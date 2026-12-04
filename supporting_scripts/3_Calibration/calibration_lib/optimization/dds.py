# Copyright 2026, Diogo Costa, diogo.costa@uevora.pt
# This file is part of OpenWQ model.

# This program, openWQ, is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

"""
Dynamically Dimensioned Search (DDS) Algorithm
==============================================

Efficient global optimization for expensive model calibration.

Reference: Tolson, B.A. and Shoemaker, C.A. (2007). "Dynamically dimensioned
search algorithm for computationally efficient watershed model calibration."
Water Resources Research, 43(1).

Key features:
- Designed for computationally expensive models (100-1000 evaluations)
- No derivative information required
- Automatically reduces search dimensionality as optimization progresses
- Simple, robust, and efficient for high-dimensional problems
"""

import numpy as np
from typing import Callable, List, Tuple, Optional, Dict, Any
import logging
from dataclasses import dataclass, field
import json
from pathlib import Path

logger = logging.getLogger(__name__)


@dataclass
class DDSResult:
    """Container for DDS optimization results."""
    best_params: np.ndarray
    best_objective: float
    param_names: List[str]
    history: List[Tuple[int, float, np.ndarray]]
    n_evaluations: int
    converged: bool = False
    convergence_reason: str = ""
    # True when the search stopped early because the next evaluation could not
    # finish before the batch job's time limit (PDDS); a --resume continues it.
    stopped_for_time: bool = False

    def to_dict(self) -> Dict:
        """Convert results to dictionary for JSON serialization."""
        return {
            "best_params": {
                name: float(val)
                for name, val in zip(self.param_names, self.best_params)
            },
            "best_objective": float(self.best_objective),
            "n_evaluations": self.n_evaluations,
            "converged": self.converged,
            "convergence_reason": self.convergence_reason,
            "stopped_for_time": bool(self.stopped_for_time),
            "history": [
                {"eval": int(h[0]), "objective": float(h[1]),
                 "params": [float(p) for p in h[2]],
                 # ParallelDDS appends a 4th element = chain id; omit otherwise.
                 **({"chain": int(h[3])} if len(h) > 3 else {})}
                for h in self.history
            ]
        }

    def save(self, filepath: Path) -> None:
        """Save results to JSON file."""
        with open(filepath, 'w') as f:
            json.dump(self.to_dict(), f, indent=2)


class DDS:
    """
    Dynamically Dimensioned Search optimizer.

    DDS is a simple, efficient, and robust algorithm for calibrating
    computationally expensive simulation models. It adaptively narrows
    the search space as the optimization progresses.

    The algorithm probabilistically perturbs fewer dimensions as iterations
    increase, focusing the search on promising regions while maintaining
    global exploration capability.
    """

    def __init__(self,
                 n_params: int,
                 bounds: List[Tuple[float, float]],
                 param_names: List[str],
                 max_evals: int,
                 r: float = 0.2,
                 seed: Optional[int] = None):
        """
        Initialize DDS optimizer.

        Parameters
        ----------
        n_params : int
            Number of parameters to optimize
        bounds : List[Tuple[float, float]]
            (min, max) bounds for each parameter
        param_names : List[str]
            Names of parameters (for reporting)
        max_evals : int
            Maximum number of objective function evaluations
        r : float
            Perturbation parameter (typically 0.2)
            Controls the standard deviation of perturbations:
            sigma_j = r * (upper_j - lower_j)
        seed : int
            Random seed for reproducibility
        """
        self.n_params = n_params
        self.bounds = np.array(bounds)
        self.param_names = param_names
        self.max_evals = max_evals
        self.r = r
        self.rng = np.random.default_rng(seed)

        # Validate inputs
        if len(bounds) != n_params:
            raise ValueError(f"bounds length ({len(bounds)}) != n_params ({n_params})")
        if len(param_names) != n_params:
            raise ValueError(f"param_names length ({len(param_names)}) != n_params ({n_params})")

        # Compute perturbation standard deviations
        self.sigma = self.r * (self.bounds[:, 1] - self.bounds[:, 0])

        logger.info(f"DDS initialized: {n_params} params, {max_evals} max evals, r={r}")

    def optimize(self,
                 objective_func: Callable[[np.ndarray], float],
                 initial_point: np.ndarray = None,
                 callback: Callable[[int, float, np.ndarray], None] = None,
                 early_stop_threshold: float = None,
                 early_stop_patience: Optional[int] = None) -> DDSResult:
        """
        Run DDS optimization.

        Parameters
        ----------
        objective_func : Callable
            Function that takes parameter array and returns scalar objective.
            The objective should be minimized (lower is better).
        initial_point : np.ndarray
            Starting point. If None, uses random point within bounds.
        callback : Callable
            Called after each evaluation: callback(eval_num, obj_val, params)
        early_stop_threshold : float
            Stop if objective falls below this value
        early_stop_patience : Optional[int]
            Stop if no improvement for this many consecutive evaluations.
            None / 0 (default) = disabled: run the full max_evals budget, as
            DDS is designed to (its perturbation radius shrinks with
            evals/max_evals, so the late evaluations do the fine-tuning).

        Returns
        -------
        DDSResult
            Optimization results including best parameters and history
        """
        history = []
        no_improvement_count = 0

        # Initialize with provided point or random
        if initial_point is not None:
            x_best = np.clip(initial_point, self.bounds[:, 0], self.bounds[:, 1])
        else:
            x_best = self._random_point()

        # Evaluate initial point
        f_best = objective_func(x_best)
        history.append((0, f_best, x_best.copy()))

        logger.info(f"DDS Eval 0: Initial objective = {f_best:.6f}")

        if callback:
            callback(0, f_best, x_best)

        # Check early stopping on initial point
        if early_stop_threshold is not None and f_best <= early_stop_threshold:
            return DDSResult(
                best_params=x_best,
                best_objective=f_best,
                param_names=self.param_names,
                history=history,
                n_evaluations=1,
                converged=True,
                convergence_reason=f"Objective below threshold ({early_stop_threshold})"
            )

        # Main DDS loop
        for i in range(1, self.max_evals):
            # Calculate probability of perturbing each dimension
            # P(i) = 1 - ln(i) / ln(max_evals)
            # This decreases from 1 to 0 as i goes from 1 to max_evals
            prob = 1.0 - np.log(i) / np.log(self.max_evals)

            # Generate new candidate by perturbing current best
            x_new = self._perturb(x_best, prob)

            # Evaluate candidate
            f_new = objective_func(x_new)

            # Update if better (greedy acceptance)
            if f_new < f_best:
                x_best = x_new
                f_best = f_new
                no_improvement_count = 0
                logger.info(f"DDS Eval {i}: New best = {f_best:.6f}")
            else:
                no_improvement_count += 1

            # Record the TRIAL actually evaluated this iteration (x_new/f_new),
            # NOT the best-so-far.  Otherwise, when DDS doesn't improve, every
            # history row is the identical initial point — which makes the
            # parameter-correlation heatmap, sensitivity scatter and evolution
            # plots degenerate (constant columns → all-NaN correlations).
            # The convergence plot derives the running best via cumulative-min
            # (results_analysis.get_convergence_data), so it's unaffected.
            history.append((i, f_new, x_new.copy()))

            # Callback keeps best-so-far (drives the --resume checkpoint, which
            # must restart from the best point, not the last trial).
            if callback:
                callback(i, f_best, x_best)

            # Check early stopping conditions
            if early_stop_threshold is not None and f_best <= early_stop_threshold:
                return DDSResult(
                    best_params=x_best,
                    best_objective=f_best,
                    param_names=self.param_names,
                    history=history,
                    n_evaluations=i + 1,
                    converged=True,
                    convergence_reason=f"Objective below threshold ({early_stop_threshold})"
                )

            if early_stop_patience and no_improvement_count >= early_stop_patience:
                return DDSResult(
                    best_params=x_best,
                    best_objective=f_best,
                    param_names=self.param_names,
                    history=history,
                    n_evaluations=i + 1,
                    converged=True,
                    convergence_reason=f"No improvement for {early_stop_patience} evaluations"
                )

        return DDSResult(
            best_params=x_best,
            best_objective=f_best,
            param_names=self.param_names,
            history=history,
            n_evaluations=self.max_evals,
            converged=False,
            convergence_reason="Maximum evaluations reached"
        )

    def _random_point(self) -> np.ndarray:
        """Generate random point within bounds."""
        return self.bounds[:, 0] + self.rng.random(self.n_params) * (
            self.bounds[:, 1] - self.bounds[:, 0])

    def _perturb(self, x: np.ndarray, prob: float) -> np.ndarray:
        """
        Perturb solution with DDS neighborhood function.

        At least one dimension is always perturbed (guaranteed exploration).
        Each dimension has probability 'prob' of being perturbed.
        """
        x_new = x.copy()

        # Decide which dimensions to perturb
        perturb_mask = self.rng.random(self.n_params) < prob

        # Ensure at least one dimension is perturbed
        if not perturb_mask.any():
            perturb_mask[self.rng.integers(self.n_params)] = True

        # Perturb selected dimensions
        for j in np.where(perturb_mask)[0]:
            x_new[j] = self._perturb_dim(x[j], j)

        return x_new

    def _perturb_dim(self, x_j: float, j: int) -> float:
        """
        Perturb a single dimension using reflection at bounds.

        Uses normal distribution with mean x_j and std sigma_j.
        Reflects at bounds to ensure feasibility.
        """
        lb, ub = self.bounds[j]

        # Normal perturbation
        x_new = x_j + self.sigma[j] * self.rng.standard_normal()

        # Reflect at bounds (keeps solution within feasible region)
        if x_new < lb:
            x_new = lb + (lb - x_new)
            # If still outside after reflection, snap to bound
            if x_new > ub:
                x_new = lb
        elif x_new > ub:
            x_new = ub - (x_new - ub)
            # If still outside after reflection, snap to bound
            if x_new < lb:
                x_new = ub

        return x_new

    def get_state(self) -> Dict[str, Any]:
        """Get optimizer state for checkpointing."""
        return {
            "rng_state": self.rng.bit_generator.state,
            "n_params": self.n_params,
            "bounds": self.bounds.tolist(),
            "param_names": self.param_names,
            "max_evals": self.max_evals,
            "r": self.r
        }

    def set_state(self, state: Dict[str, Any]) -> None:
        """Restore optimizer state from checkpoint."""
        self.rng.bit_generator.state = state["rng_state"]


class RandomSearch:
    """
    Simple random search baseline for comparison.
    """

    def __init__(self,
                 n_params: int,
                 bounds: List[Tuple[float, float]],
                 param_names: List[str],
                 max_evals: int,
                 seed: Optional[int] = None):
        """Initialize random search."""
        self.n_params = n_params
        self.bounds = np.array(bounds)
        self.param_names = param_names
        self.max_evals = max_evals
        self.rng = np.random.default_rng(seed)

    def optimize(self,
                 objective_func: Callable[[np.ndarray], float],
                 callback: Callable[[int, float, np.ndarray], None] = None) -> DDSResult:
        """Run random search optimization."""
        history = []

        # Random initial point
        x_best = self._random_point()
        f_best = objective_func(x_best)
        history.append((0, f_best, x_best.copy()))

        if callback:
            callback(0, f_best, x_best)

        for i in range(1, self.max_evals):
            x_new = self._random_point()
            f_new = objective_func(x_new)

            if f_new < f_best:
                x_best = x_new
                f_best = f_new
                logger.info(f"Random Eval {i}: New best = {f_best:.6f}")

            # Record the TRIAL actually evaluated (not best-so-far) so the
            # results analysis sees the real sampled points; convergence uses
            # cumulative-min, so it still shows the running best.
            history.append((i, f_new, x_new.copy()))

            # Callback keeps best-so-far (drives the --resume checkpoint).
            if callback:
                callback(i, f_best, x_best)

        return DDSResult(
            best_params=x_best,
            best_objective=f_best,
            param_names=self.param_names,
            history=history,
            n_evaluations=self.max_evals,
            converged=False,
            convergence_reason="Maximum evaluations reached"
        )

    def _random_point(self) -> np.ndarray:
        """Generate random point within bounds."""
        return self.bounds[:, 0] + self.rng.random(self.n_params) * (
            self.bounds[:, 1] - self.bounds[:, 0])


class ParallelDDS:
    """Parallel DDS — several independent DDS chains advanced together.

    DDS itself is strictly sequential: each step perturbs the *current best*,
    so one chain cannot be parallelised internally.  But running ``n_chains``
    INDEPENDENT chains (different seeds + initial points) and evaluating ONE
    candidate from every chain per round lets up to ``n_chains`` model runs
    proceed concurrently while preserving DDS's per-chain sample efficiency.
    The global best across all chains is returned.

    Wall-clock ≈ ``max_evals / n_chains`` sequential steps (≈ n_chains× faster);
    quality ≈ DDS, often better — N chains explore N regions and you keep the
    best, which also reduces sensitivity to the random seed / initial point.

    Unlike ``DDS``/``RandomSearch`` (whose ``optimize`` calls a single-point
    objective), this drives a BATCH objective: ``batch_objective_func(points)``
    receives a list of parameter vectors and returns a list of objective values
    (lower = better), evaluating them in parallel.  The caller wires that to the
    model runner's parallel evaluation.
    """

    def __init__(self,
                 n_params: int,
                 bounds: List[Tuple[float, float]],
                 param_names: List[str],
                 max_evals: int,
                 n_chains: int = 4,
                 r: float = 0.2,
                 seed: Optional[int] = None):
        self.n_params = n_params
        self.bounds = np.array(bounds)
        self.param_names = param_names
        self.max_evals = max_evals
        self.n_chains = max(1, int(n_chains))
        self.r = r
        # Evals per chain — at least 2 so each chain does its initial point
        # plus >=1 perturbation round (and so the prob schedule's
        # ln(evals_per_chain) denominator is never ln(1)=0).
        self.evals_per_chain = max(2, max_evals // self.n_chains)
        # One DDS engine per chain (own seed) — reused for its perturbation
        # kernel + bounds/sigma; the search loop itself is driven here so we
        # can interleave the chains round-by-round.
        self.chains = [
            DDS(n_params, bounds, param_names,
                max_evals=self.evals_per_chain, r=r,
                seed=(None if seed is None else seed + c))
            for c in range(self.n_chains)
        ]
        logger.info(
            f"ParallelDDS initialized: {self.n_chains} chains x "
            f"{self.evals_per_chain} evals = "
            f"{self.n_chains * self.evals_per_chain} total "
            f"(requested max_evals={max_evals}), {n_params} params, r={r}")

    def optimize(self,
                 batch_objective_func: Callable[[List[np.ndarray]], List[float]],
                 initial_point: np.ndarray = None,
                 callback: Callable[[int, float, np.ndarray], None] = None
                 ) -> DDSResult:
        """Advance all chains round-by-round, evaluating one candidate per
        chain per round through ``batch_objective_func`` (parallel)."""
        history = []
        eval_num = 0
        x_best = [None] * self.n_chains
        f_best = [np.inf] * self.n_chains

        # ── Round 0: an initial point for every chain ──
        init_points = []
        for c, chain in enumerate(self.chains):
            if c == 0 and initial_point is not None:
                x0 = np.clip(initial_point,
                             self.bounds[:, 0], self.bounds[:, 1])
            else:
                x0 = chain._random_point()
            init_points.append(x0)
        init_objs = batch_objective_func(init_points)
        for c in range(self.n_chains):
            x_best[c] = init_points[c]
            f_best[c] = init_objs[c]
            # 4-tuple: (eval_num, objective, params, chain_id) — the trailing
            # chain id lets the results report draw one path per chain.
            history.append((eval_num, init_objs[c], init_points[c].copy(), c))
            eval_num += 1
        gbest = int(np.argmin(f_best))
        if callback:
            callback(eval_num - 1, f_best[gbest], x_best[gbest])
        logger.info(f"ParallelDDS round 0: best of {self.n_chains} initial "
                    f"chains = {f_best[gbest]:.6f}")

        # ── Perturbation rounds ──
        for i in range(1, self.evals_per_chain):
            # DDS dimension-perturbation probability (same schedule as DDS),
            # decreasing from ~1 to ~0 across each chain's own budget.
            prob = 1.0 - np.log(i) / np.log(self.evals_per_chain)
            cands = [self.chains[c]._perturb(x_best[c], prob)
                     for c in range(self.n_chains)]
            objs = batch_objective_func(cands)
            for c in range(self.n_chains):
                if objs[c] < f_best[c]:           # greedy per-chain acceptance
                    x_best[c] = cands[c]
                    f_best[c] = objs[c]
                history.append((eval_num, objs[c], cands[c].copy(), c))
                eval_num += 1
            gbest = int(np.argmin(f_best))
            if callback:
                callback(eval_num - 1, f_best[gbest], x_best[gbest])
            logger.info(f"ParallelDDS round {i}/{self.evals_per_chain - 1}: "
                        f"global best = {f_best[gbest]:.6f}")

        gbest = int(np.argmin(f_best))
        return DDSResult(
            best_params=x_best[gbest],
            best_objective=f_best[gbest],
            param_names=self.param_names,
            history=history,
            n_evaluations=eval_num,
            converged=False,
            convergence_reason=(f"Completed {self.n_chains} parallel DDS "
                                f"chains ({eval_num} evaluations)")
        )

    def optimize_async(self,
                       chain_objective: Callable[[np.ndarray, int, int], float],
                       initial_point: np.ndarray = None,
                       callback: Callable[[int, float, np.ndarray], None] = None
                       ) -> DDSResult:
        """Run each chain on its own: a chain evaluates its next candidate as
        soon as its previous evaluation has finished, instead of waiting for
        the slowest chain of a round (as :meth:`optimize` does).

        The chains share nothing (own seed, own current best), so every chain
        draws exactly the candidates it draws in :meth:`optimize` and the result
        is the same; only the order in which evaluations finish differs.

        ``chain_objective(x, eval_num, chain)`` evaluates one candidate.
        ``eval_num`` is the candidate's number in the lockstep schedule
        (``step * n_chains + chain``), so evaluation folders are numbered as in
        :meth:`optimize`. It runs on the chain's thread; the caller serialises
        any shared work inside it.
        """
        import threading
        from concurrent.futures import ThreadPoolExecutor

        n, n_steps = self.n_chains, self.evals_per_chain
        lock = threading.Lock()
        stop = threading.Event()
        x_best = [None] * n
        f_best = [np.inf] * n
        history = []
        done = [0]
        total = n * n_steps

        def _record(eval_num, f, x, c):
            # caller holds the lock
            history.append((eval_num, f, x.copy(), c))
            done[0] += 1
            g = int(np.argmin(f_best))
            if callback:
                callback(done[0] - 1, f_best[g], x_best[g])
            if done[0] % n == 0 or done[0] == total:
                logger.info(f"ParallelDDS (chains on their own): {done[0]}/{total} "
                            f"evaluations done, global best = {f_best[g]:.6f}")

        def _run_chain(c):
            chain = self.chains[c]
            if c == 0 and initial_point is not None:
                x = np.clip(initial_point, self.bounds[:, 0], self.bounds[:, 1])
            else:
                x = chain._random_point()
            f = chain_objective(x, c, c)
            with lock:
                x_best[c], f_best[c] = x, f
                _record(c, f, x, c)
            for i in range(1, n_steps):
                if stop.is_set():
                    return
                # same dimension-perturbation schedule as optimize()
                prob = 1.0 - np.log(i) / np.log(n_steps)
                cand = chain._perturb(x_best[c], prob)
                en = i * n + c
                fc = chain_objective(cand, en, c)
                with lock:
                    if fc < f_best[c]:              # greedy per-chain acceptance
                        x_best[c], f_best[c] = cand, fc
                    _record(en, fc, cand, c)

        def _guarded(c):
            try:
                _run_chain(c)
            except BaseException:
                stop.set()                          # other chains stop after their current run
                raise

        logger.info(f"ParallelDDS: {n} chains run on their own "
                    f"({n_steps} evaluations each, no lockstep rounds)")
        with ThreadPoolExecutor(max_workers=n) as ex:
            futures = [ex.submit(_guarded, c) for c in range(n)]
        errors = [fu.exception() for fu in futures if fu.exception() is not None]
        if errors:
            raise errors[0]

        history.sort(key=lambda h: h[0])
        gbest = int(np.argmin(f_best))
        return DDSResult(
            best_params=x_best[gbest],
            best_objective=f_best[gbest],
            param_names=self.param_names,
            history=history,
            n_evaluations=len(history),
            converged=False,
            convergence_reason=(f"Completed {n} parallel DDS chains "
                                f"({len(history)} evaluations, chains on their own)")
        )


class ParallelRandom:
    """Random search that evaluates points in parallel batches.

    Random samples are independent, so up to ``batch`` of them run at once
    through a BATCH objective (same contract as :class:`ParallelDDS`).  This is
    the honest "RANDOM (parallel)" path; with ``batch == 1`` it degrades to the
    plain sequential random baseline.
    """

    def __init__(self,
                 n_params: int,
                 bounds: List[Tuple[float, float]],
                 param_names: List[str],
                 max_evals: int,
                 batch: int = 4,
                 seed: Optional[int] = None):
        self.n_params = n_params
        self.bounds = np.array(bounds)
        self.param_names = param_names
        self.max_evals = max_evals
        self.batch = max(1, int(batch))
        self.rng = np.random.default_rng(seed)

    def _random_point(self) -> np.ndarray:
        return self.bounds[:, 0] + self.rng.random(self.n_params) * (
            self.bounds[:, 1] - self.bounds[:, 0])

    def optimize(self,
                 batch_objective_func: Callable[[List[np.ndarray]], List[float]],
                 initial_point: np.ndarray = None,
                 callback: Callable[[int, float, np.ndarray], None] = None
                 ) -> DDSResult:
        history = []
        eval_num = 0
        x_best = None
        f_best = np.inf
        remaining = self.max_evals
        while remaining > 0:
            k = min(self.batch, remaining)
            pts = [self._random_point() for _ in range(k)]
            objs = batch_objective_func(pts)
            for j in range(k):
                if objs[j] < f_best:
                    x_best = pts[j]
                    f_best = objs[j]
                history.append((eval_num, objs[j], pts[j].copy()))
                eval_num += 1
            if callback:
                callback(eval_num - 1, f_best, x_best)
            remaining -= k
        return DDSResult(
            best_params=x_best,
            best_objective=f_best,
            param_names=self.param_names,
            history=history,
            n_evaluations=eval_num,
            converged=False,
            convergence_reason="Maximum evaluations reached (parallel random)"
        )
