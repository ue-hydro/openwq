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
Parallel DDS with a shared best (PDDS) and its separable variant
================================================================

``SharedParallelDDS`` — asynchronous master/worker DDS: ``n_workers`` model
runs go on at once and every worker, as soon as its run is scored, perturbs the
CURRENT BEST of the whole search (not a private chain). This is the parallel
DDS of OSTRICH (Matott): one search, many workers. The perturbation radius
schedule is the DDS one (Tolson & Shoemaker, 2007) over the total number of
evaluations. Compare ``ParallelDDS`` (independent chains that never share).

``SeparableParallelDDS`` — for problems whose parameters fall in GROUPS that
are each scored by their OWN objective and do not affect each other's (e.g. the
zones of one level of a sub-basin cascade: different stations, none upstream of
another). Every evaluation carries a candidate for EVERY group (each group's
block perturbed around that group's own best), and each group keeps its block
when its own objective improves. One model run therefore advances all groups at
once. The combined best (blocks taken from different runs) is evaluated once at
the end so its pooled objective and series are on disk.

Both support:

* a convergence stop - the search ends when the best objective (each group's,
  for the separable variant) has improved by less than ``convergence_tol`` over
  the last ``convergence_window`` completed evaluations;
* a time limit - no new evaluation is started when it would not finish before
  ``deadline`` (epoch seconds; estimated from the runs done so far, starting from
  ``prior_durations``, the run times measured earlier in the same calibration, so
  the first runs of a new cascade stage are not started late in a job when they
  cannot finish), so a batch job does not kill runs half-way; the result is
  flagged ``stopped_for_time`` and a ``--resume`` continues;
* a resumed search - ``schedule_offset`` continues the perturbation-radius
  schedule where the previous job left it, and ``prior`` evaluations seed the
  best point(s) and the convergence trace.

Evaluation order is asynchronous (whichever run finishes first is scored
first), so a run is reproducible in distribution, not bit-for-bit.
"""

import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from typing import Any, Callable, Dict, Hashable, List, Optional, Sequence, Tuple

import numpy as np

from .dds import DDS, DDSResult

logger = logging.getLogger(__name__)


def _improved_less_than(trace: Sequence[float], window: int, tol: float) -> bool:
    """True when ``trace`` (best-so-far after each completed evaluation, lower
    is better) improved by less than ``tol`` over its last ``window`` entries."""
    if window <= 0 or len(trace) <= window:
        return False
    old, now = trace[-1 - window], trace[-1]
    if not np.isfinite(old):
        return False
    return (old - now) < tol


class _RunClock:
    """Wall-clock of the evaluations, to decide whether one more fits before
    the deadline."""

    def __init__(self, deadline: Optional[float], margin: float = 1.10,
                 prior_durations: Optional[Sequence[float]] = None):
        self.deadline = float(deadline) if deadline else None
        self.margin = float(margin)
        # run times measured earlier in the same calibration (earlier cascade
        # stages, earlier jobs of this stage): without them a new stage would
        # start its first runs however little time the job has left
        self.durations: List[float] = [float(d) for d in (prior_durations or [])
                                       if d is not None and np.isfinite(d) and float(d) > 0]

    def fits(self) -> bool:
        if not self.deadline:
            return True
        if not self.durations:          # nothing measured yet: the first runs always start
            return True
        d = np.asarray(self.durations, dtype=float)
        # long runs vary (stiff parameter sets run up to ~2x slower): budget for a
        # slow one - the 90th percentile once a few are measured, else the longest
        if d.size >= 5:
            need = max(float(np.median(d)) * 1.25, float(np.percentile(d, 90))) * self.margin
        else:
            need = float(d.max()) * 1.25 * self.margin
        return time.time() + need <= self.deadline


class SharedParallelDDS:
    """Asynchronous parallel DDS whose workers share one current best."""

    def __init__(self,
                 n_params: int,
                 bounds: List[Tuple[float, float]],
                 param_names: List[str],
                 max_evals: int,
                 n_workers: int = 4,
                 r: float = 0.2,
                 seed: Optional[int] = None,
                 n_random_starts: Optional[int] = None,
                 convergence_tol: Optional[float] = None,
                 convergence_window: Optional[int] = None,
                 deadline: Optional[float] = None,
                 schedule_offset: int = 0,
                 prior_durations: Optional[Sequence[float]] = None):
        self.n_params = int(n_params)
        self.bounds = np.array(bounds, dtype=float)
        self.param_names = list(param_names)
        self.max_evals = max(1, int(max_evals))
        self.n_workers = max(1, int(n_workers))
        # Random starts besides the initial point (fresh search: one per
        # worker, so the first wave explores; resumed search: none).
        if n_random_starts is None:
            n_random_starts = self.n_workers - 1
        self.n_random_starts = max(0, min(int(n_random_starts), self.max_evals - 1))
        self.tol = (float(convergence_tol) if convergence_tol not in (None, "", 0) else None)
        self.window = int(convergence_window or 2 * self.n_workers)
        self.clock = _RunClock(deadline, prior_durations=prior_durations)
        self.offset = max(0, int(schedule_offset or 0))
        self.engine = DDS(self.n_params, bounds, self.param_names,
                          max_evals=self.max_evals, r=r, seed=seed)
        logger.info(
            "PDDS (shared best) initialized: %d workers, budget %d evaluations, "
            "%d params, %d random starts, convergence %s, time limit %s",
            self.n_workers, self.max_evals, self.n_params, self.n_random_starts,
            (f"< {self.tol:g} over {self.window} evaluations" if self.tol else "OFF"),
            (time.strftime('%Y-%m-%d %H:%M', time.localtime(self.clock.deadline))
             if self.clock.deadline else "none"))

    def _prob(self, k: int) -> float:
        """DDS probability of perturbing a dimension for the k-th perturbation
        (1-based) of the whole search (previous jobs included)."""
        n_pert = max(2, self.offset + self.max_evals - self.n_random_starts - 1)
        i = max(1, self.offset + k)
        return max(0.0, 1.0 - np.log(i) / np.log(n_pert))

    def optimize_async(self,
                       objective: Callable[[np.ndarray, int, int], float],
                       initial_point: np.ndarray = None,
                       callback: Callable[[int, float, np.ndarray], None] = None,
                       prior_objectives: Optional[Sequence[float]] = None
                       ) -> DDSResult:
        """``objective(x, eval_num, worker)`` evaluates one candidate (it runs
        on the worker's thread; the caller serialises shared work inside it).
        ``prior_objectives``: objectives of the evaluations of earlier jobs, in
        evaluation order (seeds the convergence trace)."""
        lock = threading.Lock()
        stop = threading.Event()
        reason = {"why": "Maximum evaluations reached"}
        trace: List[float] = []
        best = {"x": None, "f": np.inf}
        for f in (prior_objectives or []):
            if f is not None and np.isfinite(f) and f < best["f"]:
                best["f"] = float(f)
            trace.append(best["f"])
        if initial_point is not None:
            x0 = np.clip(np.asarray(initial_point, dtype=float),
                         self.bounds[:, 0], self.bounds[:, 1])
        else:
            x0 = self.engine._random_point()
        if prior_objectives:
            best["x"] = x0.copy()           # the resumed best point (its objective = min prior)
        history: List[Tuple[int, float, np.ndarray, int]] = []
        counters = {"next": 0, "pert": 0, "done": 0}
        timed_out = {"flag": False}

        def _next_candidate():
            # caller holds the lock; returns (eval_num, x) or None when done
            if stop.is_set():
                return None
            k = counters["next"]
            if k >= self.max_evals:
                return None
            if not self.clock.fits():
                timed_out["flag"] = True
                return None
            counters["next"] += 1
            if k == 0 and not prior_objectives:
                return k, x0.copy()
            if k <= self.n_random_starts and not prior_objectives:
                return k, self.engine._random_point()
            if best["x"] is None:           # nothing scored yet: perturb the start point
                base = x0
            else:
                base = best["x"]
            counters["pert"] += 1
            return k, self.engine._perturb(base, self._prob(counters["pert"]))

        def _worker(w):
            while True:
                with lock:
                    nxt = _next_candidate()
                if nxt is None:
                    return
                k, x = nxt
                t0 = time.time()
                f = float(objective(x, k, w))
                with lock:
                    self.clock.durations.append(time.time() - t0)
                    if np.isfinite(f) and f < best["f"]:
                        best["x"], best["f"] = x.copy(), f
                    history.append((k, f, x.copy(), w))
                    trace.append(best["f"])
                    counters["done"] += 1
                    if callback and best["x"] is not None:
                        callback(counters["done"] - 1, best["f"], best["x"])
                    if counters["done"] % self.n_workers == 0:
                        logger.info("PDDS: %d evaluations done, best = %.6f",
                                    counters["done"], best["f"])
                    if (self.tol and counters["done"] > self.n_random_starts
                            and _improved_less_than(trace, self.window, self.tol)):
                        if not stop.is_set():
                            reason["why"] = (f"Converged: best improved by less than "
                                             f"{self.tol:g} over the last {self.window} "
                                             f"evaluations")
                            logger.info("PDDS: %s - no new evaluations are started",
                                        reason["why"])
                        stop.set()

        def _guarded(w):
            try:
                _worker(w)
            except BaseException:
                stop.set()
                raise

        with ThreadPoolExecutor(max_workers=self.n_workers) as ex:
            futures = [ex.submit(_guarded, w) for w in range(self.n_workers)]
        errors = [fu.exception() for fu in futures if fu.exception() is not None]
        if errors:
            raise errors[0]
        if timed_out["flag"] and not stop.is_set():
            reason["why"] = ("Stopped before the job's time limit (the next evaluation "
                             "would not finish); resume to continue")
        history.sort(key=lambda h: h[0])
        x_best = best["x"] if best["x"] is not None else x0
        return DDSResult(
            best_params=x_best, best_objective=best["f"],
            param_names=self.param_names, history=history,
            n_evaluations=len(history),
            converged=stop.is_set() and reason["why"].startswith("Converged"),
            convergence_reason=reason["why"],
            stopped_for_time=bool(timed_out["flag"] and not stop.is_set()))


class SeparableParallelDDS:
    """Parallel DDS for parameter groups that are each scored by their own
    objective (see the module docstring)."""

    def __init__(self,
                 n_params: int,
                 bounds: List[Tuple[float, float]],
                 param_names: List[str],
                 groups: Dict[Hashable, List[int]],
                 max_evals: int,
                 n_workers: int = 4,
                 r: float = 0.2,
                 seed: Optional[int] = None,
                 convergence_tol: Optional[float] = None,
                 convergence_window: Optional[int] = None,
                 deadline: Optional[float] = None,
                 schedule_offset: int = 0,
                 prior_durations: Optional[Sequence[float]] = None):
        self.n_params = int(n_params)
        self.bounds = np.array(bounds, dtype=float)
        self.param_names = list(param_names)
        self.groups = {g: [int(i) for i in idx] for g, idx in groups.items() if idx}
        seen = [i for idx in self.groups.values() for i in idx]
        if len(seen) != len(set(seen)):
            raise ValueError("SeparableParallelDDS: a parameter belongs to two groups")
        self.ungrouped = [i for i in range(self.n_params) if i not in set(seen)]
        if self.ungrouped:
            logger.warning("SeparableParallelDDS: %d parameter(s) in no group stay at their "
                           "start value: %s", len(self.ungrouped),
                           [self.param_names[i] for i in self.ungrouped])
        self.max_evals = max(2, int(max_evals))
        self.n_workers = max(1, int(n_workers))
        self.tol = (float(convergence_tol) if convergence_tol not in (None, "", 0) else None)
        self.window = int(convergence_window or 2 * self.n_workers)
        self.clock = _RunClock(deadline, prior_durations=prior_durations)
        self.offset = max(0, int(schedule_offset or 0))
        self.engine = DDS(self.n_params, bounds, self.param_names,
                          max_evals=self.max_evals, r=r, seed=seed)
        logger.info(
            "Separable PDDS initialized: %d groups (%s values each), %d workers, budget %d "
            "evaluations, convergence %s", len(self.groups),
            "/".join(sorted({str(len(v)) for v in self.groups.values()})),
            self.n_workers, self.max_evals,
            (f"< {self.tol:g} per group over {self.window} evaluations" if self.tol else "OFF"))

    def _prob(self, k: int) -> float:
        n_pert = max(2, self.offset + self.max_evals - 2)
        i = max(1, self.offset + k)
        return max(0.0, 1.0 - np.log(i) / np.log(n_pert))

    def _perturb_block(self, x: np.ndarray, idx: List[int], prob: float) -> None:
        """Perturb dimensions ``idx`` of ``x`` in place (DDS neighbourhood,
        at least one dimension of the block)."""
        rng = self.engine.rng
        mask = rng.random(len(idx)) < prob
        if not mask.any():
            mask[rng.integers(len(idx))] = True
        for j, m in zip(idx, mask):
            if m:
                x[j] = self.engine._perturb_dim(x[j], j)

    def optimize_async(self,
                       objective: Callable[[np.ndarray, int, int], Tuple[float, Dict[Hashable, float]]],
                       initial_point: np.ndarray = None,
                       callback: Callable[[int, float, np.ndarray], None] = None,
                       prior: Optional[Sequence[Tuple[np.ndarray, Dict[Hashable, float]]]] = None
                       ) -> DDSResult:
        """``objective(x, eval_num, worker) -> (pooled, {group: objective})``.
        ``prior``: (x, per-group objectives) of earlier jobs' evaluations, in
        evaluation order; each group starts from its best block among them."""
        lock = threading.Lock()
        stop = threading.Event()
        timed_out = {"flag": False}
        x0 = (np.clip(np.asarray(initial_point, dtype=float), self.bounds[:, 0], self.bounds[:, 1])
              if initial_point is not None else self.engine._random_point())
        xb = x0.copy()                                   # combined best
        fb = {g: np.inf for g in self.groups}           # each group's best objective
        traces = {g: [] for g in self.groups}
        evaluated: List[np.ndarray] = []
        for xp, fg in (prior or []):
            xp = np.asarray(xp, dtype=float)
            evaluated.append(xp)
            for g, idx in self.groups.items():
                f = (fg or {}).get(g)
                if f is not None and np.isfinite(f) and f < fb[g]:
                    fb[g] = float(f)
                    xb[idx] = xp[idx]
                traces[g].append(fb[g])
        history: List[Tuple[int, float, np.ndarray, int]] = []
        counters = {"next": 0, "pert": 0, "done": 0}
        pooled_best = {"f": np.inf}
        resumed = bool(prior)

        def _all_converged():
            if not self.tol:
                return False
            return all(_improved_less_than(traces[g], self.window, self.tol) for g in self.groups)

        def _next_candidate():
            if stop.is_set():
                return None
            k = counters["next"]
            if k >= self.max_evals - 1:                 # keep one for the combined best
                return None
            if not self.clock.fits():
                timed_out["flag"] = True
                return None
            counters["next"] += 1
            if k == 0 and not resumed:
                return k, x0.copy()
            counters["pert"] += 1
            x = xb.copy()
            for g, idx in self.groups.items():
                self._perturb_block(x, idx, self._prob(counters["pert"]))
            return k, x

        def _record(k, x, f, fg, w):
            history.append((k, f, x.copy(), w))
            if np.isfinite(f) and f < pooled_best["f"]:
                pooled_best["f"] = f
            for g, idx in self.groups.items():
                v = (fg or {}).get(g)
                if v is not None and np.isfinite(v) and v < fb[g]:
                    fb[g] = float(v)
                    xb[idx] = x[idx]
                traces[g].append(fb[g])
            evaluated.append(x.copy())
            counters["done"] += 1

        def _worker(w):
            while True:
                with lock:
                    nxt = _next_candidate()
                if nxt is None:
                    return
                k, x = nxt
                t0 = time.time()
                f, fg = objective(x, k, w)
                with lock:
                    self.clock.durations.append(time.time() - t0)
                    _record(k, x, float(f), fg, w)
                    if callback:
                        # checkpoint: the combined best (the point a resume restarts from)
                        callback(counters["done"] - 1, pooled_best["f"], xb.copy())
                    if counters["done"] % self.n_workers == 0:
                        n_conv = sum(_improved_less_than(traces[g], self.window, self.tol or 0)
                                     for g in self.groups) if self.tol else 0
                        logger.info("Separable PDDS: %d evaluations done; %d/%d groups converged",
                                    counters["done"], n_conv, len(self.groups))
                    if _all_converged() and not stop.is_set():
                        logger.info("Separable PDDS: every group improved by less than %g over "
                                    "the last %d evaluations - no new evaluations are started",
                                    self.tol, self.window)
                        stop.set()

        def _guarded(w):
            try:
                _worker(w)
            except BaseException:
                stop.set()
                raise

        with ThreadPoolExecutor(max_workers=self.n_workers) as ex:
            futures = [ex.submit(_guarded, w) for w in range(self.n_workers)]
        errors = [fu.exception() for fu in futures if fu.exception() is not None]
        if errors:
            raise errors[0]

        converged = stop.is_set()
        stopped_for_time = bool(timed_out["flag"] and not converged)
        # The combined best: blocks taken from different runs -> run it once so
        # its pooled objective and series are on disk (skipped when it is an
        # evaluated point, or when the job is out of time: the resume does it).
        f_comb = None
        if not stopped_for_time:
            same = [i for i, xe in enumerate(evaluated) if np.allclose(xe, xb, rtol=0, atol=1e-12)]
            if same:
                own = [h for h in history if np.allclose(h[2], xb, rtol=0, atol=1e-12)]
                f_comb = own[0][1] if own else None
            if f_comb is None and self.clock.fits():
                k = counters["next"]
                logger.info("Separable PDDS: evaluating the combined best (evaluation %d)", k)
                f, fg = objective(xb.copy(), k, 0)
                _record(k, xb, float(f), fg, 0)
                f_comb = float(f)
            elif f_comb is None:
                stopped_for_time = True
        history.sort(key=lambda h: h[0])
        if f_comb is None:
            f_comb = min((h[1] for h in history), default=np.inf)
        if converged:
            why = (f"Converged: every group improved by less than {self.tol:g} over the "
                   f"last {self.window} evaluations")
        elif stopped_for_time:
            why = ("Stopped before the job's time limit (the next evaluation would not "
                   "finish); resume to continue")
        else:
            why = "Maximum evaluations reached"
        return DDSResult(
            best_params=xb, best_objective=float(f_comb),
            param_names=self.param_names, history=history,
            n_evaluations=len(history), converged=converged,
            convergence_reason=why, stopped_for_time=stopped_for_time)
