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
Calibration Driver
==================

Main entry point for running OpenWQ calibration.
Orchestrates parameter handling, model execution, and optimization.
"""

import os
import sys
import shutil
import json
import logging
import time
from pathlib import Path
from typing import Dict, List, Any, Optional
from datetime import datetime
import numpy as np

# Setup logging before imports
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# Import calibration modules (relative imports since we're inside calibration_lib)
from .parameter_handler import ParameterHandler
from .model_runner import ModelRunner, HPCJobGenerator
from .objective_functions import ObjectiveFunction
from .checkpoint import CheckpointManager
from .optimization.dds import (DDS, DDSResult, RandomSearch,
                               ParallelDDS, ParallelRandom)
from .optimization.pdds import SharedParallelDDS, SeparableParallelDDS
from .sensitivity.morris_screening import MorrisScreening
from .sensitivity.sobol_analysis import SobolAnalysis
from .postprocessing.results_analysis import ResultsAnalyzer


# Filename of the machine-readable snapshot the running calibration persists
# (alongside the HTML report) so a *separate* `--report` process can regenerate
# the report from the latest on-disk state while the run is still going.
_LIVE_SNAPSHOT_NAME = "live_report_snapshot.json"


# Human-readable names for the calibration scheme, shown in the per-eval
# banner so it's obvious which algorithm produced each simulation.
_ALGO_DISPLAY = {
    "DDS": "DDS sequential",
    "DDS_PARALLEL": "DDS parallel chains",
    "PARALLEL_DDS": "DDS parallel chains",
    "PDDS": "DDS parallel, shared best",
    "RANDOM": "RANDOM parallel",
}

# Written in <work_dir>/results when a search stopped because the next
# evaluation would not finish before the batch job's time limit: the stage is
# NOT complete, a --resume continues it (and removes the marker).
STOPPED_FOR_TIME_MARKER = "STOPPED_FOR_TIME.txt"

# Written in <work_dir>/results after a separable search (a cascade level with
# several zones): the evaluation whose parameter values the search KEPT. That is
# the combined best (each zone's values from its own best run, evaluated once
# at the end), which is not always the run with the lowest pooled objective.
# The results files, the report and the output pruning follow this record.
KEPT_EVAL_FILE = "kept_evaluation.json"


def _kept_eval_dir(work_dir) -> Optional[str]:
    """Folder of the evaluation named in ``results/kept_evaluation.json`` when
    its model output is still on disk, else ``None``."""
    try:
        with open(Path(work_dir) / "results" / KEPT_EVAL_FILE) as f:
            rec = json.load(f)
        d = Path(work_dir) / "evaluations" / str(rec["folder"])
        if d.is_dir() and any((d / "openwq_out").rglob("*.h5")):
            return str(d)
    except Exception:
        pass
    return None


def _job_deadline(reserve_min: Optional[float] = None) -> Optional[float]:
    """Epoch seconds by which the last evaluation must have finished, or None
    when not running in a batch job with a time limit.

    The job's end time comes from ``OWQ_JOB_END_EPOCH`` (explicit), else
    ``SLURM_JOB_END_TIME`` (Slurm >= 23.02 sets it in the batch environment),
    else ``squeue -j $SLURM_JOB_ID -o %e``. ``reserve_min`` minutes (default
    ``OWQ_JOB_END_RESERVE_MIN`` or 45) are kept free for the end-of-stage work
    (scoring, results report)."""
    import subprocess as _sp
    from datetime import datetime as _dt
    end = None
    for var in ("OWQ_JOB_END_EPOCH", "SLURM_JOB_END_TIME"):
        v = os.environ.get(var)
        if v:
            try:
                end = float(v)
                break
            except ValueError:
                pass
    if end is None and os.environ.get("SLURM_JOB_ID"):
        try:
            out = _sp.run(["squeue", "-h", "-j", os.environ["SLURM_JOB_ID"], "-o", "%e"],
                          capture_output=True, text=True, timeout=30).stdout.strip()
            if out and out not in ("N/A", "Unknown", "NONE"):
                end = _dt.strptime(out.splitlines()[0].strip(), "%Y-%m-%dT%H:%M:%S").timestamp()
        except Exception as e:
            logger.debug(f"job end time not read from squeue: {e}")
    if end is None:
        return None
    if reserve_min is None:
        try:
            reserve_min = float(os.environ.get("OWQ_JOB_END_RESERVE_MIN", "45"))
        except ValueError:
            reserve_min = 45.0
    return end - 60.0 * float(reserve_min)


_CASCADE_PROGRESS = ""   # set while a sub-basin cascade stage runs (shown in the banner)


def _print_eval_banner(eval_id, max_evals=None, best_obj=None, algorithm=None):
    """Print a prominent, colour-highlighted banner for each calibration
    simulation so its number stands out in the terminal amid the model's own
    (mizuRoute/openWQ) output. ANSI colour is used only when stdout is a TTY,
    so log files / pipes stay clean."""
    try:
        use_color = bool(sys.stdout.isatty())
    except Exception:
        use_color = False
    BOLD = "\033[1;96m" if use_color else ""   # bold bright cyan
    DIM  = "\033[0;90m" if use_color else ""   # grey
    RST  = "\033[0m"    if use_color else ""
    total = f" / {max_evals}" if max_evals else ""
    scheme = ""
    if algorithm:
        scheme = f" [{_ALGO_DISPLAY.get(algorithm, algorithm)}]"
    best = ""
    if best_obj is not None and best_obj < 1e9:
        best = f"{DIM}      best so far: {best_obj:.4g}{RST}"
    bar = "═" * 66
    print(f"\n{BOLD}{bar}{RST}", flush=True)
    if _CASCADE_PROGRESS:
        print(f"{BOLD}  ▶  {_CASCADE_PROGRESS}{RST}", flush=True)
    print(f"{BOLD}  ▶  SIMULATION {eval_id}{total}{scheme}{RST}{best}", flush=True)
    print(f"{BOLD}{bar}{RST}", flush=True)


def _json_default(o):
    """json.dump default: make numpy scalars / arrays serialisable."""
    try:
        import numpy as _np
        if isinstance(o, _np.integer):
            return int(o)
        if isinstance(o, _np.floating):
            return float(o)
        if isinstance(o, _np.ndarray):
            return o.tolist()
    except Exception:
        pass
    return str(o)


def _render_results_report_proc(kw):
    """Child-process entry: render an interim results report.

    Runs in a separate (spawned) process so the evaluations keep running while
    the HTML is built; the report is CPU-heavy Python and would otherwise hold
    the interpreter for minutes on large basins. Best-effort."""
    try:
        from . import Gen_Calibration_Results_Report as _GRR
        _GRR.generate_results_report(**kw)
    except Exception:
        pass


def _write_live_snapshot(results_dir, calibration_results,
                         calibration_settings, in_progress):
    """Persist a JSON snapshot of the current results so a separate
    ``--report`` invocation can rebuild the HTML report from disk mid-run.

    The HTML report itself is throttled; this snapshot is the authoritative,
    machine-readable state (calibration history + settings + in_progress flag).
    Best-effort: never raise into the calibration loop.
    """
    try:
        results_dir = Path(results_dir)
        results_dir.mkdir(parents=True, exist_ok=True)
        snap = {
            "in_progress": bool(in_progress),
            "timestamp": datetime.now().isoformat(),
            "calibration_results": calibration_results,
            "calibration_settings": calibration_settings,
        }
        with open(results_dir / _LIVE_SNAPSHOT_NAME, "w") as f:
            json.dump(snap, f, indent=2, default=_json_default)
    except Exception as _e:
        logger.debug(f"Live snapshot skipped: {_e}")


def _count_sensitivity_evals(work_dir) -> int:
    """Count completed sensitivity model runs by their eval folders.

    Sensitivity samples use eval ids 10000+i (see _run_sensitivity_analysis),
    so their working dirs are evaluations/eval_1XXXX (id >= 10000).  Lets a
    separate ``--report`` process show Morris/Sobol progress while the
    screening is still running (sensitivity_results.json only appears at the
    very end).
    """
    try:
        evdir = Path(work_dir) / "evaluations"
        if not evdir.is_dir():
            return 0
        n = 0
        for p in evdir.glob("eval_*"):
            try:
                if int(p.name.split("_")[-1]) >= 10000:
                    n += 1
            except (ValueError, IndexError):
                continue
        return n
    except Exception:
        return 0


def _validate_observation_csv(path: str, obs_source: str) -> str:
    """Make sure the observation path is a calibration-ready CSV.

    For ``observation_data_source = "grqa"`` the model config gives a path
    to the raw GRQA database *directory* (per-species ``*_GRQA.csv`` files).
    That cannot be fed straight to the objective function, which expects a
    single prepared CSV (``datetime, reach_id, species, value, units,
    source, [is_primary]``).  Fail here with actionable guidance instead of
    letting ``pd.read_csv`` raise a cryptic ``IsADirectoryError`` deep in
    the objective function.
    """
    if obs_source == "skip" or not path:
        return path
    if os.path.isdir(path):
        raise ValueError(
            "Observation path is a directory, not a prepared calibration "
            f"CSV:\n    {path}\n\n"
            "The GRQA database has not been clipped/prepared for this basin "
            "yet.\n"
            "Run your MODEL-CONFIG script once first — it clips GRQA to the "
            "basin and writes:\n"
            "    <dir2save_input_files>/openwq_in/obs_clipped_data/"
            "observations_all_sources.csv\n"
            "The calibration then reshapes that automatically (no "
            "re-download).\n\n"
            "Alternatively, set in your model config:\n"
            "      observation_data_source = \"user_csv\"\n"
            "      user_observation_csv    = \"<your_observations.csv>\"\n"
            "  with columns: datetime, reach_id, species, value, units, "
            "source, [is_primary]."
        )
    return path


def _maybe_clean_work_dir(work_dir: Path, resume: bool = False,
                          clean=None) -> None:
    """Offer to clear stale evaluation folders / old results before a run.

    A previous run (especially one with MORE evaluations) leaves ``eval_*``
    folders behind that don't belong to the new calibration.  This detects
    them and, on an interactive terminal, asks whether to delete them for a
    clean run.  Never cleans when resuming.

    ``clean`` can force the decision (True/False) for non-interactive use;
    when None it prompts (interactive) or keeps + warns (non-interactive).
    """
    if resume:
        return
    evals = work_dir / "evaluations"
    stale = sorted(evals.glob("eval_*")) if evals.is_dir() else []
    if not stale:
        return

    n = len(stale)
    decision = clean
    if decision is None:
        if sys.stdin.isatty():
            print(f"\n  The calibration work dir already contains {n} "
                  f"evaluation folder(s) from a previous run:")
            print(f"      {evals}")
            print("  These may be stale (e.g. left over from a run with more "
                  "evaluations) and don't belong to this calibration.")
            try:
                resp = input("  Delete them (and old results) for a clean "
                             "run? [y/N]: ").strip().lower()
            except EOFError:
                resp = ""
            decision = resp in ("y", "yes")
        else:
            decision = False
            logger.warning(
                f"{n} stale evaluation folder(s) found in {evals} "
                f"(non-interactive run — left in place; pass "
                f"clean_work_dir=True to auto-clean).")

    if decision:
        # Before deleting, preserve a % progress reference: the largest
        # openWQ output among the eval dirs about to be removed.  Otherwise a
        # clean run loses the only reference (no eval has necessarily
        # completed yet to persist one) and the live % can't be shown.
        try:
            best = max((ModelRunner._openwq_out_bytes(d) for d in stale),
                       default=0)
            ref_file = work_dir / ".openwq_output_reference.txt"
            prev = 0
            if ref_file.is_file():
                try:
                    prev = int(ref_file.read_text().strip())
                except (ValueError, OSError):
                    prev = 0
            if best > prev:
                ref_file.write_text(str(int(best)))
        except (OSError, ValueError):
            pass

        shutil.rmtree(evals, ignore_errors=True)
        evals.mkdir(parents=True, exist_ok=True)
        # Clear old results (plots / history) too so runs don't mix.
        results = work_dir / "results"
        if results.is_dir():
            shutil.rmtree(results, ignore_errors=True)
        results.mkdir(parents=True, exist_ok=True)
        logger.info(
            f"Cleaned {n} stale evaluation folder(s) and old results for a "
            f"fresh run.")
    else:
        logger.info("Keeping existing folders (stale evaluations from a "
                    "previous run may remain).")


class _FixedParamsHandler:
    """Parameter handler that appends fixed-value parameters (dicts with a
    ``value`` key) to every setup/apply call and delegates everything else."""

    def __init__(self, handler, fixed_parameters):
        self._h = handler
        self._fixed = [dict(p) for p in fixed_parameters]
        self._vals = np.array([float(p["value"]) for p in self._fixed])

    def _join(self, params, values):
        return (list(params) + self._fixed,
                np.concatenate([np.asarray(values, dtype=float), self._vals]))

    def setup_working_directory(self, eval_id, calibration_parameters=None,
                                params_real=None, *a, **k):
        if calibration_parameters is not None and params_real is not None:
            calibration_parameters, params_real = self._join(calibration_parameters, params_real)
        return self._h.setup_working_directory(eval_id, calibration_parameters, params_real, *a, **k)

    def apply_parameters(self, eval_dir, calibration_parameters, params_real, *a, **k):
        calibration_parameters, params_real = self._join(calibration_parameters, params_real)
        return self._h.apply_parameters(eval_dir, calibration_parameters, params_real, *a, **k)

    def __getattr__(self, name):
        return getattr(self._h, name)


def run_calibration(
        # Paths
        calibration_work_dir: str,
        base_model_config_dir: str = None,
        observation_data_path: str = None,
        test_case_dir: str = None,

        # Integrated config (preferred — replaces paths + container args)
        model_config: Optional[Dict[str, Any]] = None,

        # Chained models (SUMMA-openWQ -> mizuRoute-openWQ, ...): ORDERED list
        # of loaded model_config dicts (upstream first, last = validated). When
        # given with >1 entry, each evaluation runs the whole chain and the LAST
        # model's output is scored. A 1-element list == single-model (default).
        model_chain: Optional[List[Dict[str, Any]]] = None,

        # Container runtime
        container_runtime: str = None,
        docker_container_name: str = None,
        docker_compose_path: str = None,
        apptainer_sif_path: str = None,
        apptainer_bind_path: str = None,
        executable_name: str = "mizuroute_lakes_openwq_Release",
        executable_args: str = "",
        file_manager_path: str = None,
        executable_full_path: str = None,
        command_template: str = None,
        # SUMMA with internally coupled mizuRoute: host path of the mizuRoute
        # TOML (-c). Filled from the model config when left None.
        mizuroute_config_path: str = None,

        # Calibration parameters
        calibration_parameters: List[Dict] = None,

        # Hybrid physics-ML (activated in the report's ML tab). Layer 1A
        # regionalization is already expanded into calibration_parameters by the
        # run script (extract_parameters.apply_regionalize_to_params), so it
        # needs nothing here. Layer 2 closures / Layer 1B runtime NNs reference
        # trained weight files; they are ACCEPTED here so the generated script
        # runs, but their per-evaluation injection into the openWQ JSON is not
        # active yet (a follow-up) — a warning is logged if they are provided.
        ml_closures: Optional[Dict] = None,
        ml_runtime: Optional[Dict] = None,

        # Calibration settings
        algorithm: str = "DDS",
        max_evaluations: int = 500,
        n_parallel: int = 1,
        objective_function: str = "KGE",
        objective_weights: Dict[str, float] = None,
        calibration_targets: Dict = None,
        random_seed: int = None,
        # DDS early stop ("patience"): None/0 = OFF (run the full budget);
        # N = stop after N consecutive evaluations without improvement.
        # Sequential DDS only (parallel chains / RANDOM always run the budget).
        early_stop_patience: Optional[int] = None,

        # Sensitivity analysis
        run_sensitivity_first: bool = False,
        sensitivity_method: str = "morris",
        sensitivity_morris_trajectories: int = 10,
        sensitivity_morris_levels: int = 4,
        sensitivity_sobol_samples: int = 1024,
        sensitivity_threshold: float = 0.1,

        # HPC settings
        hpc_enabled: bool = False,
        hpc_scheduler: str = "slurm",
        hpc_partition: str = "standard",
        hpc_walltime: str = "24:00:00",
        hpc_nodes: int = 1,
        hpc_tasks_per_node: int = 4,
        hpc_memory: str = "8G",
        hpc_max_concurrent_jobs: int = 50,

        # Control
        resume: bool = False,
        **kwargs
) -> Dict:
    """
    Run complete calibration workflow.

    Returns
    -------
    Dict
        Calibration results including best parameters and diagnostics
    """

    # ── Sub-basin cascade calibration ──
    # `cascade={...}` (from the setup report's Sub-basins card) turns this call
    # into a sequence of ordinary calibrations, one per topological level of
    # the gauged zones, run by cascade.run_cascade with these same arguments.
    # Each stage comes back here with `_cascade_stage` set.
    _cascade_cfg = kwargs.get("cascade")
    if (isinstance(_cascade_cfg, dict) and _cascade_cfg.get("enabled", True)
            and not kwargs.get("_cascade_stage")):
        _call = {k: v for k, v in locals().items() if k not in ("kwargs", "_cascade_cfg")}
        _call.update(kwargs)
        try:
            from .cascade import run_cascade
        except ImportError:                    # pragma: no cover
            from cascade import run_cascade
        return run_cascade(**_call)

    start_time = datetime.now()

    # Setup
    work_dir = Path(calibration_work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / "results").mkdir(exist_ok=True)
    (work_dir / "logs").mkdir(exist_ok=True)

    # Setup file logging
    log_file = work_dir / "calibration.log"
    file_handler = logging.FileHandler(log_file)
    file_handler.setFormatter(logging.Formatter(
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
    ))
    logging.getLogger().addHandler(file_handler)

    # Hybrid physics-ML: Layer 2 flux closures + Layer 1B runtime NNs are
    # injected into each evaluation's openWQ JSON by the parameter handler
    # (single-model directly; chain split per model). Layer 1A regionalization
    # arrives as ordinary sub-params (handled upstream via
    # apply_regionalize_to_params). Empty = pure physics.
    if ml_closures:
        _cal = sum(1 for v in ml_closures.values()
                   if isinstance(v, dict) and v.get("mode") == "calibrated")
        _pre = len(ml_closures) - _cal
        logger.info("Hybrid ML: %d Layer-2 closure(s) will be injected per "
                    "evaluation (%d DDS-calibrated, %d pretrained).",
                    len(ml_closures), _cal, _pre)
        if _cal:
            logger.info("Hybrid ML: %d closure(s) are DDS-calibrated — their "
                        "(cw, cb) weights are fit during calibration; no "
                        "offline training or weights file needed.", _cal)
        if _pre:
            logger.info("Hybrid ML: pretrained closures act only if their "
                        "weights file exists and alpha != 0 (watch for "
                        "'ML INERT' in the per-evaluation log).")
    if ml_runtime:
        logger.info("Hybrid ML: %d Layer-1B runtime-NN parameter(s) will be "
                    "injected per evaluation.", len(ml_runtime))

    # Offer to clear stale evaluation folders / old results from a previous
    # run (so a smaller new run doesn't inherit leftover eval_* folders).
    _maybe_clean_work_dir(work_dir, resume=resume,
                          clean=kwargs.get("clean_work_dir"))

    # ── Chained-model calibration ──
    # The VALIDATED model (scored against observations) is the LAST in the chain;
    # use it for the observation / container / spatial resolution below. Each
    # evaluation runs the whole chain (ChainParameterHandler/ChainModelRunner).
    _is_chain = bool(model_chain) and len(model_chain) > 1
    if model_chain:
        model_config = model_chain[-1]
        logger.info(f"Chained-model calibration: {len(model_chain)} models; "
                    f"validating '{model_config.get('hostmodel','?')}' (last).")

    # ── Resolve settings from model_config (integrated mode) ──
    if model_config is not None:
        from . import config_integration
        _container = config_integration.get_container_config(model_config)
        _obs = config_integration.get_observation_config(model_config)

        # Calibration override for openWQ debug mode.  The model config may
        # set run_mode_debug=True (handy when configuring/testing), but it
        # makes openWQ write 5 extra diagnostic HDF5 files per
        # species/compartment (chemistry/transport/ewf/ic/ss) — a big
        # speed / memory / output drag across many evaluations.  Default OFF;
        # the user can re-enable it via the setup-report checkbox.  Mutating
        # the shared model_config here propagates to every per-eval config
        # (generate_config_for_eval deep-copies this dict).
        _rmd = kwargs.get("run_mode_debug")
        if _rmd is not None:
            model_config["run_mode_debug"] = bool(_rmd)
            logger.info(
                f"openWQ debug mode (run_mode_debug) overridden to "
                f"{bool(_rmd)} for calibration evaluations")

        # Fill in any blanks from model_config
        container_runtime = container_runtime or "docker"
        executable_full_path = executable_full_path or _container.get("executable_path", "")
        file_manager_path = file_manager_path or _container.get("file_manager_path", "")
        mizuroute_config_path = (mizuroute_config_path
                                 or _container.get("mizuroute_config_path", "") or None)

        # Observation data path — may be supplied directly or derived from
        # the model config the user already set up.  Honours all sources:
        #   grqa (folder or "auto" download) and user_csv.  The paths come
        #   straight from the model config; nothing is re-downloaded.
        if not observation_data_path:
            obs_source = _obs.get("source", "skip")
            _obs_sources = _obs.get("sources", [])
            _has_obs = (obs_source not in ("skip", "", None)
                        or any(s not in ("skip", "") for s in _obs_sources))
            if _has_obs:
                _log_adapter = lambda *a, **k: logger.info(
                    " ".join(str(x) for x in a)) if a else None
                observation_data_path = config_integration.prepare_calibration_observations_csv(
                    model_config, str(work_dir), log=_log_adapter)
                if not observation_data_path:
                    # Fall back to the raw config path so the guard below
                    # raises a clear, actionable error.
                    observation_data_path = (
                        _obs.get("grqa_local_data_path", "")
                        if obs_source == "grqa"
                        else _obs.get("user_observation_csv", "")
                        if obs_source == "user_csv" else "")

        # Make sure we end up with a real CSV (not the raw GRQA directory).
        observation_data_path = _validate_observation_csv(
            observation_data_path, _obs.get("source", "skip"))

        # Preflight: for mizuRoute + Copernicus SS, warn early if the basin
        # shapefile's mapping_key doesn't intersect the reach segIds (the
        # lumped-vs-delineated trap → all-zero SS loads across every eval).
        try:
            _ss_warn = config_integration.validate_ss_reach_mapping(
                model_config, log=logger.debug)
            if _ss_warn:
                for _ln in _ss_warn.splitlines():
                    logger.warning(_ln)
        except Exception:
            pass  # never let a preflight check block the run

    logger.info("=" * 60)
    logger.info("OPENWQ CALIBRATION FRAMEWORK")
    logger.info("=" * 60)
    logger.info(f"Start time: {start_time}")
    logger.info(f"Working directory: {work_dir}")
    logger.info(f"Parameters to calibrate: {len(calibration_parameters)}")
    logger.info(f"Algorithm: {algorithm}")
    logger.info(f"Max evaluations: {max_evaluations}")
    logger.info(f"Container runtime: {container_runtime}")
    if model_config is not None:
        logger.info("Mode: config-integrated (Gen_Input_Driver per eval)")
    else:
        logger.info("Mode: legacy (copy from test_case_dir)")

    # Validate inputs
    if not calibration_parameters:
        raise ValueError("calibration_parameters cannot be empty")
    if not calibration_targets or "species" not in calibration_targets:
        raise ValueError("calibration_targets must include 'species'")

    # Initialize components
    logger.info("Initializing components...")

    # Effective per-eval SIMULATION window.  With a spin-up configured, each
    # eval simulates from the spin-up start through the calibration end so the
    # model state (soil pools, in-stream conc.) equilibrates; the OBJECTIVE
    # still only scores the calibration window (its observations live there),
    # so the spin-up span is simulated but NOT scored.
    _cal_window = kwargs.get("calibration_period")
    _spinup = kwargs.get("spinup_period")
    _eval_sim_window = _cal_window
    if _spinup and _cal_window:
        try:
            _eval_sim_window = (_spinup[0], _cal_window[1])
            logger.info("Spin-up enabled: each eval simulates from %s; the "
                        "scored calibration window starts %s.",
                        _spinup[0], _cal_window[0])
        except Exception:
            _eval_sim_window = _cal_window

    # Proactive guard: a None per-eval window means every evaluation simulates
    # the model's FULL period. For a chain that is slow AND typically aborts
    # mizuRoute with a forcing time-mapping crash (the SUMMA runoff nc then spans
    # a different period than mizuRoute's sim window). ABORT up front (prompt on a
    # TTY) instead of letting a long run fail — set OWQ_ALLOW_FULL_PERIOD_CHAIN=1
    # to run the full period on purpose.
    if _eval_sim_window is None and _is_chain:
        logger.warning(
            "=" * 70 + "\n"
            "  No calibration_period / spinup_period set — each evaluation would\n"
            "  simulate the models' FULL period. For a CHAINED calibration this\n"
            "  is slow and typically aborts mizuRoute with a forcing time-mapping\n"
            "  error (timeMap_sim_forc / idxFront). Set calibration_period +\n"
            "  spinup_period in the run script (or the report's timeline slider).\n"
            + "=" * 70)
        _force_full = os.environ.get(
            "OWQ_ALLOW_FULL_PERIOD_CHAIN", "").strip().lower() in ("1", "true", "yes")
        if not _force_full:
            _ans = ""
            if sys.stdin.isatty():
                try:
                    _ans = input(
                        "  Continue and simulate the FULL model period for this "
                        "chained run anyway? [y/N] ").strip().lower()
                except (EOFError, KeyboardInterrupt):
                    _ans = ""
            if _ans not in ("y", "yes"):
                raise SystemExit(
                    "Aborted: a chained calibration with no calibration_period "
                    "would simulate the model's FULL period per evaluation "
                    "(slow, and it typically crashes mizuRoute with a forcing "
                    "time-mapping error). Set calibration_period + spinup_period "
                    "in the run script (or the report's timeline slider), then "
                    "re-run. To run the full period on purpose, set "
                    "OWQ_ALLOW_FULL_PERIOD_CHAIN=1.")

    if _is_chain:
        # Build chain-aware param handler + runner (same interface as the
        # single-model ones, so the DDS/objective/checkpoint code is unchanged).
        from . import chain_runner
        param_handler, model_runner = chain_runner.build_chain(
            chain_configs=model_chain,
            calibration_work_dir=calibration_work_dir,
            container_runtime=container_runtime,
            calibration_period=_eval_sim_window,
            max_evaluations=max_evaluations,
            docker_container_name=docker_container_name,
            docker_compose_path=docker_compose_path,
            apptainer_sif_path=apptainer_sif_path,
            apptainer_bind_path=apptainer_bind_path,
            command_template=command_template,
            executable_args=executable_args,
            ml_closures=ml_closures,
            ml_runtime=ml_runtime,
        )
        logger.info("Chain runner built (%d models)." % len(model_chain))
        # Skip the single-model construction below.
        _single_model_build = False
    else:
        _single_model_build = True

    param_handler = param_handler if _is_chain else ParameterHandler(
        calibration_work_dir=calibration_work_dir,
        model_config=model_config,
        base_model_config_dir=base_model_config_dir,
        test_case_dir=test_case_dir,
        running_on_docker=(container_runtime == "docker"),
        calibration_period=_eval_sim_window,
        ml_closures=ml_closures,
        ml_runtime=ml_runtime,
    )

    model_runner = model_runner if _is_chain else ModelRunner(
        runtime=container_runtime,
        docker_container_name=docker_container_name,
        docker_compose_path=docker_compose_path,
        apptainer_sif_path=apptainer_sif_path,
        apptainer_bind_path=apptainer_bind_path,
        executable_name=executable_name,
        executable_args=executable_args,
        file_manager_path=file_manager_path,
        executable_full_path=executable_full_path,
        command_template=command_template,
        # Wall-clock limit of one model run (s); an evaluation that takes
        # longer is stopped and scored as failed. Raise it for slow set-ups.
        timeout_seconds=int(kwargs.get("model_timeout_seconds") or 7200),
        hostmodel=(model_config.get("hostmodel", "") if model_config else ""),
        mizuroute_config_path=mizuroute_config_path,
        calibration_work_dir=calibration_work_dir,
        # Per-eval SIMULATION window (start, end) | None.  When set, each
        # eval's control file is rewritten to simulate only this window —
        # keeps runtime + memory low and avoids OOM kills.  Includes the
        # spin-up span when one is configured (scored window is narrower).
        calibration_period=_eval_sim_window,
        # Total planned evaluations — drives the cumulative-elapsed + ETA
        # progress lines printed after each eval's spinner finishes.
        total_evaluations=max_evaluations,
    )

    # Sub-basin cascade: say which stage is running in the banner and in the
    # model progress line ("cascade 1/4 · global · stations 139, 198, 212").
    global _CASCADE_PROGRESS
    _CASCADE_PROGRESS = str(kwargs.get("cascade_progress") or "")
    if _CASCADE_PROGRESS:
        try:
            model_runner.progress_tag = _CASCADE_PROGRESS.split(" · stations")[0]
        except Exception:
            pass

    # Parameters held at a known value for this run (sub-basin cascade: the
    # zones already calibrated and the non-zone parameters). They are applied
    # to every evaluation together with the calibrated ones but never optimized.
    _fixed_params = list(kwargs.get("fixed_parameters") or [])
    if _fixed_params:
        param_handler = _FixedParamsHandler(param_handler, _fixed_params)
        logger.info("Fixed parameters applied to every evaluation: %d", len(_fixed_params))


    # H5 reader path for objective function.  Prefer OPENWQ_H5_SUPPORT_LIB (set by the
    # HPC sbatch to the shipped hermetic bundle) so it never depends on a cloned openWQ.
    h5_reader_path = os.environ.get("OPENWQ_H5_SUPPORT_LIB")
    if not h5_reader_path:
        if base_model_config_dir:
            h5_reader_path = str(Path(base_model_config_dir).parent / "2_Read_Outputs" / "hdf5_support_lib")
        else:
            # Derive from this file's location
            _this_dir = Path(__file__).resolve().parent
            h5_reader_path = str(_this_dir.parent.parent / "2_Read_Outputs" / "hdf5_support_lib")

    # Get temporal resolution settings from kwargs
    temporal_resolution = kwargs.get("temporal_resolution", "native")
    aggregation_method = kwargs.get("aggregation_method", "mean")
    station_aggregation = kwargs.get("station_aggregation") or "pooled"

    logger.info(f"Temporal resolution: {temporal_resolution}")
    logger.info(f"Aggregation method: {aggregation_method}")
    logger.info(f"Stations combined: {station_aggregation}")

    # Resolve host-aware spatial mapping (mirrors Gen_Report convention).
    # Re-import defensively in case the obs-path branch above didn't fire
    # (it's gated on `model_config is not None`).
    from . import config_integration as _cint
    _spatial = _cint.get_spatial_mapping(model_config) \
        if model_config is not None else {
            "hostmodel": "mizuroute", "h5_mapping_key": "reachID"}

    obj_func = ObjectiveFunction(
        observation_path=observation_data_path,
        target_species=calibration_targets["species"],
        target_reaches=calibration_targets.get("reach_ids", "all"),
        compartments=calibration_targets.get("compartments", ["RIVER_NETWORK_REACHES"]),
        metric=objective_function,
        weights=objective_weights,
        h5_reader_path=h5_reader_path,
        temporal_resolution=temporal_resolution,
        aggregation_method=aggregation_method,
        hostmodel=_spatial.get("hostmodel", "mizuroute"),
        h5_mapping_key=_spatial.get("h5_mapping_key"),
        coupled_river=_spatial.get("coupled_river", False),
        use_primary_only=kwargs.get("use_primary_only", True),
        zone_select=kwargs.get("zone_select"),
        metric_focus=kwargs.get("metric_focus", "both"),
        # score the calibration window only (the spin-up is simulated, not scored)
        score_period=kwargs.get("calibration_period"),
        station_aggregation=station_aggregation,
        shift_bias_species=kwargs.get("shift_bias_species"),
    )

    # Simulated discharge of the host model (column discharge_m3s, m3/s) next
    # to the obs/sim pairs and the simulated series, for a concentration-
    # discharge (C-Q) diagnostic. Added only when the tables are written (end of
    # run / stage, validation, reports); never used by the objective.
    _save_q = bool(kwargs.get("save_discharge", False))
    _discharge = None
    if _save_q and model_config is not None:
        try:
            from .discharge import DischargeAttacher
            _discharge = DischargeAttacher(
                model_config, work_dir=work_dir,
                temporal_resolution=temporal_resolution,
                aggregation_method=aggregation_method,
                compartments=calibration_targets.get("compartments"),
                command_template=command_template,
                docker_paths=(getattr(model_runner, "docker_host_path", None),
                              getattr(model_runner, "docker_container_path", None)))
            _qs = _discharge.source()
            if _qs.get("kind"):
                logger.info(f"Discharge (discharge_m3s): {_qs['kind']} in {_qs.get('path')}")
                # tells later report rebuilds (other processes) where it is
                _discharge.write_source(work_dir / "results")
        except Exception as _e:
            logger.warning(f"save_discharge: discharge not set up ({_e})")
            _discharge = None

    checkpoint_mgr = CheckpointManager(work_dir / "checkpoints")

    # Extract parameter info
    param_names = [p["name"] for p in calibration_parameters]
    bounds = [p["bounds"] for p in calibration_parameters]
    transforms = [p.get("transform", "linear") for p in calibration_parameters]
    initial_values = np.array([p["initial"] for p in calibration_parameters])

    # Transform bounds and initial values to optimization space
    bounds_opt = []
    initial_opt = []
    for i, (b, t) in enumerate(zip(bounds, transforms)):
        if t == "log":
            bounds_opt.append((np.log10(b[0]), np.log10(b[1])))
            initial_opt.append(np.log10(initial_values[i]))
        else:
            bounds_opt.append(b)
            initial_opt.append(initial_values[i])
    initial_opt = np.array(initial_opt)

    logger.info(f"Parameters: {param_names}")
    logger.info(f"Transforms: {transforms}")

    # =========================================================================
    # Sensitivity Analysis (if requested)
    # =========================================================================

    # Workflow mode (from the setup-report slider):
    #   "sensitivity"  → identify influential parameters only (no calibration)
    #   "both"         → sensitivity first, then calibration
    #   "calibration"  → calibration only (no sensitivity)
    # Back-compat: when calibration_mode isn't supplied, derive it from the
    # legacy run_sensitivity_first flag.
    calibration_mode = kwargs.get("calibration_mode")
    if calibration_mode not in ("sensitivity", "both", "calibration"):
        calibration_mode = "both" if run_sensitivity_first else "calibration"
    _do_sensitivity = calibration_mode in ("sensitivity", "both")
    _do_calibration = calibration_mode in ("both", "calibration")
    logger.info(f"Workflow mode: {calibration_mode} "
                f"(sensitivity={_do_sensitivity}, calibration={_do_calibration})")

    # ── Pre-flight ──────────────────────────────────────────────────────
    # Verify the container image + model executable exist BEFORE launching
    # hundreds of evaluations.  Without this, a misconfigured executable path
    # (e.g. a stale .sbatch that never exported OWQ_EXEC_PATH, so the runner
    # falls back to the remapped model-config path) makes EVERY eval die in
    # <1 s with no output — a whole run wasted on cryptic failures.  Fail fast
    # and clearly instead.
    _pf_ok, _pf_msg = model_runner.preflight()
    if not _pf_ok:
        logger.error("=" * 60)
        logger.error("PRE-FLIGHT CHECK FAILED - aborting before any model run.")
        for _ln in _pf_msg.splitlines():
            logger.error("  " + _ln)
        logger.error("=" * 60)
        raise RuntimeError("Pre-flight check failed - " + _pf_msg.splitlines()[0])

    # ── Pre-flight: observation availability ────────────────────────────
    # Even with a valid executable + obs file, a calibration is futile if no
    # observation overlaps BOTH the target reaches/HRUs AND the simulated time
    # window.  Without this guard every evaluation silently returns the failure
    # penalty (1e10) — the user only discovers the temporal mismatch after a
    # whole run (hours).  Resolve the window the runs will actually simulate
    # (explicit calibration window if set, else the model's declared
    # <sim_start>/<sim_end>) and check ONCE, up front.
    _cp = kwargs.get("calibration_period")
    if _cp and len(_cp) == 2 and _cp[0] and _cp[1]:
        _win_start, _win_end = _cp[0], _cp[1]
    else:
        _win_start = _win_end = None
        if model_config is not None:
            try:
                _mp = _cint.get_model_sim_period(model_config, log=logger.debug)
                if _mp:
                    _win_start, _win_end = _mp["sim_start"], _mp["sim_end"]
            except Exception:
                pass  # fall through to a window-less (spatial-only) check
    try:
        _obs_chk = obj_func.check_observation_availability(_win_start, _win_end)
    except Exception as _e:  # never let the guard itself crash the run
        logger.warning(f"Observation-availability check skipped: {_e}")
        _obs_chk = {"ok": True}
    if not _obs_chk.get("ok", True):
        _msg = _obs_chk.get("message", "")
        logger.error("=" * 60)
        logger.error("PRE-FLIGHT CHECK FAILED - no usable observations for "
                     "the performance metric.")
        for _ln in _msg.splitlines():
            logger.error("  " + _ln)
        logger.error("=" * 60)
        # Print to the terminal too, so it's seen even when console logging is
        # quiet (the file handler above always captures it as well).
        _banner = "=" * 72
        print("\n" + _banner, file=sys.stderr)
        print("OPENWQ CALIBRATION ABORTED - no usable observations", file=sys.stderr)
        print(_banner, file=sys.stderr)
        print(_msg, file=sys.stderr)
        print(_banner + "\n", file=sys.stderr)
        raise RuntimeError(
            "No usable observations - " + _obs_chk.get("headline", "see log"))

    # ── Pre-flight: Copernicus land-cover cache covers the simulation years ──
    # The dynamic source/sink loads are built per simulation year from
    # lulc_areas_all.csv.  A stale single-year cache silently maps EVERY sim
    # year onto that one year (the "all → 1993" proxy trap, with land-cover
    # change over time ignored).  Verify coverage and, interactively, offer to
    # load the missing years before launching the run.
    if model_config is not None:
        try:
            _mp_full = _cint.get_model_sim_period(model_config, log=logger.debug)
            _lulc = _cint.get_lulc_cache_status(
                model_config,
                _mp_full.get("sim_start") if _mp_full else None,
                _mp_full.get("sim_end") if _mp_full else None,
                log=logger.debug)
        except Exception as _e:
            logger.warning(f"LULC cache check skipped: {_e}")
            _lulc = None
        if _lulc and not _lulc.get("ok", True):
            _cy = _lulc["cache_years"]
            _av = _lulc["available_years"]
            _bn = "=" * 72
            _expl = (
                f"{_bn}\n"
                "COPERNICUS LAND-COVER CACHE IS INCOMPLETE\n"
                f"{_bn}\n"
                f"  Cache file              : {_lulc['cache_path']}\n"
                f"  Years currently in cache: "
                f"{_cy if _cy else 'none'}\n"
                f"  Years available (source): "
                f"{(str(_av[0]) + '-' + str(_av[-1])) if _av else 'none'}\n"
                f"  Missing years           : {_lulc['missing_years']}\n\n"
                "Because the cache is missing these years, the dynamic source/sink\n"
                "loads map EVERY simulation year onto the nearest cached year "
                f"(e.g. all\n  years → "
                f"{_cy[0] if _cy else 'the single cached year'}), so land-cover "
                "change over time is ignored.\n" + _bn
            )
            print("\n" + _expl, file=sys.stderr)
            for _ln in _expl.splitlines():
                logger.warning(_ln)
            _do = False
            if getattr(sys.stdin, "isatty", lambda: False)():
                try:
                    _ans = input("Load the missing year(s) now and update "
                                 "lulc_areas_all.csv? [y/N] ").strip().lower()
                    _do = _ans in ("y", "yes")
                except EOFError:
                    _do = False
            else:
                print("(Non-interactive session — not prompting. Re-run "
                      "interactively to load the missing years, or proceed "
                      "with the proxy mapping.)", file=sys.stderr)
            if _do:
                _ok = False
                try:
                    _ok = _cint.regenerate_lulc_cache(
                        model_config,
                        _mp_full.get("sim_start") if _mp_full else None,
                        _mp_full.get("sim_end") if _mp_full else None,
                        log=lambda *a, **k: print(*a, file=sys.stderr))
                except Exception as _e:
                    logger.error(f"LULC regeneration failed: {_e}")
                if _ok:
                    # Drop stale per-eval copies so they re-seed from the fixed
                    # baseline cache on the next evaluation.
                    import glob as _glob
                    for _f in _glob.glob(os.path.join(
                            str(work_dir), "evaluations", "eval_*", "openwq_in",
                            "ss_copernicus_files", "lulc_areas_all.csv")):
                        try:
                            os.remove(_f)
                        except OSError:
                            pass
                    print("✓ lulc_areas_all.csv updated with all available "
                          "years. Continuing with the run.\n", file=sys.stderr)
                else:
                    print("⚠ Could not update the cache — continuing with "
                          "the current (proxy) land-cover data.\n", file=sys.stderr)
            else:
                print("Continuing — each simulation year will use the nearest "
                      "available land-cover year.\n", file=sys.stderr)

    # ── Interim (partial) results report ────────────────────────────────
    # Lets the user open the <stem>_results_report.html WHILE the run is still
    # going — it renders whatever is available so far (influential parameters
    # and/or partial calibration history) with an "in progress" banner.  The
    # generated run-script writes the final (complete) report at the end.
    report_stem = kwargs.get("report_stem")
    _live_history = []          # appended after each optimization evaluation
    _last_report_t = [0.0]
    _bg_report = {"proc": None, "inline": False}

    def _start_bg_report(kw):
        """Render an interim report in a spawned process. Returns True when
        started or still rendering a previous one, False to render inline
        (arguments not picklable, or processes unavailable)."""
        if _bg_report["inline"]:
            return False
        p = _bg_report["proc"]
        if p is not None and p.is_alive():
            return True                 # the previous interim report is still rendering
        try:
            import multiprocessing as _mp
            p = _mp.get_context("spawn").Process(
                target=_render_results_report_proc, args=(kw,), daemon=True)
            p.start()
            _bg_report["proc"] = p
            return True
        except Exception as _e:
            logger.debug(f"Interim report rendered inline ({_e})")
            _bg_report["inline"] = True
            return False

    def _stop_bg_report():
        """Stop an interim report still rendering, so it cannot overwrite the
        final report written after the optimisation."""
        p = _bg_report.get("proc")
        if p is not None and p.is_alive():
            p.terminate()
            p.join(10)

    def _partial_report(in_progress=True, throttle=0.0, background=False):
        """Write the user-facing results report from results available so far.

        ``background=True`` renders the HTML in a separate process (the
        machine-readable snapshot and matched data are still written here)."""
        if not report_stem or model_config is None:
            return
        now = datetime.now().timestamp()
        if throttle and (now - _last_report_t[0]) < throttle:
            return
        _last_report_t[0] = now
        try:
            from . import Gen_Calibration_Results_Report as _GRR
            _hist = list(_live_history)
            _objs = [h["objective"] for h in _hist] or [float("nan")]
            _best = min(_objs)
            _bestp = next((h["parameters"] for h in _hist
                           if h["objective"] == _best), {})
            _cr = {
                "calibration_mode": calibration_mode,
                "calibration_ran": bool(_hist),
                "best_params": _bestp,
                "best_objective": _best,
                "n_evaluations": len(_hist),
                "history": _hist,
                "converged": False,
                "convergence_reason": "in progress",
            }
            _sr = None
            _sp = work_dir / "results" / "sensitivity_results.json"
            if _sp.exists():
                with open(_sp) as _f:
                    _sr = json.load(_f)
            _cs = {
                "algorithm": algorithm, "max_evaluations": max_evaluations,
                "objective_function": objective_function,
                "temporal_resolution": kwargs.get("temporal_resolution", "native"),
                "aggregation_method": kwargs.get("aggregation_method", "mean"),
                "calibration_targets": calibration_targets or {},
                "random_seed": random_seed,
                "early_stop_patience": early_stop_patience,
                "calibration_mode": calibration_mode,
                "use_primary_only": kwargs.get("use_primary_only", True),
                "zone_select": kwargs.get("zone_select"),
                "metric_focus": kwargs.get("metric_focus", "both"),
                "calibration_period": kwargs.get("calibration_period"),   # scored window (report rebuilds skip the spin-up)
            }
            if _save_q:
                _cs["save_discharge"] = True
            try:
                _md = obj_func.get_matched_data()
            except Exception:
                _md = None
            if _discharge is not None and not in_progress:
                _md = _discharge.matched(_md)
            # Persist matched data so a separate `--report` process can render
            # the performance/obs-map sections from disk mid-run.
            _results_dir = work_dir / "results"
            try:
                if _md is not None and not _md.empty:
                    _results_dir.mkdir(parents=True, exist_ok=True)
                    _md.to_csv(_results_dir / "matched_data.csv", index=False)
            except Exception:
                pass
            # Persist the FULL simulated series (all objective species at the
            # target reaches, incl. species with no obs) so the report can plot
            # a simulated-only time series for them.  Skipped on interim
            # (in-progress) refreshes: it rewrites the entire multi-million-row
            # series every evaluation, which dominates a long calibration.  The
            # full series is written once at end-of-run and rebuilt on demand by
            # `--report` (from the best eval folder), so nothing is lost.
            if not in_progress:
                try:
                    _sd = obj_func.get_simulated_data()
                    if _sd is not None and not _sd.empty:
                        _results_dir.mkdir(parents=True, exist_ok=True)
                        if _discharge is not None:
                            _sd = _discharge.simulated(_sd)
                            _discharge.write_source(_results_dir)
                        _sd.to_csv(_results_dir / "simulated_data.csv",
                                   index=False)
                except Exception:
                    pass
            # Persist the machine-readable snapshot (authoritative state for
            # on-demand regeneration via the run-script's --report flag).
            _write_live_snapshot(_results_dir, _cr, _cs, in_progress)
            # Interim refreshes defer the heavy observed-vs-simulated section
            # (the report's costliest part, growing with stations x evals) so a
            # 100-eval run stays fast; the full report is built at end-of-run and
            # on demand via `--report`.
            _kw = dict(
                output_dir=str(work_dir), model_config=model_config,
                calibration_parameters=calibration_parameters,
                calibration_settings=_cs, calibration_results=_cr,
                sensitivity_results=_sr, matched_data=_md,
                report_stem=report_stem, in_progress=in_progress,
                defer_heavy_plots=in_progress)
            if background and in_progress and _start_bg_report(_kw):
                return
            _GRR.generate_results_report(**_kw)
        except Exception as _e:
            logger.debug(f"Interim report skipped: {_e}")

    sensitive_params = None
    if _do_sensitivity:
        logger.info("=" * 60)
        logger.info("RUNNING SENSITIVITY ANALYSIS")
        logger.info("=" * 60)

        sa_result = _run_sensitivity_analysis(
            method=sensitivity_method,
            param_handler=param_handler,
            model_runner=model_runner,
            obj_func=obj_func,
            calibration_parameters=calibration_parameters,
            bounds_opt=bounds_opt,
            transforms=transforms,
            morris_trajectories=sensitivity_morris_trajectories,
            morris_levels=sensitivity_morris_levels,
            sobol_samples=sensitivity_sobol_samples,
            threshold=sensitivity_threshold,
            work_dir=work_dir,
            random_seed=random_seed,
            n_parallel=n_parallel
        )

        sensitive_params = sa_result.influential_params
        sa_result.print_summary()
        sa_result.save(work_dir / "results" / "sensitivity_results.json")

        logger.info(f"Influential parameters: {sensitive_params}")
        logger.info(f"Non-influential parameters will be fixed at initial values")

        # TODO: Filter calibration_parameters to only include sensitive ones

        # Interim report so influential parameters are viewable immediately
        # (and while calibration runs, in 'both' mode).
        _partial_report(in_progress=_do_calibration)

    # =========================================================================
    # Sensitivity-only workflow → skip calibration entirely and return.
    # =========================================================================
    if not _do_calibration:
        logger.info("=" * 60)
        logger.info("WORKFLOW: influential-parameters only — calibration skipped")
        logger.info("=" * 60)
        results_dir = work_dir / "results"
        results_dir.mkdir(parents=True, exist_ok=True)
        sens_only = {
            "calibration_mode": calibration_mode,
            "calibration_ran": False,
            "best_params": {},
            "best_objective": float("nan"),
            "n_evaluations": 0,
            "converged": False,
            "convergence_reason": "Calibration not run (sensitivity-only workflow)",
            "history": [],
            "sensitive_params": sensitive_params,
            "results_dir": str(results_dir),
        }
        sa_path = results_dir / "sensitivity_results.json"
        if sa_path.exists():
            with open(sa_path) as f:
                sens_only["sensitivity_results"] = json.load(f)
        return sens_only

    # =========================================================================
    # Check for resume
    # =========================================================================

    start_eval = 0
    history = []
    state = None

    if resume and checkpoint_mgr.checkpoint_exists():
        state = checkpoint_mgr.load_state()
        if state:
            start_eval = state['current_eval'] + 1
            history = state.get('history', [])
            initial_opt = state['best_params_array']
            logger.info(f"Resuming from evaluation {start_eval}")

    # -------------------------------------------------------------------------
    # --resume repair: VALIDATE the existing evaluations and RE-RUN any that
    # produced no usable model output before finalising.
    #
    # A prior run can leave eval_<id>/ folders that LOOK complete (folder +
    # objective.txt exist) but whose model was effectively skipped — e.g. Docker
    # overloaded and the container returned without writing a fresh H5.  The old
    # resume trusted the checkpoint's eval COUNT (or folder existence) and never
    # re-checked, so those bad evals were silently accepted with a bogus score.
    # Here we re-run each invalid eval IN PLACE from its own saved inputs,
    # recompute the objective, then rebuild the report from the now-valid
    # folders.  Repair-only: it does NOT launch new DDS evaluations.
    # -------------------------------------------------------------------------
    if resume:
        import re as _re_r
        # A search stopped for the batch job's time limit continues here.
        _stop_marker = work_dir / "results" / STOPPED_FOR_TIME_MARKER
        if _stop_marker.is_file():
            logger.info("RESUME: the previous job stopped this search before its time "
                        "limit (%s) - continuing it", _stop_marker.name)
            try:
                _stop_marker.unlink()
            except OSError:
                pass
        # ...and one that CONVERGED is complete (its budget is only a cap),
        # unless the convergence stop has been turned OFF since
        # (convergence_tol = None): the budget is then the target again.
        _converged_before = False
        try:
            with open(work_dir / "results" / "optimization_results.json") as _f:
                _oj = json.load(_f)
            _converged_before = bool(_oj.get("converged")) and not _oj.get("stopped_for_time")
            if _converged_before and kwargs.get("convergence_tol") in (None, "", 0):
                _converged_before = False
                logger.info("RESUME: the search had stopped as converged, but the "
                            "convergence stop is now OFF - continuing to %d evaluations",
                            max_evaluations)
        except Exception:
            pass
        _evd = work_dir / "evaluations"
        _existing = ([d for d in sorted(_evd.glob("eval_*"))
                      if _re_r.search(r"eval_\d+", d.name)
                      and "999999" not in d.name]
                     if _evd.is_dir() else [])
        if _existing:
            logger.info("=" * 60)
            logger.info("RESUME — validating %d existing evaluation(s); "
                        "re-running any with no usable output", len(_existing))
            logger.info("=" * 60)
            # The re-runs on this path (repairs + the validation re-run) are NOT
            # part of the DDS eval budget, so silence the per-eval
            # "N/max evals + ETA" projection — otherwise a single validation run
            # is mislabelled "1/100" and extrapolated into a bogus multi-hour
            # calibration ETA.  (_calib_total only gates that banner; resume
            # returns before any real optimisation loop.)
            try:
                model_runner._calib_total = 0
            except Exception:
                pass
            if kwargs.get("validate_only"):
                _ns, _nr, _nb = len(_existing), 0, 0   # run.py --validate: no repairs
            else:
                _ns, _nr, _nb = _repair_invalid_evaluations(
                    work_dir, model_runner, obj_func, n_workers=n_parallel)
            logger.info("Resume repair: %d scanned, %d re-run OK, %d still "
                        "failing.", _ns, _nr, _nb)
            _topup = (len(_existing) < max_evaluations and not _converged_before
                      and not kwargs.get("validate_only"))   # run.py --validate: no new evaluations
            if kwargs.get("validate_only"):
                logger.info("VALIDATE ONLY: no new evaluations; the best of the "
                            "%d present is re-run over the validation window(s).",
                            len(_existing))
            if _converged_before:
                logger.info("RESUME: the search had already converged "
                            "(results/optimization_results.json) - no top-up.")
            if _topup:
                logger.info("RESUME TOP-UP: %d of %d target evaluations present "
                            "— after the repair the optimiser CONTINUES from the "
                            "best point for the remaining %d evaluation(s).",
                            len(_existing), max_evaluations,
                            max_evaluations - len(_existing))
            _hist = _reconstruct_history_from_evals(work_dir)
            _valid = [h for h in _hist if h["objective"] < 1e10]
            _best = (min(_valid, key=lambda h: h["objective"])
                     if _valid else None)
            _cs_repair = {
                "calibration_mode": calibration_mode,
                "algorithm": algorithm,
                "max_evaluations": max_evaluations,
                "objective_function": objective_function,
                "objective_weights": objective_weights,
                "temporal_resolution": kwargs.get("temporal_resolution",
                                                  "daily"),
                "aggregation_method": kwargs.get("aggregation_method", "mean"),
                "calibration_targets": calibration_targets or {},
                "use_primary_only": kwargs.get("use_primary_only", True),
                "zone_select": kwargs.get("zone_select"),
                "metric_focus": kwargs.get("metric_focus", "both"),
                "calibration_period": kwargs.get("calibration_period"),   # scored window (report rebuilds skip the spin-up)
                "random_seed": random_seed,
                "early_stop_patience": early_stop_patience,
            }
            calibration_results = {
                "calibration_mode": calibration_mode,
                "calibration_ran": True,
                "best_params": (_best["parameters"] if _best else {}),
                "best_objective": (_best["objective"] if _best
                                   else float("nan")),
                "n_evaluations": len(_hist),
                "history": _hist,
                "converged": False,
                "convergence_reason": "resumed (repair-only)",
            }
            # Best-fit obs/sim pairs for the report's Calibration charts.  run.py
            # renders the FINAL report via
            # generate_results_report(matched_data=results.get("matched_data"))
            # AFTER we return, so without this the Calibration section shows
            # "no data" (while the Cal & Validation section, read from
            # validation_matched_data.csv on disk, still plots).  Rebuild the
            # pairs from the global-best eval folder (same source the report's
            # own rebuild uses).
            try:
                _md_df, _sim_df, _best_label = _rebuild_best_fit_from_evals(
                    work_dir, _cs_repair, model_config)
                if _md_df is not None and not _md_df.empty:
                    calibration_results["matched_data"] = _md_df
                    from .objective_functions import compute_all_metrics
                    calibration_results["performance_metrics"] = \
                        compute_all_metrics(
                            _md_df,
                            (calibration_targets or {}).get("species", []))
            except Exception as _e:
                logger.debug("Resume: matched-data rebuild failed: %s", _e)
            # Refresh the "Calibration & Validation" graph: re-run the current
            # best over the validation period so validation_matched_data.csv is
            # consistent with the (possibly repaired) best eval.  Runs the model
            # once, so only when needed — a repair changed the best, or the file
            # is missing/empty; otherwise the existing file already reflects the
            # global-best eval, so reuse it.
            _vp = kwargs.get("validation_period")
            if _vp:
                _vfile = work_dir / "results" / "validation_matched_data.csv"
                _need = ((_nr > 0) or (not _vfile.exists())
                         or _vfile.stat().st_size == 0)
                if _need:
                    try:
                        logger.info("Re-running best parameters over the "
                                    "validation period %s to refresh the "
                                    "calibration+validation graph (runs the "
                                    "model once)...", tuple(_vp))
                        _run_validation_and_combine(
                            work_dir=work_dir,
                            results_dir=work_dir / "results",
                            validation_period=_vp,
                            best_params_real=(
                                calibration_results.get("best_params") or {}),
                            param_names=param_names,
                            calibration_parameters=calibration_parameters,
                            param_handler=param_handler,
                            model_runner=model_runner, obj_func=obj_func,
                            validation_record_dirs=kwargs.get("validation_record_dirs"),
                            validation_spinup_days=kwargs.get("validation_spinup_days"))
                    except Exception as _e:
                        logger.warning("Validation re-run on resume "
                                       "skipped: %s", _e)
                else:
                    logger.info("Validation data already reflects the best eval "
                                "(no repairs this resume) — reusing "
                                "validation_matched_data.csv.")
            try:
                regenerate_results_report(
                    calibration_work_dir=str(work_dir),
                    model_config=model_config,
                    calibration_parameters=calibration_parameters,
                    calibration_settings=_cs_repair,
                    report_stem=report_stem)
            except Exception as _e:
                logger.warning("Post-repair report rebuild failed: %s", _e)
            logger.info("Resume repair complete — best %s = %s over %d "
                        "evaluation(s).", objective_function,
                        calibration_results["best_objective"],
                        calibration_results["n_evaluations"])
            if not _topup:
                return calibration_results
            # ---- TOP-UP: continue the search for the remaining budget. New
            # evaluations are numbered after the existing folders; DDS restarts
            # from the (repaired) global best with max_evals = the remainder,
            # so its perturbation-radius schedule runs over the remainder
            # (a valid DDS run, not bit-identical to an uninterrupted one).
            start_eval = max(start_eval, len(_existing))
            if _best and isinstance(_best.get("parameters"), dict) and all(
                    n in _best["parameters"] for n in param_names):
                _io = []
                for _n, _t in zip(param_names, transforms):
                    _v = float(_best["parameters"][_n])
                    _io.append(np.log10(_v) if _t == "log" else _v)
                initial_opt = np.array(_io)
            elif state is not None and state.get("best_params_array") is not None:
                initial_opt = state["best_params_array"]
            if state is not None:
                history = list(state.get("history", []) or [])
            try:      # re-arm the per-eval "N/max + ETA" banner for the remainder
                model_runner._calib_total = max_evaluations
                model_runner._calib_done = len(_existing)
            except Exception:
                pass
            logger.info("=" * 60)
            logger.info("RESUME TOP-UP — continuing %s from evaluation %d to %d",
                        algorithm, start_eval, max_evaluations)
            logger.info("=" * 60)
        else:
            logger.info("--resume requested but no existing evaluations were "
                        "found — starting a fresh calibration run.")

    # =========================================================================
    # Create objective wrapper
    # =========================================================================

    eval_counter = [start_eval]

    # ── Fail-fast guard ──────────────────────────────────────────────────
    # A broken binary / wrong .so-load / missing host library makes EVERY
    # evaluation fail, yet the old flow just returned the penalty (1e10) for
    # each one and still printed "CALIBRATION COMPLETE, best = 1e10" after
    # burning the whole budget.  Abort early instead, pointing at the eval's
    # model_output.log.  Seed the success count from any prior run on disk so a
    # --resume whose earlier evals already succeeded is never aborted just
    # because the first RESUMED eval fails for parameter reasons.
    _prior_success = 0
    try:
        for _ot in work_dir.glob("evaluations/eval_*/objective.txt"):
            try:
                if "success: True" in _ot.read_text():
                    _prior_success += 1
            except OSError:
                pass
    except Exception:
        pass
    # Abort once this many model runs have FAILED with ZERO successes so far.
    # 1 = abort on the first failed evaluation (eval 0 uses the initial
    # parameters, which should always run).  Set OWQ_ABORT_AFTER_FAILURES=0 to
    # disable (tolerate parameter-induced failures for the whole budget).
    try:
        _abort_after = int(os.environ.get("OWQ_ABORT_AFTER_FAILURES", "1") or 0)
    except ValueError:
        _abort_after = 1
    _run_stats = {"attempts": 0, "successes": _prior_success}

    def _register_eval_outcome(success, eval_id, eval_dir, error):
        """Count run outcomes and hard-abort when the model NEVER runs (broken
        binary / wrong path / missing host libs), so the run doesn't silently
        return the penalty for every eval and exit 'CALIBRATION COMPLETE'."""
        _run_stats["attempts"] += 1
        if success:
            _run_stats["successes"] += 1
            return
        if (_abort_after and _run_stats["successes"] == 0
                and _run_stats["attempts"] >= _abort_after):
            _log = Path(eval_dir) / "model_output.log"
            msg = (
                "CALIBRATION ABORTED — the model produced no usable output on "
                f"the first {_run_stats['attempts']} run(s) and none succeeded.\n"
                f"  Last failure (evaluation {eval_id}): {error}\n"
                f"  Full model log: {_log}\n"
                "  This is almost always a broken binary, a wrong executable/SIF "
                "path, or host libraries missing from LD_LIBRARY_PATH — not the "
                "parameter values (evaluation 0 uses the initial parameters, "
                "which should run).  Fix the setup and re-run.\n"
                "  To tolerate early failures instead, set "
                "OWQ_ABORT_AFTER_FAILURES to a higher number (or 0 to disable).")
            logger.error("=" * 70 + "\n" + msg + "\n" + "=" * 70)
            raise SystemExit(msg)

    def _append_all_simulated(eval_id):
        """Append this eval's simulated series (target reach(es), objective
        species) to results/all_simulated.csv so the report can draw a light-
        gray 'all simulations' overlay behind the best-fit time series.

        The series is THINNED per (reach, species) to <= _OVERLAY_MAX_PTS points
        (uniform stride, datetime order kept) before appending.  The overlay only
        ever DISPLAYS ~200 pts per line, so this is visually lossless, yet it
        stops all_simulated.csv from exploding to tens of GB over a 100-eval run
        (full hourly is ~350 MB/eval).  The best-fit line keeps full hourly
        resolution (simulated_data.csv, written once at end-of-run).
        A basin-wide calibration with many stations and species still wrote
        gigabytes per calibration (and a report of gigabytes, hours to build):
        above _OVERLAY_BIG rows per evaluation the lines are thinned to the
        ~200 points the overlay draws, and only the best-observed stations of
        each species are kept, up to _OVERLAY_ROWS rows. The best fit, the
        scores and the per-station objectives always use every station.
        Best-effort — never breaks an evaluation."""
        _OVERLAY_MAX_PTS = 2000
        _OVERLAY_BIG, _OVERLAY_ROWS = 20000, 6000
        try:
            # Each eval's OWN series — get_simulated_data() returns the BEST
            # eval, which would stamp the running-best onto every eval_id and
            # make the overlay show identical lines for all evals after a best.
            _sim = obj_func.get_last_simulated()
            if _sim is None or _sim.empty:
                return
            _sim = _sim.copy()
            # Downsample each per-(reach, species) series so the overlay file
            # scales with eval count instead of exploding.
            try:
                import pandas as _pd
                _gc = [c for c in ("reach_id", "species") if c in _sim.columns]
                if "datetime" in _sim.columns:
                    _sim = _sim.sort_values(
                        (_gc + ["datetime"]) if _gc else "datetime")
                if _gc:
                    _parts = []
                    for _, _g in _sim.groupby(_gc, sort=False):
                        _n = len(_g)
                        _parts.append(
                            _g.iloc[:: (_n // _OVERLAY_MAX_PTS + 1)]
                            if _n > _OVERLAY_MAX_PTS else _g)
                    if _parts:
                        _sim = _pd.concat(_parts, ignore_index=True)
                elif len(_sim) > _OVERLAY_MAX_PTS:
                    _sim = _sim.iloc[:: (len(_sim) // _OVERLAY_MAX_PTS + 1)]
                if len(_sim) > _OVERLAY_BIG and len(_gc) == 2:
                    _sp = [s for s in _sim["species"].unique()]
                    _obs = obj_func.observations
                    _n_st = max(1, _OVERLAY_ROWS // (200 * max(1, len(_sp))))
                    _parts = []
                    for _s in _sp:
                        _ss = _sim[_sim["species"] == _s]
                        # stations by number of scored observations of the
                        # species (ties and unobserved species: by reach id)
                        _cnt = _obs.loc[_obs["species"] == _s, "reach_id"].value_counts()
                        _ids = sorted(_ss["reach_id"].unique(),
                                      key=lambda r: (-int(_cnt.get(r, 0)), r))[:_n_st]
                        for _, _g in _ss[_ss["reach_id"].isin(_ids)].groupby("reach_id", sort=False):
                            _parts.append(_g.iloc[:: (len(_g) // 200 + 1)]
                                          if len(_g) > 200 else _g)
                    if _parts:
                        _sim = _pd.concat(_parts, ignore_index=True)
            except Exception:
                pass  # thinning is best-effort; fall back to the full series
            _sim["eval_id"] = int(eval_id)
            _asd = work_dir / "results" / "all_simulated.csv"
            _asd.parent.mkdir(parents=True, exist_ok=True)
            _sim.to_csv(_asd, mode="a", index=False, header=not _asd.exists())
        except Exception:
            pass

    def objective_wrapper(params_opt: np.ndarray) -> float:
        """Wrapper that handles parameter transformation and model execution."""
        eval_id = eval_counter[0]
        eval_counter[0] += 1

        # Prominent, highlighted banner so this simulation's number is easy to
        # spot in the terminal amid the model's own output.
        _best_so_far = min((h["objective"] for h in _live_history), default=None)
        _print_eval_banner(eval_id, max_evaluations, _best_so_far, algorithm)
        logger.info(f"--- Evaluation {eval_id} ---")

        # Transform from optimization space to real space
        params_real = np.array([
            ParameterHandler.transform_to_real(p, t)
            for p, t in zip(params_opt, transforms)
        ])

        logger.debug(f"Parameters (real): {dict(zip(param_names, params_real))}")

        # Setup working directory.  Pass parameters+values so generation-time
        # params (e.g. dynamic SS climate-response params) are baked into the
        # config before the SS JSON is generated.
        eval_dir = param_handler.setup_working_directory(
            eval_id, calibration_parameters, params_real)

        # Apply parameters (post-hoc edits to the generated config files)
        param_handler.apply_parameters(eval_dir, calibration_parameters, params_real)

        # Save parameters for reference
        params_file = eval_dir / "parameters.json"
        with open(params_file, 'w') as f:
            json.dump({name: float(val) for name, val in zip(param_names, params_real)}, f, indent=2)

        # Run model
        master_json = str(eval_dir / "openWQ_master.json")
        success, runtime, error = model_runner.run_single_evaluation(
            eval_dir, master_json, eval_id
        )
        _register_eval_outcome(success, eval_id, eval_dir, error)

        if not success:
            logger.warning(f"Evaluation {eval_id} failed: {error}")
            obj_val = 1e10  # Penalty for failed run
        else:
            # Compute objective
            output_dir = eval_dir / "openwq_out"
            obj_val = obj_func.compute(output_dir)

        # Save objective
        obj_file = eval_dir / "objective.txt"
        with open(obj_file, 'w') as f:
            f.write(f"objective: {obj_val}\n")
            f.write(f"success: {success}\n")

        logger.info(f"Evaluation {eval_id}: obj = {obj_val:.6f}, runtime = {runtime:.1f}s")

        # Accumulate live history and refresh the partial report (throttled),
        # so the user can open the results report mid-run and see progress.
        _live_history.append({
            "eval_id": int(eval_id),
            "objective": float(obj_val),
            "parameters": {n: float(v) for n, v in zip(param_names, params_real)},
        })
        if success:
            _append_all_simulated(eval_id)
        _partial_report(in_progress=True, throttle=20.0)

        return obj_val

    def batch_objective(points_opt):
        """Evaluate a LIST of optimization-space parameter vectors, running up
        to ``n_parallel`` model evaluations concurrently.  Same per-eval work
        as ``objective_wrapper`` (setup → run → score → live history) but
        batched + parallel; used by the parallel algorithms (DDS_PARALLEL and
        RANDOM).  Returns objective values in the SAME order as the inputs."""
        n = len(points_opt)
        objs = [1e10] * n
        n_par = max(1, int(n_parallel or 1))
        # For DDS parallel chains the optimizer hands us exactly one candidate
        # per chain per call, in chain order → the position IS the chain id.
        # Tag it so mid-run partial reports can also draw one path per chain.
        _is_chains = algorithm in ("DDS_PARALLEL", "PARALLEL_DDS")

        for chunk_start in range(0, n, n_par):
            chunk = list(range(chunk_start, min(chunk_start + n_par, n)))

            # ── Setup each eval in the chunk (sequential, fast) ──
            eval_configs = []
            real_by_idx = {}
            for idx in chunk:
                params_opt = np.asarray(points_opt[idx])
                eval_id = eval_counter[0]
                eval_counter[0] += 1
                params_real = np.array([
                    ParameterHandler.transform_to_real(p, t)
                    for p, t in zip(params_opt, transforms)
                ])
                real_by_idx[idx] = (eval_id, params_real)
                eval_dir = param_handler.setup_working_directory(
                    eval_id, calibration_parameters, params_real)
                param_handler.apply_parameters(
                    eval_dir, calibration_parameters, params_real)
                with open(eval_dir / "parameters.json", 'w') as f:
                    json.dump({nm: float(v) for nm, v
                               in zip(param_names, params_real)}, f, indent=2)
                eval_configs.append({
                    "eval_id": eval_id,
                    "eval_dir": eval_dir,
                    "master_json": str(eval_dir / "openWQ_master.json"),
                    "_idx": idx,
                })

            # Banner spanning the whole concurrent chunk so the simulation
            # numbers stand out even when several run at once.
            first_id = eval_configs[0]["eval_id"]
            last_id = eval_configs[-1]["eval_id"]
            _best_so_far = min((h["objective"] for h in _live_history),
                               default=None)
            if first_id == last_id:
                _print_eval_banner(first_id, max_evaluations, _best_so_far,
                                   algorithm)
            else:
                _print_eval_banner(f"{first_id}-{last_id}  ({len(eval_configs)} "
                                   f"in parallel)", max_evaluations,
                                   _best_so_far, algorithm)
            logger.info(f"--- Evaluations {first_id}-{last_id} "
                        f"(n_parallel={n_par}) ---")

            # ── Run the chunk (parallel when n_par > 1) ──
            run_results = model_runner.run_parallel_evaluations(
                eval_configs, n_par)
            by_id = {eid: (ok, rt, err)
                     for (eid, ok, rt, err) in run_results}

            # ── Objective for each (sequential; reads HDF5 output) ──
            for cfg in eval_configs:
                idx = cfg["_idx"]
                eval_id, params_real = real_by_idx[idx]
                ok, rt, err = by_id.get(cfg["eval_id"], (False, 0.0, "no result"))
                _register_eval_outcome(ok, eval_id, cfg["eval_dir"], err)
                if ok:
                    obj_val = obj_func.compute(cfg["eval_dir"] / "openwq_out")
                    _append_all_simulated(eval_id)
                else:
                    logger.warning(f"Evaluation {eval_id} failed: {err}")
                    obj_val = 1e10
                objs[idx] = obj_val

                with open(cfg["eval_dir"] / "objective.txt", 'w') as f:
                    f.write(f"objective: {obj_val}\n")
                    f.write(f"success: {ok}\n")
                logger.info(f"Evaluation {eval_id}: obj = {obj_val:.6f}, "
                            f"runtime = {rt:.1f}s")

                _live_history.append({
                    "eval_id": int(eval_id),
                    "objective": float(obj_val),
                    "parameters": {nm: float(v) for nm, v
                                   in zip(param_names, params_real)},
                    "chain": (int(idx) if _is_chains else None),
                })
            _partial_report(in_progress=True, throttle=20.0)

        return objs

    # Chains on their own (DDS_PARALLEL): each chain runs this on its own
    # thread, one evaluation after another. Setup and scoring touch shared
    # state (parameter handler, objective function, live history), so each is
    # done under a lock; the model run itself (a subprocess) is not.
    import threading as _threading
    _setup_lock = _threading.Lock()
    _score_lock = _threading.Lock()

    _station_objs_by_eval: Dict[int, Dict[int, float]] = {}

    def chain_objective(point_opt, eval_num, chain_id):
        eval_id = int(start_eval) + int(eval_num)
        params_opt = np.asarray(point_opt)
        params_real = np.array([
            ParameterHandler.transform_to_real(p, t)
            for p, t in zip(params_opt, transforms)
        ])
        with _setup_lock:
            eval_dir = param_handler.setup_working_directory(
                eval_id, calibration_parameters, params_real)
            param_handler.apply_parameters(
                eval_dir, calibration_parameters, params_real)
            with open(eval_dir / "parameters.json", 'w') as f:
                json.dump({nm: float(v) for nm, v
                           in zip(param_names, params_real)}, f, indent=2)
        logger.info(f"Evaluation {eval_id} (chain {chain_id}) running")
        ok, rt, err = model_runner.run_single_evaluation(
            eval_dir, str(eval_dir / "openWQ_master.json"), eval_id)
        with _score_lock:
            _register_eval_outcome(ok, eval_id, eval_dir, err)
            _st_objs = {}
            if ok:
                obj_val = obj_func.compute(eval_dir / "openwq_out")
                _append_all_simulated(eval_id)
                # each station's own objective (same metric/weights as the
                # pooled one): drives the separable zone search and its resume
                try:
                    _st_objs = {int(float(k)): float(v) for k, v in
                                (getattr(obj_func, "_last_reach_objectives", None) or {}).items()}
                    with open(eval_dir / "station_objectives.json", "w") as f:
                        json.dump({str(k): v for k, v in _st_objs.items()}, f, indent=1)
                except Exception as _e:
                    logger.debug(f"station objectives not written: {_e}")
            else:
                logger.warning(f"Evaluation {eval_id} failed: {err}")
                obj_val = 1e10
            _station_objs_by_eval[eval_id] = _st_objs
            with open(eval_dir / "objective.txt", 'w') as f:
                f.write(f"objective: {obj_val}\n")
                f.write(f"success: {ok}\n")
            logger.info(f"Evaluation {eval_id}: obj = {obj_val:.6f}, "
                        f"runtime = {rt:.1f}s")
            _live_history.append({
                "eval_id": int(eval_id),
                "objective": float(obj_val),
                "parameters": {nm: float(v) for nm, v
                               in zip(param_names, params_real)},
                "chain": int(chain_id),
            })
            # interim report: snapshot here, HTML in a separate process
            _partial_report(in_progress=True, throttle=300.0, background=True)
        return obj_val

    # =========================================================================
    # Run Optimization
    # =========================================================================

    logger.info("=" * 60)
    logger.info(f"RUNNING {algorithm} OPTIMIZATION")
    logger.info("=" * 60)

    # Checkpoint callback
    def checkpoint_callback(eval_num: int, obj_val: float, params: np.ndarray):
        # Transform params back to real space for storage
        params_real = np.array([
            ParameterHandler.transform_to_real(p, t)
            for p, t in zip(params, transforms)
        ])
        checkpoint_mgr.save_state(
            current_eval=eval_num,
            max_evals=max_evaluations,
            best_objective=obj_val,
            best_params=params_real,
            param_names=param_names,
            history=history,
            algorithm=algorithm
        )

    if algorithm == "DDS":
        optimizer = DDS(
            n_params=len(calibration_parameters),
            bounds=bounds_opt,
            param_names=param_names,
            max_evals=max_evaluations - start_eval,
            seed=random_seed
        )
        logger.info("DDS early stop (patience): "
                    + (f"ON - stop after {early_stop_patience} evaluations "
                       f"without improvement" if early_stop_patience
                       else "OFF - run the full evaluation budget"))
        result = optimizer.optimize(
            objective_wrapper,
            initial_point=initial_opt,
            callback=checkpoint_callback,
            early_stop_patience=early_stop_patience or None
        )
    elif algorithm == "RANDOM":
        if early_stop_patience:
            logger.warning("early_stop_patience applies to sequential DDS only "
                           "- ignored for RANDOM (runs the full budget)")
        # RANDOM (parallel): independent samples evaluated up to n_parallel at
        # a time via the batch objective.  With n_parallel == 1 this is the
        # plain sequential random baseline.
        optimizer = ParallelRandom(
            n_params=len(calibration_parameters),
            bounds=bounds_opt,
            param_names=param_names,
            max_evals=max_evaluations - start_eval,
            batch=n_parallel,
            seed=random_seed
        )
        result = optimizer.optimize(
            batch_objective,
            callback=checkpoint_callback
        )
    elif (kwargs.get("separable_groups")
          and algorithm in ("PDDS", "DDS_PARALLEL", "PARALLEL_DDS", "DDS")) \
            or algorithm == "PDDS":
        # PDDS: n_parallel workers share ONE current best (asynchronous). With
        # separable_groups ({station: [parameter names]}, from a cascade zone
        # stage) every run carries a candidate for every group and each group
        # keeps its block by its OWN station's objective.
        if early_stop_patience:
            logger.warning("early_stop_patience applies to sequential DDS only - PDDS uses "
                           "convergence_tol / convergence_window instead")
        _deadline = (_job_deadline() if kwargs.get("stop_before_job_end", True) else None)
        _run_times = _measured_run_times(work_dir) if _deadline else []
        if _deadline:
            logger.info("PDDS: no evaluation is started that would not finish before %s "
                        "(job time limit minus the reserve for the end-of-stage work)",
                        time.strftime("%Y-%m-%d %H:%M", time.localtime(_deadline)))
            if _run_times:
                logger.info("PDDS: the run-time estimate starts from %d run(s) measured earlier "
                            "in this calibration (median %.1f h)", len(_run_times),
                            float(np.median(_run_times)) / 3600.0)
        _prior = [h for h in (_reconstruct_history_from_evals(work_dir) if start_eval > 0 else [])
                  if int(h["eval_id"]) < int(start_eval)]

        def _to_opt(params_real_dict):
            try:
                return np.array([np.log10(float(params_real_dict[n])) if t == "log"
                                 else float(params_real_dict[n])
                                 for n, t in zip(param_names, transforms)])
            except (KeyError, ValueError, TypeError):
                return None

        _groups_names = kwargs.get("separable_groups") or {}
        if _groups_names:
            _idx = {n: i for i, n in enumerate(param_names)}
            _groups = {int(g): [_idx[n] for n in names if n in _idx]
                       for g, names in _groups_names.items()}
            _groups = {g: v for g, v in _groups.items() if v}
            _prior_sep = []
            for h in _prior:
                x = _to_opt(h.get("parameters") or {})
                if x is None:
                    continue
                _so = {}
                try:
                    with open(work_dir / "evaluations" / f"eval_{int(h['eval_id']):04d}"
                              / "station_objectives.json") as f:
                        _so = {int(float(k)): float(v) for k, v in json.load(f).items()}
                except Exception:
                    pass
                _prior_sep.append((x, _so))
            try:                                # a record of an earlier search of this folder
                (work_dir / "results" / KEPT_EVAL_FILE).unlink()
            except OSError:
                pass
            optimizer = SeparableParallelDDS(
                n_params=len(calibration_parameters), bounds=bounds_opt,
                param_names=param_names, groups=_groups,
                max_evals=max_evaluations - start_eval, n_workers=n_parallel,
                seed=random_seed,
                convergence_tol=kwargs.get("convergence_tol"),
                convergence_window=kwargs.get("convergence_window"),
                deadline=_deadline, schedule_offset=start_eval,
                prior_durations=_run_times)

            def _sep_objective(point_opt, eval_num, worker):
                f = chain_objective(point_opt, eval_num, worker)
                eid = int(start_eval) + int(eval_num)
                with _score_lock:
                    so = _station_objs_by_eval.pop(eid, {}) or {}
                return f, {g: so[g] for g in _groups if g in so}

            result = optimizer.optimize_async(
                _sep_objective, initial_point=initial_opt,
                callback=checkpoint_callback, prior=_prior_sep or None)
        else:
            optimizer = SharedParallelDDS(
                n_params=len(calibration_parameters), bounds=bounds_opt,
                param_names=param_names,
                max_evals=max_evaluations - start_eval, n_workers=n_parallel,
                seed=random_seed,
                # pdds_random_starts: random points of the first wave besides
                # the initial point (None = one per worker). 0 with a
                # pdds_schedule_offset > 0 = continue from a start point that
                # is already calibrated: perturb it at once, and only the
                # share of the parameters that the DDS schedule gives after
                # that many evaluations.
                n_random_starts=(0 if _prior else kwargs.get("pdds_random_starts")),
                convergence_tol=kwargs.get("convergence_tol"),
                convergence_window=kwargs.get("convergence_window"),
                deadline=_deadline,
                schedule_offset=start_eval + int(kwargs.get("pdds_schedule_offset") or 0),
                prior_durations=_run_times)
            result = optimizer.optimize_async(
                chain_objective, initial_point=initial_opt,
                callback=checkpoint_callback,
                prior_objectives=[float(h["objective"]) for h in _prior] or None)
    elif algorithm in ("DDS_PARALLEL", "PARALLEL_DDS"):
        if early_stop_patience:
            logger.warning("early_stop_patience applies to sequential DDS only "
                           "- ignored for DDS_PARALLEL (runs the full budget)")
        # Parallel DDS chains: n_parallel independent DDS chains advanced
        # together, one candidate per chain per round evaluated concurrently —
        # keeps DDS's sample efficiency while using n_parallel model runs.
        optimizer = ParallelDDS(
            n_params=len(calibration_parameters),
            bounds=bounds_opt,
            param_names=param_names,
            max_evals=max_evaluations - start_eval,
            n_chains=n_parallel,
            seed=random_seed
        )
        # Scheduling of the chains:
        #   "own"      - each chain starts its next run as soon as its previous
        #                run is scored (no waiting for the slowest chain);
        #   "lockstep" - all chains advance together, one round at a time.
        # Both evaluate exactly the same candidates (the chains are
        # independent), so the result is the same. "auto" = "own" for native /
        # Apptainer runs; Docker keeps "lockstep" (its memory guard sizes each
        # round from the container's measured memory).
        _sched = str(kwargs.get("parallel_schedule") or "auto").lower()
        if _sched == "auto":
            _sched = ("own" if container_runtime in ("native", "apptainer")
                      and int(n_parallel or 1) > 1 else "lockstep")
        if _sched == "own":
            result = optimizer.optimize_async(
                chain_objective,
                initial_point=initial_opt,
                callback=checkpoint_callback
            )
        else:
            result = optimizer.optimize(
                batch_objective,
                initial_point=initial_opt,
                callback=checkpoint_callback
            )
    else:
        raise ValueError(f"Unknown algorithm: {algorithm}")

    # =========================================================================
    # Post-processing
    # =========================================================================

    logger.info("=" * 60)
    logger.info("POST-PROCESSING RESULTS")
    logger.info("=" * 60)
    _stop_bg_report()       # an interim report must not overwrite the final one

    # Transform best parameters back to real space
    best_params_real = {
        name: ParameterHandler.transform_to_real(val, transforms[i])
        for i, (name, val) in enumerate(zip(param_names, result.best_params))
    }

    # Save results
    results_dir = work_dir / "results"
    result.save(results_dir / "optimization_results.json")

    # A separable search keeps the COMBINED best: each group's values from its
    # own best run, evaluated once at the end. That run does not always have the
    # lowest pooled objective, which is what the objective function tracks as
    # "best". Everything written from here on (matched and simulated series,
    # plots, report, output pruning) has to describe the run whose values are
    # kept, so record it and take its series.
    _kept_rec = None
    if kwargs.get("separable_groups") and not getattr(result, "stopped_for_time", False):
        try:
            _xb = np.asarray(result.best_params, dtype=float)
            _same = [int(h[0]) for h in result.history
                     if np.allclose(np.asarray(h[2], dtype=float), _xb, rtol=0, atol=1e-12)]
            if _same:
                _kid = _same[-1] + int(start_eval)
                _kdir = work_dir / "evaluations" / f"eval_{_kid:04d}"
                _low = min(result.history, key=lambda h: h[1])
                _kept_rec = {
                    "eval_id": _kid, "folder": _kdir.name,
                    "objective": float(result.best_objective),
                    "lowest_objective_eval": int(_low[0]) + int(start_eval),
                    "lowest_objective": float(_low[1]),
                    "why": "combined best of a separable search: each group's values "
                           "come from its own best run"}
                if (_kdir / "openwq_out").is_dir() and any((_kdir / "openwq_out").rglob("*.h5")):
                    obj_func._best_obj = None          # this run's series become "the best"
                    obj_func.compute(_kdir / "openwq_out")
                    if _kept_rec["eval_id"] != _kept_rec["lowest_objective_eval"]:
                        logger.info(
                            "Separable search: results describe the kept evaluation %d (pooled "
                            "objective %.6f), not evaluation %d with the lowest pooled objective "
                            "(%.6f)", _kid, _kept_rec["objective"],
                            _kept_rec["lowest_objective_eval"], _kept_rec["lowest_objective"])
                else:
                    logger.warning("Separable search: the kept evaluation %s has no model "
                                   "output on disk; the results files describe the "
                                   "lowest-objective run instead", _kdir.name)
        except Exception as _e:
            logger.warning(f"Separable search: kept evaluation not recorded ({_e})")
            _kept_rec = None
    try:
        if _kept_rec:
            with open(results_dir / KEPT_EVAL_FILE, "w") as f:
                json.dump(_kept_rec, f, indent=2)
        elif (results_dir / KEPT_EVAL_FILE).exists():
            (results_dir / KEPT_EVAL_FILE).unlink()
    except OSError as _e:
        logger.warning(f"Could not update {KEPT_EVAL_FILE}: {_e}")
    if getattr(result, "stopped_for_time", False):
        with open(results_dir / STOPPED_FOR_TIME_MARKER, "w") as f:
            f.write("This search stopped because the next evaluation would not finish before "
                    "the batch job's time limit.\nRun the calibration again with --resume to "
                    f"continue it ({result.n_evaluations + start_eval} evaluations so far).\n")
        logger.warning("Search stopped before the job's time limit after %d evaluations - "
                       "resubmit with --resume to continue", result.n_evaluations + start_eval)

    # Save best parameters
    with open(results_dir / "best_parameters.json", 'w') as f:
        json.dump(best_params_real, f, indent=2)

    # Save calibration history in the format expected by ResultsAnalyzer.
    # Entries are (eval_num, objective, params_array) for DDS/RANDOM, or
    # (eval_num, objective, params_array, chain_id) for ParallelDDS — the
    # trailing chain id (None otherwise) lets the report draw one path/chain.
    calibration_history = []
    for entry in result.history:
        eval_num, objective, params_array = entry[0], entry[1], entry[2]
        chain = entry[3] if len(entry) > 3 else None
        hist_entry = {
            # resumed runs: the optimizer numbers from 0 again, the eval
            # FOLDERS continue from start_eval -> keep ids == folder numbers
            "eval_id": int(eval_num) + int(start_eval),
            "objective": float(objective),
            "parameters": {
                name: ParameterHandler.transform_to_real(val, transforms[i])
                for i, (name, val) in enumerate(
                    zip(param_names, params_array))
            },
            "timestamp": 0,
            "chain": (int(chain) if chain is not None else None),
        }
        calibration_history.append(hist_entry)
    if start_eval > 0:
        # Resumed / topped-up run: prepend the evaluations that already existed
        # (rebuilt from their folders) so the history, convergence plot and
        # evaluation count describe the WHOLE run, not just the continuation.
        try:
            _prev = [h for h in _reconstruct_history_from_evals(work_dir)
                     if int(h.get("eval_id", -1)) < int(start_eval)]
            calibration_history = [{
                "eval_id": int(h["eval_id"]), "objective": float(h["objective"]),
                "parameters": dict(h.get("parameters") or {}),
                "timestamp": 0, "chain": None} for h in _prev] + calibration_history
        except Exception as _e:
            logger.warning(f"Could not merge the pre-resume evaluations into the history: {_e}")

    with open(results_dir / "calibration_history.json", 'w') as f:
        json.dump(calibration_history, f, indent=2)

    # Save parameter definitions (for basin report aggregation)
    _param_defs_serializable = []
    for pdef in calibration_parameters:
        d = dict(pdef)
        # Convert tuples to lists for JSON
        if "bounds" in d and isinstance(d["bounds"], tuple):
            d["bounds"] = list(d["bounds"])
        # Convert Path-like objects to strings
        if "path" in d and not isinstance(d["path"], (str, list, dict)):
            d["path"] = str(d["path"])
        _param_defs_serializable.append(d)
    with open(results_dir / "parameter_definitions.json", 'w') as f:
        json.dump(_param_defs_serializable, f, indent=2)

    # Resolve shapefile directory from base_model_config_dir
    # Convention: ../shapefiles/ relative to variant dir
    _shapefile_dir = kwargs.get("shapefile_dir", "")
    if not _shapefile_dir and base_model_config_dir:
        _base_cfg = Path(base_model_config_dir)
        if _base_cfg.exists():
            _candidate = _base_cfg.parent / "shapefiles"
            if _candidate.is_dir():
                _shapefile_dir = str(_candidate)

    # Generate plots and HTML report
    try:
        analyzer = ResultsAnalyzer(
            results_dir,
            parameter_definitions=calibration_parameters
        )
        analyzer.plot_convergence(output_path=results_dir / "convergence.png")
        analyzer.plot_parameter_evolution(
            param_names=param_names,
            output_path=results_dir / "parameter_evolution.png"
        )
        analyzer.plot_parameter_correlations(
            output_path=results_dir / "parameter_correlations.png"
        )

        # Evaluation whose host output gives the discharge (hosts that write
        # it per evaluation); the hydrology is the same in every evaluation.
        _q_ev = None
        if _discharge is not None:
            try:
                _q_ev = _best_eval_dir(work_dir)
            except Exception:
                _q_ev = None

        # Generate performance plots if matched data is available
        matched_data = obj_func.get_matched_data()
        if matched_data is not None and not matched_data.empty:
            logger.info("Generating performance plots...")
            analyzer.generate_performance_plots(
                matched_data=matched_data,
                output_dir=results_dir / "performance",
                temporal_resolution=temporal_resolution
            )
            # Save matched data for basin report aggregation
            (_discharge.matched(matched_data, _q_ev) if _discharge is not None
             else matched_data).to_csv(
                results_dir / "matched_data.csv", index=False)

        # Save the full simulated series (all objective species at the target
        # reaches, including those with no observations) so the report can plot
        # a simulated-only time series for objective species that lack obs.
        try:
            _sim_all = obj_func.get_simulated_data()
            if _sim_all is not None and not _sim_all.empty:
                if _discharge is not None:
                    _sim_all = _discharge.simulated(_sim_all, _q_ev)
                    _discharge.write_source(results_dir)
                _sim_all.to_csv(results_dir / "simulated_data.csv", index=False)
        except Exception as _e:
            logger.debug(f"Could not persist simulated_data.csv: {_e}")

        # Auto-validation: re-run the best parameters over the validation
        # period (held-out data) and write the combined calibration+validation
        # dataset for the report's "Best Sim (Calibration & Validation)"
        # section.  Idempotent: skipped if no validation_period is given OR the
        # validation data already exists — so a --resume run produces it only if
        # a prior (interrupted) run never got to it, and never redundantly.
        _vp = kwargs.get("validation_period")
        if _vp:
            _vfile = results_dir / "validation_matched_data.csv"
            if _vfile.exists() and _vfile.stat().st_size > 0:
                logger.info("Validation data already present (%s) — skipping "
                            "the validation re-run.", _vfile.name)
            else:
                try:
                    logger.info("Re-running best parameters over the validation "
                                "period %s for the calibration+validation "
                                "report (runs the model once; may take a "
                                "while)...", tuple(_vp))
                    _run_validation_and_combine(
                        work_dir=work_dir, results_dir=results_dir,
                        validation_period=_vp,
                        best_params_real=best_params_real,
                        param_names=param_names,
                        calibration_parameters=calibration_parameters,
                        param_handler=param_handler, model_runner=model_runner,
                        obj_func=obj_func, discharge=_discharge,
                        validation_record_dirs=kwargs.get("validation_record_dirs"),
                        validation_spinup_days=kwargs.get("validation_spinup_days"))
                except Exception as _e:
                    logger.warning(f"Validation re-run skipped: {_e}")

        # Generate comprehensive HTML report
        logger.info("Generating HTML calibration report...")

        html_report_path = analyzer.generate_html_report(
            output_dir=results_dir,
            matched_data=matched_data if matched_data is not None else None,
            config_summary={
                "basin_id": kwargs.get("basin_id", ""),
                "variant": kwargs.get("variant", ""),
                "algorithm": algorithm,
                "max_evaluations": max_evaluations,
                "objective_function": objective_function,
                "temporal_resolution": temporal_resolution,
                "aggregation_method": kwargs.get("aggregation_method", "mean"),
                "n_parameters": len(calibration_parameters),
                "calibration_targets": kwargs.get("calibration_targets", {}),
                "random_seed": random_seed,
                "early_stop_patience": early_stop_patience,
                "container_runtime": kwargs.get("container_runtime", ""),
            },
            temporal_resolution=temporal_resolution,
            shapefile_dir=_shapefile_dir,
            observation_data_path=observation_data_path,
        )
        logger.info(f"HTML report saved to: {html_report_path}")
    except Exception as e:
        logger.warning(f"Could not generate plots/report: {e}")
        import traceback
        logger.debug(traceback.format_exc())

    # =========================================================================
    # Auto-generate per-basin report (aggregates all completed variants)
    # =========================================================================
    _basin_id = kwargs.get("basin_id", "")
    if _basin_id:
        try:
            from .postprocessing.results_analysis import generate_basin_report

            logger.info("Generating per-basin report...")

            # Discover sibling variant workspaces
            # Convention: workspace_{basin_id}_{variant} in the same parent
            ws_parent = work_dir.parent
            prefix = f"workspace_{_basin_id}_"
            variant_results = {}

            for ws_dir in sorted(ws_parent.iterdir()):
                if not ws_dir.is_dir():
                    continue
                if not ws_dir.name.startswith(prefix):
                    continue

                # Extract variant label from directory name
                v_label = ws_dir.name[len(prefix):]
                v_results_dir = ws_dir / "results"
                v_history = v_results_dir / "calibration_history.json"

                if not v_history.exists():
                    continue  # not yet completed

                # Load parameter definitions if saved
                v_pdefs_path = v_results_dir / "parameter_definitions.json"
                v_pdefs = []
                if v_pdefs_path.exists():
                    with open(v_pdefs_path) as f:
                        v_pdefs = json.load(f)
                    # Convert bounds lists back to tuples
                    for pd in v_pdefs:
                        if "bounds" in pd and isinstance(pd["bounds"], list):
                            pd["bounds"] = tuple(pd["bounds"])

                variant_results[v_label] = {
                    "results_dir": str(v_results_dir),
                    "calibration_parameters": v_pdefs,
                }

            if variant_results:
                # Resolve paths for map data
                _obs_path = observation_data_path or ""
                basin_report_dir = ws_parent / "basin_reports"

                basin_report_path = generate_basin_report(
                    basin_id=_basin_id,
                    variant_results=variant_results,
                    output_dir=str(basin_report_dir),
                    shapefile_dir=_shapefile_dir,
                    observation_data_path=_obs_path,
                )
                if basin_report_path:
                    logger.info(f"Basin report saved to: "
                                f"{basin_report_path}")
            else:
                logger.info("No completed variant workspaces found "
                            "for basin report")
        except Exception as e:
            logger.warning(f"Could not generate basin report: {e}")
            import traceback
            logger.debug(traceback.format_exc())

    # Compute runtime
    end_time = datetime.now()
    runtime_hours = (end_time - start_time).total_seconds() / 3600.0

    # Find convergence eval (evaluation that found the best)
    convergence_eval = 0
    if calibration_history:
        best_obj_val = result.best_objective
        for entry in calibration_history:
            if abs(entry["objective"] - best_obj_val) < 1e-12:
                convergence_eval = entry["eval_id"]
                break

    # Summary
    logger.info("=" * 60)
    logger.info("CALIBRATION COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Best objective: {result.best_objective:.6f}")
    logger.info(f"Total evaluations: {result.n_evaluations + start_eval}")
    logger.info(f"Runtime: {runtime_hours:.2f} hours")
    logger.info(f"Best parameters:")
    for name, val in best_params_real.items():
        logger.info(f"  {name}: {val}")
    logger.info(f"Results saved to: {results_dir}")

    # Build the comprehensive results dict
    # (compatible with Gen_Calibration_Results_Report.generate_results_report)
    calibration_results = {
        "calibration_mode": calibration_mode,
        "calibration_ran": True,
        "best_params": best_params_real,
        "best_objective": result.best_objective,
        "n_evaluations": result.n_evaluations + start_eval,
        "converged": result.converged,
        "convergence_reason": result.convergence_reason,
        "stopped_for_time": bool(getattr(result, "stopped_for_time", False)),
        "convergence_eval": convergence_eval,
        "runtime_hours": runtime_hours,
        "history": calibration_history,
        "sensitive_params": sensitive_params,
        "results_dir": str(results_dir),
    }

    # Load sensitivity results if available
    sa_results_path = results_dir / "sensitivity_results.json"
    if sa_results_path.exists():
        with open(sa_results_path) as f:
            calibration_results["sensitivity_results"] = json.load(f)

    # Attach matched data / performance metrics for report generation
    try:
        matched_data = obj_func.get_matched_data()
        if matched_data is not None and not matched_data.empty:
            calibration_results["matched_data"] = matched_data
            # Compute per-species metrics
            from .objective_functions import compute_all_metrics
            perf_metrics = compute_all_metrics(
                matched_data, calibration_targets.get("species", [])
            )
            calibration_results["performance_metrics"] = perf_metrics
    except Exception as e:
        logger.debug(f"Could not attach performance data: {e}")

    # Final snapshot marking the run complete (in_progress=False).  A later
    # `--report` invocation reads this so it knows the run finished and drops
    # the "in progress" banner.  We strip the in-memory DataFrame first (the
    # matched data is already persisted to results/matched_data.csv).
    _snap_cr = {k: v for k, v in calibration_results.items()
                if k not in ("matched_data", "performance_metrics")}
    _snap_cs = {
        "algorithm": algorithm, "max_evaluations": max_evaluations,
        "objective_function": objective_function,
        "temporal_resolution": kwargs.get("temporal_resolution", "native"),
        "aggregation_method": kwargs.get("aggregation_method", "mean"),
        "station_aggregation": kwargs.get("station_aggregation") or "pooled",
        "shift_bias_species": kwargs.get("shift_bias_species") or [],
        "calibration_targets": calibration_targets or {},
        "random_seed": random_seed,
        "early_stop_patience": early_stop_patience,
        "calibration_mode": calibration_mode,
        "use_primary_only": kwargs.get("use_primary_only", True),
        "zone_select": kwargs.get("zone_select"),
        "metric_focus": kwargs.get("metric_focus", "both"),
        "calibration_period": kwargs.get("calibration_period"),   # scored window (report rebuilds skip the spin-up)
    }
    if _save_q:
        _snap_cs["save_discharge"] = True     # the report rebuild adds discharge_m3s too
    _write_live_snapshot(results_dir, _snap_cr, _snap_cs, in_progress=False)

    # Optional disk saving: keep the model output (HDF5) of the best K
    # evaluations only. Every evaluation keeps its parameters, objective and
    # station series (results/all_simulated.csv); "all" (default) keeps all.
    _keep = kwargs.get("keep_eval_outputs", "all")
    _keep_n = None
    if _keep not in (None, "", "all"):
        try:
            _keep_n = int(_keep)
        except (TypeError, ValueError) as _e:
            logger.warning(f"keep_eval_outputs={_keep!r} ignored ({_e})")

    # End-of-run: build the FULL report ONCE (heavy observed-vs-simulated plots,
    # with the best-fit rebuilt from the global-best eval folder).  Interim
    # per-eval reports defer those plots for speed, so this is where the complete
    # report is produced automatically; `--report` reproduces it on demand.
    _rr_kw = dict(calibration_work_dir=str(work_dir), model_config=model_config,
                  calibration_parameters=calibration_parameters,
                  calibration_settings=_snap_cs, report_stem=report_stem)
    # In a cascade the next stage needs only results/best_parameters.json
    # (written above), not this HTML: render it (then prune) in a separate
    # process so the next stage's runs start at once. The process is not a
    # daemon, so the run waits for it before exiting.
    if kwargs.get("_cascade_stage") and kwargs.get("background_stage_report", True):
        try:
            import multiprocessing as _mp
            _p = _mp.get_context("spawn").Process(
                target=_stage_report_and_prune_proc, args=(_rr_kw, _keep_n),
                daemon=False)
            _p.start()
            logger.info(f"Stage report{' + output pruning' if _keep_n else ''} "
                        f"continue in the background (pid {_p.pid}); the next "
                        f"stage starts now")
            return calibration_results
        except Exception as _e:
            logger.debug(f"Stage report rendered inline ({_e})")
    try:
        regenerate_results_report(**_rr_kw)
    except Exception as _e:
        logger.debug(f"End-of-run full report skipped: {_e}")
    if _keep_n:
        _prune_eval_outputs(work_dir, _keep_n)

    return calibration_results


def _stage_report_and_prune_proc(rr_kw, keep_n):
    """Child-process entry: a cascade stage's full report, then (optionally)
    the output pruning - in that order, so the report reads every output it
    needs before any is removed."""
    try:
        regenerate_results_report(**rr_kw)
    except Exception:
        pass
    if keep_n:
        try:
            _prune_eval_outputs(rr_kw["calibration_work_dir"], keep_n)
        except Exception:
            pass


# Marker left in openwq_out/ of an evaluation whose HDF5 was removed by
# keep_eval_outputs; resume treats such an evaluation as run (not re-run).
_PRUNED_MARKER = "PRUNED_OUTPUT.txt"


def _prune_eval_outputs(work_dir, keep: int) -> int:
    """Delete the HDF5 output of every evaluation except the ``keep`` best
    (lowest objective) successful ones and the evaluation whose values were
    kept (``results/kept_evaluation.json``). Returns the number pruned."""
    import re as _re
    work_dir = Path(work_dir)
    scored = []
    for d in sorted((work_dir / "evaluations").glob("eval_*")):
        f = d / "objective.txt"
        o = _REPORT_PENALTY
        try:
            t = f.read_text()
            m = _re.search(r"objective:\s*([-0-9eE.+]+)", t)
            if m and "success: True" in t:
                o = float(m.group(1))
        except (OSError, ValueError):
            pass
        scored.append((o, d))
    scored.sort(key=lambda x: x[0])
    keep = max(1, int(keep))
    _kept = _kept_eval_dir(work_dir)       # the run whose values were kept (separable search)
    n_pruned, freed = 0, 0
    for o, d in scored[keep:]:
        if _kept and str(d) == _kept:
            continue
        out = d / "openwq_out"
        h5s = list(out.rglob("*.h5")) if out.is_dir() else []
        if not h5s:
            continue
        for p in h5s:
            try:
                freed += p.stat().st_size
                p.unlink()
            except OSError:
                pass
        try:
            (out / _PRUNED_MARKER).write_text(
                "Model output removed after the run (keep_eval_outputs); this "
                "evaluation's parameters, objective and station series are kept.\n"
                f"objective: {o}\n")
        except OSError:
            pass
        n_pruned += 1
    if n_pruned:
        logger.info(f"keep_eval_outputs={keep}: kept the model output of the "
                    f"{min(keep, len(scored))} best evaluations, removed it from "
                    f"{n_pruned} others ({freed / 1e9:.1f} GB)")
    return n_pruned


# Failure penalty an evaluation gets when it cannot be scored (must match
# objective_functions._FAIL value of 1e10).
_REPORT_PENALTY = 1e10


def _measured_run_times(work_dir) -> List[float]:
    """Model run times (seconds) already measured in this calibration: the
    successful runs of this folder (earlier jobs of the same search) and, for a
    sub-basin cascade stage, of the other stage folders next to it (stage_*).
    They seed the job time-limit check, so a stage that starts late in a job
    does not start runs that cannot finish before the job's limit."""
    work_dir = Path(work_dir)
    dirs = [work_dir]
    if work_dir.name.startswith("stage_"):
        dirs += [d for d in sorted(work_dir.parent.glob("stage_*"))
                 if d.is_dir() and d != work_dir]
    out: List[float] = []
    for d in dirs:
        for f in (d / "evaluations").glob("eval_*/runtime.txt"):
            rt, ok = None, True
            try:
                for ln in open(f):
                    if ln.startswith("runtime_seconds:"):
                        rt = float(ln.split(":", 1)[1])
                    elif ln.startswith("success:"):
                        ok = ln.split(":", 1)[1].strip() == "True"
                    elif ln.startswith("exit_code:"):
                        ok = ok and ln.split(":", 1)[1].strip() == "0"
            except Exception:
                continue
            if ok and rt and rt > 0:
                out.append(rt)
    return out


def _reconstruct_history_from_evals(work_dir):
    """Rebuild the calibration history from the per-evaluation folders.

    Each completed calibration evaluation writes ``evaluations/eval_<id>/
    objective.txt`` (``objective: <loss>`` + ``success: <bool>``) and
    ``parameters.json`` (flat ``{name: value}``) AS IT FINISHES.  These are the
    ground truth and survive an interrupted run, an empty/zero-length history
    pickle, or a stale ``results/*.json`` that a re-run or an HPC fetch left
    behind.  Returns a list sorted by eval id:
    ``[{eval_id, objective, parameters, success}, ...]`` (empty if none).
    """
    import re as _re
    out = []
    evdir = Path(work_dir) / "evaluations"
    if not evdir.is_dir():
        return out
    for d in sorted(evdir.glob("eval_*")):
        m = _re.search(r"eval_(\d+)", d.name)
        if not m:
            continue
        objp = d / "objective.txt"
        if not objp.exists():       # sensitivity-screening evals have none
            continue
        try:
            txt = objp.read_text()
        except Exception:
            continue
        om = _re.search(r"objective:\s*([-+0-9.eE]+)", txt)
        if not om:
            continue
        try:
            obj = float(om.group(1))
        except ValueError:
            continue
        params = {}
        pp = d / "parameters.json"
        if pp.exists():
            try:
                with open(pp) as f:
                    pj = json.load(f)
                if isinstance(pj, dict):
                    params = pj.get("parameters", pj)
            except Exception:
                params = {}
        out.append({"eval_id": int(m.group(1)), "objective": obj,
                    "parameters": params,
                    "success": ("success: True" in txt)})
    out.sort(key=lambda e: e["eval_id"])
    return out


def _eval_has_valid_h5(eval_dir) -> bool:
    """True iff this eval's ``openwq_out/`` holds at least one openable,
    NON-empty ``*.h5`` the objective could score.

    A folder existing — or even an exit-0 container that wrote nothing / left a
    stale H5 behind (the classic Docker-overload symptom) — is NOT proof the
    model ran.  Only a readable H5 is.  This is the ground-truth "did this
    evaluation actually run?" test used by ``--resume`` repair."""
    out = Path(eval_dir) / "openwq_out"
    if not out.is_dir():
        return False
    # Output removed on purpose by keep_eval_outputs after a successful run:
    # the evaluation ran and was scored, so it is not re-run.
    if (out / _PRUNED_MARKER).is_file():
        return True
    # openWQ writes its HDF5 output under openwq_out/HDF5/ (not the top level),
    # so search recursively for the scored ``*-main.h5`` files.
    h5s = [p for p in out.rglob("*.h5") if p.is_file() and p.stat().st_size > 0]
    if not h5s:
        return False
    try:
        import h5py
    except Exception:
        return True  # can't verify openability; a non-empty .h5 is our best signal
    for p in h5s:
        try:
            with h5py.File(p, "r") as hf:
                if len(hf.keys()) > 0:
                    return True
        except Exception:
            continue
    return False


def _repair_invalid_evaluations(work_dir, model_runner, obj_func, n_workers=1):
    """Re-run, IN PLACE, every calibration evaluation whose folder exists but
    produced no usable model output (fails ``_eval_has_valid_h5``).

    Re-uses the eval's OWN already-generated inputs (``openWQ_master.json`` +
    ``openwq_in/`` configs), so the exact parameter set is reproduced without
    the optimizer — then recomputes the objective and rewrites ``objective.txt``
    (``objective:``/``success:``) so the downstream best-fit scan and report
    reflect the real result.  Stale/partial ``openwq_out/`` is cleared first so
    the post-run validity check is honest.  Skips the validation re-run folder
    (``eval_999999``).  Returns ``(n_scanned, n_reran_ok, n_still_failing)``.

    The re-runs go ``n_workers`` at a time (the run's ``n_parallel``): an HPC job
    stopped by its wall time leaves one unfinished evaluation per parallel
    slot, and repairing those one by one would leave the node idle for hours.
    The model runs in worker threads (as the async DDS chains do); scoring and
    the ``objective.txt`` writes stay in this thread, one at a time."""
    import re as _re, shutil as _sh
    from concurrent.futures import ThreadPoolExecutor, as_completed
    evdir = Path(work_dir) / "evaluations"
    if not evdir.is_dir():
        return (0, 0, 0)
    n_scan = n_ok = n_bad = 0
    todo = []
    to_score = []       # model finished, job stopped before the score was written
    for d in sorted(evdir.glob("eval_*")):
        m = _re.search(r"eval_(\d+)", d.name)
        if not m or "999999" in d.name:
            continue
        n_scan += 1
        # Every evaluation path writes objective.txt only after the model has
        # finished and been scored, so a folder without it was interrupted
        # (e.g. the job hit its wall time) even if its partial H5 opens.
        if _eval_has_valid_h5(d) and (d / "objective.txt").is_file():
            continue                      # already ran properly — leave it
        eval_id = int(m.group(1))
        master = d / "openWQ_master.json"
        if not master.is_file():
            logger.warning(f"  eval_{eval_id:04d}: no openWQ_master.json — "
                           f"cannot re-run; leaving as-is.")
            n_bad += 1
            continue
        # The model run itself had finished (runtime.txt is written right after
        # a run, with its success flag) and only the scoring was cut off:
        # score its output instead of simulating it again.
        try:
            _finished = "success: True" in (d / "runtime.txt").read_text()
        except OSError:
            _finished = False
        if _finished and not (d / "objective.txt").is_file() and _eval_has_valid_h5(d):
            to_score.append((eval_id, d))
            continue
        out = d / "openwq_out"
        if out.is_dir():
            try:
                _sh.rmtree(out)           # drop stale/partial output
            except OSError:
                pass
        try:
            (d / "runtime.txt").unlink()  # a stale flag must not outlive its output
        except OSError:
            pass
        todo.append((eval_id, d, master))

    if to_score:
        logger.info("Resume repair: scoring %d finished run(s) that had no score yet",
                    len(to_score))
        for eval_id, d in to_score:
            n_ok, n_bad = _score_repaired_eval(eval_id, d, True, None, obj_func, n_ok, n_bad)

    def _rerun(item):
        eval_id, d, master = item
        logger.info(f"  eval_{eval_id:04d}: no usable model output — re-running…")
        try:
            success, _rt, error = model_runner.run_single_evaluation(
                d, str(master), eval_id)
        except Exception as _e:
            success, error = False, str(_e)
        return item, success, error

    n_workers = max(1, min(int(n_workers or 1), len(todo) or 1))
    if todo:
        logger.info("Resume repair: re-running %d evaluation(s), %d at a time",
                    len(todo), n_workers)
    with ThreadPoolExecutor(max_workers=n_workers) as _ex:
        _futs = [_ex.submit(_rerun, it) for it in todo]
        for _fut in as_completed(_futs):
            (eval_id, d, master), success, error = _fut.result()
            n_ok, n_bad = _score_repaired_eval(eval_id, d, success, error, obj_func,
                                               n_ok, n_bad)
    return (n_scan, n_ok, n_bad)


def _score_repaired_eval(eval_id, d, success, error, obj_func, n_ok, n_bad):
    """Score one re-run evaluation and rewrite its objective.txt (helper of
    _repair_invalid_evaluations; returns the updated ok / failing counts)."""
    out = d / "openwq_out"
    ok = bool(success) and _eval_has_valid_h5(d)
    if ok:
        try:
            obj_val = obj_func.compute(out)
        except Exception as _e:
            logger.warning(f"  eval_{eval_id:04d}: could not score ({_e})")
            obj_val, ok = 1e10, False
    else:
        obj_val = 1e10
    with open(d / "objective.txt", "w") as f:
        f.write(f"objective: {obj_val}\n")
        f.write(f"success: {ok}\n")
    if ok:
        n_ok += 1
        logger.info(f"  eval_{eval_id:04d}: re-run OK, obj = {obj_val:.6f}")
    else:
        n_bad += 1
        logger.warning(f"  eval_{eval_id:04d}: STILL failing after re-run "
                       f"({error or 'no usable output'})")
    return n_ok, n_bad


def _load_checkpoint_best(work_dir):
    """Return ``(best_objective, best_params, current_eval)`` from the optimizer
    checkpoint (``checkpoints/calibration_state.json``), which is updated every
    evaluation and therefore holds the authoritative best even when the run was
    interrupted before the final ``results/`` files were written.  Returns
    ``(None, None, None)`` if unavailable."""
    p = Path(work_dir) / "checkpoints" / "calibration_state.json"
    if not p.exists():
        return None, None, None
    try:
        with open(p) as f:
            st = json.load(f)
    except Exception:
        return None, None, None
    bo = st.get("best_objective")
    bo = bo if isinstance(bo, (int, float)) and bo == bo else None
    ce = st.get("current_eval")
    ce = ce if isinstance(ce, int) else None
    return bo, (st.get("best_params") or None), ce


def _n_valid_evals(history):
    """Count history entries with a finite, non-penalty objective."""
    n = 0
    for e in history or []:
        o = e.get("objective") if isinstance(e, dict) else None
        if isinstance(o, (int, float)) and o == o and o < _REPORT_PENALTY:
            n += 1
    return n


def _best_eval_dir(work_dir):
    """Path to the GLOBAL-best evaluation folder — the lowest successful,
    finite objective with HDF5 output — scanned across every
    ``evaluations/eval_*`` folder (they accumulate across the original run and
    every ``--resume``).  Returns the folder path (str) or ``None``."""
    import glob as _glob
    import re as _re
    evdir = Path(work_dir) / "evaluations"
    if not evdir.is_dir():
        return None
    # a separable search keeps the combined best, which need not be the run
    # with the lowest pooled objective: that run is the one to report
    _kept = _kept_eval_dir(work_dir)
    if _kept:
        return _kept
    best = None
    for d in _glob.glob(str(evdir / "eval_*")):
        f = os.path.join(d, "objective.txt")
        if not os.path.isfile(f):
            continue
        try:
            t = open(f).read()
        except Exception:
            continue
        if "success: True" not in t:
            continue
        m = _re.search(r"objective:\s*([-0-9eE.+]+)", t)
        if not m:
            continue
        try:
            o = float(m.group(1))
        except ValueError:
            continue
        if o >= _REPORT_PENALTY:
            continue
        if not _glob.glob(os.path.join(d, "openwq_out", "HDF5", "*.h5")):
            continue
        if best is None or o < best[1]:
            best = (d, o)
    return best[0] if best else None


def _best_params_from_eval_dir(eval_dir, param_names):
    """Read the best eval's ``parameters.json`` (real-space values keyed by
    name) and return them as an array in ``param_names`` order, or ``None``."""
    import json as _json
    if not eval_dir:
        return None
    pj = os.path.join(eval_dir, "parameters.json")
    if not os.path.isfile(pj):
        return None
    try:
        d = _json.load(open(pj))
        return np.array([float(d[n]) for n in param_names])
    except Exception:
        return None


def _validation_windows(validation_period):
    """``validation_period`` as a list of ``(start, end)`` windows: one window
    ``("2017-01-01", "2018-12-31")`` (the setup report's split after the
    calibration window) or several, e.g. held-out test years apart from the
    calibration window ``[("2013-03-01", "2013-12-31"), ("2019-03-01",
    "2019-12-31")]``."""
    if not validation_period:
        return []
    vp = list(validation_period)
    if len(vp) == 2 and all(isinstance(x, str) for x in vp):
        return [(vp[0], vp[1])]
    return [(str(w[0]), str(w[1])) for w in vp]


def _record_start(record_dir):
    """First date of a LISFLOOD recording: StepStart of the probe settings
    written next to it (``<v3>/probe_settings.xml`` for ``<v3>/openwq_record``),
    or None."""
    import re as _re
    from datetime import datetime as _dt
    for f in (Path(record_dir).parent / "probe_settings.xml",
              Path(record_dir) / "probe_settings.xml"):
        try:
            m = _re.search(r'name="StepStart" value="(\d\d/\d\d/\d{4})',
                           f.read_text(errors="replace"))
            if m:
                return _dt.strptime(m.group(1), "%d/%m/%Y")
        except OSError:
            continue
    return None


def _run_validation_and_combine(*, work_dir, results_dir, validation_period,
                                best_params_real, param_names,
                                calibration_parameters, param_handler,
                                model_runner, obj_func, discharge=None,
                                validation_record_dirs=None,
                                validation_spinup_days=None):
    """Re-run the best parameters over the VALIDATION period, then write
    ``results/validation_matched_data.csv`` = calibration-best + validation
    obs/sim pairs, period-tagged, for the report's combined cal/val section.

    Heavy (one model run over the FULL span: spin-up start → validation end, so
    the validation period is reached with correct initial conditions) — called
    once when a calibration completes.  The calibration half is taken from the
    global-best eval (so it is IDENTICAL to the standalone calibration chart);
    the validation half is this run's pairs RESTRICTED to the validation window
    (proper train/test metric separation).  Best-effort: any failure just leaves
    the section's placeholder in place.  The validation eval folder gets a
    distinct id and no ``objective.txt``, so it never affects the best-eval
    scan.

    Several windows / windows apart from the calibration window (held-out test
    years, before or after it): each window is its OWN run from ``start - spin-up``
    to its end (spin-up = the calibration's, ``validation_spinup_days`` to
    override), scored only inside the window.  A window that starts at the
    calibration end keeps the full-span run above.  Hosts whose run period is
    fixed by their input (LISFLOOD replay of a recording): the window's steps
    are replayed (``--first-step`` / ``--last-step`` from the recording's
    StepStart), from the calibration recording or from
    ``validation_record_dirs[window start]`` (a recording of that test year).
    Pairs of all windows are tagged ``period = "validation"`` and
    ``validation_window = "start..end"``."""
    import pandas as pd
    from datetime import timedelta as _td
    _VAL_ID = 999999
    windows = _validation_windows(validation_period)
    if not windows:
        return

    def _mk_of(score_period=None):
        # Fresh ObjectiveFunction cloned from obj_func's config.  Using a fresh
        # instance per period (one compute each) keeps get_matched_data() bound
        # to THAT period's pairs (no cross-period best-tracking).  The h5 reader
        # path is already on sys.path from obj_func's init.
        return ObjectiveFunction(
            observation_path=obj_func.observation_path,
            target_species=obj_func.target_species,
            target_reaches=obj_func.target_reaches,
            compartments=obj_func.compartments,
            metric=obj_func.metric, weights=obj_func.weights,
            temporal_resolution=obj_func.temporal_resolution,
            aggregation_method=obj_func.aggregation_method,
            hostmodel=obj_func.hostmodel,
            h5_mapping_key=obj_func.h5_mapping_key,
            coupled_river=getattr(obj_func, "coupled_river", False),
            use_primary_only=getattr(obj_func, "use_primary_only", True),
            zone_select=getattr(obj_func, "zone_select", None),
            metric_focus=getattr(obj_func, "metric_focus", "both"),
            score_period=score_period,
            station_aggregation=getattr(obj_func, "station_aggregation", "pooled"),
            shift_bias_species=sorted(getattr(obj_func, "shift_bias_species", ()) or ()))

    # Calibration half + best parameters from the GLOBAL-best eval folder
    # (ground truth across all runs/resumes) — independent of obj_func's
    # in-memory state, so this is correct even on a resume that adds no evals.
    best_dir = _best_eval_dir(work_dir)
    cal_md, bp_arr = None, None
    if best_dir:
        try:
            _cof = _mk_of(getattr(obj_func, "score_period", None))
            _cof.compute(Path(best_dir) / "openwq_out")
            cal_md = _cof.get_matched_data()
        except Exception as _e:
            logger.debug(f"Validation: cal half from {best_dir} failed: {_e}")
        bp_arr = _best_params_from_eval_dir(best_dir, param_names)
    if cal_md is None or cal_md.empty:
        try:
            cal_md = obj_func.get_matched_data()
        except Exception:
            cal_md = None
    if bp_arr is None:
        try:
            bp_arr = np.array([best_params_real[n] for n in param_names])
        except Exception:
            logger.warning("Validation: could not resolve best parameters; "
                           "skipping validation re-run.")
            return

    # Run the best parameters over each validation window.  Contiguous window
    # (starts at the calibration end): the FULL sim window (spin-up start → the
    # validation end) so the model reaches the validation period with correct
    # initial conditions.  A cold start at the validation boundary gives wrong
    # states and, when the trimmed SS/forcing has no entries in a bare
    # validation window, makes openWQ STOP.  Separate window: its own spin-up.
    _saved = model_runner.calibration_period
    _saved_cmd = getattr(model_runner, "command_template", None)
    _pd_saved = [pd.to_datetime(x) for x in _saved] if _saved else None
    _sp = getattr(obj_func, "score_period", None)
    if validation_spinup_days is not None:
        _spin = _td(days=int(validation_spinup_days))
    elif _pd_saved and _sp and _sp[0]:
        _spin = max(_td(0), pd.to_datetime(_sp[0]) - _pd_saved[0])
    else:
        _spin = _td(0)
    _recs = {str(k)[:10]: v for k, v in (validation_record_dirs or {}).items()}
    val_parts, sim_parts = [], []
    for _k, (_vs_s, _ve_s) in enumerate(windows):
        _vs, _ve = pd.to_datetime(_vs_s), pd.to_datetime(_ve_s)
        _contig = bool(_pd_saved) and abs((_vs - _pd_saved[1]).days) <= 1
        _run = ((_saved[0] if _saved else _vs_s), _ve_s) if _contig else \
            ((_vs - _spin).strftime("%Y-%m-%d"), _ve_s)
        _cmd = _saved_cmd
        if (not _contig and _saved_cmd and "replay.py" in _saved_cmd):
            import re as _re
            _m = _re.search(r"replay\.py\s+(\S+)", _saved_cmd)
            _rec0 = _m.group(1) if _m else None
            _rec = _recs.get(str(_vs_s)[:10]) or _recs.get(str(_vs_s)[:4]) or _rec0
            _r0 = _record_start(_rec) if _rec else None
            if _r0 is None:
                logger.warning("Validation window %s..%s: start date of the "
                               "recording %s unknown - skipped.", _vs_s, _ve_s, _rec)
                continue
            _first = (pd.to_datetime(_run[0]) - pd.Timestamp(_r0)).days + 1
            _last = (_ve - pd.Timestamp(_r0)).days + 1
            _have = len(list(Path(_rec).glob("step_*.npz")))
            if _first < 1 or _last > _have:
                logger.warning("Validation window %s..%s (run from %s) is not in "
                               "the recording %s (%d steps from %s) - skipped; "
                               "give its recording in validation_record_dirs.",
                               _vs_s, _ve_s, _run[0], _rec, _have, _r0.date())
                continue
            _cmd = _saved_cmd.replace(_rec0, _rec, 1) + \
                f" --first-step {_first} --last-step {_last}"
        # eval_999999, then eval_9999991, eval_9999992 ...: every validation
        # folder keeps "999999" in its name, which the eval scans skip
        _vid = _VAL_ID if _k == 0 else int(f"{_VAL_ID}{_k}")
        eval_dir = param_handler.setup_working_directory(
            _vid, calibration_parameters, bp_arr)
        param_handler.apply_parameters(
            eval_dir, calibration_parameters, bp_arr)
        master_json = str(Path(eval_dir) / "openWQ_master.json")
        model_runner.calibration_period = _run
        if _cmd is not None:
            model_runner.command_template = _cmd
        logger.info("Validation window %s..%s: run %s..%s%s", _vs_s, _ve_s,
                    _run[0], _run[1], "" if _contig else " (own spin-up)")
        try:
            ok, _rt, err = model_runner.run_single_evaluation(
                eval_dir, master_json, _vid)
        finally:
            model_runner.calibration_period = _saved
            if _saved_cmd is not None:
                model_runner.command_template = _saved_cmd
        if not ok:
            logger.warning(f"Validation re-run {_vs_s}..{_ve_s} did not complete: {err}")
            continue
        try:
            _vof = _mk_of()
            _vof.compute(Path(eval_dir) / "openwq_out")
            val_md = _vof.get_matched_data()
            # Persist the validation run's FULL simulated series so the report
            # can draw a continuous best-fit line (across BOTH periods for a
            # contiguous window) instead of a line through only the sparse
            # obs-matched points.
            try:
                _vsd = _vof.get_simulated_data()
                if _vsd is not None and not _vsd.empty:
                    if discharge is not None:
                        _vsd = discharge.simulated(_vsd, eval_dir)
                    sim_parts.append(_vsd)
            except Exception as _e2:
                logger.debug(f"Validation simulated series {_vs_s}: {_e2}")
            # The validation SECTION's pairs + metric reflect the validation
            # WINDOW ONLY (train/test separation).
            if (val_md is not None and not val_md.empty
                    and "datetime" in val_md.columns):
                _vdt = pd.to_datetime(val_md["datetime"], errors="coerce")
                val_md = val_md[(_vdt >= _vs) & (_vdt <= _ve)].copy()
                if not val_md.empty:
                    val_md["validation_window"] = f"{_vs_s[:10]}..{_ve_s[:10]}"
                    if discharge is not None:
                        val_md = discharge.matched(val_md, eval_dir)
                    val_parts.append(val_md)
        except Exception as _e:
            logger.warning(f"Validation: matching the run {_vs_s}..{_ve_s} failed: {_e}")
    if sim_parts:
        try:
            Path(results_dir).mkdir(parents=True, exist_ok=True)
            pd.concat(sim_parts, ignore_index=True).to_csv(
                Path(results_dir) / "validation_simulated_data.csv", index=False)
            logger.info("Wrote validation_simulated_data.csv "
                        "(best-fit series of the validation run(s)).")
        except Exception as _e2:
            logger.debug(f"Could not persist validation_simulated_data.csv: {_e2}")
    val_md = pd.concat(val_parts, ignore_index=True) if val_parts else None
    parts = []
    if cal_md is not None and not cal_md.empty:
        cal_md = cal_md.copy()
        cal_md["period"] = "calibration"
        parts.append(cal_md)
    if val_md is not None and not val_md.empty:
        val_md = val_md.copy()
        val_md["period"] = "validation"
        parts.append(val_md)
    if not parts:
        logger.warning("Validation: no matched obs/sim pairs in either period.")
        return
    if discharge is not None and parts and parts[0]["period"].iloc[0] == "calibration":
        try:
            parts[0] = discharge.matched(parts[0], _best_eval_dir(work_dir) or work_dir)
        except Exception as _e3:
            logger.debug(f"Validation: discharge on the calibration half: {_e3}")
    combined = pd.concat(parts, ignore_index=True)
    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    combined.to_csv(results_dir / "validation_matched_data.csv", index=False)
    logger.info("Wrote validation_matched_data.csv "
                "(best fit over calibration + validation).")


def _rebuild_best_fit_from_evals(work_dir, calibration_settings, model_config):
    """Find the GLOBAL-best evaluation by scanning every ``evaluations/eval_*``
    folder (the ground truth — they accumulate across the original run AND
    every ``--resume``, since eval numbering continues), then recompute that
    eval's matched + simulated series via the ObjectiveFunction.

    This makes the report's "best fit" independent of the (churning, possibly
    fragmented or stale) ``results/*.csv`` caches: no matter how many times a
    calibration is interrupted and resumed, the report always reflects the true
    best simulation for ANY basin.  Returns ``(matched_df, sim_df, best_label)``
    or ``(None, None, None)`` when nothing usable is found.
    """
    work_dir = Path(work_dir)
    # Lowest successful, finite objective with HDF5 output across ALL eval
    # folders (handles original run + every --resume).
    best_dir = _best_eval_dir(work_dir)
    if not best_dir:
        return None, None, None

    cs = calibration_settings or {}
    tg = cs.get("calibration_targets") or {}
    species = tg.get("species") or []
    if not species:
        return None, None, None
    # Observation file lives in the calibration work dir.
    obs_path = work_dir / "calibration_observations.csv"
    if not obs_path.is_file():
        return None, None, None
    # h5 reader path (parent of the hdf5_support_lib package).  Prefer the env var
    # (HPC bundle) so it works without a cloned openWQ on the cluster.
    _this = Path(__file__).resolve().parent
    h5_reader_path = os.environ.get("OPENWQ_H5_SUPPORT_LIB") or str(_this.parent.parent / "2_Read_Outputs" / "hdf5_support_lib")
    hostmodel, mapkey, _sm_coupled = "mizuroute", None, False
    try:
        from . import config_integration as _cint
        _sm = (_cint.get_spatial_mapping(model_config) if model_config else {})
        hostmodel = _sm.get("hostmodel", "mizuroute")
        mapkey = _sm.get("h5_mapping_key")
        _sm_coupled = bool(_sm.get("coupled_river", False))
    except Exception:
        pass
    try:
        _of = ObjectiveFunction(
            observation_path=str(obs_path),
            target_species=species,
            target_reaches=tg.get("reach_ids", "all"),
            compartments=tg.get("compartments") or ["RIVER_NETWORK_REACHES"],
            metric=cs.get("objective_function", "KGE"),
            weights=cs.get("objective_weights"),
            h5_reader_path=h5_reader_path,
            temporal_resolution=cs.get("temporal_resolution", "native"),
            aggregation_method=cs.get("aggregation_method", "mean"),
            hostmodel=hostmodel, h5_mapping_key=mapkey,
            coupled_river=_sm_coupled,
            use_primary_only=cs.get("use_primary_only", True),
            zone_select=cs.get("zone_select"),
            metric_focus=cs.get("metric_focus", "both"),
            score_period=cs.get("calibration_period"),
            station_aggregation=cs.get("station_aggregation") or "pooled",
            shift_bias_species=cs.get("shift_bias_species"))
        _of.compute(Path(best_dir) / "openwq_out")
        return (_of.get_matched_data(), _of.get_simulated_data(),
                os.path.basename(best_dir))
    except Exception as _e:
        logger.debug(f"best-fit rebuild from eval folders failed: {_e}")
        return None, None, None


def cascade_active_stage(work_dir) -> Optional[Path]:
    """The stage folder a sub-basin cascade is working on (or finished last):
    the latest ``stage_NN_*`` folder that has evaluations. None when
    ``work_dir`` is not the top folder of a cascade."""
    work_dir = Path(work_dir)
    if not (work_dir / "wq_zones").is_dir():
        return None
    stages = sorted(d for d in work_dir.glob("stage_[0-9][0-9]_*") if d.is_dir())
    with_evals = [d for d in stages
                  if (d / "evaluations").is_dir() and any((d / "evaluations").iterdir())]
    return with_evals[-1] if with_evals else None


def cascade_stage_stations(stage_dir) -> Optional[List[int]]:
    """Station reaches scored in one cascade stage: from the stage parameter
    file, else all target stations (global and polish stages) or the stations
    of the level (``stage_NN_levelL``) from ``wq_zones/zones.json``."""
    stage_dir = Path(stage_dir)
    f = stage_dir / "cascade_stage_params.json"
    if f.is_file():
        try:
            with open(f) as fh:
                st = json.load(fh).get("stations")
            if st:
                return [int(x) for x in st]
        except Exception:
            pass
    zf = stage_dir.parent / "wq_zones" / "zones.json"
    if not zf.is_file():
        return None
    try:
        with open(zf) as fh:
            zones = json.load(fh).get("zones") or []
    except Exception:
        return None
    name = stage_dir.name
    if "_level" in name:
        try:
            lv = int(name.split("_level")[-1])
            return [int(z["station_reach"]) for z in zones if z.get("level") == lv]
        except ValueError:
            return None
    return [int(z["station_reach"]) for z in zones]


def cascade_stage_parameters(stage_dir) -> Optional[List[Dict]]:
    """Parameter definitions of one cascade stage (written by cascade.py)."""
    f = Path(stage_dir) / "cascade_stage_params.json"
    if not f.is_file():
        return None
    try:
        with open(f) as fh:
            params = json.load(fh).get("calibration_parameters")
        for p in params or []:
            if isinstance(p.get("bounds"), list):
                p["bounds"] = tuple(p["bounds"])
        return params or None
    except Exception as _e:
        logger.debug(f"cascade stage parameters not read from {f}: {_e}")
        return None


def regenerate_results_report(*, calibration_work_dir, model_config,
                              calibration_parameters, calibration_settings,
                              report_stem):
    """Rebuild the calibration results report from whatever state is on disk.

    Safe to call WHILE a calibration / sensitivity run is still going (e.g.
    from a second terminal via the run-script's ``--report`` flag): it reads
    the persisted live snapshot + result files and regenerates the HTML,
    keeping an "in progress" banner until the run has finished.  Returns the
    report path (or None).
    """
    from . import Gen_Calibration_Results_Report as _GRR
    work_dir = Path(calibration_work_dir)

    # Sub-basin cascade: the evaluations live in stage_NN_* sub-folders. Build
    # the report of the active stage (with that stage's own parameter set) and
    # place a copy where the run's report is normally opened.
    _stage = cascade_active_stage(work_dir)
    if _stage is not None:
        _sp = cascade_stage_parameters(_stage) or calibration_parameters
        # score and show the stations of that stage, not the run script's targets
        _cs = dict(calibration_settings or {})
        _st = cascade_stage_stations(_stage)
        if _st:
            _cs["calibration_targets"] = {**(_cs.get("calibration_targets") or {}),
                                          "reach_ids": list(_st)}
        _rp = regenerate_results_report(
            calibration_work_dir=str(_stage), model_config=model_config,
            calibration_parameters=_sp, calibration_settings=_cs,
            report_stem=report_stem)
        if _rp:
            _top = work_dir / Path(_rp).name
            try:
                shutil.copy2(_rp, _top)
                return str(_top)
            except Exception as _e:
                logger.warning(f"cascade report not copied to {_top}: {_e}")
        return _rp

    results_dir = work_dir / "results"
    cs = dict(calibration_settings or {})
    mode = cs.get("calibration_mode") or "both"

    cr = {
        "calibration_mode": mode,
        "calibration_ran": False,
        "best_params": {},
        "best_objective": float("nan"),
        "n_evaluations": 0,
        "history": [],
        "converged": False,
        "convergence_reason": "in progress",
    }
    in_progress = True

    # 1) Live snapshot — authoritative interim/final state written by the run.
    snap_path = results_dir / _LIVE_SNAPSHOT_NAME
    if snap_path.exists():
        try:
            with open(snap_path) as f:
                snap = json.load(f)
            if isinstance(snap.get("calibration_results"), dict):
                cr.update(snap["calibration_results"])
            if isinstance(snap.get("calibration_settings"), dict):
                for k, v in snap["calibration_settings"].items():
                    cs.setdefault(k, v)   # caller's settings win
            in_progress = bool(snap.get("in_progress", True))
        except Exception as _e:
            logger.debug(f"Snapshot read failed: {_e}")

    # 2) Final result files override once the run has completed.
    hist_path = results_dir / "calibration_history.json"
    if hist_path.exists():
        try:
            with open(hist_path) as f:
                hist = json.load(f)
            if hist:
                cr["history"] = hist
                cr["n_evaluations"] = len(hist)
                cr["calibration_ran"] = True
        except Exception:
            pass
    bp_path = results_dir / "best_parameters.json"
    if bp_path.exists():
        try:
            with open(bp_path) as f:
                cr["best_params"] = json.load(f)
        except Exception:
            pass
    opt_path = results_dir / "optimization_results.json"
    if opt_path.exists():
        try:
            with open(opt_path) as f:
                _opt = json.load(f)
            cr["best_objective"] = _opt.get("best_objective", cr["best_objective"])
            cr["converged"] = _opt.get("converged", cr["converged"])
            cr["convergence_reason"] = _opt.get("convergence_reason",
                                                cr["convergence_reason"])
        except Exception:
            pass

    # ── Robustness: trust the per-eval folders + checkpoint over stale aggregates ──
    # results/*.json can be stale, empty, or left over from a DIFFERENT run (an
    # interrupted run never wrote its finals; the live history pickle can be
    # empty; a re-run or an HPC fetch can overwrite results/ with another run's
    # files).  The per-evaluation ``objective.txt`` folders and the optimizer
    # checkpoint are written continuously and are the ground truth, so reconcile
    # against them: if they reveal MORE successful evaluations — or a BETTER
    # best — than the loaded aggregates, use them.  This keeps the report honest
    # for ANY user without depending on a pristine results/ directory.  In a
    # cleanly-finished run all sources agree, so this is a no-op.
    recon = _reconstruct_history_from_evals(work_dir)
    if _n_valid_evals(recon) > _n_valid_evals(cr.get("history")):
        logger.info(
            "Report: results/ history had %d valid evals; reconstructed %d from "
            "evaluations/ folders - using the reconstruction.",
            _n_valid_evals(cr.get("history")), _n_valid_evals(recon))
        cr["history"] = recon
        cr["n_evaluations"] = max(cr.get("n_evaluations", 0), len(recon))
        cr["calibration_ran"] = True

    ck_best, ck_params, ck_eval = _load_checkpoint_best(work_dir)

    # Best objective = lowest (best) finite, non-penalty value across every
    # source: the loaded aggregate, the checkpoint, and the reconstructed evals.
    _cands = []   # list of (objective, params)
    _bo = cr.get("best_objective")
    if isinstance(_bo, (int, float)) and _bo == _bo:
        _cands.append((_bo, cr.get("best_params") or {}))
    if ck_best is not None:
        _cands.append((ck_best, ck_params or {}))
    _rb = min((e for e in cr.get("history", [])
               if isinstance(e.get("objective"), (int, float))),
              key=lambda e: e["objective"], default=None)
    if _rb is not None:
        _cands.append((_rb["objective"], _rb.get("parameters") or {}))
    _finite = [(o, p) for (o, p) in _cands if o < _REPORT_PENALTY]
    if _finite:
        _best_o, _best_p = min(_finite, key=lambda x: x[0])
        cr["best_objective"] = _best_o
        if _best_p:
            cr["best_params"] = _best_p
    if ck_eval is not None:
        cr["n_evaluations"] = max(cr.get("n_evaluations", 0), ck_eval + 1)

    # Evaluation that found the best, and the model run time so far (from the
    # per-evaluation runtime.txt files), when the run has not reported them.
    if cr.get("convergence_eval") is None:
        _bh = min((e for e in cr.get("history", [])
                   if isinstance(e.get("objective"), (int, float))
                   and e["objective"] < _REPORT_PENALTY),
                  key=lambda e: e["objective"], default=None)
        if _bh is not None and _bh.get("eval_id") is not None:
            cr["convergence_eval"] = _bh["eval_id"]
    if not cr.get("runtime_hours"):
        _rt = 0.0
        for _f in (work_dir / "evaluations").glob("eval_*/runtime.txt"):
            try:
                for _ln in open(_f):
                    if _ln.startswith("runtime_seconds:"):
                        _rt += float(_ln.split(":", 1)[1])
            except Exception:
                pass
        if _rt > 0:
            cr["runtime_hours"] = _rt / 3600.0

    # ── Sensitivity state ──
    sr = None
    sp = results_dir / "sensitivity_results.json"
    if sp.exists():
        try:
            with open(sp) as f:
                sr = json.load(f)
        except Exception:
            sr = None

    # Sensitivity expected but not finished → surface live screening progress
    # (count of completed model runs) so the banner isn't empty during Morris.
    if sr is None and mode in ("sensitivity", "both"):
        _done = _count_sensitivity_evals(work_dir)
        if _done:
            _traj = cs.get("sensitivity_morris_trajectories")
            try:
                _total = (int(_traj) * (len(calibration_parameters) + 1)
                          if _traj else None)
            except (TypeError, ValueError):
                _total = None
            cr["sensitivity_progress"] = (f"{_done}/{_total}" if _total
                                          else str(_done))

    # ── Matched data (performance / observation map) ──
    md = None
    md_path = results_dir / "matched_data.csv"
    if md_path.exists():
        try:
            import pandas as _pd
            md = _pd.read_csv(md_path)
        except Exception:
            md = None
    # discharge_m3s: asked by the run (save_discharge) or already in the file
    _want_q = bool(cs.get("save_discharge")) or (
        md is not None and "discharge_m3s" in getattr(md, "columns", []))

    # Bulletproof best fit: rebuild matched + simulated from the GLOBAL-best
    # eval folder (ground truth across all runs/resumes), overriding the
    # possibly-stale/last-eval CSV.  This guarantees the report's best fit is
    # the true best for any basin, however many times it was interrupted.
    try:
        _bmd, _bsd, _beid = _rebuild_best_fit_from_evals(
            work_dir, cs, model_config)
        if _bmd is not None and not _bmd.empty and _want_q and model_config:
            try:
                from .discharge import DischargeAttacher
                _qa = DischargeAttacher.from_settings(model_config, work_dir, cs)
                _qev = work_dir / "evaluations" / _beid if _beid else None
                _bmd = _qa.matched(_bmd, _qev)
                if _bsd is not None and not _bsd.empty:
                    _bsd = _qa.simulated(_bsd, _qev)
                _qa.write_source(results_dir, _qev)
            except Exception as _qe:
                logger.debug(f"discharge not added in the report rebuild: {_qe}")
        if _bmd is not None and not _bmd.empty:
            md = _bmd
            try:
                md.to_csv(md_path, index=False)            # refresh cache
                if _bsd is not None and not _bsd.empty:
                    _bsd.to_csv(results_dir / "simulated_data.csv", index=False)
            except Exception:
                pass
            logger.info("Report best fit taken from %s (global best across all "
                        "eval folders).", _beid)
    except Exception as _e:
        logger.debug(f"best-fit rebuild skipped: {_e}")

    # ── Performance metrics (same best-effort path as the driver) ──
    perf = None
    if md is not None and not md.empty:
        try:
            from .objective_functions import compute_all_metrics
            perf = compute_all_metrics(
                md, (cs.get("calibration_targets") or {}).get("species", []))
        except Exception:
            perf = None

    # Nothing computed yet → definitely still in progress.
    if not cr.get("history") and sr is None:
        in_progress = True

    return _GRR.generate_results_report(
        output_dir=str(work_dir), model_config=model_config or {},
        calibration_parameters=calibration_parameters,
        calibration_settings=cs, calibration_results=cr,
        sensitivity_results=sr, performance_metrics=perf,
        matched_data=md, report_stem=report_stem,
        in_progress=in_progress)


def _run_sensitivity_analysis(
        method: str,
        param_handler: ParameterHandler,
        model_runner: ModelRunner,
        obj_func: ObjectiveFunction,
        calibration_parameters: List[Dict],
        bounds_opt: List,
        transforms: List[str],
        morris_trajectories: int,
        morris_levels: int,
        sobol_samples: int,
        threshold: float,
        work_dir: Path,
        random_seed: int,
        n_parallel: int = 1
):
    """Run sensitivity analysis.

    Sensitivity samples are independent, so their (slow) model runs are
    executed up to ``n_parallel`` at a time.  Per-sample setup and the
    objective computation stay on the main thread; only the model execution
    is parallelised.
    """

    param_names = [p["name"] for p in calibration_parameters]

    if method == "morris":
        sa = MorrisScreening(
            param_names=param_names,
            bounds=bounds_opt,
            num_trajectories=morris_trajectories,
            num_levels=morris_levels,
            seed=random_seed
        )
    elif method == "sobol":
        sa = SobolAnalysis(
            param_names=param_names,
            bounds=bounds_opt,
            num_samples=sobol_samples,
            seed=random_seed
        )
    else:
        raise ValueError(f"Unknown sensitivity method: {method}")

    # Generate samples
    samples = sa.generate_samples()
    logger.info(f"Generated {len(samples)} samples for {method} analysis")

    # Evaluate samples.  Model runs are independent → run up to n_parallel
    # at a time (works for Docker and Apptainer).  Setup + objective compute
    # stay on the main thread; only the model execution is parallelised.
    n_samples = len(samples)
    n_par = max(1, int(n_parallel or 1))
    outputs = [1e10] * n_samples

    for chunk_start in range(0, n_samples, n_par):
        chunk = list(range(chunk_start, min(chunk_start + n_par, n_samples)))

        # ── Setup each eval in the chunk (sequential, fast) ──
        eval_configs = []
        for i in chunk:
            params_real = np.array([
                ParameterHandler.transform_to_real(p, t)
                for p, t in zip(samples[i], transforms)
            ])
            # Setup (bake generation-time params before generation) + patch
            eval_dir = param_handler.setup_working_directory(
                10000 + i, calibration_parameters, params_real)
            param_handler.apply_parameters(
                eval_dir, calibration_parameters, params_real)

            params_file = eval_dir / "parameters.json"
            with open(params_file, 'w') as f:
                json.dump({name: float(val)
                           for name, val in zip(param_names, params_real)},
                          f, indent=2)

            eval_configs.append({
                "eval_id": 10000 + i,
                "eval_dir": eval_dir,
                "master_json": str(eval_dir / "openWQ_master.json"),
                "_idx": i,
            })

        logger.info(
            f"Sensitivity samples {chunk[0] + 1}-{chunk[-1] + 1}/{n_samples} "
            f"(running {len(eval_configs)} with n_parallel={n_par})")

        # ── Run the chunk (parallel when n_par > 1) ──
        run_results = model_runner.run_parallel_evaluations(eval_configs, n_par)
        success_by_id = {eid: ok for (eid, ok, _rt, _err) in run_results}

        # ── Objective for each (sequential; reads HDF5 output) ──
        for cfg in eval_configs:
            if success_by_id.get(cfg["eval_id"], False):
                outputs[cfg["_idx"]] = obj_func.compute(
                    cfg["eval_dir"] / "openwq_out")
            else:
                outputs[cfg["_idx"]] = 1e10

    outputs = np.array(outputs)

    # Analyze
    result = sa.analyze(samples, outputs, threshold=threshold)
    return result


def run_sensitivity_analysis(**kwargs) -> Dict:
    """
    Run only sensitivity analysis (without optimization).
    """
    # Extract relevant kwargs
    work_dir = Path(kwargs['calibration_work_dir'])
    work_dir.mkdir(parents=True, exist_ok=True)
    (work_dir / "results").mkdir(exist_ok=True)

    _model_config = kwargs.get('model_config')
    _container_runtime = kwargs.get('container_runtime', 'docker')

    # Calibration override for openWQ debug mode (see run_calibration) — keeps
    # evaluations from writing the 5 extra diagnostic HDF5 files per
    # species/compartment.  Default OFF; user-overridable via the report.
    _rmd = kwargs.get("run_mode_debug")
    if _rmd is not None and _model_config is not None:
        _model_config["run_mode_debug"] = bool(_rmd)

    # Initialize components (same as run_calibration)
    param_handler = ParameterHandler(
        calibration_work_dir=kwargs['calibration_work_dir'],
        model_config=_model_config,
        base_model_config_dir=kwargs.get('base_model_config_dir'),
        test_case_dir=kwargs.get('test_case_dir'),
        running_on_docker=(_container_runtime == "docker"),
        calibration_period=kwargs.get("calibration_period"),
    )

    model_runner = ModelRunner(
        runtime=_container_runtime,
        docker_container_name=kwargs.get('docker_container_name'),
        docker_compose_path=kwargs.get('docker_compose_path'),
        apptainer_sif_path=kwargs.get('apptainer_sif_path'),
        apptainer_bind_path=kwargs.get('apptainer_bind_path'),
        executable_name=kwargs.get('executable_name', "mizuroute_lakes_openwq_Release"),
        executable_args=kwargs.get('executable_args', ""),
        file_manager_path=kwargs.get('file_manager_path'),
        executable_full_path=kwargs.get('executable_full_path'),
        command_template=kwargs.get('command_template'),
        timeout_seconds=int(kwargs.get("model_timeout_seconds") or 7200),
        hostmodel=(_model_config.get("hostmodel", "") if _model_config else ""),
        mizuroute_config_path=(kwargs.get('mizuroute_config_path')
                               or (_model_config or {}).get('mizuroute_config_path') or None),
        calibration_work_dir=kwargs.get('calibration_work_dir'),
        calibration_period=kwargs.get("calibration_period"),
    )

    h5_reader_path = os.environ.get("OPENWQ_H5_SUPPORT_LIB")
    if not h5_reader_path:
        if kwargs.get('base_model_config_dir'):
            h5_reader_path = str(Path(kwargs['base_model_config_dir']).parent / "2_Read_Outputs" / "hdf5_support_lib")
        else:
            _this_dir = Path(__file__).resolve().parent
            h5_reader_path = str(_this_dir.parent.parent / "2_Read_Outputs" / "hdf5_support_lib")

    # Get temporal resolution settings
    temporal_resolution = kwargs.get("temporal_resolution", "native")
    aggregation_method = kwargs.get("aggregation_method", "mean")

    # Resolve observation data path
    _obs_path = kwargs.get('observation_data_path', '')
    if not _obs_path and _model_config:
        from . import config_integration
        _obs = config_integration.get_observation_config(_model_config)
        obs_source = _obs.get("source", "skip")
        if obs_source in ("grqa", "user_csv"):
            # Reuse the observations the model config points to (GRQA folder/
            # "auto" download, or user_csv), reshaped to the objective CSV
            # format (no re-download).
            _log_adapter = lambda *a, **k: logger.info(
                " ".join(str(x) for x in a)) if a else None
            _obs_path = config_integration.prepare_calibration_observations_csv(
                _model_config, str(work_dir), log=_log_adapter)
            if not _obs_path:
                _obs_path = (
                    _obs.get("grqa_local_data_path", "")
                    if obs_source == "grqa"
                    else _obs.get("user_observation_csv", ""))
        _obs_path = _validate_observation_csv(_obs_path, obs_source)

    # Re-import defensively so this branch works even when the obs-path
    # resolution above (which is the only other importer of
    # config_integration in this function) didn't fire.
    from . import config_integration as _cint
    _spatial = _cint.get_spatial_mapping(_model_config) \
        if _model_config is not None else {
            "hostmodel": "mizuroute", "h5_mapping_key": "reachID"}
    obj_func = ObjectiveFunction(
        observation_path=_obs_path,
        target_species=kwargs['calibration_targets']["species"],
        target_reaches=kwargs['calibration_targets'].get("reach_ids", "all"),
        compartments=kwargs['calibration_targets'].get("compartments", ["RIVER_NETWORK_REACHES"]),
        metric=kwargs.get('objective_function', "KGE"),
        weights=kwargs.get('objective_weights'),
        h5_reader_path=h5_reader_path,
        temporal_resolution=temporal_resolution,
        aggregation_method=aggregation_method,
        hostmodel=_spatial.get("hostmodel", "mizuroute"),
        h5_mapping_key=_spatial.get("h5_mapping_key"),
        coupled_river=_spatial.get("coupled_river", False),
        use_primary_only=kwargs.get("use_primary_only", True),
        score_period=kwargs.get("calibration_period"),
        station_aggregation=kwargs.get("station_aggregation") or "pooled",
        shift_bias_species=kwargs.get("shift_bias_species"),
    )

    # Parameter info
    calibration_parameters = kwargs['calibration_parameters']
    param_names = [p["name"] for p in calibration_parameters]
    bounds = [p["bounds"] for p in calibration_parameters]
    transforms = [p.get("transform", "linear") for p in calibration_parameters]

    bounds_opt = []
    for b, t in zip(bounds, transforms):
        if t == "log":
            bounds_opt.append((np.log10(b[0]), np.log10(b[1])))
        else:
            bounds_opt.append(b)

    result = _run_sensitivity_analysis(
        method=kwargs.get('sensitivity_method', 'morris'),
        param_handler=param_handler,
        model_runner=model_runner,
        obj_func=obj_func,
        calibration_parameters=calibration_parameters,
        bounds_opt=bounds_opt,
        transforms=transforms,
        morris_trajectories=kwargs.get('sensitivity_morris_trajectories', 10),
        morris_levels=kwargs.get('sensitivity_morris_levels', 4),
        sobol_samples=kwargs.get('sensitivity_sobol_samples', 1024),
        threshold=kwargs.get('sensitivity_threshold', 0.1),
        work_dir=work_dir,
        random_seed=kwargs.get('random_seed'),
        n_parallel=kwargs.get('n_parallel', 1)
    )

    result.print_summary()
    result.save(work_dir / "results" / "sensitivity_results.json")

    return {
        "influential_params": result.influential_params,
        "rankings": result.rankings,
        "n_evaluations": result.n_evaluations
    }
