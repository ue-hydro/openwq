# Copyright 2026, Diogo Costa
# This file is part of OpenWQ model.
#
# Sub-basin ("cascade") calibration — stage driver.
"""Upstream-to-downstream calibration of water-quality zones.

``run_cascade`` receives the arguments of :func:`calibration_driver.run_calibration`
plus ``cascade={...}`` and runs a sequence of ordinary calibrations in
sub-folders of the work directory:

* ``stage_00_global``: every selected parameter lumped (one value for the whole
  domain), scored at all target stations. Baseline and starting point.
* ``stage_NN_levelL``: one stage per topological level of the gauged zones. The
  zone-specific parameters of the zones in that level are free (one value per
  zone, starting at the global value); zones already calibrated keep their
  values, zones not yet calibrated and the ungauged zone use the inherited
  value; the non-zone parameters keep their global values. Scored at the
  stations of the level.
* ``stage_NN_polish`` (optional): every zone value free, scored at all stations.

Zone-specific values travel as Layer-1 ``per_class`` sub-parameters on the
``wq_zone`` attribute (see :mod:`wq_zones`), so the parameter handler writes
them as the usual per-cell maps and the ML tab of the report can combine them
with any other regionalization. The within-year shape of the loads (monthly
multipliers, harmonic amplitude and phase) varies in time, so its zone values
multiply the load rows of the zone's cells instead (``path["zone"]``, applied
by ``ParameterHandler._apply_ss_loads``). Results of the last stage are copied to
``<work_dir>/results`` so the standard results report works, and
``<work_dir>/wq_zones/cascade_summary.json`` holds the per-zone values and fits.

``cascade`` keys (all optional except ``enabled``):
    min_obs (20), target_reaches [..], excluded_reaches [..],
    zone_parameters [names], global_evaluations, stage_evaluations,
    polish_evaluations (0 = none), inherit ("global" | "upstream" | "downstream_most"),
    zone_only [names]: zone parameters held at their initial value in the global
    stage (free per zone in the level stages), e.g. the annual load scale when
    per-class load coefficients carry the global magnitudes;
    zone_search ("pooled" | "separable"): how a level stage searches its zones.
    "pooled" (default) = one search over every zone value of the level, scored
    on the pooled objective of the level's stations; "separable" = the zones of
    a level drain to different stations and none is upstream of another, so
    every run carries a candidate for every zone and each zone keeps its values
    by its OWN station's objective (SeparableParallelDDS; one run advances all
    zones of the level). The global and polish stages always search pooled.
    load_shape_start ("observed" | "global"): where each zone's monthly load
    multipliers start; "observed" (default) follows the observed seasonal cycle
    at the zone's station (see :func:`_observed_load_start`)
"""

import copy
import json
import logging
import os
import shutil
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

try:
    from . import wq_zones
    from . import extract_parameters as _ep
except ImportError:                                  # pragma: no cover
    import wq_zones
    import extract_parameters as _ep

logger = logging.getLogger(__name__)

STAGE_PARAMS_FILE = "cascade_stage_params.json"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
# Parameter types that can carry one value per zone: reaction-network rate
# parameters and the sink/source load scale (written as per-cell maps), and the
# within-year shape of the loads (monthly multipliers, harmonic amplitude and
# phase), applied to the load rows of each zone's own cells. The other types
# (climate response of the loads, sediment, lateral exchange) stay global.
_ZONE_ELIGIBLE_PREFIXES = ("bgc_json", "ss_csv_scale", "ss_seasonal_")


def zone_eligible(param: Dict[str, Any]) -> bool:
    ft = str(param.get("file_type", ""))
    return any(ft.startswith(x) for x in _ZONE_ELIGIBLE_PREFIXES)


def _row_zoned(param: Dict[str, Any], scale_rows: bool = False) -> bool:
    """Load-shape parameters: their zone values multiply the load rows of the
    zone's cells (time-varying), not a per-cell map. The global parameter stays
    in the run as the value of every cell outside the zones being set.

    ``scale_rows``: the annual load scale (``ss_csv_scale``, e.g. S0 of the
    harmonic shape) goes the same way. Used for LISFLOOD, whose HDF5 output
    holds only the river cells it was asked to write: a per-cell map (built from
    the output's cell ids) cannot reach the land cells that receive the loads,
    while every load row carries its cell id."""
    ft = str(param.get("file_type", ""))
    return ft.startswith("ss_seasonal_") or (scale_rows and ft == "ss_csv_scale")


def _untag(name: str):
    head, sep, rest = name.partition(":")
    if sep and head.startswith("m") and head[1:].isdigit():
        return int(head[1:]), rest
    return None, name


def _zone_spec(param: Dict[str, Any], classes: Dict[str, List[float]], default: float,
               table_path: str, river_table_path: Optional[str] = None) -> Dict[str, Any]:
    """The ML_REGIONALIZE block that makes ``param`` zone-specific.

    ``river_table_path`` (coupled SUMMA + mizuRoute) is the reach table: the
    land units follow ``table_path`` and the reaches this one, each in its own
    compartment family."""
    ft = str(param.get("file_type", ""))
    spec: Dict[str, Any] = {
        "rung": "per_class",
        "attribute": wq_zones.ZONE_ATTRIBUTE,
        "attribute_table": table_path,
        "id_column": "id",
        "default": float(default),
        "classes": classes,
        "icmp": -1,
    }
    if river_table_path:
        spec["attribute_table_river"] = river_table_path
    if ft.startswith("ss_"):
        spec["module"] = "ss"
        if param.get("species"):
            spec["species"] = param["species"]
    elif ft.startswith("ts_"):
        spec["module"] = "ts"
        spec["ts_param"] = param.get("ts_param")
    elif ft.startswith("module_") or param.get("module_key"):
        spec["module"] = param.get("module", "td")
        spec["module_key"] = param.get("module_key")
    else:
        spec["module"] = "bgc"
    if param.get("path"):
        spec["path"] = param["path"]
    return spec


# The cell mapping (cell / HRU / reach id -> openWQ index) of the per-cell zone
# maps, saved next to the zone tables when the cascade pins it, so a copy of the
# results (results/ + wq_zones/, e.g. pulled from a cluster) rebuilds the same maps.
MAPPING_FILE = "cell_mapping.json"
MAPPING_FILE_RIVER = "cell_mapping_river.json"


def _save_zone_mapping(zdir: Path, h5_dir: str, host: str, coupled: bool) -> None:
    try:
        from .reach_mapping import ReachMapper
    except ImportError:                # pragma: no cover
        from reach_mapping import ReachMapper
    try:
        m = ReachMapper(hostmodel=host or "mizuroute")
        if m.load_mapping(h5_dir) and len(m):
            m.save_mapping(Path(zdir) / MAPPING_FILE)
        if coupled:
            r = ReachMapper(hostmodel=host or "summa", preferred_compartment="RIVER_NETWORK_REACHES")
            if r.load_mapping(h5_dir) and len(r):
                r.save_mapping(Path(zdir) / MAPPING_FILE_RIVER)
    except Exception as e:
        logger.warning("Cascade: cell mapping not saved to %s (%s)", zdir, e)


def _zone_subparams_of(p: Dict[str, Any], classes: Dict[str, List[float]], default: float,
                       table_path: str, river_table_path: Optional[str], row_zoned: bool,
                       mapping_source: Optional[str] = None,
                       mapping_source_river: Optional[str] = None) -> List[Dict[str, Any]]:
    """One sub-parameter per zone in ``classes`` ({zone: [lo, hi]}), each
    tagged with its parent (``regionalize_of`` or ``zone_of``) and its zone
    (``subparam_key``). Rates and the load scale become per-cell maps on the
    zone tables; load-shape parameters become row multipliers of the zone
    (``row_zoned``, see :func:`_row_zoned`)."""
    if row_zoned:
        path = dict(p.get("path") or {})
        subs = []
        for z, (lo, hi) in classes.items():
            s = {k: v for k, v in p.items() if k not in ("value",)}
            s.update({
                "name": f"{p['name']}@{z}",
                "path": {**path, "zone": int(z), "zone_table": table_path,
                         "zone_table_river": river_table_path},
                "bounds": (float(lo), float(hi)),
                "initial": float(default),
                "zone_of": p["name"],
                "subparam_key": str(z),
                "description": f"{p.get('description', p['name'])} · zone {z}",
            })
            subs.append(s)
        return subs
    spec = _zone_spec(p, classes, default, table_path, river_table_path)
    if mapping_source:
        spec["mapping_source"] = mapping_source
    if mapping_source_river:
        spec["mapping_source_river"] = mapping_source_river
    subs = _ep.apply_regionalize_to_params([dict(p)], {p["name"]: spec})
    return [s for s in subs if s.get("regionalize_group")]


def final_parameter_set(work_dir, params: List[Dict[str, Any]], cfg: Optional[Dict[str, Any]] = None,
                        model_config: Optional[Dict[str, Any]] = None,
                        model_chain: Optional[List[Dict[str, Any]]] = None
                        ) -> Optional[List[Dict[str, Any]]]:
    """Every parameter of a cascade with the value it ended with (``value``),
    in the form the stages hand to the parameter handler: one sub-parameter per
    zone for the zone parameters (zone 0, the ungauged part, at the inherited
    value) and the other parameters at their global-stage values. The global
    value of a load-shape parameter stays in the list: it is the value of
    every cell outside the zones.

    Built from ``<work_dir>/wq_zones`` (``cascade_summary.json``, ``zones.json``
    and the zone tables of THIS folder), so it also works on a copy of the
    results made on another machine. ``params`` are the calibration parameters
    of the run script, ``cfg`` its ``cascade`` settings. Returns ``None`` when
    ``work_dir`` holds no cascade."""
    work_dir = Path(work_dir)
    zdir = work_dir / wq_zones.ZONES_DIRNAME
    zones = wq_zones.load_zones(str(work_dir))
    try:
        with open(zdir / "cascade_summary.json") as f:
            summary = json.load(f)
    except (OSError, ValueError):
        return None
    stages = summary.get("stages") or []
    if zones is None or not stages:
        return None
    cfg = dict(cfg or {})
    inherit = cfg.get("inherit") or summary.get("inherit") or "global"
    global_best = {k: float(v) for k, v in (stages[0].get("best") or {}).items()}
    zone_values = {str(n): {int(z): float(v) for z, v in (d or {}).items()}
                   for n, d in (summary.get("zone_values") or {}).items()}
    network_cfg = model_chain[-1] if model_chain else model_config
    network_index = (len(model_chain) - 1) if model_chain else 0
    host = str((network_cfg or {}).get("hostmodel") or "").lower()
    scale_rows = host == "lisflood"
    coupled = (not model_chain and host == "summa"
               and bool((network_cfg or {}).get("mizuroute_config_path")))
    reaches, hrus = str(zdir / "zone_reaches.csv"), str(zdir / "zone_hrus.csv")

    def _table(p):
        mi = p.get("model_index")
        if mi is None:
            mi = _untag(p["name"])[0] or 0
        if coupled:
            return hrus
        return reaches if (not model_chain or mi == network_index) else hrus

    # per-cell zone maps take their cell mapping from a finished evaluation of
    # the global stage, as the stages do (not needed for row multipliers)
    pinned = None
    done = []
    for f in (work_dir / "stage_00_global" / "evaluations").glob("eval_*/objective.txt"):
        h5 = f.parent / "openwq_out" / "HDF5"
        if h5.is_dir() and any(h5.glob("*.h5")):
            try:
                done.append((float(open(f).readline().split()[1]), str(h5)))
            except Exception:
                continue
    pinned_river = None
    if done:
        pinned = sorted(done)[0][1]
        if not (zdir / MAPPING_FILE).is_file():
            _save_zone_mapping(zdir, pinned, host, coupled)
    elif (zdir / MAPPING_FILE).is_file():
        pinned = str(zdir / MAPPING_FILE)
        if (zdir / MAPPING_FILE_RIVER).is_file():
            pinned_river = str(zdir / MAPPING_FILE_RIVER)
    need = [p["name"] for p in params if p["name"] in zone_values and not _row_zoned(p, scale_rows)]
    if need and not pinned:
        raise FileNotFoundError(
            f"zone parameters {need} are per-cell maps and need the cell mapping of the cascade: "
            f"neither {zdir / MAPPING_FILE} nor a finished global-stage evaluation with openwq_out/HDF5 "
            f"is under {work_dir} (copy wq_zones/ of the finished cascade, which holds it)")

    out: List[Dict[str, Any]] = []
    for p in params:
        if p["name"] not in zone_values:
            continue
        gval = float(global_best.get(p["name"], p["initial"]))
        vals = dict(zone_values[p["name"]])
        vals[0] = wq_zones.inherit_value(zones, zone_values[p["name"]], gval, inherit)
        classes = {str(z): [v, v] for z, v in vals.items()}
        for s in _zone_subparams_of(p, classes, gval, _table(p),
                                    reaches if coupled else None,
                                    _row_zoned(p, scale_rows), pinned, pinned_river):
            s["value"] = float(vals[int(s["subparam_key"])])
            out.append(s)
    for p in params:
        if p["name"] not in zone_values or _row_zoned(p, scale_rows):
            out.append({**p, "value": float(global_best.get(p["name"], p["initial"]))})
    return out


def _observed_load_start(obs_csv: str, station: int, species: str, period,
                         global_months: Dict[int, float], beta: Optional[float]) -> Optional[Dict[int, float]]:
    """Starting monthly load multipliers of a zone that follow the observed
    seasonal cycle at its station (``load_shape_start = "observed"``).

    Shape: mean observation per calendar month over the calibration period,
    missing months filled by circular interpolation, smoothed over 3 months
    and normalised to a mean of 1. Level: the annual sum of the global-stage
    multipliers, divided by the station's bias in the global stage (``beta`` =
    simulated / observed mean), the correction kept within a factor of 3.
    Returns None (keep the global values) when fewer than 6 calendar months
    have observations."""
    try:
        import pandas as pd
        df = pd.read_csv(obs_csv)
        tcol = "datetime" if "datetime" in df.columns else df.columns[0]
        df[tcol] = pd.to_datetime(df[tcol], errors="coerce")
        df = df[(df["reach_id"].astype(float).astype(int) == int(station))]
        if species and "species" in df.columns and species in set(df["species"]):
            df = df[df["species"] == species]
        if period:
            df = df[(df[tcol] >= pd.Timestamp(period[0])) & (df[tcol] < pd.Timestamp(period[1]))]
        clim = df.groupby(df[tcol].dt.month)["value"].mean().dropna()
    except Exception as e:
        logger.warning(f"cascade: observed load shape not available for station {station}: {e}")
        return None
    if len(clim) < 6 or float(clim.mean()) <= 0:
        return None
    months = np.arange(1, 13)
    known = clim.index.to_numpy(dtype=float)
    vals = clim.to_numpy(dtype=float)
    # circular interpolation over the gaps, then a 3-month circular mean
    xs = np.concatenate([known - 12, known, known + 12])
    ys = np.concatenate([vals, vals, vals])
    filled = np.interp(months, xs, ys)
    smooth = (np.roll(filled, 1) + filled + np.roll(filled, -1)) / 3.0
    shape = smooth / smooth.mean()
    total = float(sum(global_months.values()))
    if beta and beta > 0:
        total *= float(np.clip(1.0 / beta, 1.0 / 3.0, 3.0))
    return {int(m): float(total / 12.0 * s) for m, s in zip(months, shape)}


def _station_fit(stage_dir: Path, metric_name: str) -> Dict[str, Dict[str, float]]:
    """Per-station fit of the best evaluation of a stage from its matched data."""
    out: Dict[str, Dict[str, float]] = {}
    f = stage_dir / "results" / "matched_data.csv"
    if not f.is_file():
        return out
    try:
        import pandas as pd
        try:
            from .objective_functions import ObjectiveFunction as _OF
        except ImportError:                          # pragma: no cover
            from objective_functions import ObjectiveFunction as _OF
        df = pd.read_csv(f)
        for rid, g in df.groupby("reach_id"):
            o, s = g["observed"].values.astype(float), g["simulated"].values.astype(float)
            m = ~(np.isnan(o) | np.isnan(s))
            if m.sum() < 2:
                continue
            key = str(int(float(rid)))
            out[key] = {"n": int(m.sum()), "kge": float(_OF.kge(o[m], s[m])),
                        "pbias": float(_OF.pbias(o[m], s[m])) if hasattr(_OF, "pbias") else float("nan")}
    except Exception as e:                           # the fit table is a convenience only
        logger.debug(f"station fit not computed for {stage_dir}: {e}")
    return out


def _best_params(stage_dir: Path) -> Dict[str, float]:
    f = stage_dir / "results" / "best_parameters.json"
    if f.is_file():
        with open(f) as fh:
            return {k: float(v) for k, v in json.load(fh).items()}
    return {}


def _stage_done(stage_dir: Path) -> bool:
    # a stage cut short by the batch job's time limit is NOT done: --resume continues it
    return ((stage_dir / "results" / "best_parameters.json").is_file()
            and not (stage_dir / "results" / "STOPPED_FOR_TIME.txt").is_file())


class _StoppedForTime(Exception):
    """A stage stopped before the batch job's time limit: end the cascade here
    (the stages after it need its values); --resume continues."""


# ---------------------------------------------------------------------------
# main entry
# ---------------------------------------------------------------------------
def run_cascade(**call) -> Dict[str, Any]:
    """Run the cascade (see the module docstring). When a stage stops before the
    batch job's time limit, the cascade ends there and reports it; a --resume
    continues that stage and the ones after it."""
    work_dir = Path(call["calibration_work_dir"])
    try:
        return _run_cascade(**call)
    except _StoppedForTime as e:
        logger.warning("Cascade: stage %s stopped before the job's time limit - resubmit "
                       "with --resume to continue it and the stages after it", e)
        for h in list(logging.getLogger().handlers):
            if isinstance(h, logging.FileHandler) and str(getattr(h, "baseFilename", "")).endswith(
                    os.sep + "cascade.log") and str(work_dir) in str(h.baseFilename):
                logging.getLogger().removeHandler(h)
        return {"best_params": {}, "best_objective": None, "stopped_for_time": True,
                "stopped_stage": str(e), "results_dir": str(work_dir / "results"),
                "n_evaluations": 0}


def _run_cascade(**call) -> Dict[str, Any]:
    try:
        from .calibration_driver import run_calibration
    except ImportError:                              # pragma: no cover
        from calibration_driver import run_calibration

    cfg = dict(call.pop("cascade"))
    work_dir = Path(call["calibration_work_dir"])
    work_dir.mkdir(parents=True, exist_ok=True)
    resume = bool(call.get("resume"))
    params: List[Dict[str, Any]] = list(call.get("calibration_parameters") or [])
    targets = dict(call.get("calibration_targets") or {})
    species = list(targets.get("species") or [])
    period = call.get("calibration_period")

    log_file = work_dir / "cascade.log"
    fh = logging.FileHandler(log_file)
    fh.setFormatter(logging.Formatter("%(asctime)s - %(name)s - %(levelname)s - %(message)s"))
    logging.getLogger().addHandler(fh)

    # ── model with the river network: the last model of a chain ──
    chain = call.get("model_chain")
    model_cfg = call.get("model_config")
    network_cfg = chain[-1] if chain else model_cfg
    network_index = (len(chain) - 1) if chain else 0
    # LISFLOOD: zone load scales multiply the zone's load rows (see _row_zoned)
    _scale_rows = str((network_cfg or {}).get("hostmodel") or "").lower() == "lisflood"

    # ── zones ──
    obs_csv = str(work_dir / "calibration_observations.csv")
    try:
        from . import config_integration as _ci
    except ImportError:                              # pragma: no cover
        import config_integration as _ci
    # prepare it when missing, or rebuild it when the model config was re-run
    # since (newer clipped observations); a resume keeps the zones' own file
    if not os.path.isfile(obs_csv) or (
            not resume and _ci.calibration_observations_stale(network_cfg, obs_csv)):
        try:
            _p = _ci.prepare_calibration_observations_csv(network_cfg, str(work_dir),
                                                          log=lambda *a, **k: None)
            # a user CSV already in objective format is returned as-is (not
            # copied into the work folder): use the path the function returns
            if _p and os.path.isfile(str(_p)) and not os.path.isfile(obs_csv):
                obs_csv = str(_p)
        except Exception as e:
            logger.warning(f"cascade: could not prepare the observation CSV: {e}")
    zones = wq_zones.load_zones(str(work_dir)) if resume else None
    if zones is None:
        zones = wq_zones.delineate(
            network_cfg, obs_csv, species,
            min_obs=int(cfg.get("min_obs", 20)),
            period=tuple(period) if period else None,
            target_reaches=cfg.get("target_reaches") or None,
            excluded_reaches=cfg.get("excluded_reaches") or None)
    tables = wq_zones.write_zone_tables(zones, str(work_dir / wq_zones.ZONES_DIRNAME))
    if not zones["zones"]:
        raise ValueError("cascade: no station qualifies as a calibration target "
                         "(check min_obs and the target reaches)")
    station_of = {z["id"]: int(z["station_reach"]) for z in zones["zones"]}
    all_stations = sorted(station_of.values())
    logger.info("Cascade: %d zones in %d levels: %s", len(zones["zones"]), len(zones["levels"]),
                "; ".join(f"L{i+1}: zones {lv}" for i, lv in enumerate(zones["levels"])))

    # ── which parameters become zone-specific ──
    wanted = [str(n) for n in (cfg.get("zone_parameters") or [])]
    by_name = {p["name"]: p for p in params}
    zone_params: List[Dict[str, Any]] = []
    for n in wanted:
        p = by_name.get(n)
        if p is None:
            # accept an un-tagged name for a chain-tagged parameter
            p = next((q for q in params if _untag(q["name"])[1] == n), None)
        if p is None:
            logger.warning(f"cascade: zone parameter '{n}' is not a calibration parameter, ignored")
        elif p.get("regionalize_group"):
            logger.warning(f"cascade: '{n}' is already regionalized in the ML tab, kept as is")
        elif not zone_eligible(p):
            logger.warning(f"cascade: '{n}' ({p.get('file_type')}) has one value per domain and "
                           "cannot vary by zone, kept global")
        else:
            zone_params.append(p)
    if not zone_params:
        logger.warning("cascade: no zone-specific parameter selected; every stage after the "
                       "global one would be empty. Running the global stage only.")

    # SUMMA with internally coupled mizuRoute: one model holds land units (HRU
    # ids) and reaches (segIds); zone values go to both through their own tables
    _coupled = (chain is None and str((network_cfg or {}).get("hostmodel") or "").lower() == "summa"
                and bool((network_cfg or {}).get("mizuroute_config_path")))
    if _coupled:
        logger.info("Cascade: coupled land + river model, zone values applied to the HRUs "
                    "(land compartments) and to the reaches (river compartment)")

    def _table_for(p):
        mi = p.get("model_index")
        if mi is None:
            mi = _untag(p["name"])[0] or 0
        if _coupled:
            return tables["hrus"]
        return tables["reaches"] if (chain is None or mi == network_index) else tables["hrus"]

    def _river_table_for(p):
        return tables["reaches"] if _coupled else None

    # Mapping of the per-cell zone maps (cell ids -> openWQ indices): pinned to
    # the output of a completed evaluation of the global stage, whose files are
    # closed and never rewritten. The default search ends at the model's baseline
    # output folder, which a forward run started there can be writing to (an
    # unreadable HDF5 then leaves the zone maps at their default value).
    pinned_mapping: Optional[str] = None

    def _pin_mapping(stage_dir: Path) -> None:
        nonlocal pinned_mapping
        done = []
        for f in (stage_dir / "evaluations").glob("eval_*/objective.txt"):
            h5 = f.parent / "openwq_out" / "HDF5"
            if h5.is_dir() and any(h5.glob("*.h5")):
                try:
                    done.append((float(open(f).readline().split()[1]), str(h5)))
                except Exception:
                    continue
        if done:
            pinned_mapping = sorted(done)[0][1]
            logger.info("Cascade: zone maps use the cell mapping of %s", pinned_mapping)
            _save_zone_mapping(work_dir / wq_zones.ZONES_DIRNAME, pinned_mapping,
                               str((network_cfg or {}).get("hostmodel") or ""), bool(_coupled))

    def _zone_subparams(p, classes: Dict[str, List[float]], default: float) -> List[Dict[str, Any]]:
        return _zone_subparams_of(p, classes, default, _table_for(p), _river_table_for(p),
                                  _row_zoned(p, _scale_rows), pinned_mapping)

    def _parent_of(s) -> str:
        return s.get("regionalize_of") or s.get("zone_of")

    # bookkeeping across stages
    zone_values: Dict[str, Dict[int, float]] = {p["name"]: {} for p in zone_params}
    summary: Dict[str, Any] = {"schema": "openwq_cascade/1", "zones": zones["zones"],
                               "ungauged": {k: v for k, v in zones["ungauged"].items()
                                            if k not in ("reaches", "hrus")},
                               "levels": zones["levels"], "stages": [],
                               "zone_parameters": [p["name"] for p in zone_params],
                               "inherit": cfg.get("inherit", "global"),
                               # planned evaluations per stage (the report's progress panel)
                               "plan": {"global_evaluations": int(cfg.get("global_evaluations")
                                                                  or call.get("max_evaluations") or 100),
                                        "stage_evaluations": int(cfg.get("stage_evaluations")
                                                                 or call.get("max_evaluations") or 100),
                                        "polish_evaluations": int(cfg.get("polish_evaluations") or 0)}}
    summary_path = work_dir / wq_zones.ZONES_DIRNAME / "cascade_summary.json"

    def _save_summary():
        with open(summary_path, "w") as f:
            json.dump(summary, f, indent=2, default=float)

    # number of stages of this run, for the "cascade k/N" progress text
    n_stages_total = 1 + (len(zones["levels"]) if zone_params else 0) \
        + (1 if (zone_params and int(cfg.get("polish_evaluations") or 0) > 0) else 0)

    def _progress(stage_dir: Path, label: str, reach_ids) -> str:
        k = int(stage_dir.name.split("_")[1]) + 1
        if label == "global":
            what = "global"
        elif label.startswith("level"):
            zs = [z for z in zones["zones"] if z["station_reach"] in set(int(r) for r in reach_ids)]
            what = "zone " + ", ".join(str(z["id"]) for z in zs)
        else:
            what = "polish (all zones)"
        return (f"cascade stage {k}/{n_stages_total} · {what} · stations "
                + ", ".join(str(r) for r in reach_ids))

    def _stage_call(stage_dir: Path, stage_params, fixed, reach_ids, n_evals, label, start_values=None,
                    groups=None):
        # the reports rebuild a stage from this file (its own parameter set)
        stage_dir.mkdir(parents=True, exist_ok=True)
        try:
            with open(stage_dir / STAGE_PARAMS_FILE, "w") as f:
                json.dump({"label": label, "stations": list(reach_ids),
                           "calibration_parameters": stage_params}, f, indent=1, default=str)
        except Exception as e:
            logger.debug(f"cascade: stage parameter file not written: {e}")
        summary["active_stage"] = stage_dir.name
        _save_summary()
        c = copy.copy(call)
        c["calibration_work_dir"] = str(stage_dir)
        c["calibration_parameters"] = stage_params
        c["fixed_parameters"] = fixed
        c["calibration_targets"] = {**targets, "reach_ids": list(reach_ids)}
        c["max_evaluations"] = int(n_evals)
        c["_cascade_stage"] = label
        c["cascade_progress"] = _progress(stage_dir, label, reach_ids)
        logger.info("Cascade progress: %s", c["cascade_progress"])
        c["resume"] = resume and stage_dir.exists()
        # The observations were matched to the river network once, above (the
        # zones are built from them). Give every stage that same file instead of
        # letting each stage re-match every source record (same inputs, same
        # result; ~12 min of single-core work per stage on large basins). The
        # copy sits where the stage's reports look for it.
        if not c.get("observation_data_path") and os.path.isfile(obs_csv):
            _stage_obs = stage_dir / "calibration_observations.csv"
            try:
                if (not _stage_obs.is_file()
                        or _stage_obs.stat().st_size != os.path.getsize(obs_csv)):
                    shutil.copy2(obs_csv, _stage_obs)
                c["observation_data_path"] = str(_stage_obs)
            except OSError as e:
                logger.debug(f"cascade: stage re-prepares observations ({e})")
        c.pop("cascade", None)
        c.pop("separable_groups", None)
        if groups:
            c["separable_groups"] = groups
        out = run_calibration(**c)
        if isinstance(out, dict) and out.get("stopped_for_time"):
            summary["stopped_for_time"] = stage_dir.name
            _save_summary()
            raise _StoppedForTime(stage_dir.name)
        summary.pop("stopped_for_time", None)
        return out

    # ── stage 0: global ──
    n_global = int(cfg.get("global_evaluations") or call.get("max_evaluations") or 100)
    g_dir = work_dir / "stage_00_global"
    if resume and _stage_done(g_dir):
        logger.info("Cascade stage 00 (global): already complete, reusing")
    else:
        logger.info("=" * 60)
        logger.info("CASCADE STAGE 00: global calibration (%d parameters, stations %s)",
                    len(params), all_stations)
        logger.info("=" * 60)
        zone_only = {str(n) for n in (cfg.get("zone_only") or [])}
        g_free = [p for p in params if p["name"] not in zone_only]
        g_fixed = [{**p, "value": float(p["initial"])} for p in params if p["name"] in zone_only]
        if g_fixed:
            logger.info("Cascade stage 00: held at their start value (zones only): %s",
                        ", ".join(f"{p['name']}={p['value']:g}" for p in g_fixed))
        _stage_call(g_dir, g_free, g_fixed, all_stations, n_global, "global")
    global_best = _best_params(g_dir)
    summary["stages"].append({"stage": "stage_00_global", "level": 0, "zones": [],
                              "stations": all_stations, "best": global_best,
                              "fit": _station_fit(g_dir, call.get("objective_function", "KGE"))})
    _save_summary()
    global_fixed = [{**p, "value": global_best.get(p["name"], p["initial"])} for p in params]
    _pin_mapping(g_dir)

    # ── one stage per level ──
    n_stage = int(cfg.get("stage_evaluations") or call.get("max_evaluations") or 100)
    inherit = cfg.get("inherit", "global")
    # Deepest level to calibrate (None = all levels; 0 = the global stage only).
    # Stages already run below it are left on disk untouched; a later run with
    # a deeper (or no) max_level and --resume continues from where this stops.
    max_level = cfg.get("max_level")
    max_level = None if max_level in (None, "") else int(max_level)
    last_dir = g_dir
    n_levels_run = 0

    # Where the zone values of the monthly load multipliers start: "observed"
    # (default) = the observed seasonal cycle at the zone's station, so the
    # search refines a smooth shape; "global" = the global-stage values (a
    # shape fitted to all stations at once, often dominated by one month).
    load_start = str(cfg.get("load_shape_start", "observed")).lower()
    month_start: Dict[int, Dict[str, Dict[int, float]]] = {}
    if load_start == "observed" and (max_level is None or max_level >= 1):
        month_params = [p for p in zone_params if str(p.get("file_type")) == "ss_seasonal_month"]
        groups: Dict[str, Dict[int, float]] = {}
        for p in month_params:
            sp = str((p.get("path") or {}).get("species", "all"))
            groups.setdefault(sp, {})[int(p["path"]["month"])] = float(global_best.get(p["name"], p["initial"]))
        g_fit = summary["stages"][0].get("fit", {}) if summary["stages"] else {}
        for z in zones["zones"]:
            st = int(z["station_reach"])
            pb = (g_fit.get(str(st)) or {}).get("pbias")
            beta = (1.0 + float(pb) / 100.0) if pb is not None and pb == pb else None
            for sp, gm in groups.items():
                if len(gm) != 12:
                    continue
                obs_sp = sp if sp != "all" else (species[0] if species else None)
                start = _observed_load_start(obs_csv, st, obs_sp, period, gm, beta)
                if start:
                    month_start.setdefault(z["id"], {})[sp] = start
                    logger.info("Cascade: zone %s starts its monthly load multipliers (%s) from the observed "
                                "seasonal cycle at station %s: %s", z["id"], sp, st,
                                ", ".join(f"{start[m]:.3g}" for m in range(1, 13)))
                else:
                    logger.info("Cascade: zone %s keeps the global monthly load multipliers (%s) as its start "
                                "(fewer than 6 months observed at station %s)", z["id"], sp, st)

    def _start_value(p, z, gval):
        if str(p.get("file_type")) != "ss_seasonal_month":
            return gval
        sp = str((p.get("path") or {}).get("species", "all"))
        v = month_start.get(int(z), {}).get(sp, {}).get(int(p["path"]["month"]))
        if v is None:
            return gval
        lo, hi = float(p["bounds"][0]), float(p["bounds"][1])
        return float(min(max(v, lo), hi))
    stage_no = 1
    for level, zone_ids in enumerate(zones["levels"], start=1):
        if not zone_params:
            break
        if max_level is not None and level > max_level:
            logger.info("Cascade: stopping after level %d (max_level); levels %d-%d not calibrated in this run",
                        max_level, level, len(zones["levels"]))
            break
        stage_dir = work_dir / f"stage_{stage_no:02d}_level{level}"
        stations = sorted(station_of[z] for z in zone_ids)
        free: List[Dict[str, Any]] = []
        # load-shape parameters keep their global value as the base of the
        # cells outside the zones being set (the per-cell maps use a DEFAULT)
        fixed: List[Dict[str, Any]] = [dict(f) for f in global_fixed
                                       if f["name"] not in zone_values or _row_zoned(f, _scale_rows)]
        for p in zone_params:
            gval = float(global_best.get(p["name"], p["initial"]))
            lo, hi = float(p["bounds"][0]), float(p["bounds"][1])
            classes = {str(z): [lo, hi] for z in zone_ids}
            subs = _zone_subparams(p, classes, gval)
            for s in subs:
                s["initial"] = _start_value(p, s["subparam_key"], gval)
            free.extend(subs)
            # frozen classes: calibrated zones at their values, zone 0 at the inherited value
            frozen = dict(zone_values[p["name"]])
            frozen[0] = wq_zones.inherit_value(zones, zone_values[p["name"]], gval, inherit)
            fclasses = {str(z): [v, v] for z, v in frozen.items()}
            if fclasses:
                for s in _zone_subparams(p, fclasses, gval):
                    s["value"] = float(frozen[int(s["subparam_key"])])
                    fixed.append(s)
        if resume and _stage_done(stage_dir):
            logger.info("Cascade stage %02d (level %d): already complete, reusing", stage_no, level)
        else:
            logger.info("=" * 60)
            logger.info("CASCADE STAGE %02d: level %d, zones %s, stations %s, %d free values",
                        stage_no, level, zone_ids, stations, len(free))
            logger.info("=" * 60)
            groups = None
            if str(cfg.get("zone_search", "pooled")).lower() == "separable":
                groups = {station_of[z]: [s["name"] for s in free if int(s["subparam_key"]) == z]
                          for z in zone_ids}
                logger.info("Cascade stage %02d: separable search, %d zones x %s values, each "
                            "scored at its own station", stage_no, len(groups),
                            "/".join(sorted({str(len(v)) for v in groups.values()})))
            _stage_call(stage_dir, free, fixed, stations, n_stage, f"level{level}", groups=groups)
        best = _best_params(stage_dir)
        for s in free:
            if s["name"] in best:
                zone_values[_parent_of(s)][int(s["subparam_key"])] = best[s["name"]]
        summary["stages"].append({"stage": stage_dir.name, "level": level, "zones": zone_ids,
                                  "stations": stations, "best": best,
                                  "fit": _station_fit(stage_dir, call.get("objective_function", "KGE"))})
        summary["zone_values"] = {k: {str(z): v for z, v in d.items()} for k, d in zone_values.items()}
        _save_summary()
        last_dir = stage_dir
        n_levels_run += 1
        stage_no += 1

    # ── optional polish: every zone value free, all stations ──
    # (only after the full cascade: with max_level set, the deeper zones have no values yet)
    n_polish = int(cfg.get("polish_evaluations") or 0)
    all_levels_run = n_levels_run == len(zones["levels"])
    if zone_params and n_polish > 0 and not all_levels_run:
        logger.info("Cascade: polish stage skipped (max_level=%s stops before the last level)", max_level)
    if zone_params and n_polish > 0 and all_levels_run:
        stage_dir = work_dir / f"stage_{stage_no:02d}_polish"
        free, fixed = [], [dict(f) for f in global_fixed
                           if f["name"] not in zone_values or _row_zoned(f, _scale_rows)]
        for p in zone_params:
            gval = float(global_best.get(p["name"], p["initial"]))
            lo, hi = float(p["bounds"][0]), float(p["bounds"][1])
            classes = {str(z): [lo, hi] for z in zone_values[p["name"]]}
            classes["0"] = [lo, hi]
            for s in _zone_subparams(p, classes, gval):
                z = int(s["subparam_key"])
                s["initial"] = float(zone_values[p["name"]].get(z,
                                     wq_zones.inherit_value(zones, zone_values[p["name"]], gval, inherit)))
                free.append(s)
        if resume and _stage_done(stage_dir):
            logger.info("Cascade polish stage: already complete, reusing")
        else:
            logger.info("CASCADE STAGE %02d: polish, %d free values, stations %s", stage_no, len(free), all_stations)
            _stage_call(stage_dir, free, fixed, all_stations, n_polish, "polish")
        best = _best_params(stage_dir)
        for s in free:
            if s["name"] in best:
                zone_values[_parent_of(s)][int(s["subparam_key"])] = best[s["name"]]
        summary["stages"].append({"stage": stage_dir.name, "level": "polish", "zones": [z["id"] for z in zones["zones"]],
                                  "stations": all_stations, "best": best,
                                  "fit": _station_fit(stage_dir, call.get("objective_function", "KGE"))})
        summary["zone_values"] = {k: {str(z): v for z, v in d.items()} for k, d in zone_values.items()}
        last_dir = stage_dir
    _save_summary()

    # ── expose the final stage as the run's results ──
    res_dir = work_dir / "results"
    res_dir.mkdir(exist_ok=True)
    if (last_dir / "results").is_dir():
        for f in (last_dir / "results").iterdir():
            if f.is_file():
                shutil.copy2(f, res_dir / f.name)
    combined = dict(global_best)
    for pname, d in zone_values.items():
        for z, v in d.items():
            combined[f"{pname}@zone{z}"] = v
    with open(res_dir / "best_parameters_cascade.json", "w") as f:
        json.dump(combined, f, indent=2)
    (work_dir / "evaluations").mkdir(exist_ok=True)
    logger.info("Cascade complete: %d stages, summary in %s", len(summary["stages"]), summary_path)
    logging.getLogger().removeHandler(fh)

    last_best = _best_params(last_dir)
    return {"best_params": combined, "best_objective": None, "results_dir": str(res_dir),
            "cascade": summary, "last_stage": str(last_dir),
            "n_evaluations": n_stage * n_levels_run + n_global,
            "last_stage_best": last_best}
