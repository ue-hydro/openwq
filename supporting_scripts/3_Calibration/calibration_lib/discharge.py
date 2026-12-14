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
Simulated discharge at the calibration targets (every host model)
=================================================================

Adds the optional column ``discharge_m3s`` to the observed/simulated pairs of a
calibration (``results/matched_data.csv``, ``validation_matched_data.csv``) and
to its simulated series (``simulated_data.csv``,
``validation_simulated_data.csv``), for a concentration-discharge (C-Q)
diagnostic per station. The value is the host model's own simulated discharge,
in m3/s, at the reach / cell / HRU where the concentration is matched. openWQ
does not feed back into the host's hydrology, so this discharge is the same in
every evaluation (default and calibrated parameters alike).

Where each host model keeps its discharge
-----------------------------------------
``lisflood``
    The coupling recording (``<OpenWQRecordDir>/step_NNNNN.npz``) that every
    evaluation replays: ``F_CH_DOWN`` is the channel outflow of each cell in the
    step, in m3 per step (``ChanQAvg * DtSec``); divided by ``dtsec`` of
    ``static.npz`` it is the step's mean discharge in m3/s. Time = the step's
    ``date`` (end of the step), the time openWQ writes its output at.
``mizuroute`` (also mizuRoute-CSLM)
    The routed-runoff NetCDF of the run, ``<output_dir>/<case_name>.h.*.nc``:
    the routed runoff (m3/s) of the first routing method of ``<route_opt>``
    (IRF, KWT, KW, MC or DW), per ``reachID``. The folder is shared by every
    evaluation and by other runs, so the files of the evaluation's own window
    (``<sim_start>`` of its ``control_eval.txt``) are read.
``summa`` with internally coupled mizuRoute
    River targets: ``Q_reach`` (m3/s, per ``seg`` = segId) of the evaluation's
    SUMMA output, written only when the mizuRoute TOML sets
    ``write_Qreach = true``. Land targets: as SUMMA.
``summa``
    ``averageRoutedRunoff`` (m/s, per GRU) times the GRU area (``HRUarea`` of the
    attributes file, m2) = the runoff leaving the target's own GRU, in m3/s. It
    is not routed through upstream units.
A model chain is scored on its last model and uses that model's discharge.

Matching (same clock and periods as the concentrations)
-------------------------------------------------------
* ``temporal_resolution="native"``: discharge at the host time nearest to the
  pair's time, within one day (the window the concentrations are matched in).
* ``"daily"`` (the templates' default), ``"weekly"``, ``"monthly"``,
  ``"yearly"``: discharge aggregated over the pair's period with the
  calibration's ``aggregation_method`` (mean by default), i.e. the daily mean
  discharge for daily pairs.
* simulated series: discharge at the same time stamp (within half a host step).

Nothing here changes the concentrations or the objective: the column is added
to copies of the tables when they are written. Old files stay valid: a missing
column means "no discharge".

Read-only helper for finished calibrations (it reads the host output and only
rewrites the results CSVs, appending the column; the other columns stay
byte-identical, which it checks)::

    python -m calibration_lib.discharge <work_dir or results_dir> [...]
        [--model-config model_config.py] [--record-dir DIR] [--dry-run]
"""

import glob
import json
import logging
import os
import re
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

DISCHARGE_COLUMN = "discharge_m3s"
DISCHARGE_UNITS = "m3/s"
SOURCE_FILE = "discharge_source.json"
MATCHED_FILES = ("matched_data.csv", "validation_matched_data.csv")
SERIES_FILES = ("simulated_data.csv", "validation_simulated_data.csv")

# openWQ river compartments (scored on reaches / channel cells)
_RIVER_COMPARTMENTS = {"RIVER_NETWORK_REACHES", "QLOCAL_OUT", "REACH_OUTFLOW", "CHANNEL"}
# mizuRoute <route_opt> digit -> routed-runoff variable
_MIZU_ROUTE_VARS = {"1": "IRFroutedRunoff", "2": "KWTroutedRunoff", "3": "KWroutedRunoff",
                    "4": "MCroutedRunoff", "5": "DWroutedRunoff"}
_MIZU_FALLBACK = ["IRFroutedRunoff", "KWTroutedRunoff", "KWroutedRunoff",
                  "MCroutedRunoff", "DWroutedRunoff", "sumUpstreamRunoff"]

# discharge series already read in this process: {(source key, ids): DataFrame}
_SERIES_CACHE: Dict[Tuple, pd.DataFrame] = {}


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------
def _id_key(x):
    """Feature id as an int when it is integral (``1237``, ``1237.0``,
    ``"1237"``), else the stripped string."""
    try:
        f = float(x)
        if np.isfinite(f) and f == int(f):
            return int(f)
    except (TypeError, ValueError):
        pass
    return str(x).strip()


def _host_kind(model_config: Dict[str, Any], compartments=None) -> str:
    h = str((model_config or {}).get("hostmodel") or "mizuroute").strip().lower()
    if h == "lisflood":
        return "lisflood"
    if h.startswith("summa"):
        coupled = bool((model_config or {}).get("mizuroute_config_path")) or "mizuroute" in h
        river = bool(compartments) and all(
            str(c).strip().upper() in _RIVER_COMPARTMENTS for c in compartments)
        return "summa_river" if (coupled and river) else "summa_land"
    return "mizuroute"


def _to_dt(values) -> pd.Series:
    """Datetimes of a column whose rows may mix ``YYYY-MM-DD`` and
    ``YYYY-MM-DD HH:MM[:SS]`` (pandas >= 2 otherwise infers one format from
    the first row and turns the others into NaT)."""
    s = pd.Series(values)
    if int(pd.__version__.split(".")[0]) >= 2:
        return pd.to_datetime(s, errors="coerce", format="mixed")
    # pandas 1.x parses row by row ("mixed" would be taken as a format: all NaT)
    return pd.to_datetime(s, errors="coerce")


def _ancestors(path: str) -> List[str]:
    out, p = [], os.path.abspath(path)
    while True:
        out.append(p)
        q = os.path.dirname(p)
        if q == p:
            return out
        p = q


def _host_path(p: str, anchors: Iterable[str] = (), docker_paths=None) -> Optional[str]:
    """Host path of a path written in a host-model control file, which may be
    the container path of a Docker run. Tries the path itself, the container ->
    host mount, then the longest tail of the path that exists under a folder
    containing one of ``anchors`` (known host paths)."""
    if not p:
        return None
    p = str(p).strip().strip("'\"")
    norm = re.sub(r"/+", "/", p).rstrip("/") or p
    if os.path.exists(norm):
        return norm
    if docker_paths and all(docker_paths):
        hroot, croot = docker_paths
        croot = str(croot).rstrip("/")
        if norm.startswith(croot + "/"):
            cand = os.path.join(str(hroot), norm[len(croot) + 1:])
            if os.path.exists(cand):
                return cand
    parts = [x for x in norm.split("/") if x]
    roots: List[str] = []
    for a in anchors:
        if a:
            for r in _ancestors(str(a)):
                if r not in roots:
                    roots.append(r)
    for i in range(len(parts) - 1):          # longest tail first, at least 2 parts
        tail = parts[i:]
        for r in roots:
            cand = os.path.join(r, *tail)
            if os.path.exists(cand):
                return cand
    return None


def _anchors(model_config: Dict[str, Any], work_dir=None) -> List[str]:
    mc = model_config or {}
    out = [str(work_dir) if work_dir else "",
           mc.get("file_manager_path") or "", mc.get("dir2save_input_files") or "",
           mc.get("mizuroute_config_path") or "", mc.get("executable_path") or "",
           mc.get("_model_config_path") or ""]
    return [o for o in out if o]


def _num2date(tvar) -> pd.DatetimeIndex:
    import netCDF4 as nc
    vals = tvar[:]
    d = nc.num2date(vals, tvar.units, getattr(tvar, "calendar", "standard"),
                    only_use_cftime_datetimes=False, only_use_python_datetimes=True)
    # float time axes (SUMMA: seconds since ...) carry sub-second noise
    return pd.DatetimeIndex(pd.to_datetime(list(np.ravel(d)))).round("s")


def _objective_of(eval_dir: Path) -> float:
    """Objective of an evaluation (``objective.txt``: "objective: <value>")."""
    try:
        txt = open(Path(eval_dir) / "objective.txt").read()
    except Exception:
        return float("inf")
    m = re.search(r"objective\s*:\s*(\S+)", txt) or re.match(r"\s*(\S+)", txt)
    try:
        v = float(m.group(1)) if m else float("inf")
    except ValueError:
        return float("inf")
    return v if np.isfinite(v) else float("inf")


# ---------------------------------------------------------------------------
# where the discharge is
# ---------------------------------------------------------------------------
def find_source(model_config: Dict[str, Any], *, compartments=None, work_dir=None,
                eval_dir=None, record_dir=None, command_template=None,
                docker_paths=None, hint: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Locate the host model's discharge for this calibration.

    Returns a dict with ``kind`` (``lisflood_record``, ``mizuroute_nc``,
    ``summa_qreach``, ``summa_runoff`` or ``None`` when nothing is found),
    ``host`` and the paths needed to read it; ``note`` says why when ``kind``
    is ``None``. ``eval_dir`` names the evaluation whose output is read: SUMMA
    reads its ``summa_out``, mizuRoute the history files of its window
    (``control_eval.txt``). By default SUMMA takes the evaluation covering the
    longest period (then the best one) and mizuRoute the best evaluation of
    ``work_dir`` (or of its cascade stages)."""
    mc = dict(model_config or {})
    kind = _host_kind(mc, compartments)
    anchors = _anchors(mc, work_dir)
    hint = hint or {}
    if kind == "lisflood":
        return _find_lisflood(mc, record_dir, command_template, hint)
    if kind == "mizuroute":
        return _find_mizuroute(mc, anchors, docker_paths, eval_dir, hint, work_dir)
    return _find_summa(mc, kind, anchors, docker_paths, work_dir, eval_dir)


def _find_lisflood(mc, record_dir, command_template, hint) -> Dict[str, Any]:
    cands = []
    if record_dir:
        cands.append(("argument", str(record_dir)))
    if os.environ.get("LISFLOOD_OPENWQ_RECORD_DIR"):
        cands.append(("LISFLOOD_OPENWQ_RECORD_DIR", os.environ["LISFLOOD_OPENWQ_RECORD_DIR"]))
    if command_template:
        m = re.search(r"replay[\w]*\.py['\"]?\s+['\"]?([^\s'\"]+)", str(command_template))
        if m:
            cands.append(("command_template", m.group(1)))
    # the source this run resolved itself (results/discharge_source.json)
    if hint.get("kind") == "lisflood_record" and hint.get("path"):
        cands.append(("discharge_source.json of the run", hint["path"]))
    xml = mc.get("file_manager_path") or mc.get("control_file_path") or ""
    if xml and os.path.isfile(xml):
        m = re.search(r'name="OpenWQRecordDir"\s+value="([^"]+)"',
                      open(xml, encoding="utf-8", errors="ignore").read())
        if m:
            cands.append(("settings XML OpenWQRecordDir", m.group(1)))
    tried, no_steps = [], []
    for how, d in cands:
        tried.append(d)
        if not os.path.isfile(os.path.join(d, "static.npz")):
            continue
        if not glob.glob(os.path.join(d, "step_*.npz")):
            no_steps.append(d)
            continue
        return {"kind": "lisflood_record", "host": "lisflood", "path": d, "found_by": how,
                "variable": "F_CH_DOWN / dtsec (channel outflow of the cell, mean of the step)",
                "time": "step date (end of the LISFLOOD step), as openWQ's output"}
    if no_steps:
        return {"kind": None, "host": "lisflood", "path": no_steps[0],
                "note": "the LISFLOOD recording has no step files (only static.npz): "
                        "discharge needs the step_NNNNN.npz files (" + ", ".join(no_steps) + ")"}
    return {"kind": None, "host": "lisflood",
            "note": "no LISFLOOD recording (static.npz) found; tried: " + (", ".join(tried) or "none")}


def _mizu_control_tags(path: str) -> Dict[str, str]:
    tags = {}
    for line in open(path, encoding="utf-8", errors="ignore"):
        m = re.match(r"\s*<(\w+)>\s*([^!\n]*)", line)
        if m:
            tags[m.group(1)] = m.group(2).strip()
    return tags


def _evals_by_objective(work_dir) -> List[Path]:
    """Evaluation folders of ``work_dir`` (and of its cascade stages), best
    objective first."""
    if not work_dir:
        return []
    evs = [p for p in list(Path(work_dir).glob("evaluations/eval_*"))
           + list(Path(work_dir).glob("stage_*/evaluations/eval_*")) if p.is_dir()]
    return sorted(evs, key=lambda p: (_objective_of(p), str(p)))


def _find_mizuroute(mc, anchors, docker_paths, eval_dir, hint, work_dir=None) -> Dict[str, Any]:
    ctrl = mc.get("file_manager_path") or mc.get("control_file_path") or ""
    if not ctrl or not os.path.isfile(ctrl):
        if hint.get("kind") == "mizuroute_nc" and hint.get("path"):
            return dict(hint)
        return {"kind": None, "host": "mizuroute",
                "note": f"mizuRoute control file not found ({ctrl or 'file_manager_path unset'})"}
    tags = _mizu_control_tags(ctrl)
    # The output folder is shared by other runs: read the files of the
    # evaluation's own window, from its control_eval.txt (same output folder).
    # Without one (no calibration window) the evaluations ran with the base
    # control file and its window.
    ev_start, ev_end = tags.get("sim_start"), tags.get("sim_end")
    for ev in ([Path(eval_dir)] if eval_dir else []) + _evals_by_objective(work_dir):
        f = ev / "control_eval.txt"
        if f.is_file():
            et = _mizu_control_tags(str(f))
            ev_start, ev_end = et.get("sim_start"), et.get("sim_end")
            break
    out_raw = tags.get("output_dir", "")
    out_dir = _host_path(out_raw, anchors + [ctrl], docker_paths)
    if not out_dir or not os.path.isdir(out_dir):
        return {"kind": None, "host": "mizuroute",
                "note": f"mizuRoute output folder not found on this machine ({out_raw})"}
    case = tags.get("case_name", "")
    files = sorted(glob.glob(os.path.join(out_dir, f"{case}.h.*.nc")))
    if not files:
        return {"kind": None, "host": "mizuroute", "path": out_dir,
                "note": f"no mizuRoute history files {case}.h.*.nc in {out_dir}"}
    route = re.sub(r"\D", "", tags.get("route_opt", ""))
    return {"kind": "mizuroute_nc", "host": "mizuroute", "path": out_dir, "case_name": case,
            "route_opt": route, "eval_sim_start": ev_start, "eval_sim_end": ev_end,
            "new_file_frequency": tags.get("newFileFrequency", "single"),
            "variable": "routed runoff of the first <route_opt> method (m3/s) per reachID"}


def _summa_out_files(eval_dir: Path) -> List[str]:
    return sorted(glob.glob(str(eval_dir / "summa_out" / "*.nc")))


def _find_summa(mc, kind, anchors, docker_paths, work_dir, eval_dir) -> Dict[str, Any]:
    var = "Q_reach" if kind == "summa_river" else "averageRoutedRunoff"
    host = "summa+mizuroute" if kind == "summa_river" else "summa"
    cands: List[Path] = []
    if eval_dir:
        cands.append(Path(eval_dir))
    if work_dir:
        cands += [p for p in sorted(Path(work_dir).glob("evaluations/eval_*")) if p.is_dir()]
        # a cascade's top-level results are a copy of its last stage's
        cands += [p for p in sorted(Path(work_dir).glob("stage_*/evaluations/eval_*"))
                  if p.is_dir()]
    try:
        import netCDF4 as nc
    except ImportError:
        return {"kind": None, "host": host, "note": "netCDF4 is not installed"}
    best = None   # (explicit eval first, n_time, -objective) -> file
    seen = set()
    for i, ev in enumerate(cands):
        if ev in seen:
            continue
        seen.add(ev)
        for f in _summa_out_files(ev):
            try:
                with nc.Dataset(f) as ds:
                    if var not in ds.variables:
                        continue
                    nt = len(ds.dimensions.get("time", []))
            except Exception:
                continue
            key = (1 if (eval_dir and i == 0) else 0, nt, -_objective_of(ev))
            if best is None or key > best[0]:
                best = (key, f, ev)
    if best is None:
        if kind == "summa_river":
            note = ("no SUMMA output with Q_reach in the evaluations: set write_Qreach = true "
                    "in the mizuRoute TOML to save reach discharge")
        else:
            note = "no SUMMA output with averageRoutedRunoff in the evaluations"
        return {"kind": None, "host": host, "note": note}
    src = {"kind": "summa_qreach" if kind == "summa_river" else "summa_runoff",
           "host": host, "path": best[1], "eval_dir": str(best[2])}
    if kind == "summa_river":
        src["variable"] = "Q_reach (m3/s) per seg (segId), first routing method"
        return src
    # GRU areas from the SUMMA attributes file named by the fileManager
    fm = mc.get("file_manager_path") or ""
    attr = None
    if fm and os.path.isfile(fm):
        txt = open(fm, encoding="utf-8", errors="ignore").read()
        ms = re.search(r"^\s*settingsPath\s+'?([^'\s]+)'?", txt, re.M)
        ma = re.search(r"^\s*attributeFile\s+'?([^'\s]+)'?", txt, re.M)
        if ms and ma:
            sdir = _host_path(ms.group(1), anchors + [fm], docker_paths)
            if sdir and os.path.isfile(os.path.join(sdir, ma.group(1))):
                attr = os.path.join(sdir, ma.group(1))
    if not attr:
        return {"kind": None, "host": host,
                "note": "SUMMA attributes file (HRUarea) not found: averageRoutedRunoff "
                        "(m/s) cannot be turned into m3/s"}
    src["attributes"] = attr
    src["variable"] = ("averageRoutedRunoff (m/s) x GRU area (HRUarea, m2): runoff leaving "
                       "the target's own GRU, not routed through upstream units")
    return src


# ---------------------------------------------------------------------------
# reading it
# ---------------------------------------------------------------------------
def read_discharge(source: Dict[str, Any], reach_ids, start=None, end=None) -> pd.DataFrame:
    """Discharge series ``datetime, reach_id, discharge_m3s`` (host time stamps)
    at ``reach_ids`` between ``start`` and ``end`` (both optional)."""
    ids = sorted({_id_key(r) for r in reach_ids if r is not None and str(r) != "nan"},
                 key=lambda x: (isinstance(x, str), x))
    empty = pd.DataFrame(columns=["datetime", "reach_id", DISCHARGE_COLUMN])
    if not source or not source.get("kind") or not ids:
        return empty
    t0 = pd.Timestamp(start) if start is not None else None
    t1 = pd.Timestamp(end) if end is not None else None
    ckey = (source.get("kind"), source.get("path"), source.get("eval_sim_start"),
            source.get("eval_sim_end"), source.get("new_file_frequency"),
            tuple(ids), str(t0), str(t1))
    if ckey in _SERIES_CACHE:
        return _SERIES_CACHE[ckey].copy()
    reader = {"lisflood_record": _read_lisflood, "mizuroute_nc": _read_mizuroute,
              "summa_qreach": _read_summa_qreach, "summa_runoff": _read_summa_runoff}[source["kind"]]
    df = reader(source, ids, t0, t1)
    if df is None or df.empty:
        df = empty
    else:
        df = df.sort_values(["reach_id", "datetime"], kind="mergesort").reset_index(drop=True)
    _SERIES_CACHE[ckey] = df
    return df.copy()


def _frame(times, ids, values) -> pd.DataFrame:
    values = np.asarray(values, dtype=float)
    return pd.DataFrame({
        "datetime": np.repeat(pd.DatetimeIndex(times).values, len(ids)),
        "reach_id": np.tile(np.array(ids, dtype=object), len(times)),
        DISCHARGE_COLUMN: values.reshape(len(times), len(ids)).ravel()})


def _read_lisflood(src, ids, t0, t1) -> pd.DataFrame:
    rec = src["path"]
    st = np.load(os.path.join(rec, "static.npz"))
    dtsec = float(st["dtsec"])
    ncells = int(st["ncells"]) if "ncells" in st.files else None
    cells = [i for i in ids if isinstance(i, int) and i >= 0 and (ncells is None or i < ncells)]
    if len(cells) < len(ids):
        logger.info(f"discharge: {len(ids) - len(cells)} target id(s) are not LISFLOOD cells "
                    f"of {rec} (ncells={ncells})")
    if not cells:
        return None
    idx = np.array(cells, dtype=np.int64)
    pad = pd.Timedelta(days=2)
    times, rows = [], []
    for f in sorted(glob.glob(os.path.join(rec, "step_*.npz"))):
        with np.load(f) as z:
            d = [int(v) for v in np.asarray(z["date"]).ravel()[:5]]
            t = pd.Timestamp(datetime(d[0], d[1], d[2], d[3], d[4]))
            if (t0 is not None and t < t0 - pad) or (t1 is not None and t > t1 + pad):
                continue
            q = np.asarray(z["F_CH_DOWN"], dtype=np.float64)[idx] / dtsec
        times.append(t)
        rows.append(q)
    if not times:
        return None
    return _frame(times, cells, np.vstack(rows))


def _mizu_file_start(path: str) -> Optional[pd.Timestamp]:
    """Start of a mizuRoute history file from its name: ``<case>.h.YYYY-MM-DD-SSSSS.nc``
    (single / daily files), ``.h.YYYY-MM.nc`` (monthly) or ``.h.YYYY.nc`` (yearly)."""
    b = os.path.basename(path)
    m = re.search(r"\.h\.(\d{4}-\d{2}-\d{2})-(\d{5})\.nc$", b)
    if m:
        return pd.Timestamp(m.group(1)) + pd.Timedelta(seconds=int(m.group(2)))
    m = re.search(r"\.h\.(\d{4})-(\d{2})\.nc$", b)
    if m:
        return pd.Timestamp(int(m.group(1)), int(m.group(2)), 1)
    m = re.search(r"\.h\.(\d{4})\.nc$", b)
    if m:
        return pd.Timestamp(int(m.group(1)), 1, 1)
    return None


def _mizu_run_files(files: List[str], ev_start, ev_end, freq: str) -> List[str]:
    """History files written by the run of one evaluation window: with
    ``single`` files, the file named after its ``<sim_start>``; with daily,
    monthly or yearly files, those whose period starts in the window (the
    first one at the period holding ``<sim_start>``). Empty when not found."""
    if ev_start is None:
        return []
    starts = {f: _mizu_file_start(f) for f in files}
    freq = (freq or "single").strip().lower()
    if freq in ("", "single"):
        return [f for f, t in starts.items() if t == ev_start]
    if freq.startswith("month"):
        lo = pd.Timestamp(ev_start.year, ev_start.month, 1)
    elif freq.startswith(("annual", "year")):
        lo = pd.Timestamp(ev_start.year, 1, 1)
    else:                                   # day / daily
        lo = ev_start.normalize()
    hi = ev_end if ev_end is not None else ev_start
    return [f for f, t in starts.items() if t is not None and lo <= t <= hi]


def _read_mizuroute(src, ids, t0, t1) -> pd.DataFrame:
    import netCDF4 as nc
    files = sorted(glob.glob(os.path.join(src["path"], f"{src['case_name']}.h.*.nc")))
    ev_start = pd.Timestamp(src["eval_sim_start"]) if src.get("eval_sim_start") else None
    ev_end = pd.Timestamp(src["eval_sim_end"]) if src.get("eval_sim_end") else None
    # The output folder is shared by every evaluation and by other runs of the
    # set-up (other windows, possibly other settings): read the files of the
    # evaluation's own run (see _mizu_run_files). Without them, every file,
    # later runs winning on overlaps.
    own = _mizu_run_files(files, ev_start, ev_end, src.get("new_file_frequency"))
    if own:
        files = own
    elif ev_start is not None:
        src["fallback"] = (f"no history file of the run starting {ev_start}: every "
                           f"{src['case_name']}.h.*.nc read, newest winning")
        logger.info(f"discharge: {src['fallback']} ({src['path']})")
    order = sorted(files, key=os.path.getmtime)
    parts, used = [], []
    for rank, f in enumerate(order):
        try:
            ds = nc.Dataset(f)
        except Exception:
            continue
        with ds:
            if "reachID" not in ds.variables or "time" not in ds.variables:
                continue
            var = _MIZU_ROUTE_VARS.get((src.get("route_opt") or "")[:1])
            if var not in ds.variables:
                var = next((v for v in _MIZU_FALLBACK if v in ds.variables), None)
            if var is None:
                continue
            times = _num2date(ds["time"])
            keep = np.ones(len(times), bool)
            if t0 is not None:
                keep &= times >= t0 - pd.Timedelta(days=2)
            if t1 is not None:
                keep &= times <= t1 + pd.Timedelta(days=2)
            if not keep.any():
                continue
            rid = [_id_key(r) for r in np.asarray(ds["reachID"][:]).ravel()]
            pos = {r: i for i, r in enumerate(rid)}
            have = [r for r in ids if r in pos]
            if not have:
                continue
            have = sorted(have, key=lambda r: pos[r])
            tix = np.where(keep)[0]
            vals = _read_cols(ds[var], "seg", [pos[r] for r in have], tix)
            df = _frame(times[keep], have, vals)
            df["_rank"] = rank
            parts.append(df)
            used.append(os.path.basename(f) + ":" + var)
    if not parts:
        return None
    src.setdefault("files_used", used)
    allq = pd.concat(parts, ignore_index=True)
    allq = (allq.sort_values("_rank", kind="mergesort")
                .drop_duplicates(["datetime", "reach_id"], keep="last")
                .drop(columns="_rank"))
    return allq


def _read_summa_qreach(src, ids, t0, t1) -> pd.DataFrame:
    import netCDF4 as nc
    with nc.Dataset(src["path"]) as ds:
        seg_name = next((n for n in ("seg", "reachID", "segId") if n in ds.variables), None)
        if seg_name is None:
            return None
        segs = [_id_key(s) for s in np.asarray(ds[seg_name][:]).ravel()]
        pos = {s: i for i, s in enumerate(segs)}
        have = [r for r in ids if r in pos]
        if not have:
            return None
        have = sorted(have, key=lambda r: pos[r])
        times = _num2date(ds["time"])
        keep = _keep(times, t0, t1)
        if not keep.any():
            return None
        vals = _read_cols(ds["Q_reach"], "seg", [pos[r] for r in have], np.where(keep)[0])
        return _frame(times[keep], have, vals)


def _read_cols(v, axis_name, cols, tix) -> np.ndarray:
    """Values of NetCDF variable ``v`` at time indices ``tix`` (increasing) and
    positions ``cols`` (increasing) of dimension ``axis_name``, as a float
    (time, col) array with NaN for fill values. A trailing extra dimension
    (SUMMA's routing ``method``) is read at its first index."""
    dims = list(v.dimensions)
    tsl = slice(int(tix[0]), int(tix[-1]) + 1)
    key = []
    for d in dims:
        if d == "time":
            key.append(tsl)
        elif d == axis_name:
            key.append(list(cols) if len(cols) > 1 else slice(cols[0], cols[0] + 1))
        else:
            key.append(0)
    raw = v[tuple(key)]
    arr = np.ma.filled(np.ma.asarray(raw, dtype=float), np.nan)
    kept = [d for d in dims if d in ("time", axis_name)]
    if kept[0] != "time":
        arr = arr.T
    return arr[np.asarray(tix) - int(tix[0])]


def _keep(times, t0, t1):
    keep = np.ones(len(times), bool)
    if t0 is not None:
        keep &= times >= t0 - pd.Timedelta(days=2)
    if t1 is not None:
        keep &= times <= t1 + pd.Timedelta(days=2)
    return keep


def _read_summa_runoff(src, ids, t0, t1) -> pd.DataFrame:
    import netCDF4 as nc
    with nc.Dataset(src["attributes"]) as at:
        hru = [_id_key(h) for h in np.asarray(at["hruId"][:]).ravel()]
        area = np.asarray(at["HRUarea"][:], dtype=float).ravel()
        h2g = ([_id_key(g) for g in np.asarray(at["hru2gruId"][:]).ravel()]
               if "hru2gruId" in at.variables else hru)
    gru_area: Dict[Any, float] = {}
    for g, a in zip(h2g, area):
        gru_area[g] = gru_area.get(g, 0.0) + float(a)
    hru_gru = dict(zip(hru, h2g))
    with nc.Dataset(src["path"]) as ds:
        gids = ([_id_key(g) for g in np.asarray(ds["gruId"][:]).ravel()]
                if "gruId" in ds.variables else list(gru_area))
        gpos = {g: i for i, g in enumerate(gids)}
        have, col, fac = [], [], []
        for r in ids:                        # target ids are hruIds
            g = hru_gru.get(r)
            if g in gpos and gru_area.get(g):
                have.append(r)
                col.append(gpos[g])
                fac.append(gru_area[g])
        if not have:
            return None
        times = _num2date(ds["time"])
        keep = _keep(times, t0, t1)
        v = ds["averageRoutedRunoff"]
        raw = v[:]
        arr = np.ma.filled(raw.astype(float), np.nan) if np.ma.isMaskedArray(raw) \
            else np.asarray(raw, dtype=float)
        if v.dimensions[0] != "time":
            arr = arr.T
        return _frame(times[keep], have, arr[keep][:, col] * np.asarray(fac)[None, :])


# ---------------------------------------------------------------------------
# attaching it to the tables
# ---------------------------------------------------------------------------
def _period(t: pd.Series, resolution: str):
    if resolution == "daily":
        return t.dt.normalize()
    if resolution == "weekly":
        iso = t.dt.isocalendar()
        return iso.year.astype(str) + "-W" + iso.week.astype(str).str.zfill(2)
    if resolution == "monthly":
        return t.dt.to_period("M").astype(str)
    if resolution == "yearly":
        return t.dt.to_period("Y").astype(str)
    raise ValueError(resolution)


def _nearest(df_ids, df_t, q: pd.DataFrame, tol: pd.Timedelta) -> np.ndarray:
    """Discharge at the host time nearest to each (id, time), within ``tol``;
    ties go to the earlier time (as the concentration matching)."""
    out = np.full(len(df_ids), np.nan)
    qg = {k: g for k, g in q.groupby("reach_id", sort=False)}
    ids = np.asarray(df_ids, dtype=object)
    tv = np.asarray(df_t, dtype="datetime64[ns]")
    for rid in pd.unique(ids):
        g = qg.get(rid)
        if g is None:
            continue
        rows = np.where(ids == rid)[0]
        qt = g["datetime"].values.astype("datetime64[ns]")
        qv = g[DISCHARGE_COLUMN].values
        x = tv[rows]
        ok = ~np.isnat(x)
        j = np.searchsorted(qt, x[ok], side="left")
        jl = np.clip(j - 1, 0, len(qt) - 1)
        jr = np.clip(j, 0, len(qt) - 1)
        dl = np.abs((x[ok] - qt[jl]).astype("timedelta64[ns]").astype(np.int64))
        dr = np.abs((qt[jr] - x[ok]).astype("timedelta64[ns]").astype(np.int64))
        pick = np.where(dl <= dr, jl, jr)
        dist = np.minimum(dl, dr)
        val = np.where(dist <= tol.value, qv[pick], np.nan)
        out[rows[ok]] = val
    return out


def discharge_for(df: pd.DataFrame, q: pd.DataFrame, *, temporal_resolution="native",
                  aggregation_method="mean", series=False) -> np.ndarray:
    """Discharge (m3/s) for each row of ``df`` (columns ``reach_id`` and
    ``datetime``), in row order. ``series=True``: a simulated series (same time
    stamp); otherwise observed/simulated pairs (see the module docstring)."""
    n = len(df)
    if q is None or q.empty or n == 0:
        return np.full(n, np.nan)
    ids = df["reach_id"].map(_id_key)
    t = _to_dt(df["datetime"])
    q = q.copy()
    q["reach_id"] = q["reach_id"].map(_id_key)
    q["datetime"] = _to_dt(q["datetime"])
    q = q.sort_values(["reach_id", "datetime"], kind="mergesort")
    if series:
        steps = q.groupby("reach_id")["datetime"].diff().dropna()
        step = steps.median() if len(steps) else pd.Timedelta(days=1)
        tol = min(pd.Timedelta(days=1), step / 2) if pd.notna(step) else pd.Timedelta(hours=12)
        return _nearest(ids.values, t.values, q, tol)
    res = str(temporal_resolution or "native").lower()
    if res == "native":
        return _nearest(ids.values, t.values, q, pd.Timedelta(days=1))
    how = str(aggregation_method or "mean").lower()
    if how not in ("mean", "median", "min", "max"):
        how = "mean"
    q["_p"] = _period(q["datetime"], res)
    agg = q.groupby(["reach_id", "_p"])[DISCHARGE_COLUMN].agg(how)
    p = _period(t, res)
    key = pd.MultiIndex.from_arrays([ids.values, p.values])
    return agg.reindex(key).to_numpy(dtype=float)


def add_discharge(df: Optional[pd.DataFrame], q: Optional[pd.DataFrame], **kw) -> Optional[pd.DataFrame]:
    """Copy of ``df`` with ``discharge_m3s`` appended (or replaced). The other
    columns, their order and the row order are untouched. ``df`` is returned
    unchanged when there is no discharge series."""
    if df is None or df.empty or q is None or q.empty:
        return df
    if not {"reach_id", "datetime"} <= set(df.columns):
        return df
    out = df.copy()
    vals = discharge_for(out, q, **kw)
    if DISCHARGE_COLUMN in out.columns:
        out[DISCHARGE_COLUMN] = vals
    else:
        out.insert(len(out.columns), DISCHARGE_COLUMN, vals)
    return out


def _span(*dfs) -> Tuple[Optional[pd.Timestamp], Optional[pd.Timestamp]]:
    ts = []
    for d in dfs:
        if d is not None and not d.empty and "datetime" in d.columns:
            t = _to_dt(d["datetime"]).dropna()
            if len(t):
                ts += [t.min(), t.max()]
    return (min(ts), max(ts)) if ts else (None, None)


class DischargeAttacher:
    """Adds ``discharge_m3s`` to the result tables of one calibration (work
    folder). Reads the host output once per evaluation folder and target set.
    Never raises: any failure leaves the table unchanged and is logged once."""

    def __init__(self, model_config: Dict[str, Any], *, work_dir=None,
                 temporal_resolution="native", aggregation_method="mean",
                 compartments=None, command_template=None, record_dir=None,
                 docker_paths=None):
        self.model_config = dict(model_config or {})
        self.work_dir = Path(work_dir) if work_dir else None
        self.temporal_resolution = temporal_resolution or "native"
        self.aggregation_method = aggregation_method or "mean"
        self.compartments = list(compartments or [])
        self.command_template = command_template
        self.record_dir = record_dir
        self.docker_paths = docker_paths
        self._sources: Dict[str, Dict[str, Any]] = {}
        self._warned = False
        self.last_source: Optional[Dict[str, Any]] = None

    @classmethod
    def from_settings(cls, model_config, work_dir, settings: Dict[str, Any], **kw):
        tg = (settings or {}).get("calibration_targets") or {}
        return cls(model_config, work_dir=work_dir,
                   temporal_resolution=(settings or {}).get("temporal_resolution", "native"),
                   aggregation_method=(settings or {}).get("aggregation_method", "mean"),
                   compartments=tg.get("compartments"),
                   command_template=(settings or {}).get("command_template"), **kw)

    def _hint(self) -> Dict[str, Any]:
        if self.work_dir is None:
            return {}
        try:
            with open(self.work_dir / "results" / SOURCE_FILE) as f:
                return json.load(f).get("source") or {}
        except Exception:
            return {}

    def source(self, eval_dir=None) -> Dict[str, Any]:
        key = str(eval_dir or "")
        if key in self._sources:
            return self._sources[key]
        try:
            src = find_source(
                self.model_config, compartments=self.compartments, work_dir=self.work_dir,
                eval_dir=eval_dir, record_dir=self.record_dir,
                command_template=self.command_template, docker_paths=self.docker_paths,
                hint=self._hint())
        except Exception as e:
            src = {"kind": None, "note": f"discharge source not resolved: {e}"}
        if src.get("kind"):              # a miss is looked up again (outputs appear later)
            self._sources[key] = src
        return src

    def _attach(self, df, eval_dir, series):
        if df is None or getattr(df, "empty", True):
            return df
        try:
            src = self.source(eval_dir)
            self.last_source = src
            if not src.get("kind"):
                if not self._warned:
                    logger.info(f"Discharge ({DISCHARGE_COLUMN}) not added: {src.get('note')}")
                    self._warned = True
                return df
            t0, t1 = _span(df)
            q = read_discharge(src, df["reach_id"].unique(), t0, t1)
            if q.empty:
                if not self._warned:
                    logger.info(f"Discharge ({DISCHARGE_COLUMN}) not added: no discharge at the "
                                f"target reaches in {src.get('path')}")
                    self._warned = True
                return df
            return add_discharge(df, q, temporal_resolution=self.temporal_resolution,
                                 aggregation_method=self.aggregation_method, series=series)
        except Exception as e:
            if not self._warned:
                logger.warning(f"Discharge ({DISCHARGE_COLUMN}) not added: {e}")
                self._warned = True
            return df

    def matched(self, df, eval_dir=None):
        """Observed/simulated pairs (matched_data, validation_matched_data)."""
        return self._attach(df, eval_dir, series=False)

    def simulated(self, df, eval_dir=None):
        """Simulated series (simulated_data, validation_simulated_data)."""
        return self._attach(df, eval_dir, series=True)

    def write_source(self, results_dir, eval_dir=None) -> None:
        """``results/discharge_source.json``: where the column comes from, its
        unit and how it is matched (or why it is missing)."""
        try:
            src = dict(self.last_source or self.source(eval_dir))
            info = {
                "column": DISCHARGE_COLUMN, "units": DISCHARGE_UNITS,
                "available": bool(src.get("kind")),
                "meaning": ("simulated discharge of the host model at the reach/cell/HRU of "
                            "each row; the same in every evaluation (openWQ does not feed "
                            "back into the host's hydrology)"),
                "matching": _matching_text(self.temporal_resolution, self.aggregation_method),
                "source": src,
                "written": datetime.now().isoformat(timespec="seconds"),
            }
            Path(results_dir).mkdir(parents=True, exist_ok=True)
            with open(Path(results_dir) / SOURCE_FILE, "w") as f:
                json.dump(info, f, indent=1, default=str)
        except Exception as e:
            logger.debug(f"{SOURCE_FILE} not written: {e}")


def _matching_text(res, how) -> str:
    res = str(res or "native").lower()
    if res == "native":
        return ("pairs: discharge at the host time nearest to the pair's time, within one "
                "day; series: discharge at the same time stamp")
    return (f"pairs: {how or 'mean'} discharge over the pair's {res} period "
            f"(as the concentrations); series: discharge at the same time stamp")


# ---------------------------------------------------------------------------
# read-only helper for finished calibrations
# ---------------------------------------------------------------------------
def _results_dirs(path: Path) -> List[Path]:
    path = Path(path)
    if any((path / f).is_file() for f in MATCHED_FILES + SERIES_FILES):
        return [path]
    out = []
    for f in sorted(path.glob("**/results/matched_data.csv")):
        d = f.parent
        if "evaluations" in d.parts:
            continue
        out.append(d)
    return out


def _settings_of(results_dir: Path) -> Dict[str, Any]:
    try:
        with open(results_dir / "live_report_snapshot.json") as f:
            return json.load(f).get("calibration_settings") or {}
    except Exception:
        return {}


def _model_config_from_run_script(work_dir: Path) -> Optional[str]:
    for d in [work_dir] + list(work_dir.parents)[:3]:
        for s in sorted(d.glob("*_run.py")):
            m = re.search(r'^model_config_path\s*=\s*["\']([^"\']+)["\']',
                          s.read_text(errors="ignore"), re.M)
            if m:
                return m.group(1)
    return None


def _command_template_from_run_script(work_dir: Path) -> Optional[str]:
    for d in [work_dir] + list(work_dir.parents)[:3]:
        for s in sorted(d.glob("*_run.py")):
            m = re.search(r'^command_template\s*=\s*(["\'])(.+)\1\s*$',
                          s.read_text(errors="ignore"), re.M)
            if m:
                return m.group(2)
    return None


def rewrite_with_discharge(csv_path: Path, values: np.ndarray, dry_run=False) -> Dict[str, Any]:
    """Append (or replace) ``discharge_m3s`` in ``csv_path`` and check that the
    other columns are byte-identical to the original file."""
    original = csv_path.read_bytes()
    txt = pd.read_csv(csv_path, dtype=str, keep_default_na=False)
    # every cell is kept as the text it is in the file; the file must write
    # back to exactly its own bytes, so the columns other than discharge_m3s
    # are byte-identical in the new file
    if txt.to_csv(index=False).encode() != original:
        raise RuntimeError(f"{csv_path.name}: the CSV does not write back byte-identically; "
                           f"left unchanged")
    had = DISCHARGE_COLUMN in txt.columns
    base = txt.drop(columns=[DISCHARGE_COLUMN]) if had else txt
    out = base.copy()
    out[DISCHARGE_COLUMN] = [("" if not np.isfinite(v) else repr(float(v)))
                             for v in np.asarray(values, dtype=float)]
    new = out.to_csv(index=False).encode()
    n_q = int(np.isfinite(values).sum())
    if not dry_run:
        tmp = csv_path.with_suffix(csv_path.suffix + ".tmp")
        tmp.write_bytes(new)
        os.replace(tmp, csv_path)
    return {"file": str(csv_path), "rows": len(out), "rows_with_q": n_q, "replaced": had}


def attach_to_results(results_dir, model_config: Dict[str, Any], *, settings=None,
                      record_dir=None, command_template=None, eval_dir=None,
                      dry_run=False) -> Dict[str, Any]:
    """Add ``discharge_m3s`` to the result CSVs of ``results_dir`` (a finished
    calibration or stage). Reads the host output only; returns a summary."""
    results_dir = Path(results_dir)
    work_dir = results_dir.parent
    settings = dict(settings or _settings_of(results_dir))
    att = DischargeAttacher.from_settings(model_config, work_dir, settings,
                                          record_dir=record_dir)
    if command_template:
        att.command_template = command_template
    summary = {"results_dir": str(results_dir),
               "temporal_resolution": att.temporal_resolution,
               "aggregation_method": att.aggregation_method, "files": []}
    for name in MATCHED_FILES + SERIES_FILES:
        f = results_dir / name
        if not f.is_file():
            continue
        df = pd.read_csv(f)
        if df.empty or not {"reach_id", "datetime"} <= set(df.columns):
            continue
        ev = eval_dir
        if ev is None and name.startswith("validation_") and (work_dir / "evaluations" / "eval_999999").is_dir():
            ev = work_dir / "evaluations" / "eval_999999"
        src = att.source(ev)
        att.last_source = src
        if not src.get("kind"):
            summary["note"] = src.get("note")
            break
        t0, t1 = _span(df)
        q = read_discharge(src, df["reach_id"].unique(), t0, t1)
        vals = discharge_for(df, q, temporal_resolution=att.temporal_resolution,
                             aggregation_method=att.aggregation_method,
                             series=name in SERIES_FILES)
        if not np.isfinite(vals).any():
            summary.setdefault("skipped", []).append(
                f"{name}: no discharge at its reaches and dates in {src.get('path')}")
            continue
        summary["files"].append(rewrite_with_discharge(f, vals, dry_run=dry_run))
    summary["source"] = att.last_source
    if not dry_run and summary["files"]:
        att.write_source(results_dir)
    return summary


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(
        prog="python -m calibration_lib.discharge",
        description="Add the simulated discharge (discharge_m3s, m3/s) of the host model to the "
                    "result CSVs of finished calibrations. Reads the host output only; the "
                    "other columns stay byte-identical.")
    ap.add_argument("paths", nargs="+", help="calibration work folder(s) or results folder(s); "
                    "every results/ below a work folder (cascade stages, default runs) is done")
    ap.add_argument("--model-config", help="model_config .py of the calibration (default: "
                    "model_config_path of the *_run.py next to the work folder)")
    ap.add_argument("--record-dir", help="LISFLOOD: the recording folder (openwq_record) "
                    "when the settings XML points elsewhere")
    ap.add_argument("--temporal-resolution", help="override the run's setting")
    ap.add_argument("--aggregation-method", help="override the run's setting")
    ap.add_argument("--dry-run", action="store_true", help="check and report, write nothing")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    try:
        from . import config_integration as _ci
    except ImportError:                                   # pragma: no cover
        import config_integration as _ci
    rc = 0
    for p in a.paths:
        p = Path(p).resolve()
        work = p.parent if p.name == "results" else p
        mc_path = a.model_config or _model_config_from_run_script(work)
        if not mc_path or not os.path.isfile(mc_path):
            print(f"{p}: model config not found ({mc_path}); pass --model-config")
            rc = 1
            continue
        mc = _ci.load_model_config(mc_path)
        mc.setdefault("_model_config_path", mc_path)
        ct = _command_template_from_run_script(work)
        for rd in _results_dirs(p):
            st = _settings_of(rd)
            if a.temporal_resolution:
                st["temporal_resolution"] = a.temporal_resolution
            if a.aggregation_method:
                st["aggregation_method"] = a.aggregation_method
            try:
                s = attach_to_results(rd, mc, settings=st, record_dir=a.record_dir,
                                      command_template=ct, dry_run=a.dry_run)
            except Exception as e:
                print(f"{rd}: FAILED: {e}")
                rc = 1
                continue
            src = s.get("source") or {}
            print(f"{rd}: {src.get('kind') or 'no discharge'} "
                  f"({src.get('path') or src.get('note')}); "
                  f"{s['temporal_resolution']}/{s['aggregation_method']}")
            for f in s["files"]:
                print(f"   {Path(f['file']).name}: {f['rows_with_q']}/{f['rows']} rows with "
                      f"{DISCHARGE_COLUMN}{' (replaced)' if f['replaced'] else ''}"
                      f"{' [dry run]' if a.dry_run else ''}")
            for k in s.get("skipped", []):
                print(f"   left unchanged: {k}")
            if not s["files"] and s.get("note"):
                print(f"   {s['note']}")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
