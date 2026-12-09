# Copyright 2026, Diogo Costa, diogo.costa@uevora.pt
# This file is part of OpenWQ model.
#
# This program, openWQ, is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
"""
The CALIBRATED MODEL CONFIG (``<model_template>_config_run.py``).

A calibration leaves its best parameter values inside the best evaluation's
input files, while the model-config template keeps generating the DEFAULT
values. The calibration results report therefore offers to save a
*calibrated model config*: the user's own model-config template with a short
block appended that (1) writes the inputs to a new run folder, (2) bakes the
generation-time calibrated values (climate-response parameters) as template
variables, and (3) tells the input generator to apply the calibrated best
parameters and the ML layers to the freshly generated, FULL-PERIOD inputs
exactly as the best evaluation was configured.

That file is a normal model-config template: running it produces the
calibrated model's inputs + config report (with the usual run / output-report
snippets), and the scenario template uses it as the base of what-if runs.
"""
from __future__ import annotations

import os
import re
import json
import logging
import importlib.util
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)

CALIBRATED_SETUP_FILE = "calibrated_setup.json"
_MARKER = "END OF USER CONFIGURATION"

# generation-time calibration parameters -> model-config template variables
_GEN_TIME_PARAMS = {
    "precip_scaling_power": "ss_climate_precip_scaling_power",
    "Q10_biological": "ss_climate_temp_q10",
    "T_reference": "ss_climate_temp_reference_c",
}


def config_run_path_for(template_path: str) -> str:
    """``<dir>/<template stem>_config_run.py`` next to the model template."""
    p = Path(template_path)
    return str(p.with_name(p.stem + "_config_run.py"))


def calibrated_dir_for(model_config: Dict[str, Any]) -> str:
    """The calibrated run folder: ``<dir2save_input_files>_calibrated``."""
    base = str(model_config.get("dir2save_input_files") or "").rstrip("/\\")
    if not base:
        exe = model_config.get("executable_path", "")
        base = os.path.join(os.path.dirname(os.path.abspath(exe)) if exe else os.getcwd(), "openwq_run")
    return base + "_calibrated"


def cascade_root(path) -> Optional[str]:
    """The top folder of a sub-basin cascade when ``path`` is that folder or
    one of its ``stage_NN_*`` folders, else ``None``. A cascade keeps its
    values in ``<top>/wq_zones/cascade_summary.json``; each stage folder holds
    only that stage's own search."""
    p = Path(str(path))
    if (p / "wq_zones" / "cascade_summary.json").is_file():
        return str(p)
    if re.match(r"stage_\d\d_", p.name) and (p.parent / "wq_zones" / "cascade_summary.json").is_file():
        return str(p.parent)
    return None


def cascade_best(root: str) -> Tuple[Dict[str, float], List[Dict[str, Any]], str]:
    """``(values, parameter definitions of the global stage, label)`` of a
    cascade: the global-stage values plus one ``<parameter>@zone<N>`` value per
    zone (``results/best_parameters_cascade.json`` once the cascade is
    complete, the summary before that)."""
    root_p = Path(root)
    with open(root_p / "wq_zones" / "cascade_summary.json") as f:
        summary = json.load(f)
    stages = summary.get("stages") or []
    best: Dict[str, float] = {}
    try:
        with open(root_p / "results" / "best_parameters_cascade.json") as f:
            best = {k: float(v) for k, v in json.load(f).items()}
    except (OSError, ValueError):
        best = {k: float(v) for k, v in ((stages[0].get("best") if stages else None) or {}).items()}
        for name, d in (summary.get("zone_values") or {}).items():
            for z, v in (d or {}).items():
                best[f"{name}@zone{z}"] = float(v)
    pdefs: List[Dict[str, Any]] = []
    try:
        with open(root_p / "stage_00_global" / "results" / "parameter_definitions.json") as f:
            pdefs = json.load(f)
    except (OSError, ValueError):
        pass
    n_levels = sum(1 for s in stages if str(s.get("level")) not in ("0", "polish"))
    label = (f"sub-basin cascade, {len(stages)} stages (global + {n_levels} level"
             f"{'s' if n_levels != 1 else ''}"
             + (" + polish" if any(str(s.get("level")) == "polish" for s in stages) else "")
             + f"), {len(summary.get('zones') or [])} zones")
    return best, pdefs, label


def build_config_run_text(template_path: str, calibration_dir: str, run_script_path: str,
                          model_config: Dict[str, Any], best_params: Optional[Dict[str, float]] = None,
                          parameter_definitions: Optional[List[Dict[str, Any]]] = None,
                          best_eval: Optional[str] = None, best_objective=None,
                          objective_name: str = "") -> Tuple[str, str]:
    """The calibrated model config as text (+ its recommended path). The
    user's template is copied verbatim; the calibrated block goes right
    before the END-OF-USER-CONFIGURATION marker (later assignments override
    the template's own values, so the original lines stay untouched)."""
    text = Path(template_path).read_text(encoding="utf-8", errors="replace")
    out_dir = calibrated_dir_for(model_config)
    best_params = best_params or {}
    gen_lines = []
    for p in (parameter_definitions or []):
        if str(p.get("file_type", "")).startswith("ss_climate"):
            key = ((p.get("path") or {}).get("param") if isinstance(p.get("path"), dict) else None)
            var = _GEN_TIME_PARAMS.get(str(key))
            if var and p.get("name") in best_params:
                gen_lines.append(f"{var} = {float(best_params[p['name']])!r}")
    # per-land-cover-class export coefficients → the full calibrated table in
    # the template's custom-coefficient setting (lulc_class_coeffs.py)
    class_lines = []
    try:
        try:
            from . import lulc_class_coeffs
        except ImportError:
            import lulc_class_coeffs
        class_lines = lulc_class_coeffs.config_lines(
            model_config, parameter_definitions, best_params)
    except Exception as exc:
        logger.warning(f"Calibrated per-class LULC coefficients not written: {exc}")
    stamp = datetime.now().strftime("%Y-%m-%d %H:%M")
    block = [
        "",
        "# ╔" + "═" * 72 + "╗",
        "# ║  CALIBRATED MODEL CONFIG — written by the calibration results report" + " " * 2 + "║",
        "# ╚" + "═" * 72 + "╝",
        f"#  Saved {stamp}. Base template: {os.path.basename(template_path)}",
        f"#  Calibration: {calibration_dir}",
        (f"#  {'Calibrated values' if str(best_eval).startswith('sub-basin cascade') else 'Best evaluation'}: {best_eval}"
         + (f"  ({objective_name} = {best_objective})" if best_objective is not None else ""))
        if best_eval else "#  Best evaluation: (see results/best_parameters.json)",
        "#",
        "#  Running this file generates the inputs for the FULL model period in the",
        "#  folder below, then applies the calibrated best parameter values and the",
        "#  ML layers to them (exactly as the best evaluation was configured), and",
        "#  writes the usual config report with the run / output-report snippets.",
        "#  It is the base of scenario analyses (supporting_scripts/4_Scenarios).",
        f'dir2save_input_files = {out_dir!r}',
        f'calibrated_from_calibration_dir = {os.path.abspath(calibration_dir)!r}',
        f'calibrated_from_run_script = {os.path.abspath(run_script_path)!r}',
        "force_regenerate = True   # a calibrated run folder is always rebuilt from scratch",
    ]
    # a chained calibration (SUMMA -> mizuRoute, ...): which model this config is
    _chain_i = _chain_index(run_script_path, template_path)
    if _chain_i is not None:
        block.append(f"calibrated_model_index = {_chain_i}   # position of this model in the calibration's model_chain")
    if gen_lines:
        block.append("# generation-time calibrated values (climate response of the loads)")
        block.extend(gen_lines)
    if class_lines:
        block.append("# generation-time calibrated values (export coefficient per land-cover "
                     "class, kg/ha/yr)")
        block.extend(class_lines)
    block.append("")
    block_txt = "\n".join(block) + "\n"
    lines = text.split("\n")
    idx = next((i for i, l in enumerate(lines) if _MARKER in l), None)
    if idx is None:
        # no marker: insert before the first import of the generator call block
        idx = next((i for i, l in enumerate(lines) if l.startswith("from Gen_Report import") or
                    l.startswith("import Gen_Report")), len(lines))
    # step back over the box-drawing lines that frame the marker
    while idx > 0 and lines[idx - 1].startswith("# ╔"):
        idx -= 1
    new = "\n".join(lines[:idx]) + "\n" + block_txt + "\n".join(lines[idx:])
    return new, config_run_path_for(template_path)


def _chain_index(run_script_path: str, template_path: str) -> Optional[int]:
    """Position of ``template_path`` in the run script's ``model_chain`` when
    that chain has more than one model; None for a single-model calibration.
    Raises when the template is not one of the chain's models."""
    try:
        chain = list(getattr(_load_run_script(run_script_path), "model_chain", None) or [])
    except Exception:
        return None
    if len(chain) < 2:
        return None
    me = os.path.realpath(template_path)
    for i, c in enumerate(chain):
        if os.path.realpath(str(c)) == me:
            return i
    names = [os.path.basename(str(c)) for c in chain]
    for i, c in enumerate(names):
        if c == os.path.basename(template_path):
            return i
    raise ValueError(f"{template_path} is not one of the models of the calibration chain {names}")


def _load_run_script(run_script: str):
    spec = importlib.util.spec_from_file_location("owq_calibration_run_for_apply", run_script)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def apply_calibrated_best(dir2save: str, calibration_dir: str, run_script: str,
                          model_config: Optional[Dict[str, Any]] = None,
                          model_index: Optional[int] = None) -> Dict[str, Any]:
    """Apply the calibration's best parameter values (+ ML layers) to the
    inputs in ``dir2save`` (freshly generated, full period). Returns the
    provenance dict also written to ``<dir2save>/calibrated_setup.json``.
    For a chained calibration (``model_chain`` of the run script, e.g. SUMMA ->
    mizuRoute) ``model_index`` says which model of the chain these inputs are
    for; only that model's parameters are applied, with that model's config."""
    import numpy as np
    from .parameter_handler import ParameterHandler
    calibration_dir = os.path.abspath(calibration_dir)
    dir2save = os.path.abspath(dir2save)
    if not os.path.isfile(run_script):
        raise FileNotFoundError(f"calibration run script not found: {run_script}")
    cal = _load_run_script(run_script)
    params = list(getattr(cal, "calibration_parameters", []) or [])
    # The calibration's own model config (every host setting, e.g. SUMMA's
    # mizuroute_config_path) under what the caller passes (e.g. the folder of
    # the inputs to calibrate): a caller that passes only a few keys must not
    # hide the coupling or the host from the parameter mapping.
    cfg = {}
    try:
        from . import config_integration as _ci
        cfg = dict(_ci.load_model_config(getattr(cal, "model_config_path")) or {})
    except Exception as _e:
        logger.warning(f"calibrated config: model config of the run script not read ({_e})")
    cfg.update({k: v for k, v in (model_config or {}).items() if v is not None})
    cfg["dir2save_input_files"] = (model_config or {}).get("dir2save_input_files") or dir2save
    # A chained calibration (e.g. SUMMA -> mizuRoute): one config per model
    chain_cfgs = None
    _chain = list(getattr(cal, "model_chain", None) or [])
    if len(_chain) > 1:
        try:
            from . import config_integration as _ci
            chain_cfgs = [dict(_ci.load_model_config(str(p)) or {}) for p in _chain]
        except Exception as _e:
            raise RuntimeError(f"calibrated config: model chain configs not read ({_e})")
        if model_index is None or not (0 <= int(model_index) < len(_chain)):
            raise ValueError(f"calibrated config: {run_script} calibrates a chain of {len(_chain)} models; "
                             "say which one these inputs are for (calibrated_model_index in the "
                             "calibrated model config, written by write_config_run)")
        cfg = {**chain_cfgs[int(model_index)],
               **{k: v for k, v in (model_config or {}).items() if v is not None}}
        cfg["dir2save_input_files"] = (model_config or {}).get("dir2save_input_files") or dir2save
    # A sub-basin cascade: results/best_parameters.json holds the LAST stage's
    # own values only. The calibrated model is the whole cascade: the global
    # values plus every zone's values, applied as the stages apply them.
    cascade_info = None
    _croot = cascade_root(calibration_dir)
    if _croot:
        from . import cascade as _cas
        _final = _cas.final_parameter_set(_croot, params, getattr(cal, "cascade", None),
                                          model_config=cfg, model_chain=chain_cfgs)
        if not _final:
            raise FileNotFoundError(f"no cascade values found under {_croot}/wq_zones "
                                    "(has the global stage finished?)")
        calibration_dir = _croot
        params = _final
        values = np.array([float(p["value"]) for p in params], dtype=float)
        n_hit = len(params)
        bp = os.path.join(_croot, "wq_zones", "cascade_summary.json")
        _zp = sorted({str(p["zone_of"]) for p in params if p.get("zone_of")})
        cascade_info = {"zone_parameters": _zp,
                        "n_zone_values": sum(1 for p in params if p.get("zone_of")),
                        "n_global_values": sum(1 for p in params if not p.get("zone_of"))}
        logger.info("Cascade: %d zone values (%s) + %d global values", cascade_info["n_zone_values"],
                    ", ".join(_zp), cascade_info["n_global_values"])
    else:
        bp = os.path.join(calibration_dir, "results", "best_parameters.json")
        if not os.path.isfile(bp):
            raise FileNotFoundError(f"no calibrated values found: {bp} (has the calibration finished?)")
        best = json.load(open(bp))
        values = np.array([float(best.get(p["name"], p.get("initial", 0.0))) for p in params], dtype=float)
        n_hit = sum(1 for p in params if p["name"] in best)
    if chain_cfgs:
        _mine = [j for j, p in enumerate(params) if int(p.get("model_index") or 0) == int(model_index)]
        params = [params[j] for j in _mine]
        values = values[_mine] if len(_mine) else np.array([], dtype=float)
        n_hit = min(n_hit, len(params)) if cascade_info else sum(1 for p in params if p["name"] in best)
    handler = ParameterHandler(calibration_work_dir=calibration_dir, model_config=cfg,
                               running_on_docker=True, calibration_period=None,
                               ml_closures=getattr(cal, "ml_closures", None),
                               ml_runtime=getattr(cal, "ml_runtime", None))
    if params or handler.ml_closures or handler.ml_runtime:
        handler.apply_parameters(Path(dir2save), params, values)
    # provenance
    best_eval, best_obj = None, None
    try:
        ores = json.load(open(os.path.join(calibration_dir, "results", "optimization_results.json")))
        best_obj = ores.get("best_objective")
    except Exception:
        pass
    try:
        from .calibration_driver import _best_eval_dir
        bd = _best_eval_dir(Path(calibration_dir))
        best_eval = os.path.basename(bd) if bd else None
    except Exception:
        pass
    if cascade_info:
        # the last stage's own best run and objective do not describe the cascade
        best_eval, best_obj = None, None
    prov = {"schema": "openwq_calibrated_setup/1",
            "applied": datetime.now().isoformat(timespec="seconds"),
            "calibration_dir": calibration_dir, "run_script": os.path.abspath(run_script),
            "best_eval": best_eval, "best_objective": best_obj,
            "objective_function": getattr(cal, "objective_function", None),
            "n_parameters": len(params), "n_from_best": n_hit,
            "parameters": {p["name"]: float(v) for p, v in zip(params, values)},
            "cascade": cascade_info,
            "model_index": (int(model_index) if chain_cfgs else None),
            "ml_closures": bool(handler.ml_closures), "ml_runtime": bool(handler.ml_runtime),
            "mapping_json": (os.path.join(calibration_dir, "ml_attributes", "mapping.json")
                             if os.path.isfile(os.path.join(calibration_dir, "ml_attributes", "mapping.json")) else None)}
    json.dump(prov, open(os.path.join(dir2save, CALIBRATED_SETUP_FILE), "w"), indent=2)
    logger.info(f"Calibrated best applied to {dir2save}: {n_hit}/{len(params)} parameter(s) "
                f"from {bp}" + (f", best eval {best_eval}" if best_eval else ""))
    return prov


def read_calibrated_setup(dir2save: str) -> Optional[Dict[str, Any]]:
    p = os.path.join(str(dir2save or ""), CALIBRATED_SETUP_FILE)
    if os.path.isfile(p):
        try:
            return json.load(open(p))
        except Exception:
            return None
    return None



def write_config_run(model_template: str, calibration_dir: str, run_script: str,
                     out_path: Optional[str] = None) -> str:
    """Write the calibrated model config from results that are on disk: the
    same file the results report offers to save, built from ``model_template``
    (the model config on THIS computer), ``calibration_dir`` (the folder that
    holds ``results/`` and, for a sub-basin cascade, ``wq_zones/``; a copy of a
    cluster run's folders works) and the calibration ``run_script``. Returns
    the path written (``<template>_config_run.py`` unless ``out_path``)."""
    from . import config_integration as _ci
    model_template = os.path.abspath(model_template)
    calibration_dir = os.path.abspath(calibration_dir)
    run_script = os.path.abspath(run_script)
    for f in (model_template, run_script):
        if not os.path.isfile(f):
            raise FileNotFoundError(f)
    model_config = _ci.load_model_config(model_template)
    cal = _load_run_script(run_script)
    croot = cascade_root(calibration_dir)
    best_eval, best_obj = None, None
    if croot:
        calibration_dir = croot
        best, pdefs, best_eval = cascade_best(croot)
        # a copy of the results without the stage folders: the global stage's
        # parameters are the run script's own
        pdefs = pdefs or list(getattr(cal, "calibration_parameters", []) or [])
    else:
        bp = os.path.join(calibration_dir, "results", "best_parameters.json")
        if not os.path.isfile(bp):
            raise FileNotFoundError(f"no calibrated values found: {bp} (has the calibration finished?)")
        best = json.load(open(bp))
        try:
            pdefs = json.load(open(os.path.join(calibration_dir, "results", "parameter_definitions.json")))
        except (OSError, ValueError):
            pdefs = list(getattr(cal, "calibration_parameters", []) or [])
        try:
            best_obj = json.load(open(os.path.join(
                calibration_dir, "results", "optimization_results.json"))).get("best_objective")
        except (OSError, ValueError):
            pass
    text, path = build_config_run_text(
        model_template, calibration_dir, run_script, model_config,
        best_params=best, parameter_definitions=pdefs, best_eval=best_eval,
        best_objective=best_obj, objective_name=str(getattr(cal, "objective_function", "") or ""))
    path = os.path.abspath(out_path) if out_path else path
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


if __name__ == "__main__":                           # pragma: no cover
    import argparse
    _ap = argparse.ArgumentParser(
        description="Write the calibrated model config (<model config>_config_run.py) from "
                    "calibration results on disk, e.g. a copy of a cluster run's results/ "
                    "(and wq_zones/ for a sub-basin cascade).")
    _ap.add_argument("--model-config", required=True, help="the model config on this computer")
    _ap.add_argument("--calibration-dir", required=True,
                     help="folder with results/ (and wq_zones/ for a cascade)")
    _ap.add_argument("--run-script", required=True, help="the calibration run script (<name>_run.py)")
    _ap.add_argument("--out", default=None, help="file to write (default: <model config>_config_run.py)")
    _a = _ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    _p = write_config_run(_a.model_config, _a.calibration_dir, _a.run_script, _a.out)
    print(f"Calibrated model config written: {_p}")
    print(f"Run it to generate the calibrated inputs:  cd {os.path.dirname(_p)} && python {os.path.basename(_p)}")
