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
Config Integration Module
==========================

Loads model_config_template.py as a Python module and exposes its variables
for use by the calibration framework.  Also provides functions to generate
config files for individual calibration evaluations using Gen_Input_Driver.

Manifest handoff
----------------
When the user runs the *config* template (1_Model_Config/...), Gen_Report
writes ``openwq_baseline_manifest.json`` alongside the HTML report.  The
calibration side prefers values from that manifest over re-detecting them,
so the calibration runs use exactly the same spatial mapping keys, host-
model conventions, and shapefile paths the user saw in the config viewer.
The manifest is OPTIONAL — if it's not there, calibration falls back to
re-exec'ing the template the way it always has.
"""

import os
import glob
import sys
import copy
import json
import logging
from pathlib import Path
from typing import Dict, Any, Optional, List, Tuple

logger = logging.getLogger(__name__)

# Manifest filename written by Gen_Report.generate_simulation_report.
_MANIFEST_FILENAME = "openwq_baseline_manifest.json"
# Where load_model_config stores the loaded manifest dict in the returned
# config so downstream consumers (get_observation_config, get_spatial_mapping)
# can find it without re-reading the disk.
_MANIFEST_CFG_KEY = "_baseline_manifest"

# Variables that should NOT be forwarded to Gen_Input_Driver
_EXCLUDED_VARS = {
    # Python builtins / imports
    'sys', 'os', 'io', 'webbrowser', '__builtins__', '__name__',
    '__doc__', '__file__', '__loader__', '__spec__', '__cached__',
    # model_config_template internal imports
    'gJSON_lib', 'uniform_param', '_generate_report',
    '_has_errors', '_config_error_msg', '_report_path', '_tb',
    '_excluded', '_config', '_basin_shp', '_h5_mapping_key',
    '_seasonal_method',
    # Bookkeeping entries stored on the returned config dict — never
    # forwarded to Gen_Input_Driver.
    _MANIFEST_CFG_KEY,
    '_model_config_path', '_model_config_cwd',
}


def _try_load_manifest(model_config: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Locate and load ``openwq_baseline_manifest.json`` for this config.

    The manifest is written next to the config HTML report under
    ``{dir2save_input_files}/openwq_baseline_manifest.json``.  We probe a
    couple of directories so this still works when the user has moved the
    output around.  Returns the parsed dict or ``None`` if no manifest is
    found / parseable.
    """
    candidates = []
    d = model_config.get('dir2save_input_files')
    if d:
        candidates.append(os.path.join(d, _MANIFEST_FILENAME))
    ex = model_config.get('executable_path')
    if ex:
        candidates.append(
            os.path.join(os.path.dirname(os.path.abspath(ex)),
                         _MANIFEST_FILENAME))
    # Deduplicate while preserving order
    seen = set()
    uniq = []
    for c in candidates:
        if c and c not in seen:
            seen.add(c)
            uniq.append(c)
    for path in uniq:
        if not os.path.isfile(path):
            continue
        try:
            with open(path, 'r', encoding='utf-8') as f:
                manifest = json.load(f)
            logger.info(f"Loaded baseline manifest: {path}")
            return manifest
        except Exception as e:
            logger.warning(f"Found manifest at {path} but failed to parse: {e}")
            return None
    logger.debug(
        f"No baseline manifest found (looked in: {uniq}). "
        f"Calibration will re-detect mapping keys."
    )
    return None


def load_model_config(model_config_path: str) -> Dict[str, Any]:
    """
    Import model_config_template.py and extract user-defined variables.

    Reads the file up to the "END OF USER CONFIGURATION" marker and
    executes only that portion in an isolated namespace.  This gives us
    all user-defined variables (paths, module settings, species, etc.)
    without triggering config generation or report opening.

    Parameters
    ----------
    model_config_path : str
        Absolute path to the user's copy of model_config_template.py.

    Returns
    -------
    Dict[str, Any]
        Dictionary of all user-defined configuration variables.

    Raises
    ------
    FileNotFoundError
        If model_config_path does not exist.
    RuntimeError
        If the file cannot be parsed or executed.
    """
    model_config_path = os.path.abspath(model_config_path)

    if not os.path.isfile(model_config_path):
        raise FileNotFoundError(
            f"Model config file not found: {model_config_path}"
        )

    logger.info(f"Loading model config from: {model_config_path}")

    with open(model_config_path, 'r') as f:
        content = f.read()

    # Find the "END OF USER CONFIGURATION" marker
    marker = "END OF USER CONFIGURATION"
    marker_pos = content.find(marker)
    if marker_pos > 0:
        # Find the beginning of the line containing the marker
        line_start = content.rfind('\n', 0, marker_pos) + 1
        config_content = content[:line_start]
    else:
        logger.warning(
            f"Could not find '{marker}' marker in {model_config_path}. "
            f"Using entire file content."
        )
        config_content = content

    # Set up sys.path so that imports in the config file work
    config_dir = os.path.dirname(model_config_path)
    old_path = sys.path[:]
    old_cwd = os.getcwd()

    namespace = {'__builtins__': __builtins__}

    config_cwd = None
    try:
        sys.path.insert(0, config_dir)
        os.chdir(config_dir)
        exec(compile(config_content, model_config_path, 'exec'), namespace)
        # The directory the config works in after its own setup: a config may
        # chdir itself (e.g. into openWQ's 1_Model_Config so the template's
        # relative paths resolve), and its relative paths are meant from there.
        config_cwd = os.getcwd()
    except Exception as e:
        raise RuntimeError(
            f"Failed to load model config from {model_config_path}: {e}"
        ) from e
    finally:
        sys.path = old_path
        os.chdir(old_cwd)

    # Filter to user-defined variables
    config = {}
    for k, v in namespace.items():
        if k.startswith('_'):
            continue
        if k in _EXCLUDED_VARS:
            continue
        if callable(v) and k not in ('chemical_species',):
            # Skip functions/classes but keep list/dict values
            if not isinstance(v, (list, dict, tuple, str, int, float, bool, type(None))):
                continue
        config[k] = v

    # Remember the source .py path so downstream consumers (e.g. the
    # calibration results report's "Run with Best Parameters" section,
    # which dumps the template content) can find the file again
    # without it having to be passed through every helper signature.
    config['_model_config_path'] = os.path.abspath(model_config_path)
    # Working directory the config's relative paths resolve from (see above);
    # generate_config_for_eval regenerates the inputs from there.
    config['_model_config_cwd'] = config_cwd or os.path.abspath(config_dir)
    # Host model named in the template: "summa-mizuroute" = SUMMA with internally
    # coupled mizuRoute. Handled as "summa" plus mizuroute_config_path; the
    # template's name is kept in hostmodel_label for the reports.
    _hm = str(config.get('hostmodel') or '')
    if _hm.strip().lower().replace('_', '-') == 'summa-mizuroute':
        config['hostmodel_label'] = _hm.strip()
        config['hostmodel'] = 'summa'
        if not config.get('mizuroute_config_path'):
            logger.warning("hostmodel 'summa-mizuroute' but mizuroute_config_path is empty: "
                           "the run will not be coupled to mizuRoute")
    elif _hm.lower() == 'summa' and config.get('mizuroute_config_path'):
        config['hostmodel_label'] = 'summa-mizuroute'

    # Resolve dir2save_input_files (where config files are generated + results
    # written).  Honour an explicit user path; otherwise — absent OR left as
    # None/"" in the template — default to the executable's own directory.
    if not config.get('dir2save_input_files'):
        if 'executable_path' in config:
            config['dir2save_input_files'] = os.path.dirname(
                os.path.abspath(config['executable_path'])
            )
    else:
        config['dir2save_input_files'] = os.path.abspath(
            os.path.expanduser(str(config['dir2save_input_files'])))
    # Create the output / working folder if it does not exist yet.
    if config.get('dir2save_input_files'):
        try:
            os.makedirs(config['dir2save_input_files'], exist_ok=True)
        except Exception:
            pass

    # Overlay the baseline manifest if Gen_Report.generate_simulation_report
    # wrote one.  We attach the parsed dict under _baseline_manifest so
    # callers (get_observation_config / get_spatial_mapping) can prefer
    # manifest values over local re-detection.  We also use it to backfill
    # river_network_mapping_key into the config dict itself when the user
    # left it as the default None in the template — that way the very
    # first time calibration runs after the user runs the config template,
    # the resolved key is available without any extra wiring.
    manifest = _try_load_manifest(config)
    if manifest:
        config[_MANIFEST_CFG_KEY] = manifest
        # Backfill river_network_mapping_key from the manifest when the user
        # left it unset in the template.
        if not config.get('river_network_mapping_key') and manifest.get(
                'river_network_mapping_key'):
            config['river_network_mapping_key'] = manifest[
                'river_network_mapping_key']

    logger.info(f"Loaded {len(config)} config variables"
                + (" + baseline manifest" if manifest else ""))
    logger.debug(f"Config keys: {sorted(config.keys())}")

    return config


def get_gen_input_driver_module(model_config: Dict[str, Any]):
    """
    Import Gen_Input_Driver from the Model_Config support library.

    Parameters
    ----------
    model_config : Dict[str, Any]
        Loaded model configuration (from load_model_config).

    Returns
    -------
    module
        The Gen_Input_Driver module.
    """
    # The Gen_Input_Driver module is in Model_Config/config_support_lib/
    # relative to the model config file.
    # We can locate it from executable_path or from a known relative path.

    # ── Preferred: load the engine from the openWQ CLONE that ships THIS
    # calibration_lib, so a `git pull` of the clone updates it — never a stale
    # project copy.  Layout (mirrors how calibration_lib itself is used):
    #   <clone>/supporting_scripts/3_Calibration/calibration_lib/   (this file)
    #   <clone>/supporting_scripts/1_Model_Config/config_support_lib/
    import importlib, types
    this_dir = os.path.dirname(os.path.abspath(__file__))
    clone_csl = os.path.normpath(
        os.path.join(this_dir, '..', '..', '1_Model_Config', 'config_support_lib'))
    if not os.path.isfile(os.path.join(clone_csl, 'Gen_Input_Driver.py')):
        # Hermetic HPC bundle ships config_support_lib FLAT next to calibration_lib
        # (.../_owq_calib_code/{calibration_lib, config_support_lib}) - accept that too,
        # so the engine still loads when the repo's supporting_scripts/<N>_*/ layout is
        # collapsed for the version-locked deploy.
        _flat_csl = os.path.normpath(os.path.join(this_dir, '..', 'config_support_lib'))
        if os.path.isfile(os.path.join(_flat_csl, 'Gen_Input_Driver.py')):
            clone_csl = _flat_csl
    if os.path.isfile(os.path.join(clone_csl, 'Gen_Input_Driver.py')):
        # Evict any config_support_lib modules already imported from a PROJECT
        # copy (e.g. cached when the model config was exec-loaded), so the
        # clone's versions — and their sibling imports — load fresh.
        _marker = os.path.join('1_Model_Config', 'config_support_lib')
        _clone_prefix = os.path.abspath(clone_csl) + os.sep
        for _name in list(sys.modules):
            _m = sys.modules.get(_name)
            if not isinstance(_m, types.ModuleType):
                continue
            _f = getattr(_m, '__file__', None) or ''
            if _marker in _f and not os.path.abspath(_f).startswith(_clone_prefix):
                del sys.modules[_name]
        # Make the clone's config_support_lib win on sys.path.
        while clone_csl in sys.path:
            sys.path.remove(clone_csl)
        sys.path.insert(0, clone_csl)
        return importlib.import_module('Gen_Input_Driver')

    # ── Legacy fallback (no clone layout found) ──────────────────────────────
    # Try multiple strategies to find it
    search_paths = []

    # Strategy 1: It was imported during config loading — check if it's
    # already in sys.modules or in the config namespace
    if 'gJSON_lib' in sys.modules:
        return sys.modules['gJSON_lib']

    # Strategy 2: Look relative to common known locations
    for base_key in ('executable_path', 'dir2save_input_files'):
        if base_key not in model_config:
            continue
        base = os.path.dirname(os.path.abspath(model_config[base_key]))
        # Walk up to find supporting_scripts
        for _ in range(10):
            candidate = os.path.join(
                base, 'supporting_scripts', '1_Model_Config', 'config_support_lib'
            )
            if os.path.isdir(candidate):
                search_paths.append(candidate)
                break
            base = os.path.dirname(base)

    # Strategy 3: Look relative to this file
    this_dir = os.path.dirname(os.path.abspath(__file__))
    # We're in: supporting_scripts/3_Calibration/calibration_lib/
    # Target:   supporting_scripts/1_Model_Config/config_support_lib/
    candidate = os.path.join(
        this_dir, '..', '..', '1_Model_Config', 'config_support_lib'
    )
    candidate = os.path.normpath(candidate)
    if os.path.isdir(candidate):
        search_paths.append(candidate)

    for path in search_paths:
        if path not in sys.path:
            sys.path.insert(0, path)
        try:
            import Gen_Input_Driver as gJSON_lib
            return gJSON_lib
        except ImportError:
            continue

    raise ImportError(
        "Could not find Gen_Input_Driver module. "
        "Searched in: " + ", ".join(search_paths)
    )


def load_model_chain(model_chain_paths) -> "list":
    """Load an ordered chain of model config templates.

    Accepts a single path (str) or an ordered list of paths (upstream first,
    the last entry being the validated/downstream model). Returns the list of
    loaded model_config dicts in the SAME order.
    """
    if isinstance(model_chain_paths, str):
        model_chain_paths = [model_chain_paths]
    return [load_model_config(p) for p in model_chain_paths]


def generate_config_for_eval(
    model_config: Dict[str, Any],
    eval_dir: str,
    suppress_report: bool = True,
    calibration_period: Optional[Tuple[str, str]] = None,
) -> None:
    """
    Generate OpenWQ config files for a calibration evaluation directory.

    Calls Gen_Input_Driver with the model config, but redirects output
    to the evaluation directory.

    Parameters
    ----------
    model_config : Dict[str, Any]
        Loaded model configuration (from load_model_config).
    eval_dir : str
        Path to the evaluation working directory.
    suppress_report : bool
        If True, suppress HTML report generation during config generation.
    calibration_period : (start, end), optional
        The calibration window.  Forwarded to Gen_Input_Driver so the SS
        size guard is evaluated over the window (the per-eval SS is trimmed
        to it before the model runs), not the full simulation period.
    """
    gJSON_lib = get_gen_input_driver_module(model_config)

    # Clone config and redirect output directory
    eval_config = copy.deepcopy(model_config)
    eval_config['dir2save_input_files'] = str(eval_dir)

    # Reuse the heavy Copernicus LULC processing: seed this eval's
    # ss_copernicus_files with the baseline's already-computed LULC areas, so the
    # per-eval (dynamic-coefficient) regeneration only re-applies the cheap
    # climate adjustment instead of re-clipping the multi-GB ESA-CCI rasters.
    # The climate params still affect the loading every eval; only the slow
    # raster clipping is skipped.
    try:
        import shutil as _shutil
        # Locate the baseline openwq_in that holds the pre-computed cache.  Prefer
        # dir2save_input_files (the basin's model-run dir): on HPC the binary
        # (executable_path) lives in a SEPARATE build/bin tree, so deriving the
        # baseline from os.path.dirname(executable_path) misses the cache and forces
        # a multi-GB ESA-CCI re-clip.  Fall back to the binary dir for local setups.
        _base_roots = []
        _d2s = model_config.get('dir2save_input_files', '')
        if _d2s:
            _base_roots.append(_d2s)
        _exe = model_config.get('executable_path', '')
        if _exe:
            _base_roots.append(os.path.dirname(_exe))
        for _br in _base_roots:
            _base_areas = os.path.join(_br, 'openwq_in',
                                       'ss_copernicus_files', 'lulc_areas_all.csv')
            if os.path.isfile(_base_areas):
                _eval_ss = os.path.join(str(eval_dir), 'openwq_in', 'ss_copernicus_files')
                os.makedirs(_eval_ss, exist_ok=True)
                _dst = os.path.join(_eval_ss, 'lulc_areas_all.csv')
                if not os.path.isfile(_dst):
                    _shutil.copy2(_base_areas, _dst)
                break
    except Exception:
        pass  # fall back to full regeneration if seeding fails

    # Suppress report generation during calibration
    if suppress_report:
        eval_config.pop('generate_report', None)
        eval_config.pop('open_report', None)

    # Remove variables that Gen_Input_Driver doesn't accept
    keys_to_remove = []
    for k in eval_config:
        if k in _EXCLUDED_VARS:
            keys_to_remove.append(k)
    for k in keys_to_remove:
        eval_config.pop(k, None)

    # Remove report-only keys that Gen_Input_Driver does not consume.
    #
    # NOTE: do NOT drop ``file_manager_path`` — Gen_Input_Driver reads it
    # (via **kwargs) to auto-detect the simulation period for the Copernicus
    # source/sink loads when ``ss_method_copernicus_period`` is None.  It is
    # one of the model-config settings that must be carried over, exactly as
    # the model-config script passes it when run directly.  (``executable_path``
    # is kept too — harmless via **kwargs and lets any executable-relative
    # derivation behave as in the user's own run.)
    for k in ('generate_report', 'open_report',
              'river_network_shapefile',
              # Report-side configuration not consumed by Gen_Input_Driver.
              'river_network_mapping_key',
              'observation_compartments',
              'observation_data_source', 'grqa_local_data_path',
              'grqa_buffer_km', 'user_observation_csv',
              'mpi_np', 'ss_method_copernicus_use_proxy_if_outside_range'):
        eval_config.pop(k, None)

    # Run Gen_Input_Driver with the cwd set to the model-config's own
    # directory, so RELATIVE paths inside the model config (e.g.
    # path2selected_NATIVE_BGC_FLEX_framework =
    # "config_support_lib/BGC_templates/…/SWAT_full_nutrients.json") resolve
    # exactly as they do when the user runs the model-config script from
    # that directory.  This mirrors load_model_config(), which exec's the
    # config with cwd set to its directory.  Output still goes to the
    # (absolute) eval_dir via dir2save_input_files, so cwd doesn't affect it.
    _mcp = model_config.get('_model_config_path')
    _cfg_dir = (model_config.get('_model_config_cwd')
                or (os.path.dirname(os.path.abspath(_mcp)) if _mcp else None))
    _old_cwd = os.getcwd()
    try:
        if _cfg_dir and os.path.isdir(_cfg_dir):
            os.chdir(_cfg_dir)

        # Calibration deliberately (re)generates each evaluation's config every
        # time - reusing the template's already-processed GRQA/Copernicus via the
        # baseline manifest, NOT re-running them.  So the interactive
        # "inputs already exist" guard must never fire here.
        eval_config["force_regenerate"] = True
        # Forward the calibration window so the SS size guard is evaluated over
        # it (the per-eval SS is trimmed to this window before the model runs).
        if calibration_period:
            eval_config["calibration_period"] = calibration_period
        # Call Gen_Input_Driver
        try:
            gJSON_lib.Gen_Input_Driver(**eval_config)
        except TypeError as e:
            # If there are unexpected kwargs, filter them out and retry
            logger.warning(f"Gen_Input_Driver got unexpected kwargs: {e}")
            # Get the function signature to determine valid kwargs
            import inspect
            sig = inspect.signature(gJSON_lib.Gen_Input_Driver)
            valid_params = set(sig.parameters.keys())
            has_var_keyword = any(
                p.kind == inspect.Parameter.VAR_KEYWORD
                for p in sig.parameters.values()
            )
            if not has_var_keyword:
                filtered = {k: v for k, v in eval_config.items()
                            if k in valid_params}
                gJSON_lib.Gen_Input_Driver(**filtered)
            else:
                raise
    finally:
        os.chdir(_old_cwd)


def get_observation_config(model_config: Dict[str, Any]) -> Dict[str, Any]:
    """
    Extract observation data configuration from the model config.

    Parameters
    ----------
    model_config : Dict[str, Any]
        Loaded model configuration.

    Returns
    -------
    Dict[str, Any]
        Observation data config with keys:
        - source: "grqa", "user_csv", or "skip"
        - grqa_local_data_path: path to GRQA data (if source == "grqa")
        - grqa_buffer_km: search radius (if source == "grqa")
        - user_observation_csv: path to user CSV (if source == "user_csv")
        - basin_shapefile: path to basin shapefile (if available)
        - basin_mapping_key: mapping key in basin shapefile
        - river_network_shapefile: path to river network shapefile
    """
    # Multi-source selection (list) with legacy singular back-compat.
    _plural = model_config.get("observation_data_sources")
    if _plural is None:
        _single = model_config.get("observation_data_source")
        _plural = [_single] if _single else []
    if isinstance(_plural, str):
        _plural = [_plural]
    _sources = [str(s).strip().lower() for s in _plural if str(s).strip()]

    obs_config = {
        # legacy singular key: the old value, else the first selected source
        "source": (model_config.get("observation_data_source")
                   or (_sources[0] if _sources else "skip")),
        "sources": _sources,
        "observation_source_manual_paths":
            model_config.get("observation_source_manual_paths", {}) or {},
        "observation_dedup_overlaps":
            model_config.get("observation_dedup_overlaps", "ask"),
    }

    # GRQA settings
    obs_config["grqa_local_data_path"] = model_config.get(
        "grqa_local_data_path", None
    )
    obs_config["grqa_buffer_km"] = model_config.get("grqa_buffer_km", 100)

    # User CSV settings
    obs_config["user_observation_csv"] = model_config.get(
        "user_observation_csv", None
    )

    # Basin shapefile
    basin_info = model_config.get("ss_method_copernicus_basins_hrus", {})
    if isinstance(basin_info, dict):
        obs_config["basin_shapefile"] = basin_info.get("path_to_shp", None)
        obs_config["basin_mapping_key"] = basin_info.get("mapping_key", None)
    else:
        obs_config["basin_shapefile"] = None
        obs_config["basin_mapping_key"] = None

    # River network
    obs_config["river_network_shapefile"] = model_config.get(
        "river_network_shapefile", None
    )
    # User-supplied (or manifest-resolved) override for the column in the
    # river-network shapefile whose values match the reach IDs OpenWQ
    # writes to HDF5.  ``None`` means "let downstream auto-detect".
    obs_config["river_network_mapping_key"] = model_config.get(
        "river_network_mapping_key", None
    )

    # Species
    obs_config["chemical_species"] = model_config.get(
        "chemical_species", []
    )

    return obs_config


def get_observation_period(model_config: Dict[str, Any],
                           work_dir: Optional[str] = None,
                           log=None) -> Optional[Dict[str, Any]]:
    """Return the time span covered by the available observation data.

    Reads the SAME already-prepared data as the obs-prep functions (no
    re-download): the GRQA clipped observations CSV or the user observation
    CSV.  Used by the calibration setup report to *propose* a calibration /
    validation split (first half = calibration, second half = validation).

    Returns
    -------
    Optional[Dict[str, Any]]
        ``{"obs_start": "YYYY-MM-DD HH:MM", "obs_end": ..., "n_obs": int,
        "dates_by_species": {species: [epoch_ms, ...]}}`` or ``None`` when no
        observation data / dates can be found.  ``dates_by_species`` lets the
        setup-report slider show a live "observations in window" count that
        updates with the selected target species.
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)
    source = _primary_obs_source(model_config)
    dd = None      # primary-only obs → slider range + in-window count
    dd_all = None  # ALL obs (primary + secondary) → per-species coverage lanes

    # 1) Prefer the already-prepared objective CSV in the calibration work
    #    dir — it carries the ``is_primary`` flag, so the slider's range and
    #    in-window count reflect exactly the observations the metric uses by
    #    default (primary / pouring-point stations).  This makes the
    #    calibratable range START at the first primary obs, structurally
    #    preventing the user from choosing a window the metric can't score.
    #    Only present after a prior run; first-time setup falls back to (2).
    try:
        if work_dir:
            _prep = os.path.join(work_dir, 'calibration_observations.csv')
            if os.path.isfile(_prep):
                pf = pd.read_csv(_prep)
                if 'datetime' in pf.columns and 'species' in pf.columns:
                    _base = pd.DataFrame({
                        'datetime': pd.to_datetime(pf['datetime'],
                                                   errors='coerce'),
                        'species': pf['species'].astype(str),
                        'is_primary': (
                            pf['is_primary'].fillna(True).astype(bool)
                            if 'is_primary' in pf.columns else True),
                    }).dropna(subset=['datetime'])
                    if len(_base):
                        # ALL obs → coverage lanes (so secondary-only species
                        # like NH4 still show up); primary subset → range/count.
                        dd_all = _base[['datetime', 'species']].copy()
                        _prim = _base[_base['is_primary']]
                        dd = _prim[['datetime', 'species']].copy()
                        if len(dd) == 0:
                            dd = None
    except Exception as exc:
        _log(f"Could not read prepared observation CSV: {exc}")
        dd = None

    # 2) Fallback: the raw clipped GRQA / user observation CSV.
    try:
        if dd is None and source not in ("user_csv", "skip"):
            # basin-clipped observations of the model-config step (any layout)
            df = load_clipped_obs_frame(model_config, _log)
            if df is not None and len(df):
                dt = pd.to_datetime(pd.DataFrame({
                    'year': df['year'], 'month': df['month'].replace(0, 1),
                    'day': df['day'].replace(0, 1)}), errors='coerce')
                dd = pd.DataFrame({'datetime': dt,
                                   'species': df['parameter'].astype(str)}
                                  ).dropna(subset=['datetime'])
        elif dd is None and source == "user_csv":
            csv_path = model_config.get('user_observation_csv')
            if csv_path and os.path.isfile(csv_path):
                df = pd.read_csv(csv_path)
                cols = {c.lower(): c for c in df.columns}
                spc_c = cols.get('parameter') or cols.get('species')
                _spc = (df[spc_c].astype(str) if spc_c else 'all')
                if 'datetime' in cols:
                    dt = pd.to_datetime(df[cols['datetime']], errors='coerce')
                    dd = pd.DataFrame({'datetime': dt, 'species': _spc}
                                      ).dropna(subset=['datetime'])
                elif all(k in cols for k in ('year', 'month', 'day')):
                    parts = pd.DataFrame({
                        'year': pd.to_numeric(df[cols['year']], errors='coerce'),
                        'month': pd.to_numeric(df[cols['month']], errors='coerce'),
                        'day': pd.to_numeric(df[cols['day']], errors='coerce'),
                    })
                    dt = pd.to_datetime(parts, errors='coerce')
                    dd = pd.DataFrame({'datetime': dt, 'species': _spc}
                                      ).dropna(subset=['datetime'])
    except Exception as exc:
        _log(f"Could not determine observation period: {exc}")
        return None

    if dd is None or len(dd) == 0:
        return None

    # Raw fallback sources (GRQA / user CSV) carry no is_primary flag, so the
    # "all obs" coverage is the same data as the primary set there.
    if dd_all is None:
        dd_all = dd

    dates = dd['datetime']
    # Epoch-ms timestamps grouped by species. Cap per species to keep the
    # embedded payload small (counts stay representative for the window).
    _MAX_PER_SP = 6000

    def _by_species(frame):
        out: Dict[str, list] = {}
        for sp, grp in frame.groupby('species'):
            ms = (grp['datetime'].astype('int64') // 1_000_000).tolist()
            if len(ms) > _MAX_PER_SP:
                step = len(ms) // _MAX_PER_SP + 1
                ms = ms[::step]
            out[str(sp)] = ms
        return out

    # Primary-only → drives the in-window obs count (what the metric scores).
    dates_by_species = _by_species(dd)
    # All obs (primary + secondary) → per-species coverage lanes, so a species
    # with only secondary obs (e.g. NH4 here) still appears under the slider.
    dates_by_species_all = _by_species(dd_all)

    # TRUE per-species totals + full date range (computed on the UNCAPPED
    # frames). The tick arrays above are subsampled for very large datasets,
    # so the coverage-lane LABELS must read their counts/ranges from here to
    # stay correct for ANY number of observations.
    _prim_n: Dict[str, int] = {
        str(sp): int(len(grp)) for sp, grp in dd.groupby('species')
    }
    species_summary: Dict[str, Dict[str, Any]] = {}
    for sp, grp in dd_all.groupby('species'):
        d = grp['datetime']
        species_summary[str(sp)] = {
            "n": int(len(grp)),
            "n_primary": _prim_n.get(str(sp), 0),
            "start": int(d.min().value // 1_000_000),
            "end": int(d.max().value // 1_000_000),
        }

    return {
        "obs_start": dates.min().strftime('%Y-%m-%d %H:%M'),
        "obs_end": dates.max().strftime('%Y-%m-%d %H:%M'),
        "n_obs": int(len(dates)),
        "dates_by_species": dates_by_species,
        "dates_by_species_all": dates_by_species_all,
        "species_summary": species_summary,
    }


def get_model_sim_period(model_config: Dict[str, Any],
                         log=None) -> Optional[Dict[str, Any]]:
    """Return the model's full simulation period from its control file.

    SUMMA   → ``simStartTime`` / ``simEndTime`` in the fileManager.
    mizuRoute → ``<sim_start>`` / ``<sim_end>`` in the control file.

    Used as the *outer* bound for the calibration/validation slider (the
    span outside the observation period is greyed out).

    Returns
    -------
    Optional[Dict[str, Any]]
        ``{"sim_start": "...", "sim_end": "...", "hostmodel": "..."}`` or
        ``None`` when the control file / dates can't be read.
    """
    import re
    _log = log or (lambda *a, **k: None)
    fm = (model_config.get('file_manager_path')
          or model_config.get('control_file_path') or '')
    if not fm or not os.path.isfile(fm):
        return None
    hostmodel = (model_config.get('hostmodel') or '').lower()
    try:
        with open(fm, 'r') as fh:
            text = fh.read()
    except Exception as exc:
        _log(f"Could not read control file {fm}: {exc}")
        return None

    # SUMMA fileManager: simStartTime '1990-10-01 01:00'
    m1 = re.search(r"simStartTime\s+'([^']*)'", text)
    m2 = re.search(r"simEndTime\s+'([^']*)'", text)
    if m1 and m2:
        return {"sim_start": m1.group(1).strip(),
                "sim_end": m2.group(1).strip(),
                "hostmodel": hostmodel or "summa"}

    # mizuRoute control file: <sim_start>  1990-10-01 00:00:00  ! comment
    m1 = re.search(r"<sim_start>\s*([0-9][^!<\n]*)", text)
    m2 = re.search(r"<sim_end>\s*([0-9][^!<\n]*)", text)
    if m1 and m2:
        return {"sim_start": m1.group(1).strip(),
                "sim_end": m2.group(1).strip(),
                "hostmodel": hostmodel or "mizuroute"}

    # LISFLOOD settings XML: <textvar name="StepStart" value="02/01/2015 00:00">
    # (dates as DD/MM/YYYY HH:MM; a step number instead of a date is not resolved)
    m1 = re.search(r'name="StepStart"\s+value="(\d{2})/(\d{2})/(\d{4})(?:\s+(\d{2}:\d{2}))?"', text)
    m2 = re.search(r'name="StepEnd"\s+value="(\d{2})/(\d{2})/(\d{4})(?:\s+(\d{2}:\d{2}))?"', text)
    if m1 and m2:
        def _iso(m):
            return f"{m.group(3)}-{m.group(2)}-{m.group(1)} {m.group(4) or '00:00'}"
        return {"sim_start": _iso(m1), "sim_end": _iso(m2),
                "hostmodel": hostmodel or "lisflood"}

    return None


def get_observation_counts_by_reach(model_config: Dict[str, Any],
                                    work_dir: Optional[str] = None,
                                    target_species: Optional[list] = None,
                                    sim_start: Optional[str] = None,
                                    sim_end: Optional[str] = None,
                                    log=None) -> Dict[str, Dict[str, int]]:
    """Per-reach / per-HRU observation counts for the setup-report Targets tab.

    Reads the already-prepared objective CSV
    (``<work_dir>/calibration_observations.csv`` — the same primary/secondary-
    flagged data the metric scores) and returns, for each reach/HRU id, how
    many observations exist in total and how many fall inside the simulated
    window ``[sim_start, sim_end]``.

    Counts use the PRIMARY observations only (when the ``is_primary`` column is
    present) so they reflect exactly what the objective function will score by
    default — mirroring ``ObjectiveFunction.use_primary_only=True``.

    Returns
    -------
    Dict[str, Dict[str, int]]
        ``{reach_id_str: {"total": int, "in_window": int}}``.  Returns an empty
        dict when no prepared CSV with a ``reach_id`` column is available (the
        caller then simply omits per-reach counts — they only exist after the
        observations have been spatially matched to reaches).

    Notes
    -----
    Keys are normalised so a float id like ``740457350.0`` becomes
    ``"740457350"`` — matching the reach/HRU option values the setup report
    renders from the shapefile.
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)

    def _norm_key(v):
        try:
            f = float(v)
            return str(int(f)) if f == int(f) else str(f)
        except (TypeError, ValueError):
            return str(v).strip()

    df = None
    try:
        if work_dir:
            prep = os.path.join(work_dir, 'calibration_observations.csv')
            if os.path.isfile(prep):
                df = pd.read_csv(prep)
    except Exception as exc:
        _log(f"Could not read prepared obs CSV for reach counts: {exc}")
        df = None
    if (df is None or 'reach_id' not in df.columns
            or 'datetime' not in df.columns):
        return {}

    try:
        dt = pd.to_datetime(df['datetime'], errors='coerce')
        # Filter to the target species (if given).
        if target_species and 'species' in df.columns:
            keep = df['species'].astype(str).isin(
                [str(s) for s in target_species])
            df, dt = df[keep], dt[keep]
        # Prefer primary obs — what the metric scores by default.
        if 'is_primary' in df.columns:
            prim = df['is_primary'].fillna(True).astype(bool)
            if prim.any():
                df, dt = df[prim], dt[prim]
        ws = pd.to_datetime(sim_start) if sim_start else None
        we = pd.to_datetime(sim_end) if sim_end else None
        if ws is not None and we is not None:
            in_win = (dt >= ws) & (dt <= we)
        else:
            in_win = pd.Series(True, index=df.index)
        has_src = 'source' in df.columns
        out: Dict[str, Dict[str, int]] = {}
        for rid, grp in df.groupby('reach_id'):
            gwin = grp[in_win.loc[grp.index]]
            out[_norm_key(rid)] = {
                "total": int(len(grp)),
                "in_window": int(in_win.loc[grp.index].sum()),
                # number of distinct monitoring stations on this reach/HRU
                # (the obs CSV's ``source`` column identifies the station)
                "n_stations": int(grp['source'].nunique()) if has_src else 0,
                "n_stations_in_window": (int(gwin['source'].nunique())
                                         if has_src else 0),
            }
        return out
    except Exception as exc:
        _log(f"Could not compute per-reach obs counts: {exc}")
        return {}


def get_observation_dates_by_reach(model_config: Dict[str, Any],
                                   work_dir: Optional[str] = None,
                                   target_species: Optional[list] = None,
                                   max_per_reach: int = 4000,
                                   log=None) -> Dict[str, list]:
    """Per-reach observation timestamps (epoch-ms) for the setup report, so the
    Targets list + map can recompute "obs in window" live as the calibration-
    window slider moves.  Primary obs only (what the metric scores).  Keys are
    normalised (``740457350.0`` → ``"740457350"``) to match the option values.
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)

    def _norm_key(v):
        try:
            f = float(v)
            return str(int(f)) if f == int(f) else str(f)
        except (TypeError, ValueError):
            return str(v).strip()

    df = None
    try:
        if work_dir:
            prep = os.path.join(work_dir, 'calibration_observations.csv')
            if os.path.isfile(prep):
                df = pd.read_csv(prep)
    except Exception as exc:
        _log(f"Could not read prepared obs CSV for reach dates: {exc}")
        df = None
    if (df is None or 'reach_id' not in df.columns
            or 'datetime' not in df.columns):
        return {}
    try:
        dt = pd.to_datetime(df['datetime'], errors='coerce')
        if target_species and 'species' in df.columns:
            keep = df['species'].astype(str).isin([str(s) for s in target_species])
            df, dt = df[keep], dt[keep]
        if 'is_primary' in df.columns:
            prim = df['is_primary'].fillna(True).astype(bool)
            if prim.any():
                df, dt = df[prim], dt[prim]
        out: Dict[str, list] = {}
        for rid, grp in df.groupby('reach_id'):
            ms = (dt.loc[grp.index].dropna().astype('int64') // 1_000_000).tolist()
            ms.sort()
            if len(ms) > max_per_reach:
                step = len(ms) // max_per_reach + 1
                ms = ms[::step]
            out[_norm_key(rid)] = ms
        return out
    except Exception as exc:
        _log(f"Could not compute per-reach obs dates: {exc}")
        return {}


def _obs_sources_lib():
    """Import ``Gen_Observation_Sources`` from the openWQ clone's
    config_support_lib (or the flat hermetic HPC bundle) — the module that owns
    the clipped-observation layout."""
    import importlib
    this_dir = os.path.dirname(os.path.abspath(__file__))
    for cand in (os.path.normpath(os.path.join(this_dir, '..', '..', '1_Model_Config', 'config_support_lib')),
                 os.path.normpath(os.path.join(this_dir, '..', 'config_support_lib'))):
        if os.path.isfile(os.path.join(cand, 'Gen_Observation_Sources.py')):
            if cand not in sys.path:
                sys.path.insert(0, cand)
            break
    return importlib.import_module('Gen_Observation_Sources')


def _primary_obs_source(model_config: Dict[str, Any]) -> str:
    """'user_csv' when only a user CSV is selected, else the first data source
    of ``observation_data_sources`` (or the legacy singular
    ``observation_data_source``), else 'skip'."""
    sel = model_config.get('observation_data_sources')
    if isinstance(sel, str):
        sel = [sel]
    sel = [str(x).strip().lower() for x in (sel or []) if str(x).strip()]
    if not sel:
        return (model_config.get('observation_data_source') or 'skip').strip().lower()
    dk = [x for x in sel if x not in ('user_csv', 'skip')]
    return 'user_csv' if ('user_csv' in sel and not dk) else (dk[0] if dk else 'skip')


def _dir2save(model_config: Dict[str, Any]):
    d = model_config.get('dir2save_input_files')
    if not d:
        exe = model_config.get('executable_path', '')
        d = os.path.dirname(os.path.abspath(exe)) if exe else None
    return d


def calibration_observations_stale(model_config: Dict[str, Any], csv_path: str) -> bool:
    """True when a prepared ``calibration_observations.csv`` is older than the
    basin-clipped observations the model-config step wrote (i.e. the model
    config was re-run, e.g. with another observation source, after the CSV was
    prepared). A missing CSV is not "stale" (callers prepare it anyway); when the
    clipped observations cannot be found, an existing CSV is kept."""
    if not csv_path or not os.path.isfile(csv_path):
        return False
    # station placement by upstream area: the CSV is stale when the placement
    # settings (or the list of excluded stations) changed since it was prepared
    try:
        _pc = get_station_placement(model_config)
        if _pc["method"] == "upstream_area" and _placement_on_reaches(model_config):
            import json as _json
            _meta = os.path.join(station_placement_dir(model_config) or "", "station_placement.json")
            if not os.path.isfile(_meta):
                return True
            _saved = _json.load(open(_meta, encoding="utf-8"))
            if (_saved.get("settings") != _placement_signature(_pc)
                    or sorted(_saved.get("exclude_stations") or [])
                    != sorted(str(x) for x in (_pc.get("exclude_stations") or []))):
                return True
    except Exception:
        pass
    try:
        d = _obs_sources_lib().find_clipped_obs_dir(_dir2save(model_config))
    except Exception:
        return False
    if not d or not os.path.isdir(d):
        return False
    newest = 0.0
    for fn in os.listdir(d):
        p = os.path.join(d, fn)
        if os.path.isfile(p):
            newest = max(newest, os.path.getmtime(p))
    return newest > os.path.getmtime(csv_path)


def load_clipped_obs_frame(model_config: Dict[str, Any], log=None):
    """The basin-clipped observations the model-config step wrote for this run
    (``openwq_in/obs_clipped_data/`` or the legacy ``grqa_clipped_data/``) as
    one harmonized frame — ``station_id, lat, lon, parameter, year, month,
    day, minute, value, units, source`` — or None. Every calibration consumer
    (setup-report period + station map, objective CSV, results-report map)
    reads observations through this so the on-disk layout is decided in ONE
    place (Gen_Observation_Sources)."""
    _log = log or (lambda *a, **k: None)
    d = _dir2save(model_config)
    if not d:
        return None
    try:
        return _obs_sources_lib().load_clipped_observations(d)
    except Exception as exc:
        _log(f"Could not load clipped observations: {exc}")
        return None


def get_station_locations(model_config: Dict[str, Any],
                          work_dir: Optional[str] = None,
                          log=None) -> list:
    """Observation-station coordinates for the setup-report Targets map.

    Returns a list of ``{"lat": float, "lon": float, "name": str}`` for every
    monitoring station available to the calibration — read straight from the
    data the model-config step already clipped (no re-download):

      * data sources → the basin-clipped observations (any layout, via
        :func:`load_clipped_obs_frame`)
      * ``user_csv`` → the user CSV's lat/lon columns (deduplicated by site)

    Best-effort: returns ``[]`` when coordinates can't be found, in which case
    the map simply omits the station dots.
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)
    src = _primary_obs_source(model_config)

    def _num(s):
        return pd.to_numeric(s, errors='coerce')

    try:
        if src not in ('user_csv', 'skip'):
            # one marker per station of the basin-clipped observations
            df = load_clipped_obs_frame(model_config, _log)
            if df is None or not len(df):
                return []
            _agg = df.groupby('station_id').agg(lat=('lat', 'median'),
                                                lon=('lon', 'median')).reset_index()
            lat = _num(_agg['lat'])
            lon = _num(_agg['lon'])
            name = _agg['station_id'].astype(str)
        elif src == 'user_csv':
            csv_path = model_config.get('user_observation_csv')
            if not csv_path or not os.path.isfile(csv_path):
                return []
            df = pd.read_csv(csv_path)
            cols = {c.lower(): c for c in df.columns}
            latc = cols.get('lat') or cols.get('latitude') or cols.get('lat_wgs84')
            lonc = (cols.get('lon') or cols.get('long') or cols.get('longitude')
                    or cols.get('lng') or cols.get('lon_wgs84'))
            if not latc or not lonc:
                return []
            namec = (cols.get('site_name') or cols.get('station')
                     or cols.get('site_id') or cols.get('name'))
            lat = _num(df[latc]); lon = _num(df[lonc])
            name = (df[namec] if namec else pd.Series(['']*len(df)))
            # one marker per distinct station coordinate
            _d = pd.DataFrame({'lat': lat, 'lon': lon,
                               'name': name.astype(str)}).dropna(
                                   subset=['lat', 'lon'])
            _d = _d.drop_duplicates(subset=['lat', 'lon'])
            return [{"lat": float(r.lat), "lon": float(r.lon),
                     "name": str(r.name)} for r in _d.itertuples()]
        else:
            return []

        out = []
        for la, lo, nm in zip(lat, lon, name.astype(str)):
            if pd.isna(la) or pd.isna(lo):
                continue
            out.append({"lat": float(la), "lon": float(lo), "name": str(nm)})
        return out
    except Exception as exc:
        _log(f"Could not read station locations: {exc}")
        return []


def get_model_forcing_period(model_config: Dict[str, Any],
                             log=None) -> Optional[Dict[str, Any]]:
    """Return the ACTUAL forcing-data availability window (host-readable).

    Unlike :func:`get_model_sim_period` (the *declared* period in the control
    file), this reads the real time axis of the forcing/runoff file.  A
    control file can request a period the forcing doesn't cover; calibrating
    outside the forcing yields empty output (no matched obs-sim pairs), so the
    report draws this as its own bar so the mismatch is visible.

      mizuRoute → time span of the runoff file  <input_dir>/<fname_qsim>

    Control-file paths are *container* paths (e.g. ``/code/...``); they are
    translated back to host paths using the known host location of the control
    file itself (longest-common-suffix prefix swap).  Returns
    ``{"forcing_start", "forcing_end", "source"}`` (``'YYYY-MM-DD HH:MM'``
    strings) or ``None`` when it can't be determined (missing file, no
    netCDF4, unreadable) — the report then simply omits the forcing bar.
    """
    import re
    _log = log or (lambda *a, **k: None)
    fm = (model_config.get('file_manager_path')
          or model_config.get('control_file_path') or '')
    if not fm or not os.path.isfile(fm):
        return None
    try:
        with open(fm, 'r') as fh:
            text = fh.read()
    except Exception:
        return None

    def _c2h(cpath, cref, href):
        """Translate a container path to host using a reference dir known on
        both sides (the control-file dir == its <ancil_dir>)."""
        if not cpath:
            return cpath
        cp = cref.rstrip('/').split('/')
        hp = href.rstrip('/').split('/')
        i = 0
        while i < len(cp) and i < len(hp) and cp[-1 - i] == hp[-1 - i]:
            i += 1
        if i == 0:
            return cpath
        c_pre = '/'.join(cp[:len(cp) - i])
        h_pre = '/'.join(hp[:len(hp) - i])
        return (h_pre + cpath[len(c_pre):]) if (c_pre and cpath.startswith(c_pre)) else cpath

    def _nc_span(p):
        """First/last 'time' value of a NetCDF as 'YYYY-MM-DD HH:MM' strings."""
        try:
            from netCDF4 import Dataset, num2date  # type: ignore
        except Exception:
            return None
        if not p or not os.path.isfile(p):
            return None
        try:
            ds = Dataset(p)
            try:
                tv = ds.variables.get('time')
                if tv is None or len(tv) == 0:
                    return None
                u = getattr(tv, 'units', None)
                if not u:
                    return None
                cal = getattr(tv, 'calendar', 'standard')
                d0 = num2date(tv[0], u, cal)
                d1 = num2date(tv[-1], u, cal)
                f = lambda d: ('%04d-%02d-%02d %02d:%02d'
                               % (d.year, d.month, d.day,
                                  getattr(d, 'hour', 0), getattr(d, 'minute', 0)))
                return (f(d0), f(d1))
            finally:
                ds.close()
        except Exception as exc:
            _log("forcing nc read failed (%s): %s" % (p, exc))
            return None

    host_dir = os.path.dirname(os.path.abspath(fm))

    # mizuRoute: runoff file = <input_dir>/<fname_qsim>.  <ancil_dir> (container)
    # corresponds to the control-file dir (host), giving the prefix swap.
    m_anc = re.search(r"<ancil_dir>\s*([^!<\n]+)", text)
    m_in = re.search(r"<input_dir>\s*([^!<\n]+)", text)
    m_q = re.search(r"<fname_qsim>\s*([^!<\n]+)", text)
    if m_in and m_q:
        in_dir = m_in.group(1).strip()
        cref = m_anc.group(1).strip() if m_anc else os.path.dirname(in_dir)
        host_in = _c2h(in_dir, cref, host_dir)
        span = _nc_span(os.path.join(host_in, m_q.group(1).strip()))
        if span:
            return {"forcing_start": span[0], "forcing_end": span[1],
                    "source": m_q.group(1).strip(),
                    "hostmodel": (model_config.get('hostmodel') or 'mizuroute').lower()}

    return None


def get_lulc_cache_status(model_config: Dict[str, Any],
                          sim_start: Optional[str] = None,
                          sim_end: Optional[str] = None,
                          log=None) -> Optional[Dict[str, Any]]:
    """Check whether the Copernicus land-cover cache (``lulc_areas_all.csv``)
    covers every land-cover year available within the simulation period.

    The dynamic source/sink loads are built per simulation year; a cache that
    holds only one year silently collapses every sim year onto that year (the
    "all years → 1993" proxy trap).  Returns ``None`` when the check doesn't
    apply (non-Copernicus SS, or paths missing); otherwise a dict:
    ``{cache_path, cache_years, available_years, needed_years, missing_years,
    ok}`` (years are sorted lists).
    """
    import re as _re
    import pandas as pd
    _log = log or (lambda *a, **k: None)
    ss_method = (model_config.get('ss_method') or '').lower()
    if ss_method != 'based_on_lulc':
        return None

    exe = model_config.get('executable_path', '')
    base = (model_config.get('dir2save_input_files')
            or (os.path.dirname(os.path.abspath(exe)) if exe else None))
    if not base:
        return None
    ss_dir = os.path.join(base, 'openwq_in', 'ss_copernicus_files')
    cache = os.path.join(ss_dir, 'lulc_areas_all.csv')

    def _years_in_dir(d, exts):
        ys = set()
        try:
            if d and os.path.isdir(d):
                for f in os.listdir(d):
                    if any(f.lower().endswith(e) for e in exts):
                        m = _re.search(r'(?:19|20)\d{2}', f)
                        if m:
                            ys.add(int(m.group(0)))
        except OSError:
            pass
        return ys

    # Years the model COULD use: prefer the source rasters, fall back to the
    # already-clipped rasters sitting next to the cache.
    src_dir = model_config.get('ss_method_copernicus_nc_lc_dir')
    available = (_years_in_dir(src_dir, ('.nc', '.tif'))
                 or _years_in_dir(os.path.join(ss_dir, 'lulc_clipped_rasters'),
                                  ('.tif',)))

    def _yr(s):
        m = _re.search(r'(?:19|20)\d{2}', str(s)) if s else None
        return int(m.group(0)) if m else None
    y0, y1 = _yr(sim_start), _yr(sim_end)
    if y0 and y1 and available:
        sim_years = set(range(min(y0, y1), max(y0, y1) + 1))
        # Only years that actually exist in the source are "needed" — sim years
        # outside the land-cover record legitimately proxy to the nearest year.
        needed = available & sim_years
    else:
        needed = set(available)

    cache_years = set()
    if os.path.isfile(cache):
        try:
            cache_years = {int(y) for y in
                           pd.read_csv(cache, usecols=['Year'])['Year']
                             .dropna().unique()}
        except Exception as exc:
            _log(f"Could not read {cache}: {exc}")
            return None

    missing = needed - cache_years
    return {
        "cache_path": cache,
        "cache_years": sorted(cache_years),
        "available_years": sorted(available),
        "needed_years": sorted(needed),
        "missing_years": sorted(missing),
        "ok": len(missing) == 0,
    }


def regenerate_lulc_cache(model_config: Dict[str, Any],
                          sim_start: Optional[str] = None,
                          sim_end: Optional[str] = None,
                          log=None) -> bool:
    """Rebuild ``lulc_areas_all.csv`` so it covers all available land-cover
    years in the simulation period: drops the stale cache + derived nutrient
    files and re-runs the Copernicus LULC area computation (re-clipping from
    the source rasters).  Returns True when the rebuilt cache is complete.
    """
    _log = log or (lambda *a, **k: print(*a))
    status = get_lulc_cache_status(model_config, sim_start, sim_end, log=_log)
    if not status:
        _log("LULC cache regeneration not applicable.")
        return False
    available = status['available_years']
    if not available:
        _log("No source land-cover years found to load — check "
             "ss_method_copernicus_nc_lc_dir.")
        return False

    # Import the SS driver from the same engine the calibration runs on.
    try:
        get_gen_input_driver_module(model_config)   # puts config_support_lib on sys.path
        import Gen_SS_Driver as _ssd
    except Exception as exc:
        _log(f"Could not import Gen_SS_Driver: {exc}")
        return False

    ss_dir = os.path.dirname(status['cache_path'])
    openwq_in = os.path.dirname(ss_dir)
    for fn in ('lulc_areas_all.csv', 'nutrient_loads_pivot.csv',
               'nutrient_loads_detailed.csv', 'nutrient_loads_summary_by_hru.csv'):
        try:
            os.remove(os.path.join(ss_dir, fn))
        except OSError:
            pass

    basin_info = model_config.get('ss_method_copernicus_basins_hrus', {})
    nc_dir = model_config.get('ss_method_copernicus_nc_lc_dir')
    y0, y1 = min(available), max(available)
    # Only the PARENT of ss_config_filepath matters (→ <openwq_in>/ss_copernicus_files).
    ss_config_filepath = os.path.join(openwq_in, 'ss_regen.json')
    _log(f"Recomputing LULC areas for {y0}-{y1} from {nc_dir} "
         "(re-clipping source rasters; this can take a few minutes)…")
    # Honour the selected LULC source(s): a GEE selection recomputes the areas
    # via Earth Engine (server-side), not the local ESA-CCI rasters. calc_
    # copernicus_lulc dispatches on lulc_sources (None/"copernicus" = legacy).
    _lulc_sources = model_config.get("lulc_source",
                                     model_config.get("lulc_sources"))
    try:
        _ssd.calc_copernicus_lulc(
            ss_config_filepath=ss_config_filepath,
            ss_method_copernicus_basins_hrus=basin_info,
            ss_method_copernicus_nc_lc_dir=nc_dir,
            ss_method_copernicus_period=[y0, y1],
            recursive=False,
            file_pattern='ESACCI-LC-*.nc',
            lulc_sources=_lulc_sources,
            lulc_raster_pixel_area=model_config.get(
                "lulc_raster_pixel_area", "nominal"),
        )
    except Exception as exc:
        _log(f"LULC recompute failed: {exc}")
        return False

    after = get_lulc_cache_status(model_config, sim_start, sim_end, log=_log)
    if after and after.get('ok'):
        _cy = after['cache_years']
        _log(f"Updated lulc_areas_all.csv now covers {_cy[0]}–{_cy[-1]} "
             f"({len(_cy)} years).")
        return True
    return False


def validate_ss_reach_mapping(model_config: Dict[str, Any], log=None) -> Optional[str]:
    """Preflight for mizuRoute + Copernicus SS: do the basin shapefile's
    ``mapping_key`` values intersect the river-network reach ``segId``s?

    Returns a warning STRING when they're DISJOINT (the loads would silently
    apply to no reach → all-zero SS output — the lumped-vs-delineated-catchment
    trap), else ``None``.  Best-effort: returns ``None`` on any read failure so
    it never blocks a run.
    """
    import re
    _log = log or (lambda *a, **k: None)
    try:
        hostmodel = (model_config.get('hostmodel') or '').lower()
        ss_method = (model_config.get('ss_method') or '').lower()
        if 'mizuroute' not in hostmodel or 'copernicus' not in ss_method:
            return None
        binfo = model_config.get('ss_method_copernicus_basins_hrus') or {}
        shp = binfo.get('path_to_shp')
        key = binfo.get('mapping_key')
        fm = (model_config.get('file_manager_path')
              or model_config.get('control_file_path') or '')
        if not (shp and key and os.path.isfile(shp) and fm and os.path.isfile(fm)):
            return None
        text = open(fm, encoding='utf-8', errors='ignore').read()
        _m = re.search(r"<fname_ntopOld>\s*([^\n!<]+)", text)
        topo_name = _m.group(1).strip() if _m else 'topology.nc'
        _ms = re.search(r"<varname_segId>\s*([^\n!<]+)", text)
        seg_var = _ms.group(1).strip() if _ms else 'segId'
        # topology lives in the control file's own dir (= <ancil_dir>).
        topo = os.path.join(os.path.dirname(os.path.abspath(fm)), topo_name)
        if not os.path.isfile(topo):
            return None

        def _norm(v):
            try:
                return str(int(float(v)))
            except Exception:
                return str(v).strip()

        try:
            import geopandas as gpd
            _vals = list(gpd.read_file(shp)[key])
        except Exception:
            import fiona
            with fiona.open(shp) as src:
                _vals = [f['properties'].get(key) for f in src]
        basin_ids = set(_norm(v) for v in _vals if v is not None)

        from netCDF4 import Dataset
        ds = Dataset(topo)
        try:
            seg = ds.variables.get(seg_var)
            if seg is None:
                return None
            reach_ids = set(str(int(v)) for v in seg[:])
        finally:
            ds.close()

        if not basin_ids or not reach_ids or (basin_ids & reach_ids):
            return None
        return (
            "Copernicus SS reach-mapping mismatch: NONE of the basin shapefile's "
            f"'{key}' values match the river-network reach segIds — openWQ would "
            "apply the loads to no reach (ALL-ZERO source/sink output).\n"
            f"    basin shapefile : {shp}\n"
            f"    basin '{key}'    : {sorted(basin_ids)[:5]}{' ...' if len(basin_ids) > 5 else ''}\n"
            f"    reach segIds     : {sorted(reach_ids)[:5]}{' ...' if len(reach_ids) > 5 else ''}\n"
            "  Fix: point ss_method_copernicus_basins_hrus at the DELINEATED "
            "per-reach catchment whose mapping_key == segId (not the lumped "
            "HRUs_GRUs catchment).")
    except Exception as exc:
        _log(f"validate_ss_reach_mapping skipped: {exc}")
        return None


def get_spatial_mapping(model_config: Dict[str, Any]) -> Dict[str, Any]:
    """Return the resolved spatial-mapping convention for this model run.

    Mirrors the host-specific branches in
    ``Gen_Report.generate_simulation_report`` (around lines 2640-2668) so
    that calibration code uses the same conventions as the config viewer
    without duplicating the detection logic.

    Resolution order for each field:
      1. The baseline manifest written by Gen_Report (most authoritative —
         it captures what the user actually saw on the report).
      2. Explicit override on the model config (e.g.
         ``river_network_mapping_key`` in the template).
      3. Host-defaulted value (``reachID``/``hruId`` for the H5 key,
         ``HRU_ID``/``SegId`` for the shapefile key, etc.).

    Returns a dict with:
      - ``hostmodel`` — lower-cased host model name
      - ``h5_mapping_key`` — column name OpenWQ writes to HDF5 (``reachID``
        for mizuRoute, ``hruId`` for SUMMA)
      - ``river_network_mapping_key`` — column in river-network shapefile
      - ``basin_mapping_key`` — column in basin shapefile
      - ``feature_label`` — label used in viewer trace names
    """
    manifest = model_config.get(_MANIFEST_CFG_KEY) or {}
    hostmodel = (model_config.get('hostmodel') or
                 manifest.get('hostmodel') or '').lower()
    # SUMMA with internally coupled mizuRoute: land compartments on the basin
    # polygons (hruId), river outputs on the reaches (segId); same HDF5 key
    mizu_toml = (model_config.get('mizuroute_config_path')
                 or manifest.get('mizuroute_config_path') or '')
    coupled_river = bool(hostmodel == 'summa' and mizu_toml)

    # Sensible host-aware defaults (mirrors Gen_Report.py:2645/2660)
    if hostmodel == 'summa':
        default_h5_key = 'hruId'
        default_shp_key = 'segId' if coupled_river else 'HRU_ID'
    elif hostmodel == 'lisflood':
        # openwq_py bridge: cell id = LISFLOOD cell index, HDF5 dataset "cell"
        default_h5_key = 'cell'
        default_shp_key = 'cell'
    else:
        default_h5_key = 'reachID'
        default_shp_key = 'SegId'

    # h5_mapping_key: manifest > user override > host default
    h5_key = (manifest.get('h5_mapping_key')
              or model_config.get('openwq_h5_mapping_key')
              or default_h5_key)

    # river_network_mapping_key: manifest > model config > default
    rn_key = (manifest.get('river_network_mapping_key')
              or model_config.get('river_network_mapping_key')
              or default_shp_key)

    # basin_mapping_key: manifest > model config (via ss_method_copernicus_basins_hrus)
    basin_info = model_config.get('ss_method_copernicus_basins_hrus', {})
    basin_user_key = (basin_info.get('mapping_key')
                      if isinstance(basin_info, dict) else None)
    basin_key = (manifest.get('basin_mapping_key')
                 or basin_user_key
                 or ('HRU_ID' if hostmodel == 'summa' else ''))

    feature_label = (manifest.get('feature_label')
                     or model_config.get('openwq_h5_mapping_key')
                     or rn_key)

    return {
        'hostmodel': hostmodel,
        'h5_mapping_key': h5_key,
        'river_network_mapping_key': rn_key,
        'basin_mapping_key': basin_key,
        'feature_label': feature_label,
        'from_manifest': bool(manifest),
        'coupled_river': coupled_river,
        'mizuroute_config_path': mizu_toml,
        'river_compartments': list(manifest.get('river_compartments') or
                                   (['RIVER_NETWORK_REACHES', 'Qlocal_out'] if coupled_river else [])),
    }


def host_model_label(model_config: Dict[str, Any]) -> str:
    """Host model name for display: the template's own name ("summa-mizuroute"
    for SUMMA with internally coupled mizuRoute), else the hostmodel value."""
    if not isinstance(model_config, dict):
        return str(model_config or "")
    lbl = model_config.get("hostmodel_label")
    if lbl:
        return str(lbl)
    hm = str(model_config.get("hostmodel") or "")
    if hm.lower() == "summa" and model_config.get("mizuroute_config_path"):
        return "summa-mizuroute"
    return hm


def get_compartment_indices(model_config: Dict[str, Any],
                            eval_dir: Optional[str] = None) -> Optional[Dict[str, Any]]:
    """Compartment name -> index of the OpenWQ instance, from the
    ``openwq_compartments.json`` the SUMMA hydrolink writes into ``openwq_out``
    (an evaluation folder first, then the baseline run of the model config).

    Returns ``{"indices": {name: idx}, "river": idx or -1, "lake": idx or -1}``
    or None when no table is found and the run is not coupled.  A coupled run
    without the table falls back to the hydrolink's fixed declaration order.
    """
    import json as _json
    cands = []
    for base in ([str(eval_dir)] if eval_dir else []) + ([str(model_config.get("dir2save_input_files"))]
                                                        if model_config.get("dir2save_input_files") else []):
        # the hydrolink writes it into OpenWQ's output folder (RESULTS_FOLDERPATH, usually .../HDF5)
        cands += [os.path.join(base, "openwq_out", "HDF5", "openwq_compartments.json"),
                  os.path.join(base, "openwq_out", "openwq_compartments.json")]
    d2s = model_config.get("dir2save_input_files") or ""
    for c in cands:
        if os.path.isfile(c):
            try:
                data = _json.load(open(c))
                idx = {str(e["name"]).upper(): int(e["index"]) for e in data.get("compartments", [])}
                return {"indices": idx, "river": int(data.get("river_compartment", -1)),
                        "lake": int(data.get("lake_compartment", -1)), "source": c}
            except Exception:
                continue
    spatial = get_spatial_mapping(model_config)
    if not spatial.get("coupled_river"):
        return None
    # fixed order of the SUMMA + mizuRoute hydrolink (lake only when lake layers exist)
    names = ["SCALARCANOPYWAT", "ILAYERVOLFRACWAT_SNOW", "RUNOFF", "ILAYERVOLFRACWAT_SOIL",
             "SCALARAQUIFER", "RUNOFF_TO_STREAM"]
    has_lake = bool(d2s and glob.glob(os.path.join(str(d2s), "openwq_out", "HDF5",
                                                   "ILAYERVOLFRACWAT_LAKE@*.h5")))
    if has_lake:
        names.append("ILAYERVOLFRACWAT_LAKE")
    names.append("RIVER_NETWORK_REACHES")
    idx = {n: i for i, n in enumerate(names)}
    return {"indices": idx, "river": idx["RIVER_NETWORK_REACHES"],
            "lake": idx.get("ILAYERVOLFRACWAT_LAKE", -1), "source": "hydrolink declaration order"}


def coupled_regionalize_targets(model_config: Dict[str, Any],
                                eval_dir: Optional[str] = None) -> Optional[Dict[str, Any]]:
    """For a coupled SUMMA + mizuRoute run: the compartment indices a
    regionalized (spatially varying) parameter must address so that land
    values go to the land compartments and reach values to the river
    compartment (their cell indices overlap).  None when the run is not coupled.
    """
    spatial = get_spatial_mapping(model_config)
    if not spatial.get("coupled_river"):
        return None
    ci = get_compartment_indices(model_config, eval_dir)
    if not ci:
        return None
    river = ci.get("river", -1)
    land = sorted(i for n, i in ci["indices"].items() if i != river)
    return {"land_icmps": land, "river_icmp": river, "indices": ci["indices"], "source": ci.get("source")}


def coupled_obs_target(model_config: Dict[str, Any],
                       compartments=None) -> Optional[str]:
    """Which features the observations belong to in a coupled SUMMA + mizuRoute run.

    Returns ``'river'`` when every target compartment is a river output
    (``RIVER_NETWORK_REACHES``, ``Qlocal_out``), ``'basin'`` for land
    compartments, and ``None`` when the run is not coupled (host dispatch applies).
    ``compartments`` defaults to the template's ``observation_compartments``.
    """
    spatial = get_spatial_mapping(model_config)
    if not spatial.get('coupled_river'):
        return None
    cmps = compartments if compartments is not None else model_config.get('observation_compartments')
    if isinstance(cmps, str):
        cmps = [cmps]
    cmps = [str(c).strip().upper() for c in (cmps or []) if str(c).strip()]
    river_names = {'RIVER_NETWORK_REACHES', 'QLOCAL_OUT', 'REACH_OUTFLOW'}
    if cmps and all(c in river_names for c in cmps):
        return 'river'
    if cmps and any(c in river_names for c in cmps):
        _warn = f"observation compartments mix land and river outputs ({cmps}); stations are matched to basins"
        print(f"  WARNING: {_warn}")
    return 'basin'


def prepare_calibration_observations_csv(model_config: Dict[str, Any],
                                         output_dir: str,
                                         log=None) -> Optional[str]:
    """Resolve a calibration-ready observations CSV straight from the model
    config the user set up, honouring ``observation_data_source``:

      * ``"grqa"``    → reshape the GRQA data the model-config setup already
                        clipped to the basin (folder *or* "auto" download —
                        both end up in ``openwq_in/grqa_clipped_data/``).
      * ``"user_csv"``→ reshape the user-provided CSV
                        (``user_observation_csv``).
      * ``"skip"``    → no observations.

    All paths come from ``model_config`` (no re-download).  Returns the path
    to ``<output_dir>/calibration_observations.csv`` or ``None`` when nothing
    is configured / preparable.
    """
    # Prefer the merged MULTI-SOURCE observations the model-config setup wrote
    # (openwq_in/obs_clipped_data/observations_all_sources.csv) — already
    # harmonized, BGC-species-named and basin-clipped across every selected
    # source. Falls through to the single-source preparers for legacy configs.
    merged = prepare_multisource_calibration_csv(model_config, output_dir, log)
    if merged:
        return merged

    _plural = model_config.get('observation_data_sources') or []
    if isinstance(_plural, str):
        _plural = [_plural]
    _first = next((str(s).strip().lower() for s in _plural if str(s).strip()), None)
    src = (model_config.get('observation_data_source') or _first or 'skip').strip().lower()
    if src == 'grqa':
        return prepare_grqa_calibration_csv(model_config, output_dir, log)
    if src == 'user_csv':
        return prepare_user_csv_calibration_csv(model_config, output_dir, log)
    return None


def prepare_multisource_calibration_csv(model_config: Dict[str, Any],
                                        output_dir: str,
                                        log=None) -> Optional[str]:
    """Reshape the merged multi-source observations that the model-config setup
    (``Gen_Observation_Sources``) wrote to
    ``<dir2save>/openwq_in/obs_clipped_data/observations_all_sources.csv`` into
    the objective-function CSV via :func:`_match_and_write_obs`.

    The merged file is already harmonized (``station_id, lat, lon, parameter,
    year, month, day, minute, value, units, source``) with ``parameter`` set to
    the BGC/model species names. Returns the prepared CSV path, or ``None`` when
    the merged file is absent (legacy single-source configs fall through).
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)

    dir2save = model_config.get('dir2save_input_files')
    if not dir2save:
        exe = model_config.get('executable_path', '')
        dir2save = os.path.dirname(os.path.abspath(exe)) if exe else None
    if not dir2save:
        return None

    df = load_clipped_obs_frame(model_config, _log)   # any on-disk layout
    if df is None:
        return None
    if df.empty:
        _log("Merged multi-source observations CSV is empty.")
        return None
    df.columns = [str(c).strip().lower() for c in df.columns]
    need = {'station_id', 'lat', 'lon', 'parameter', 'value'}
    if not need.issubset(df.columns):
        _log(f"Merged observations CSV missing {need - set(df.columns)}; "
             "falling back to single-source.")
        return None

    station_locations: Dict[str, tuple] = {}
    for sid, grp in df.groupby('station_id'):
        r = grp.iloc[0]
        try:
            station_locations[str(sid)] = (float(r['lat']), float(r['lon']))
        except (TypeError, ValueError):
            pass

    def _dt(r):
        try:
            y = int(r.get('year', 0)) or 1900
            mo = int(r.get('month', 0)) or 1
            d = int(r.get('day', 0)) or 1
            mn = int(r.get('minute', 0) or 0)
            return f"{y:04d}-{mo:02d}-{d:02d} {mn // 60:02d}:{mn % 60:02d}:00"
        except Exception:
            return None

    records = [{
        'site_id': str(r.get('station_id', '')),
        'datetime': _dt(r),
        'species': r.get('parameter'),
        'value': r.get('value'),
        'units': r.get('units', ''),
        'source_label': str(r.get('source', 'obs')),
    } for _, r in df.iterrows()]

    _log(f"Preparing calibration observations from {len(records)} merged "
         f"multi-source records ({df['source'].nunique() if 'source' in df else 1} "
         "source(s)).")
    return _match_and_write_obs(model_config, station_locations, records,
                                output_dir, 'multi', _log)


# ── Station placement (observation_station_placement in the model config) ────
STATION_PLACEMENT_DIRNAME = "station_placement"
_PLACEMENT_DEFAULTS = {
    "method": "nearest",              # "nearest" | "upstream_area"
    "reference_rivers": None,         # line map with an upstream-area attribute (km2)
    "reference_area_field": "UPLAND_SKM",
    "reference_area_units": "km2",    # "km2" | "m2" (units of reference_area_field)
    "model_area_field": None,         # upstream-area column of river_network_shapefile
    "model_area_units": "km2",        # "km2" | "m2" (mizuRoute's upArea is m2)
    "max_distance_m": 500.0,          # station -> reference river
    "ambiguity_factor": 3.0,          # another river within max(max_distance, factor x distance)
    "ambiguity_min_area_km2": 0.0,    # rivers smaller than this do not make a station ambiguous
    "area_tolerance": 0.30,           # station river vs model reach (ratio within 1/1.3 .. 1.3)
    "search_radius_km": 5.0,          # model reaches looked at around the station
    "min_upstream_area_km2": 0.0,     # smaller rivers are left out
    "exclude_stations": [],           # station ids left out after checking the table
}


def get_station_placement(model_config: Dict[str, Any]) -> Dict[str, Any]:
    """The model config's ``observation_station_placement`` with defaults filled
    in. ``method`` is ``"nearest"`` (default: nearest reach, as before) or
    ``"upstream_area"`` (reach that drains the same area as the station's river)."""
    raw = model_config.get("observation_station_placement") or {}
    if isinstance(raw, str):
        raw = {"method": raw}
    unknown = sorted(set(raw) - set(_PLACEMENT_DEFAULTS))
    if unknown:
        raise ValueError(f"observation_station_placement: unknown key(s) {unknown}; "
                         f"allowed: {sorted(_PLACEMENT_DEFAULTS)}")
    cfg = dict(_PLACEMENT_DEFAULTS)
    cfg.update(raw)
    cfg["method"] = str(cfg["method"] or "nearest").strip().lower()
    if cfg["method"] not in ("nearest", "upstream_area"):
        raise ValueError("observation_station_placement: method must be 'nearest' or "
                         f"'upstream_area' (got {cfg['method']!r})")
    for _k in ("reference_area_units", "model_area_units"):
        cfg[_k] = str(cfg[_k] or "km2").strip().lower().replace("²", "2")
        if cfg[_k] not in _AREA_TO_KM2:
            raise ValueError(f"observation_station_placement: {_k} must be one of "
                             f"{sorted(_AREA_TO_KM2)} (got {cfg[_k]!r})")
    return cfg


_AREA_TO_KM2 = {"km2": 1.0, "m2": 1e-6, "ha": 0.01}


def station_placement_dir(model_config: Dict[str, Any]) -> Optional[str]:
    """``<dir2save_input_files>/openwq_in/station_placement``: where the
    placement table of a run is kept (it travels with the case, so a machine
    without the reference river map reuses it)."""
    d = _dir2save(model_config)
    return os.path.join(str(d), "openwq_in", STATION_PLACEMENT_DIRNAME) if d else None


def _placement_signature(cfg: Dict[str, Any]) -> Dict[str, Any]:
    sig = {k: cfg[k] for k in sorted(cfg) if k not in ("reference_rivers", "exclude_stations")
           # unit keys at their default (km2) leave tables made before they existed valid
           and not (k in ("reference_area_units", "model_area_units") and cfg[k] == "km2")}
    # the map is named by its file name: the same case is read on other machines
    sig["reference_rivers"] = os.path.basename(str(cfg.get("reference_rivers") or ""))
    return sig


def _placement_on_reaches(model_config: Dict[str, Any], target: Optional[str] = None) -> bool:
    """True when the stations of this model config are matched to river reaches
    (where observation_station_placement applies); False when they go to basin
    polygons (SUMMA alone, or coupled SUMMA + mizuRoute with land observations).
    ``target`` is the caller's explicit choice ("river" / "basin"), else the
    coupled run's own (coupled_obs_target)."""
    host = str(get_spatial_mapping(model_config).get("hostmodel", "") or "").lower()
    t = str(target or "").lower()
    if not t:
        try:
            t = str(coupled_obs_target(model_config) or "").lower()
        except Exception:
            t = ""
    return not ((t == "basin") or (host == "summa" and t != "river"))


def match_observation_stations(model_config: Dict[str, Any],
                               station_locations: Dict[str, tuple],
                               river_gj, basin_gj, sm,
                               log=None, output_dir: Optional[str] = None,
                               match_kwargs: Optional[Dict[str, Any]] = None):
    """Station -> model feature, following ``observation_station_placement``.

    ``nearest`` (default) is the shared :func:`spatial_matching.match_stations`.
    ``upstream_area`` places each station on the river reach that drains the same
    area as the river the station is on and leaves out the stations for which
    that cannot be told (see ``spatial_matching.match_stations_by_upstream_area``).
    The decision for every station is written to
    ``<case>/openwq_in/station_placement/station_placement.csv`` (and copied to
    ``output_dir``); a saved table made with the same settings is reused, so the
    reference river map is only needed where the table is first made.

    Returns ``(station_to_feature, primary_stations)``.
    """
    import json as _json
    import pandas as pd
    _log = log or (lambda *a, **k: None)
    spatial = get_spatial_mapping(model_config)
    cfg = get_station_placement(model_config)
    kw = dict(match_kwargs or {})
    host = spatial.get("hostmodel", "")
    on_basins = not _placement_on_reaches(model_config, kw.get("target"))
    if cfg["method"] == "nearest" or on_basins:
        # a placement table left from an earlier "upstream_area" setting would
        # still steer the output reports (Plot_h5_driver follows it): remove it
        for _d in (station_placement_dir(model_config), output_dir):
            for _f in ("station_placement.csv", "station_placement.json"):
                _p = os.path.join(str(_d), _f) if _d else None
                if _p and os.path.isfile(_p):
                    try:
                        os.remove(_p)
                        _log(f"station placement: {_p} removed (stations matched by nearest feature now)")
                    except OSError:
                        pass
        if cfg["method"] != "nearest":
            _log("observation_station_placement 'upstream_area' applies to river "
                 "reaches; these stations are matched to basin polygons")
        return sm.match_stations(
            station_locations, hostmodel=host,
            river_geojson=river_gj, basin_geojson=basin_gj,
            river_mapping_key=spatial.get("river_network_mapping_key") or "SegId",
            basin_mapping_key=spatial.get("basin_mapping_key") or "HRU_ID",
            log=_log, **kw)

    if not river_gj:
        raise ValueError("observation_station_placement 'upstream_area' needs "
                         "river_network_shapefile")
    key = spatial.get("river_network_mapping_key") or "SegId"
    area_key = cfg.get("model_area_field")
    if not area_key:
        raise ValueError("observation_station_placement: set 'model_area_field' to the "
                         "upstream-area column (km2) of river_network_shapefile")
    pdir = station_placement_dir(model_config)
    table = os.path.join(pdir, "station_placement.csv") if pdir else None
    meta = os.path.join(pdir, "station_placement.json") if pdir else None
    sig = _placement_signature(cfg)
    rows = None
    if table and meta and os.path.isfile(table) and os.path.isfile(meta):
        try:
            saved = _json.load(open(meta, encoding="utf-8"))
            df = pd.read_csv(table, dtype={"station_id": str, "reach_id": str,
                                           "nearest_reach_id": str}, keep_default_na=False)
            have = set(df["station_id"].astype(str))
            if saved.get("settings") == sig and set(map(str, station_locations)) <= have:
                rows = df[df["station_id"].isin(set(map(str, station_locations)))].to_dict("records")
                _log(f"Station placement: reusing {table}")
        except Exception as e:
            _log(f"Station placement: saved table not usable ({e}); placing again")
            rows = None
    if rows is None:
        ref = cfg.get("reference_rivers")
        if not ref or not os.path.isfile(str(ref)):
            raise FileNotFoundError(
                "observation_station_placement 'upstream_area': the reference river map "
                f"{ref!r} is not on this machine and no placement table made with these "
                f"settings is saved in {pdir}")
        areas = sm.station_areas_from_reference_rivers(
            station_locations, str(ref),
            area_field=cfg["reference_area_field"],
            max_distance_m=float(cfg["max_distance_m"]),
            ambiguity_factor=float(cfg["ambiguity_factor"]),
            area_tolerance=float(cfg["area_tolerance"]),
            ambiguity_min_area_km2=float(cfg["ambiguity_min_area_km2"]),
            log=_log, area_factor_to_km2=_AREA_TO_KM2[cfg["reference_area_units"]])
        for v in areas.values():
            v["source"] = os.path.basename(str(ref))
        _, rows = sm.match_stations_by_upstream_area(
            station_locations, river_gj, mapping_key=key, reach_area_key=area_key,
            station_areas=areas,
            area_tolerance=float(cfg["area_tolerance"]),
            search_radius_km=float(cfg["search_radius_km"]),
            min_upstream_area_km2=float(cfg["min_upstream_area_km2"]),
            log=_log, reach_area_factor_to_km2=_AREA_TO_KM2[cfg["model_area_units"]])
        if pdir:
            os.makedirs(pdir, exist_ok=True)
            pd.DataFrame(rows, columns=sm.PLACEMENT_COLUMNS).to_csv(table, index=False)
            with open(meta, "w", encoding="utf-8") as f:
                _json.dump({"settings": sig, "n_stations": len(rows),
                            "n_placed": sum(1 for r in rows if r["status"] == "placed"),
                            "exclude_stations": []},
                           f, indent=1)
    # stations the user left out after checking the table (written back to it)
    _excl = {str(x) for x in (cfg.get("exclude_stations") or [])}
    _changed = False
    for r in rows:
        if str(r["station_id"]) in _excl and r.get("status") == "placed":
            r["status"] = "left out"
            r["reason"] = "excluded by the user (exclude_stations)"
            _changed = True
        elif (str(r["station_id"]) not in _excl
              and str(r.get("reason", "")).startswith("excluded by the user")
              and str(r.get("reach_id", "")) != ""):
            r["status"] = "placed"
            r["reason"] = ""
            _changed = True
    if _changed and table:
        try:
            pd.DataFrame(rows, columns=sm.PLACEMENT_COLUMNS).to_csv(table, index=False)
        except Exception as e:
            _log(f"Station placement: could not update {table}: {e}")
    s2f = {str(r["station_id"]): str(r["reach_id"]) for r in rows
           if r.get("status") == "placed" and str(r.get("reach_id", "")) != ""}
    if meta and os.path.isfile(meta):
        try:
            _m = _json.load(open(meta, encoding="utf-8"))
            if sorted(_m.get("exclude_stations") or []) != sorted(_excl):
                _m["exclude_stations"] = sorted(_excl)
                with open(meta, "w", encoding="utf-8") as f:
                    _json.dump(_m, f, indent=1)
        except Exception as e:
            _log(f"Station placement: could not update {meta}: {e}")
    left = [r for r in rows if r.get("status") != "placed"]
    _log(f"Station placement by upstream area: {len(s2f)} of {len(rows)} stations placed "
         f"on {len(set(s2f.values()))} reaches; {len(left)} left out")
    if output_dir and table and os.path.isfile(table):
        try:
            import shutil as _sh
            os.makedirs(output_dir, exist_ok=True)
            _sh.copyfile(table, os.path.join(output_dir, "station_placement.csv"))
        except Exception as e:
            _log(f"Station placement: could not copy the table to {output_dir}: {e}")
    return s2f, set(s2f.keys())


def _match_and_write_obs(model_config: Dict[str, Any],
                         station_locations: Dict[str, tuple],
                         records: List[Dict[str, Any]],
                         output_dir: str,
                         source_prefix: str,
                         log=None) -> Optional[str]:
    """Match station locations → model feature (mizuRoute reach / SUMMA HRU)
    with the SAME shared ``spatial_matching`` helper the results-report map
    uses, then write the objective-format CSV
    (``datetime, reach_id, species, value, units, source, is_primary``).

    ``records`` is a list of dicts with keys
    ``site_id, datetime, species, value, units``.  Returns the CSV path or
    ``None`` on failure.
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)
    if not station_locations or not records:
        _log("No stations / records to prepare observations from.")
        return None

    spatial = get_spatial_mapping(model_config)
    hostmodel = spatial.get('hostmodel', '')
    obs_cfg = get_observation_config(model_config)
    river_shp = obs_cfg.get('river_network_shapefile')
    basin_shp = obs_cfg.get('basin_shapefile')

    # Lazy imports (avoid a circular import with the results-report module,
    # and keep config_integration importable without geopandas/fiona).
    try:
        from .Gen_Calibration_Results_Report import (
            _import_spatial_matching, _load_shapefile_as_geojson)
        sm = _import_spatial_matching()
    except Exception as e:  # pragma: no cover - defensive
        _log(f"spatial_matching unavailable for obs preparation: {e}")
        return None

    river_gj = _load_shapefile_as_geojson(river_shp)[0] if river_shp else None
    basin_gj = _load_shapefile_as_geojson(basin_shp)[0] if basin_shp else None

    # Coupled SUMMA + mizuRoute: match to reaches when the observation
    # compartments are river outputs, to basins otherwise
    _target = coupled_obs_target(model_config)
    _match_kwargs = {}
    if _target:
        _match_kwargs['target'] = _target
        _log(f"Coupled land + river run: stations matched to the "
             f"{'river reaches' if _target == 'river' else 'basin polygons'}")
    # nearest feature, or the reach that drains the same area as the station's
    # river (observation_station_placement in the model config)
    s2f, primary = match_observation_stations(
        model_config, station_locations, river_gj, basin_gj, sm,
        log=_log, output_dir=output_dir, match_kwargs=_match_kwargs)
    if not s2f:
        _log("No observation stations matched a model feature.")
        return None

    rows = []
    for rec in records:
        sid = str(rec.get('site_id', ''))
        feat = s2f.get(sid)
        if not feat:
            continue
        rows.append({
            'datetime': rec.get('datetime'),
            'reach_id': feat,
            'species': rec.get('species'),
            'value': rec.get('value'),
            'units': rec.get('units', ''),
            # keep per-record provenance (dataset name) for multi-source; falls
            # back to the caller's prefix for single-source preparers
            'source': f"{rec.get('source_label', source_prefix)}:{sid}",
            'is_primary': sid in primary,
        })
    if not rows:
        _log("No observations fell on a matched feature.")
        return None

    out_df = pd.DataFrame(rows).dropna(
        subset=['datetime', 'value', 'species', 'reach_id'])
    if out_df.empty:
        return None

    os.makedirs(output_dir, exist_ok=True)
    out_path = os.path.join(output_dir, 'calibration_observations.csv')
    out_df.to_csv(out_path, index=False)
    _log(f"Prepared {len(out_df)} calibration observations "
         f"({out_df['reach_id'].nunique()} features, "
         f"{out_df['species'].nunique()} species) → {out_path}")
    return out_path


def prepare_grqa_calibration_csv(model_config: Dict[str, Any],
                                 output_dir: str,
                                 log=None) -> Optional[str]:
    """Reshape the GRQA observations already extracted by the model-config
    setup into the objective-function CSV format — *no re-download*.

    When the user runs their model-config script, ``Gen_Report`` clips the
    GRQA database (folder *or* "auto" Zenodo download) to the basin and
    writes::

        <dir2save_input_files>/openwq_in/grqa_clipped_data/
            grqa_clipped_observations.csv   (station-based: obs_date, site_id,
                                             model_species, obs_value, unit …)
            grqa_clipped_stations.csv       (site_id, lat_wgs84, lon_wgs84 …)

    Returns the prepared CSV path, or ``None`` when the clipped data is
    absent (caller surfaces a clear "run the model-config setup first"
    message).
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)

    dir2save = model_config.get('dir2save_input_files')
    if not dir2save:
        exe = model_config.get('executable_path', '')
        dir2save = os.path.dirname(os.path.abspath(exe)) if exe else None
    if not dir2save:
        return None

    clipped_dir = os.path.join(dir2save, 'openwq_in', 'grqa_clipped_data')
    obs_csv = os.path.join(clipped_dir, 'grqa_clipped_observations.csv')
    stn_csv = os.path.join(clipped_dir, 'grqa_clipped_stations.csv')
    if not os.path.isfile(obs_csv):
        _log(f"No clipped GRQA observations at {obs_csv}")
        return None

    obs = pd.read_csv(obs_csv)
    if obs.empty:
        _log("Clipped GRQA observations CSV is empty.")
        return None

    # Column aliases (clipped/GRQA names → objective names)
    date_col = 'obs_date' if 'obs_date' in obs.columns else 'datetime'
    spc_col = 'model_species' if 'model_species' in obs.columns else 'species'
    val_col = 'obs_value' if 'obs_value' in obs.columns else 'value'
    unit_col = next((c for c in ('unit', 'units') if c in obs.columns), None)
    lat_col = 'lat_wgs84' if 'lat_wgs84' in obs.columns else 'lat'
    lon_col = 'lon_wgs84' if 'lon_wgs84' in obs.columns else 'lon'

    # Station locations {site_id: (lat, lon)} — from the stations CSV, or
    # derived from the observations as a fallback.
    station_locations: Dict[str, tuple] = {}
    if os.path.isfile(stn_csv):
        st = pd.read_csv(stn_csv)
        s_lat = 'lat_wgs84' if 'lat_wgs84' in st.columns else 'lat'
        s_lon = 'lon_wgs84' if 'lon_wgs84' in st.columns else 'lon'
        for _, r in st.iterrows():
            sid = str(r.get('site_id', ''))
            if sid:
                try:
                    station_locations[sid] = (float(r[s_lat]), float(r[s_lon]))
                except (TypeError, ValueError, KeyError):
                    pass
    if not station_locations and lat_col in obs.columns and lon_col in obs.columns:
        for sid, grp in obs.groupby('site_id'):
            r = grp.iloc[0]
            try:
                station_locations[str(sid)] = (float(r[lat_col]), float(r[lon_col]))
            except (TypeError, ValueError):
                pass

    records = [{
        'site_id': str(r.get('site_id', '')),
        'datetime': r.get(date_col),
        'species': r.get(spc_col),
        'value': r.get(val_col),
        'units': (r.get(unit_col) if unit_col else ''),
    } for _, r in obs.iterrows()]

    return _match_and_write_obs(
        model_config, station_locations, records, output_dir, 'GRQA', _log)


def prepare_user_csv_calibration_csv(model_config: Dict[str, Any],
                                     output_dir: str,
                                     log=None) -> Optional[str]:
    """Reshape the user-provided observation CSV into the objective format.

    Expected user columns (case-insensitive, any order, as documented in the
    model-config template)::

        station_id, lat, lon, parameter, year, month, day, minute, value, units

    Each station is matched to its model feature with the shared
    ``spatial_matching`` helper.  If the CSV is ALREADY in objective format
    (has both ``datetime`` and ``reach_id`` columns) it is returned as-is.
    Returns the prepared CSV path or ``None``.
    """
    import pandas as pd
    _log = log or (lambda *a, **k: None)

    csv_path = model_config.get('user_observation_csv')
    if not csv_path or not os.path.isfile(csv_path):
        _log(f"User observation CSV not found: {csv_path}")
        return None

    df = pd.read_csv(csv_path)
    if df.empty:
        _log("User observation CSV is empty.")
        return None

    cols = {c.lower(): c for c in df.columns}

    # Already in objective format → use as-is (no reshape needed).
    if 'datetime' in cols and 'reach_id' in cols:
        _log("User CSV already in objective format; using as-is.")
        return csv_path

    required = ['station_id', 'lat', 'lon', 'parameter', 'year', 'month',
                'day', 'value']
    missing = [n for n in required if n not in cols]
    if missing:
        _log(f"User CSV missing required columns {missing}; cannot reshape.")
        return None

    def C(name):
        return cols.get(name)

    station_locations: Dict[str, tuple] = {}
    for sid, grp in df.groupby(C('station_id')):
        r = grp.iloc[0]
        try:
            station_locations[str(sid)] = (float(r[C('lat')]), float(r[C('lon')]))
        except (TypeError, ValueError):
            pass

    minute_c = cols.get('minute')
    unit_c = cols.get('units') or cols.get('unit')
    records = []
    for _, r in df.iterrows():
        try:
            y = int(r[C('year')]); mo = int(r[C('month')]); d = int(r[C('day')])
            mins = int(r[minute_c]) if (minute_c and pd.notna(r[minute_c])) else 0
            dt = pd.Timestamp(year=y, month=mo, day=d) + pd.Timedelta(minutes=mins)
        except (TypeError, ValueError):
            continue
        records.append({
            'site_id': str(r[C('station_id')]),
            'datetime': dt.isoformat(sep=' '),
            'species': r[C('parameter')],
            'value': r[C('value')],
            'units': (r[unit_c] if unit_c else ''),
        })

    return _match_and_write_obs(
        model_config, station_locations, records, output_dir, 'USER', _log)


def get_container_config(model_config: Dict[str, Any]) -> Dict[str, Any]:
    """
    Extract container runtime configuration from the model config.

    Values not explicitly set in model_config fall back to sensible defaults
    (Docker runtime, ``docker_openwq`` container name, docker-compose.yml
    auto-derived from the ``containers/`` directory relative to the
    executable path).

    Parameters
    ----------
    model_config : Dict[str, Any]
        Loaded model configuration.

    Returns
    -------
    Dict[str, Any]
        Container config with keys matching calibration_driver expectations.
    """
    # Resolve docker_compose_path.  Needed so ModelRunner parses the SAME
    # host→/code volume mount the container actually uses (otherwise it falls
    # back to a wrong ~→/code guess and the per-eval `cd` into the container
    # fails).  Try, in order:
    #   1. an explicit model-config value;
    #   2. .../openwq/bin/exe → .../openwq/containers/docker-compose.yml
    #      (only works when the executable lives inside the openWQ repo);
    #   3. the openWQ repo's containers/ dir relative to THIS file
    #      (config_integration lives at
    #       <openwq>/supporting_scripts/3_Calibration/calibration_lib/), which
    #      is the robust path when the executable is a host-model binary in a
    #      domain folder (e.g. SUMMA/mizuRoute).
    docker_compose = model_config.get("docker_compose_path", "")
    if not docker_compose:
        exe = model_config.get("executable_path", "")
        if exe:
            _openwq_root = os.path.dirname(os.path.dirname(os.path.abspath(exe)))
            _candidate = os.path.join(_openwq_root, "containers", "docker-compose.yml")
            if os.path.isfile(_candidate):
                docker_compose = _candidate
    if not docker_compose:
        _here = os.path.dirname(os.path.abspath(__file__))
        # calibration_lib → 3_Calibration → supporting_scripts → <openwq>
        _openwq = os.path.dirname(os.path.dirname(os.path.dirname(_here)))
        _candidate = os.path.join(_openwq, "containers", "docker-compose.yml")
        if os.path.isfile(_candidate):
            docker_compose = _candidate

    return {
        "executable_path": model_config.get("executable_path", ""),
        "file_manager_path": model_config.get("file_manager_path", ""),
        "control_file_path": model_config.get("control_file_path", ""),
        "mpi_np": model_config.get("mpi_np", 2),
        "hostmodel": model_config.get("hostmodel", "mizuroute"),
        "hostmodel_label": host_model_label(model_config),
        # SUMMA with internally coupled mizuRoute: TOML passed to SUMMA with -c
        "mizuroute_config_path": model_config.get("mizuroute_config_path", "") or "",
        "container_runtime": model_config.get("container_runtime", "docker"),
        "docker_container_name": model_config.get(
            "docker_container_name", "docker_openwq"
        ),
        "docker_compose_path": docker_compose,
    }


def get_bgc_template_path(model_config: Dict[str, Any]) -> Optional[str]:
    """
    Get the absolute path to the BGC template file.

    Parameters
    ----------
    model_config : Dict[str, Any]
        Loaded model configuration.

    Returns
    -------
    Optional[str]
        Absolute path to the BGC template, or None if not applicable.
    """
    bgc_module = model_config.get("bgc_module_name", "")
    if bgc_module != "NATIVE_BGC_FLEX":
        return None

    template_path = model_config.get(
        "path2selected_NATIVE_BGC_FLEX_framework", ""
    )
    if not template_path:
        return None

    # The path may be relative to the model_config_template.py directory
    if not os.path.isabs(template_path):
        # Try relative to executable dir
        exe_dir = os.path.dirname(
            model_config.get("executable_path", "")
        )
        if exe_dir:
            candidate = os.path.join(exe_dir, template_path)
            if os.path.isfile(candidate):
                return os.path.abspath(candidate)

        # Try relative to Model_Config dir
        this_dir = os.path.dirname(os.path.abspath(__file__))
        model_config_dir = os.path.normpath(
            os.path.join(this_dir, '..', '..', '1_Model_Config')
        )
        candidate = os.path.join(model_config_dir, template_path)
        if os.path.isfile(candidate):
            return os.path.abspath(candidate)

        # HPC bundle ($HPC_BASE/_owq_calib_code, made by the copy step): the
        # support libs sit side by side, config_support_lib next to calibration_lib
        candidate = os.path.join(os.path.dirname(this_dir), template_path)
        if os.path.isfile(candidate):
            return os.path.abspath(candidate)

    if os.path.isfile(template_path):
        return os.path.abspath(template_path)

    logger.warning(f"BGC template not found: {template_path}")
    return None


def get_module_selections(model_config: Dict[str, Any]) -> Dict[str, Any]:
    """
    Summarize which modules are active and their key settings.

    Parameters
    ----------
    model_config : Dict[str, Any]
        Loaded model configuration.

    Returns
    -------
    Dict[str, Any]
        Summary of active modules and their settings.
    """
    bgc_module = model_config.get("bgc_module_name", "NONE")
    td_module = model_config.get("td_module_name", "NONE")
    ts_module = model_config.get("ts_module_name", "NONE")
    le_module = model_config.get("le_module_name", "NONE")
    si_module = model_config.get("si_module_name", "NONE")
    ss_method = model_config.get("ss_method", "none")

    # BGC template basename
    bgc_template = ""
    bgc_path = model_config.get("path2selected_NATIVE_BGC_FLEX_framework", "")
    if bgc_path:
        bgc_template = os.path.basename(bgc_path)

    # Lateral exchange interface count
    le_config = model_config.get("le_module_config", [])
    le_count = len(le_config) if isinstance(le_config, list) else 0

    # Sorption species
    si_species_params = model_config.get("si_species_params", None)
    si_species = []
    if isinstance(si_species_params, dict):
        si_species = list(si_species_params.keys())

    return {
        "bgc_module": bgc_module,
        "bgc_active": bgc_module not in ("NONE", "", None),
        "bgc_template": bgc_template,
        "td_module": td_module,
        "td_active": td_module == "OPENWQ_NATIVE_TD_ADVDISP",
        "ts_module": ts_module,
        "ts_active": ts_module in ("HYPE_MMF", "HYPE_HBVSED"),
        "le_module": le_module,
        "le_active": le_module == "NATIVE_LE_BOUNDMIX",
        "le_interface_count": le_count,
        "si_module": si_module,
        "si_active": si_module in ("FREUNDLICH", "LANGMUIR"),
        "si_species": si_species,
        "ss_method": ss_method,
        "ss_active": ss_method not in ("none", "", None),
    }


def get_ss_species_with_loads(model_config: Dict[str, Any]) -> set:
    """
    Read the generated SS JSON config to find which model species
    actually have source/sink loads.

    The config template already resolved stoichiometric conversions
    (e.g. TN → NO3-N, NH4 → NH4-N) when generating the SS JSON.
    This function simply reads those resolved species names.

    Returns
    -------
    set
        Set of model species names that have SS load entries
        (e.g. {"NH4-N", "NO3-N"}).
    """
    import json as _json

    output_dir = model_config.get("dir2save_input_files", "")
    ss_method = model_config.get("ss_method", "none")
    if not output_dir or ss_method in ("none", "", None):
        return set()

    # Construct SS JSON path (same naming convention as Gen_SS_Driver)
    ss_json_path = os.path.join(
        output_dir, "openwq_in", f"openWQ_SS_{ss_method}.json"
    )
    if not os.path.isfile(ss_json_path):
        logger.debug(f"SS JSON not found: {ss_json_path}")
        return set()

    try:
        with open(ss_json_path, 'r') as f:
            content = f.read()
        # Strip comment lines (// ...)
        json_start = content.find('{')
        if json_start < 0:
            return set()
        data = _json.loads(content[json_start:])
    except Exception as e:
        logger.warning(f"Could not parse SS JSON: {e}")
        return set()

    species = set()
    for key, entry in data.items():
        if isinstance(entry, dict):
            chem = entry.get("CHEMICAL_NAME", "")
            if chem:
                species.add(chem)
    logger.info(f"SS species with loads: {species}")
    return species


def get_species_observation_availability(
    model_config: Dict[str, Any],
) -> Dict[str, Dict[str, Any]]:
    """
    Check which model species have observation data available.

    For GRQA source, scans the local data directory for CSV files matching
    each species.  For user CSV source, reads the file to identify unique
    species.  Returns a dict keyed by model species name with availability
    metadata.

    Parameters
    ----------
    model_config : Dict[str, Any]
        Loaded model configuration (must include ``chemical_species``,
        ``observation_data_source``, and related fields).

    Returns
    -------
    Dict[str, Dict[str, Any]]
        Mapping of model species → ``{"has_obs": bool, "source": str,
        "details": str}``.  Species not in the model are omitted.
    """
    species_list = model_config.get("chemical_species", [])

    # Resolve "all" → actual species list from BGC template
    _is_all = (
        (isinstance(species_list, str) and species_list.lower() == "all")
        or (isinstance(species_list, list) and len(species_list) == 1
            and isinstance(species_list[0], str)
            and species_list[0].lower() == "all")
    )
    if _is_all:
        try:
            # Use the same resolver that model_config_template uses,
            # but pass the fully-resolved BGC template path
            this_dir = os.path.dirname(os.path.abspath(__file__))
            model_config_lib = os.path.normpath(
                os.path.join(this_dir, '..', '..', '1_Model_Config',
                             'config_support_lib')
            )
            if model_config_lib not in sys.path:
                sys.path.insert(0, model_config_lib)
            from Gen_Input_Driver import extract_species_from_bgc

            resolved_bgc_path = get_bgc_template_path(model_config) or ""
            species_list = extract_species_from_bgc(
                bgc_module_name=model_config.get("bgc_module_name", ""),
                path2selected_NATIVE_BGC_FLEX_framework=resolved_bgc_path,
                phreeqc_mobile_species=model_config.get(
                    "phreeqc_mobile_species", None
                ),
            )
        except Exception as exc:
            logger.debug(f"Could not resolve 'all' species: {exc}")
            species_list = []

    if isinstance(species_list, str):
        species_list = [species_list]
    species_list = list(species_list)

    # the template's observation_data_sources list (legacy singular key first),
    # resolved the same way as get_observation_config
    source = get_observation_config(model_config).get("source", "skip")
    result: Dict[str, Dict[str, Any]] = {}

    if source == "skip":
        for sp in species_list:
            result[sp] = {
                "has_obs": False,
                "source": "skip",
                "details": "Observations disabled",
            }
        return result

    # The model-config run wrote the basin-clipped observations of EVERY selected source
    # (observation_data_sources: GRQA, GEMStat, Waterbase, ...) in model-species names: a species has
    # observations when it is in that file. The GRQA-file check below sees only GRQA, which has no major
    # ions (an equilibrium PHREEQC model compares Ca, Mg, S, pH, HCO3 ... with GEMStat / Waterbase data).
    try:
        _d2s = str(model_config.get("dir2save_input_files") or "")
        _clip = os.path.join(_d2s, "openwq_in", "obs_clipped_data", "observations_all_sources.csv")
        if _d2s and os.path.isfile(_clip):
            import pandas as _pd
            _cnt = _pd.read_csv(_clip, usecols=["parameter"])["parameter"].astype(str).value_counts().to_dict()
            if any(sp in _cnt for sp in species_list):
                for sp in species_list:
                    _n = int(_cnt.get(sp, 0))
                    result[sp] = {"has_obs": _n > 0, "source": "observation_data_sources",
                                  "details": (f"{_n} observations in the basin (obs_clipped_data)" if _n
                                              else "no observations in the basin (obs_clipped_data)")}
                return result
    except Exception as exc:
        logger.debug(f"clipped observations not read: {exc}")

    if source == "grqa":
        grqa_path = model_config.get("grqa_local_data_path", "")

        # Import GRQA mapping tables
        try:
            from .observation_data.grqa_extract_stations import (
                GRQA_V14_FILENAME_MAP,
                GRQA_PARAMETERS,
            )
        except ImportError:
            GRQA_V14_FILENAME_MAP = {}
            GRQA_PARAMETERS = {}

        # Build reverse map: model species → GRQA parameter code
        # The species_mapping in model_config (if any) maps
        # GRQA param → model species.
        grqa_to_model = {}
        species_mapping = model_config.get("grqa_species_mapping", {})
        if isinstance(species_mapping, dict) and species_mapping:
            grqa_to_model = species_mapping
        else:
            # Use identity mapping (species name == GRQA param)
            grqa_to_model = {sp: sp for sp in species_list}

        model_to_grqa = {v: k for k, v in grqa_to_model.items()}

        def _resolve_grqa_param(model_species: str) -> str:
            """Try to map a model species name to a GRQA parameter code.

            Handles common naming conventions like NH4-N → NH4,
            PO4-P → PO4, etc.
            """
            # Direct match first
            if model_species in GRQA_PARAMETERS:
                return model_species
            # PHREEQC decoupled components (see BGC_templates/PHREEQC and
            # _MODEL_SPECIES_TO_GRQA in Gen_Report.py)
            _phreeqc_components = {"Nit": "NO3", "Amm": "NH4", "Oxg": "DO", "Doc": "DOC"}
            if model_species in _phreeqc_components:
                return _phreeqc_components[model_species]
            # Strip common suffixes: -N, -P, _N, _P
            for suffix in ('-N', '-P', '_N', '_P'):
                if model_species.endswith(suffix):
                    base = model_species[:-len(suffix)]
                    if base in GRQA_PARAMETERS:
                        return base
            # Case-insensitive search
            lower = model_species.lower()
            for code in GRQA_PARAMETERS:
                if code.lower() == lower:
                    return code
            return model_species

        for sp in species_list:
            grqa_param = model_to_grqa.get(sp)
            # Fall back to fuzzy resolution if no explicit mapping
            # or if the mapped name is not a known GRQA parameter
            if not grqa_param or grqa_param not in GRQA_PARAMETERS:
                grqa_param = _resolve_grqa_param(sp)
            has_obs = False
            details = ""

            # Check if GRQA parameter is known
            if grqa_param in GRQA_PARAMETERS:
                info = GRQA_PARAMETERS[grqa_param]
                details = info.get("name", grqa_param)

                # Check if file exists locally
                if grqa_path and os.path.isdir(grqa_path):
                    candidates = [grqa_param]
                    if grqa_param in GRQA_V14_FILENAME_MAP:
                        candidates.append(GRQA_V14_FILENAME_MAP[grqa_param])
                    for c in candidates:
                        fpath = os.path.join(grqa_path, f"{c}_GRQA.csv")
                        if os.path.isfile(fpath):
                            has_obs = True
                            break
                    if not has_obs:
                        details += " (file not found locally)"
                else:
                    # GRQA path not set but parameter is valid
                    has_obs = True
                    details += " (available in GRQA)"
            else:
                details = "Not available in GRQA"

            result[sp] = {
                "has_obs": has_obs,
                "source": "grqa",
                "details": details,
            }
        return result

    if source in ("user_csv", "csv"):
        csv_path = model_config.get("user_observation_csv", "")
        csv_species: set = set()
        if csv_path and os.path.isfile(csv_path):
            try:
                import csv as csv_mod
                with open(csv_path, "r", encoding="utf-8") as f:
                    reader = csv_mod.DictReader(f)
                    # Find the species/parameter column
                    fieldnames = [n.lower().strip() for n in (reader.fieldnames or [])]
                    sp_col = None
                    for candidate_col in ("parameter", "species", "param"):
                        if candidate_col in fieldnames:
                            # Get original-case column name
                            idx = fieldnames.index(candidate_col)
                            sp_col = (reader.fieldnames or [])[idx]
                            break
                    if sp_col:
                        for row in reader:
                            val = row.get(sp_col, "").strip()
                            if val:
                                csv_species.add(val)
            except Exception as exc:
                logger.warning(f"Could not read user CSV: {exc}")

        for sp in species_list:
            has_obs = sp in csv_species
            details = "Found in observation CSV" if has_obs else "Not in CSV"
            result[sp] = {
                "has_obs": has_obs,
                "source": "user_csv",
                "details": details,
            }
        return result

    # Unknown source
    for sp in species_list:
        result[sp] = {
            "has_obs": False,
            "source": source,
            "details": f"Unknown source: {source}",
        }
    return result


def _read_json_with_comments(path: str):
    """openWQ JSON files may carry '//' comment lines (as the generator writes them)."""
    txt = open(path).read()
    body = "\n".join(l for l in txt.splitlines() if not l.strip().startswith("//"))
    return json.loads(body)


def resolve_model_species(model_config: Dict[str, Any]) -> List[str]:
    """The model's species as a LIST. ``chemical_species`` may be the string
    ``"all"`` (every species of the BGC framework): then read the baseline
    run's ``openWQ_config.json`` initial conditions, else the master's output
    species list. Used by the calibration and scenario reports."""
    cs = model_config.get("chemical_species")
    if isinstance(cs, (list, tuple)) and cs:
        return [str(x) for x in cs]
    base = str(model_config.get("dir2save_input_files") or "")
    if base:
        try:
            cfg = _read_json_with_comments(os.path.join(base, "openwq_in", "openWQ_config.json"))
            for comp in (cfg.get("BIOGEOCHEMISTRY_CONFIGURATION") or {}).values():
                ic = ((comp or {}).get("INITIAL_CONDITIONS") or {}).get("DATA") or {}
                if ic:
                    return [str(k) for k in ic.keys()]
        except Exception:
            pass
        try:
            m = _read_json_with_comments(os.path.join(base, "openWQ_master.json"))
            out = (m.get("OPENWQ_OUTPUT") or {}).get("CHEMICAL_SPECIES")
            if isinstance(out, list) and out:
                return [str(x) for x in out]
        except Exception:
            pass
    return [] if not isinstance(cs, str) or cs.strip().lower() == "all" else [cs]

