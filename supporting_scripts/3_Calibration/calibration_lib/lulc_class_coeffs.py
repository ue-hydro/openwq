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
Per-land-cover-class export-coefficient calibration (ss_method="based_on_lulc").

The based_on_lulc generator computes each unit's annual load as

    load(unit, species) = Σ_class  area(unit, class) × coeff(class, species)

(``lulc_areas_all.csv`` × the export-coefficient table →
``nutrient_loads_detailed.csv``) and then SUMS the classes per unit into the SS
JSON.  The SS JSON therefore carries no class information, so a per-class
coefficient cannot be edited in it afterwards.  It is applied at GENERATION
time instead: each evaluation multiplies the calibrated classes' coefficients
and hands the full table to the generator through the template's own
custom-coefficient setting

    ss_method_copernicus_default_loads_bool = False
    ss_method_copernicus_optional_custom_annual_load_coeffs_per_lulc_class = {...}

which regenerates the loads from the cached ``lulc_areas_all.csv`` (no raster
re-processing).  Works for every LULC source (local ESA-CCI raster, the Earth
Engine rasters and the vector source): the class codes are the ones written to
``lulc_areas_all.csv`` and the coefficient table is resolved exactly as the
generator resolves it.

Enabled by the model-config key ``lulc_class_dependency``:
    False  → no per-class knobs (default)
    True   → one knob per class carrying >= 1 % of the basin's land area OR of
             its default load (classes with a zero coefficient are skipped)
    [codes] → one knob per listed class code
"""

import copy
import logging
import os
from typing import Any, Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)

# Calibration parameter file types that carry a per-class coefficient.
FILE_TYPES = ("ss_copernicus_static", "ss_copernicus_dynamic")

# Automatic class selection (lulc_class_dependency = True).
AUTO_MIN_SHARE = 0.01

_CUSTOM_KEY = "ss_method_copernicus_optional_custom_annual_load_coeffs_per_lulc_class"
_DEFAULT_KEY = "ss_method_copernicus_default_loads_bool"

# ESA-CCI land cover legend (UN-LCCS), for knob descriptions.
_ESACCI_NAMES = {
    0: "No data", 10: "Cropland, rainfed", 11: "Cropland, herbaceous cover",
    12: "Cropland, tree or shrub cover", 20: "Cropland, irrigated or post-flooding",
    30: "Mosaic cropland (>50%) / natural vegetation",
    40: "Mosaic natural vegetation (>50%) / cropland",
    50: "Tree cover, broadleaved, evergreen", 60: "Tree cover, broadleaved, deciduous",
    61: "Tree cover, broadleaved, deciduous, closed",
    62: "Tree cover, broadleaved, deciduous, open",
    70: "Tree cover, needleleaved, evergreen",
    71: "Tree cover, needleleaved, evergreen, closed",
    72: "Tree cover, needleleaved, evergreen, open",
    80: "Tree cover, needleleaved, deciduous",
    81: "Tree cover, needleleaved, deciduous, closed",
    82: "Tree cover, needleleaved, deciduous, open",
    90: "Tree cover, mixed leaf type",
    100: "Mosaic tree and shrub (>50%) / herbaceous cover",
    110: "Mosaic herbaceous cover (>50%) / tree and shrub",
    120: "Shrubland", 121: "Shrubland, evergreen", 122: "Shrubland, deciduous",
    130: "Grassland", 140: "Lichens and mosses", 150: "Sparse vegetation",
    151: "Sparse tree", 152: "Sparse shrub", 153: "Sparse herbaceous cover",
    160: "Tree cover, flooded, fresh or brackish water",
    170: "Tree cover, flooded, saline water",
    180: "Shrub or herbaceous cover, flooded", 190: "Urban areas",
    200: "Bare areas", 201: "Consolidated bare areas",
    202: "Unconsolidated bare areas", 210: "Water bodies",
    220: "Permanent snow and ice",
}


# ─────────────────────────────────────────────────────────────────────────────
#  Helpers
# ─────────────────────────────────────────────────────────────────────────────
def _support_libs(model_config: Dict[str, Any]):
    """(Gen_SS_Driver, Gen_LULC_Sources or None), imported from the same
    config_support_lib the calibration uses to generate the inputs."""
    try:
        from . import config_integration
    except ImportError:  # imported as a plain module
        import config_integration
    config_integration.get_gen_input_driver_module(model_config)  # sets sys.path
    import Gen_SS_Driver
    try:
        import Gen_LULC_Sources
    except Exception:
        Gen_LULC_Sources = None
    return Gen_SS_Driver, Gen_LULC_Sources


def _lulc_sources(model_config: Dict[str, Any], lulc_lib) -> List[str]:
    """The normalized LULC source selection, as Gen_Input_Driver resolves it."""
    sel = model_config.get("lulc_source", model_config.get("lulc_sources", "copernicus"))
    if lulc_lib is None:
        return ["copernicus"]
    try:
        return lulc_lib.normalize_selection(sel)
    except Exception:
        return ["copernicus"]


def _ss_files_dir(model_config: Dict[str, Any]) -> Optional[str]:
    """``<dir2save_input_files>/openwq_in/ss_copernicus_files`` (baseline)."""
    base = model_config.get("dir2save_input_files")
    if not base:
        exe = model_config.get("executable_path", "")
        base = os.path.dirname(os.path.abspath(exe)) if exe else None
    if not base:
        return None
    return os.path.join(str(base), "openwq_in", "ss_copernicus_files")


def _code_names(model_config: Dict[str, Any], lulc_lib, sources) -> Dict[int, str]:
    names = dict(_ESACCI_NAMES)
    if lulc_lib is not None:
        try:
            if lulc_lib.is_engine_selection(sources):
                names = dict(lulc_lib.class_legend(sources))
        except Exception:
            pass
    return names


def _normalize_code(code, lulc_lib, sources) -> int:
    """A user-given class code → the code used in lulc_areas_all.csv (engine
    sources namespace their codes; a small code on a single-source run is that
    source's native code, as in Gen_LULC_Sources.build_load_coefficients)."""
    code = int(code)
    if lulc_lib is None:
        return code
    try:
        if lulc_lib.is_engine_selection(sources):
            eng = lulc_lib.engine_sources(sources)
            if len(eng) == 1 and code < 1_000_000:
                return lulc_lib.namespaced_code(eng[0], code)
    except Exception:
        pass
    return code


# ─────────────────────────────────────────────────────────────────────────────
#  Coefficient table (exactly as the generator resolves it)
# ─────────────────────────────────────────────────────────────────────────────
def effective_coefficients(model_config: Dict[str, Any]) -> Dict[int, Dict[str, float]]:
    """The export-coefficient table {class: {species: kg/ha/yr}} the generator
    uses for this model config (defaults or the user's custom table, per the
    selected LULC source)."""
    gss, lulc_lib = _support_libs(model_config)
    sources = _lulc_sources(model_config, lulc_lib)
    observed = None
    ss_dir = _ss_files_dir(model_config)
    if ss_dir:
        areas = os.path.join(ss_dir, "lulc_areas_all.csv")
        if os.path.isfile(areas):
            try:
                import pandas as pd
                observed = set(int(c) for c in
                               pd.read_csv(areas, usecols=["LC_Class"])["LC_Class"].unique())
            except Exception:
                observed = None
    custom = model_config.get(_CUSTOM_KEY) or None
    table = gss._resolve_lulc_coefficients(
        sources, bool(model_config.get(_DEFAULT_KEY, True)), custom,
        observed_classes=observed)
    return {int(k): dict(v) for k, v in table.items()}


def class_shares(model_config: Dict[str, Any]):
    """Per-class land area and default load in the basin, from the baseline
    ``nutrient_loads_detailed.csv`` (written by the model-config run).

    Returns a DataFrame [LC_Class, area_ha, area_share, load_kg_yr, load_share]
    or None when the file is missing.  Load = sum over the species the model
    simulates; years are averaged."""
    import pandas as pd
    ss_dir = _ss_files_dir(model_config)
    path = os.path.join(ss_dir, "nutrient_loads_detailed.csv") if ss_dir else None
    if not path or not os.path.isfile(path):
        return None
    gss, _ = _support_libs(model_config)
    chem = model_config.get("chemical_species") or []
    if isinstance(chem, str):
        chem = [chem]
    df = pd.read_csv(path)
    id_col = df.columns[0]
    n_years = max(df["Year"].nunique(), 1)
    area = (df.drop_duplicates([id_col, "Year", "LC_Class"])
              .groupby("LC_Class")["Area_ha"].sum() / n_years)
    simulated = [n for n in df["Nutrient"].unique()
                 if gss._model_name_for_load(n, chem) is not None]
    load = (df[df["Nutrient"].isin(simulated)]
              .groupby("LC_Class")["Load_kg_yr"].sum() / n_years)
    out = pd.DataFrame({"area_ha": area}).join(
        pd.DataFrame({"load_kg_yr": load}), how="left").fillna(0.0)
    out["area_share"] = out["area_ha"] / max(out["area_ha"].sum(), 1e-30)
    out["load_share"] = out["load_kg_yr"] / max(out["load_kg_yr"].sum(), 1e-30)
    out.index = out.index.astype(int)
    return out.reset_index().rename(columns={"index": "LC_Class"})


# ─────────────────────────────────────────────────────────────────────────────
#  Calibration knobs
# ─────────────────────────────────────────────────────────────────────────────
def build_class_params(model_config: Dict[str, Any],
                       ss_load_species=None,
                       make_param=None) -> List[Dict]:
    """Per-class coefficient knobs for ``lulc_class_dependency`` (see the module
    docstring).  ``make_param`` is extract_parameters.make_ss_copernicus_param."""
    spec = model_config.get("lulc_class_dependency", False)
    if spec is None or spec is False:
        return []
    if str(model_config.get("ss_method", "")).lower() != "based_on_lulc":
        logger.warning("lulc_class_dependency is set but ss_method is not "
                       "'based_on_lulc' — no per-class knobs.")
        return []

    gss, lulc_lib = _support_libs(model_config)
    sources = _lulc_sources(model_config, lulc_lib)
    names = _code_names(model_config, lulc_lib, sources)
    table = effective_coefficients(model_config)
    shares = class_shares(model_config)
    share_of = {}
    if shares is not None:
        share_of = {int(r.LC_Class): (float(r.area_share), float(r.load_share))
                    for r in shares.itertuples()}

    if spec is True or str(spec).lower() == "true":
        if shares is None:
            logger.warning(
                "lulc_class_dependency=True needs the class areas of the baseline "
                "(nutrient_loads_detailed.csv): run the model-config script first. "
                "No per-class knobs.")
            return []
        codes = [c for c, (a, l) in share_of.items()
                 if any(v > 0 for v in table.get(c, {}).values())
                 and (a >= AUTO_MIN_SHARE or l >= AUTO_MIN_SHARE)]
    else:
        raw = spec if isinstance(spec, (list, tuple, set)) else [spec]
        codes = []
        for c in raw:
            try:
                codes.append(_normalize_code(c, lulc_lib, sources))
            except (TypeError, ValueError):
                logger.warning(f"lulc_class_dependency: ignoring class '{c}'")
        for c in codes:
            if c not in table:
                logger.warning(f"lulc_class_dependency: class {c} has no export "
                               "coefficient in the table — knob has no effect.")
            if share_of and c not in share_of:
                logger.warning(f"lulc_class_dependency: class {c} is not present "
                               "in this basin — knob has no effect.")
    # largest default load first (the order the report lists them)
    codes = sorted(set(codes), key=lambda c: -share_of.get(c, (0.0, 0.0))[1])

    per_species = bool(model_config.get("species_dependency", True))
    chem = model_config.get("chemical_species") or []
    if isinstance(chem, str):
        chem = [chem]
    dynamic = str(model_config.get("lulc_loads", "static")).lower() == "dynamic"

    params = []
    for c in codes:
        a, l = share_of.get(c, (float("nan"), float("nan")))
        label = names.get(c, f"class {c}")
        native = c % 1_000_000
        if per_species:
            sp_list = sorted({gss._model_name_for_load(s, chem)
                              for s, v in table.get(c, {}).items()
                              if v > 0 and gss._model_name_for_load(s, chem)})
            if ss_load_species:
                sp_list = [s for s in sp_list if s in set(ss_load_species)]
        else:
            sp_list = ["all"]
        for sp in sp_list:
            sp_clean = str(sp).replace("-", "_").replace(" ", "_")
            p = make_param(
                f"SS_COP_class{native}_{sp_clean}", lulc_class=int(c), species=sp,
                initial=1.0, bounds=(0.001, 10.0), dynamic=dynamic,
                description=(f"Export-coefficient multiplier, land-cover class "
                             f"{native} ({label}; {a:.1%} of the area, {l:.1%} "
                             f"of the default load)"))
            params.append(p)
    return params


# ─────────────────────────────────────────────────────────────────────────────
#  Generation-time application
# ─────────────────────────────────────────────────────────────────────────────
def _class_items(parameters, values) -> List[Tuple[Dict, float]]:
    items = []
    if not parameters or values is None:
        return items
    for i, p in enumerate(parameters):
        if p.get("file_type") not in FILE_TYPES:
            continue
        try:
            items.append((p, float(values[i])))
        except (TypeError, ValueError, IndexError):
            continue
    return items


def coefficient_table(model_config: Dict[str, Any],
                      items: List[Tuple[Dict, float]],
                      base: Optional[Dict[int, Dict[str, float]]] = None
                      ) -> Dict[int, Dict[str, float]]:
    """The full coefficient table with the calibrated classes applied.

    Each item is (parameter, value).  ``path`` = {"lulc_class", "species",
    "mode"}: mode "multiplier" scales the class's base coefficient(s), mode
    "absolute" (or units "kg/ha/yr" without a mode) sets them in kg/ha/yr.
    species "all" acts on every species of the class; otherwise on the table
    species that load the named model species."""
    gss, _ = _support_libs(model_config)
    chem = model_config.get("chemical_species") or []
    if isinstance(chem, str):
        chem = [chem]
    base = base if base is not None else effective_coefficients(model_config)
    table = copy.deepcopy(base)
    for p, v in items:
        path = p.get("path") or {}
        try:
            code = int(path.get("lulc_class"))
        except (TypeError, ValueError):
            continue
        if code not in table:
            logger.warning(f"{p.get('name')}: class {code} not in the coefficient "
                           "table — skipped.")
            continue
        sp = str(path.get("species", "all"))
        mode = path.get("mode") or ("absolute" if p.get("units") == "kg/ha/yr"
                                    else "multiplier")
        for load_sp in list(table[code]):
            if sp != "all" and load_sp != sp and gss._model_name_for_load(load_sp, chem) != sp:
                continue
            table[code][load_sp] = (base[code][load_sp] * v if mode == "multiplier"
                                    else float(v))
    return table


def eval_overrides(model_config: Dict[str, Any], parameters, values,
                   base: Optional[Dict[int, Dict[str, float]]] = None) -> Dict[str, Any]:
    """Model-config overrides that bake this evaluation's per-class
    coefficients into the generator ({} when there are no per-class knobs)."""
    items = _class_items(parameters, values)
    if not items:
        return {}
    table = coefficient_table(model_config, items, base=base)
    return {_DEFAULT_KEY: False, _CUSTOM_KEY: table}


def config_lines(model_config: Dict[str, Any], parameter_definitions,
                 best_params: Dict[str, float]) -> List[str]:
    """Lines for the calibrated model config (calibrated_config.py)."""
    defs = [p for p in (parameter_definitions or [])
            if p.get("file_type") in FILE_TYPES and p.get("name") in best_params]
    if not defs:
        return []
    items = [(p, float(best_params[p["name"]])) for p in defs]
    table = coefficient_table(model_config, items)
    body = ",\n".join(f"    {k}: {{" + ", ".join(f"{s!r}: {float(v)!r}"
                                                  for s, v in table[k].items()) + "}"
                      for k in sorted(table))
    return [f"{_DEFAULT_KEY} = False",
            f"{_CUSTOM_KEY} = {{\n{body}\n}}"]
