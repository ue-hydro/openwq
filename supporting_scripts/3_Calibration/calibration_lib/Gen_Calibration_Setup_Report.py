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
Calibration Setup Report
=========================

Provides two report generators:

1. ``generate_setup_report()`` — static HTML report (used by the generated
   calibration script after the user has finalised settings).

2. ``generate_interactive_setup()`` — **interactive** HTML report where all
   calibration options are presented as form elements (dropdowns, editable
   tables, checkboxes).  The user adjusts settings in the browser and then
   downloads a ready-to-run Python calibration script.
"""

import os
import json
import inspect
import html as html_lib
import logging
from datetime import datetime
from typing import List, Dict, Any, Optional

from . import report_helpers as rh
from . import config_integration as _ci


def _caller_template_stem(default="calibration"):
    """Basename (no extension) of the *calibration template* that called
    into this module — used to name the setup + results reports after it.

    Walks the stack outward and returns the first frame whose file lives
    OUTSIDE this calibration_lib package (i.e. the user's
    ``calibration_config_template*.py``).  Falls back to ``default``."""
    try:
        _here = os.path.dirname(os.path.abspath(__file__))
        for fr in inspect.stack()[1:]:
            fn = fr.filename or ""
            if not fn or fn.startswith("<"):
                continue
            if os.path.dirname(os.path.abspath(fn)) == _here:
                continue
            stem = os.path.splitext(os.path.basename(fn))[0]
            if stem:
                return stem
    except Exception:
        pass
    return default


def _true_case_path(p):
    """Return *p* with every component in its TRUE on-disk case.

    macOS filesystems are case-insensitive: a path typed with the wrong case
    (e.g. ``model_config_template_mizuRoute_...py`` for a file actually named
    ``..._MIZUROUTE_...py``) opens fine locally, but once baked into the
    report's HPC snippets / generated run script and rsync'd to a
    case-SENSITIVE cluster (Linux), only the real name exists — so the deploy
    fails with "No such file or directory".  Canonicalising here makes every
    baked path HPC-safe.  Returns *p* unchanged when it can't be resolved.
    """
    try:
        if not p or not os.path.exists(p):
            return p
        parts = os.path.normpath(os.path.abspath(p)).split(os.sep)
        out = os.sep
        for comp in parts[1:]:
            if not comp:
                continue
            try:
                entries = os.listdir(out)
            except Exception:
                return p
            if comp in entries:                      # exact-case match
                out = os.path.join(out, comp)
                continue
            ci = [e for e in entries if e.lower() == comp.lower()]
            if len(ci) == 1:                         # unique case-insensitive match
                out = os.path.join(out, ci[0])
            else:
                return p
        return out
    except Exception:
        return p

logger = logging.getLogger(__name__)


def generate_setup_report(
    output_dir: str,
    model_config: Dict[str, Any],
    calibration_parameters: List[Dict],
    calibration_settings: Dict[str, Any],
    observation_config: Dict[str, Any],
    container_config: Dict[str, Any],
) -> Optional[str]:
    """
    Generate the calibration setup HTML report.

    Parameters
    ----------
    output_dir : str
        Directory where the report HTML file will be saved.
    model_config : Dict
        Loaded model configuration variables.
    calibration_parameters : List[Dict]
        Final list of calibration parameters (auto-extracted + overrides + additional).
    calibration_settings : Dict
        Calibration settings (algorithm, max_evaluations, objective_function, etc.).
    observation_config : Dict
        Observation data configuration (source, paths, species, etc.).
    container_config : Dict
        Container runtime config (executable path, file manager, mpi_np, etc.).

    Returns
    -------
    Optional[str]
        Path to the generated HTML report, or None on failure.
    """
    try:
        os.makedirs(output_dir, exist_ok=True)
        report_path = os.path.join(output_dir, "calibration_setup_report.html")

        H = []  # HTML content accumulator

        # ── Head ──
        H.append(rh.build_html_head("OpenWQ Calibration Setup Report"))
        H.append("<body>")
        H.append('<div class="layout">')

        # ── Sidebar ──
        nav_items = [
            {"id": "summary", "label": "Summary"},
            {"id": "parameters", "label": "Calibration Parameters"},
            {"id": "settings", "label": "Settings"},
            {"id": "model-config", "label": "Model Configuration"},
            {"id": "observations", "label": "Observations"},
            {"id": "output-config", "label": "Output Configuration"},
            {"id": "run-commands", "label": "Run Commands"},
        ]
        H.append(rh.build_sidebar(nav_items, logo_text="OpenWQ Calibration"))

        H.append('<div class="main">')

        # ── Header ──
        project_name = model_config.get("project_name", "Calibration")
        authors = model_config.get("authors", "")
        date_str = model_config.get("date", datetime.now().strftime("%B %Y"))

        meta_items = [
            f"Authors: {authors}" if authors else "",
            f"Date: {date_str}",
            f"Algorithm: {calibration_settings.get('algorithm', 'DDS')}",
            f"Parameters: {len(calibration_parameters)}",
        ]
        meta_items = [m for m in meta_items if m]

        H.append(rh.build_header(
            title=project_name,
            subtitle="Calibration Setup Report",
            meta_items=meta_items,
            badge_text="SETUP",
            badge_class="badge-accent"
        ))

        H.append('<div class="container">')

        # ── Section: Summary ──
        H.append(_build_summary_section(
            calibration_parameters, calibration_settings, model_config
        ))

        # ── Section: Calibration Parameters ──
        H.append(_build_parameters_section(calibration_parameters))

        # ── Section: Calibration Settings ──
        H.append(_build_settings_section(calibration_settings))

        # ── Section: Model Configuration ──
        H.append(_build_model_config_section(model_config))

        # ── Section: Observation Data ──
        H.append(_build_observations_section(observation_config))

        # ── Section: Output Configuration (last, after Observation Data) ──
        H.append(_build_output_config_section(model_config))

        # ── Section: Run Commands ──
        H.append(_build_run_commands_section(
            model_config, container_config, calibration_settings
        ))

        H.append('</div>')  # container
        H.append(rh.build_footer())
        H.append('</div>')  # main
        H.append('</div>')  # layout

        H.append(rh.build_theme_toggle_js())
        H.append("</body></html>")

        # Write report
        with open(report_path, 'w', encoding='utf-8') as f:
            f.write("\n".join(H))

        logger.info(f"Setup report saved to: {report_path}")
        return report_path

    except Exception as e:
        logger.error(f"Failed to generate setup report: {e}")
        import traceback
        logger.debug(traceback.format_exc())
        return None


# =========================================================================
# Section Builders
# =========================================================================

def _build_summary_section(
    parameters: List[Dict],
    settings: Dict[str, Any],
    model_config: Dict[str, Any]
) -> str:
    """Build the summary KPI section."""

    # Count parameter sources
    auto_count = sum(1 for p in parameters if p.get("source", "").startswith("auto"))
    user_count = len(parameters) - auto_count

    # Count BGC vs other parameters
    bgc_count = sum(1 for p in parameters if p.get("file_type") == "bgc_json")
    other_count = len(parameters) - bgc_count

    kpis = [
        {"icon": "\U0001f4ca", "value": str(len(parameters)), "label": "Parameters"},
        {"icon": "\U0001f3af", "value": settings.get("algorithm", "DDS"), "label": "Algorithm"},
        {"icon": "\U0001f504", "value": str(settings.get("max_evaluations", 500)), "label": "Max Evaluations"},
        {"icon": "\U0001f4cf", "value": settings.get("objective_function", "KGE"), "label": "Objective"},
    ]

    kpi_html = rh.build_kpi_grid(kpis)

    # Info boxes
    info_parts = []
    if bgc_count > 0:
        info_parts.append(f"{bgc_count} BGC reaction rate parameters")
    if other_count > 0:
        info_parts.append(f"{other_count} non-BGC parameters (transport, SS, etc.)")
    if auto_count > 0:
        info_parts.append(f"{auto_count} auto-extracted from template")
    if user_count > 0:
        info_parts.append(f"{user_count} user-defined")

    info_html = rh.build_highlight_box(
        "<strong>Parameter breakdown:</strong> " + " &bull; ".join(info_parts),
        "info"
    )

    # Sensitivity analysis info
    sa_html = ""
    if settings.get("run_sensitivity_first", False):
        sa_method = settings.get("sensitivity_method", "morris").upper()
        sa_html = rh.build_highlight_box(
            f"<strong>Sensitivity analysis</strong> ({sa_method}) will run "
            f"before calibration to identify influential parameters.",
            "warning"
        )

    bgc_name = model_config.get("bgc_module_name", "")
    bgc_template = os.path.basename(
        model_config.get("path2selected_NATIVE_BGC_FLEX_framework", "")
    )

    model_info = rh.build_highlight_box(
        f"<strong>Model:</strong> {_ci.host_model_label(model_config)} "
        f"&bull; <strong>BGC:</strong> {bgc_name} "
        + (f"(<code>{bgc_template}</code>)" if bgc_template else ""),
        "success"
    )

    return f"""
<div class="section" id="summary">
    <h2>Summary</h2>
    {kpi_html}
    {info_html}
    {model_info}
    {sa_html}
</div>
"""


def _build_parameters_section(parameters: List[Dict]) -> str:
    """Build the calibration parameters table section."""

    if not parameters:
        return """
<div class="section" id="parameters">
    <h2>Calibration Parameters</h2>
    <div class="card"><p>No calibration parameters defined.</p></div>
</div>
"""

    # Format functions
    def fmt_num(v):
        if isinstance(v, (int, float)):
            if abs(v) < 0.01 or abs(v) >= 10000:
                return f"{v:.4g}"
            return f"{v:.4f}"
        return str(v)

    def fmt_bounds(v):
        if isinstance(v, (list, tuple)) and len(v) == 2:
            return f"[{fmt_num(v[0])}, {fmt_num(v[1])}]"
        return str(v)

    def fmt_source(v):
        v = str(v)
        if "regionalize" in v.lower():
            return ('<span class="badge" style="background:#7c3aed;color:#fff;">'
                    'regionalized</span>')
        if "auto" in v.lower():
            return '<span class="badge badge-secondary">auto</span>'
        return '<span class="badge badge-primary">user</span>'

    columns = [
        {"key": "name", "label": "Parameter", "align": "left"},
        {"key": "initial", "label": "Initial", "align": "right",
         "format": fmt_num},
        {"key": "bounds", "label": "Bounds", "align": "right",
         "format": fmt_bounds},
        {"key": "transform", "label": "Transform", "align": "left"},
        {"key": "units", "label": "Units", "align": "left"},
        {"key": "description", "label": "Description", "align": "left"},
        {"key": "source", "label": "Source", "align": "left",
         "format": fmt_source},
    ]

    table_html = rh.build_param_table(parameters, columns, table_id="param-table")

    # Group by file_type for summary
    type_counts = {}
    for p in parameters:
        ft = p.get("file_type", "unknown")
        type_counts[ft] = type_counts.get(ft, 0) + 1

    type_summary = " &bull; ".join(
        f"{ft}: {count}" for ft, count in sorted(type_counts.items())
    )

    # Regionalization summary (ML Layer 1): group the sub-params by their parent
    # physical parameter so the report shows WHAT is regionalized and HOW.
    reg_groups: Dict[str, Dict] = {}
    for p in parameters:
        if p.get("file_type") in ("bgc_regionalize", "sorption_regionalize"):
            g = p.get("regionalize_of") or p.get("regionalize_group", "?")
            spec = p.get("regionalize_spec", {}) or {}
            entry = reg_groups.setdefault(g, {
                "rung": spec.get("rung", "?"),
                "attr": (spec.get("attribute")
                         or ", ".join(spec.get("attributes", []) or [])),
                "keys": []})
            entry["keys"].append(p.get("subparam_key"))
    reg_html = ""
    if reg_groups:
        items = "".join(
            f"<li><code>{g}</code> — {d['rung']}"
            + (f" by <em>{d['attr']}</em>" if d['attr'] else "")
            + f" ({len(d['keys'])}: {', '.join(map(str, d['keys']))})</li>"
            for g, d in reg_groups.items())
        reg_html = (
            '<div class="card" style="border-left:3px solid #7c3aed;'
            'margin-bottom:1rem;">'
            '<p style="margin:0 0 .4rem;">'
            '<span class="badge" style="background:#7c3aed;color:#fff;">ML</span> '
            '<strong>Regionalized parameters</strong> — calibrated as a '
            'low-dimensional attribute&rarr;parameter mapping (expanded to a '
            'per-cell field each evaluation), so the number of calibrated '
            'values is independent of the number of cells:</p>'
            f'<ul style="margin:.2rem 0 0 1.2rem;">{items}</ul></div>')

    return f"""
<div class="section" id="parameters">
    <h2>Calibration Parameters ({len(parameters)})</h2>
    <p style="color:var(--text2);margin-bottom:1rem;">
        Parameter types: {type_summary}
    </p>
    {reg_html}
    {table_html}
</div>
"""


def _early_stop_label(settings: Dict[str, Any]) -> str:
    """Human label for the DDS early-stop ("patience") setting."""
    _p = settings.get("early_stop_patience")
    if _p:
        return (f"ON &mdash; stop after {_p} consecutive evaluations without "
                f"improvement (sequential DDS only)")
    return "OFF &mdash; runs the full Max Evaluations budget"


def _build_settings_section(settings: Dict[str, Any]) -> str:
    """Build the calibration settings section."""

    # Main settings card
    rows = [
        ("Algorithm", settings.get("algorithm", "DDS")),
        ("Max Evaluations", str(settings.get("max_evaluations", 500))),
        ("Objective Function", settings.get("objective_function", "KGE")),
        ("Temporal Resolution", settings.get("temporal_resolution", "native")),
        ("Aggregation Method", settings.get("aggregation_method", "mean")),
        ("Combine stations", settings.get("station_aggregation", "pooled")),
        ("KGE bias as a shift", ", ".join(settings.get("shift_bias_species") or []) or "none"),
        ("Random Seed", str(settings.get("random_seed", "None"))),
        ("Early stop (DDS patience)", _early_stop_label(settings)),
        ("Convergence stop (PDDS)",
         (f"ON &mdash; best improves by less than {settings.get('convergence_tol')} over "
          f"{settings.get('convergence_window') or '2 x parallel runs'} evaluations"
          if settings.get("convergence_tol") else "OFF &mdash; runs the full budget")),
    ]

    settings_rows = "".join(
        f"<tr><td><strong>{k}</strong></td><td>{v}</td></tr>"
        for k, v in rows
    )

    # Target species
    targets = settings.get("calibration_targets", {})
    species = targets.get("species", [])
    reaches = targets.get("reach_ids", "all")
    compartments = targets.get("compartments", [])

    species_str = ", ".join(species) if isinstance(species, list) else str(species)
    comp_str = ", ".join(compartments) if isinstance(compartments, list) else str(compartments)

    # Weights
    weights = settings.get("objective_weights", {})
    weights_str = ", ".join(
        f"{k}: {v}" for k, v in weights.items()
    ) if weights else "Equal"

    target_rows = f"""
    <tr><td><strong>Target Species</strong></td><td>{html_lib.escape(species_str)}</td></tr>
    <tr><td><strong>Target Reaches</strong></td><td>{reaches}</td></tr>
    <tr><td><strong>Compartments</strong></td><td>{html_lib.escape(comp_str)}</td></tr>
    <tr><td><strong>Objective Weights</strong></td><td>{html_lib.escape(weights_str)}</td></tr>
    """

    # Sensitivity analysis settings
    sa_html = ""
    if settings.get("run_sensitivity_first", False):
        sa_method = settings.get("sensitivity_method", "morris")
        sa_rows = [
            ("Method", sa_method.upper()),
        ]
        if sa_method == "morris":
            sa_rows.append(("Trajectories", str(settings.get("sensitivity_morris_trajectories", 10))))
            sa_rows.append(("Levels", str(settings.get("sensitivity_morris_levels", 4))))
        elif sa_method == "sobol":
            sa_rows.append(("Samples", str(settings.get("sensitivity_sobol_samples", 1024))))
        sa_rows.append(("Threshold", str(settings.get("sensitivity_threshold", 0.1))))

        sa_table_rows = "".join(
            f"<tr><td><strong>{k}</strong></td><td>{v}</td></tr>"
            for k, v in sa_rows
        )

        sa_html = f"""
        <div class="card secondary">
            <h3>Sensitivity Analysis</h3>
            <table class="param-table" style="max-width:400px;">
                <tbody>{sa_table_rows}</tbody>
            </table>
        </div>
        """

    return f"""
<div class="section" id="settings">
    <h2>Calibration Settings</h2>
    <div class="card primary">
        <h3>Optimization</h3>
        <table class="param-table" style="max-width:500px;">
            <tbody>{settings_rows}</tbody>
        </table>
    </div>
    <div class="card primary">
        <h3>Calibration Targets</h3>
        <table class="param-table" style="max-width:500px;">
            <tbody>{target_rows}</tbody>
        </table>
    </div>
    {sa_html}
</div>
"""


def _tpl_open_button(path: str) -> str:
    """A small 'Open' button for a config-template callout. On click it tries to
    open the file in a new tab (file://) and copies the absolute path to the
    clipboard (see window.owqOpenTemplate). Safe to embed in any callout."""
    if not path:
        return ""
    p = path.replace("\\", "\\\\").replace("'", "\\'").replace('"', "&quot;")
    return (
        '<button type="button" onclick="owqOpenTemplate(\'' + p + '\', this)" '
        'style="margin-top:.55rem;display:inline-block;cursor:pointer;'
        'font:700 .72rem/1 ui-monospace,SFMono-Regular,Menlo,monospace;'
        'letter-spacing:.04em;text-transform:uppercase;padding:.36rem .8rem;'
        'border-radius:6px;border:1px solid var(--accent,#ff8c42);'
        'background:var(--accent,#ff8c42);color:#fff;">&#128194; Open</button>')


def _build_chain_overview_banner(chain_models, model_chain_paths):
    """Prominent Overview banner that makes the CHAINED (multi-host-model)
    nature obvious up front: the ordered model flow (e.g. SUMMA -> mizuRoute),
    each model's role (upstream vs the validated target), and its config
    template with an Open button. Returns '' for a single-model calibration
    (chain_models None or of length 1) so single-model reports are unchanged."""
    if not chain_models or len(chain_models) <= 1:
        return ""
    import html as _hl
    paths = list(model_chain_paths or [])
    n = len(chain_models)
    flow = ' &nbsp;&rarr;&nbsp; '.join(
        '<strong>' + _hl.escape(str(cm.get("hostmodel_label") or cm.get("hostmodel")
                                    or cm.get("label") or ("m%d" % i))) + '</strong>'
        for i, cm in enumerate(chain_models))
    cards = []
    for i, cm in enumerate(chain_models):
        lbl = _hl.escape(str(cm.get('label', 'Model %d' % (i + 1))))
        is_tgt = cm.get('is_target', i == n - 1)
        role = (
            '<span style="background:#0a7d33;color:#fff;border-radius:4px;'
            'padding:1px 7px;font-size:.72rem;font-weight:700">&#127919; CALIBRATION '
            'TARGET &mdash; scored vs observations</span>') if is_tgt else (
            '<span style="color:var(--muted);font-size:.75rem">upstream &mdash; feeds '
            'the next model via the coupled flux (EWF)</span>')
        p = paths[i] if i < len(paths) else ''
        p_row = ('<div style="font-size:.78rem;color:var(--muted);word-break:break-all;'
                 'margin-top:.25rem">config template: <code>' + _hl.escape(p) +
                 '</code></div>') if p else ''
        btn = ('<div style="margin-top:.35rem">' + _tpl_open_button(p) + '</div>') if p else ''
        arrow = ('<div style="text-align:center;color:var(--primary);font-size:1.3rem;'
                 'line-height:1;margin:.15rem 0">&darr;</div>') if i < n - 1 else ''
        cards.append(
            '<div style="border:1px solid var(--border);border-radius:8px;'
            'padding:.55rem .8rem;background:var(--surface)">'
            '<div style="font-weight:700"><code>m' + str(i) + ':</code> ' + lbl +
            ' &nbsp; ' + role + '</div>' + p_row + btn + '</div>' + arrow)
    return (
        '<div style="border:1px solid var(--primary);border-left:5px solid var(--primary);'
        'border-radius:10px;background:rgba(59,117,175,.06);padding:.9rem 1.1rem;'
        'margin:.2rem 0 1.1rem">'
        '<div style="font-weight:800;font-size:.8rem;letter-spacing:.03em;'
        'text-transform:uppercase;color:var(--primary);margin-bottom:.15rem">'
        '&#9939; Chained calibration</div>'
        '<div style="font-size:1.05rem;margin-bottom:.2rem">' + flow + '</div>'
        '<div style="font-size:.85rem;color:var(--muted);margin-bottom:.7rem">' +
        str(n) + ' host models run in sequence per evaluation &mdash; each upstream '
        'model feeds the next through the coupled flux (EWF); only the final model '
        'is scored against observations.</div>' + ''.join(cards) + '</div>')


def _build_model_config_section(
    model_config: Dict[str, Any],
    species_obs_availability: Optional[Dict[str, Dict[str, Any]]] = None,
    config_template_path: Optional[str] = None,
) -> str:
    """Build the model configuration summary section.

    When ``config_template_path`` is given, a prominent "Based on config
    template" callout is rendered right under the section heading (before the
    Module Summary) — used by the calibration results report.
    """

    bgc = model_config.get("bgc_module_name", "N/A")
    td = model_config.get("td_module_name", "N/A")
    le = model_config.get("le_module_name", "N/A")
    ts = model_config.get("ts_module_name", "N/A")
    si = model_config.get("si_module_name", "N/A")
    ss = model_config.get("ss_method", "N/A")
    solver = model_config.get("solver", "N/A")
    hostmodel = _ci.host_model_label(model_config) or "N/A"

    species = model_config.get("chemical_species", [])
    if isinstance(species, list):
        species_str = ", ".join(species)
    else:
        species_str = str(species)

    def _module_badge(name):
        if name in ("NONE", "none", "N/A", ""):
            return f'<span class="badge badge-none">{name}</span>'
        return f'<span class="badge badge-secondary">{name}</span>'

    bgc_template = os.path.basename(
        model_config.get("path2selected_NATIVE_BGC_FLEX_framework", "")
    )

    rows = [
        ("Host Model", hostmodel),
        ("Solver", solver),
        ("BGC Module", f"{_module_badge(bgc)}" + (f" &mdash; <code>{bgc_template}</code>" if bgc_template else "")),
        ("Transport Dissolved", _module_badge(td)),
        ("Lateral Exchange", _module_badge(le)),
        ("Sediment Transport", _module_badge(ts)),
        ("Sorption Isotherm", _module_badge(si)),
        ("Source/Sink Method", _module_badge(ss)),
    ]

    # Source/Sink climate detail — mirrors the model-config report's
    # "Source/Sink Setup" card.  For the Copernicus seasonal/dynamic methods,
    # spell out HOW annual loads are distributed across months and WHERE the
    # climate that scales them comes from: hand-typed fixed monthly values vs a
    # NetCDF/CSV time series (adjusted at every time step).  All openWQ-level, so
    # this is host-model-independent.  Defensive .get() means older configs that
    # lack these keys simply omit the extra rows.
    if str(ss).lower() == "based_on_lulc":
        _lulc_loads = str(model_config.get("lulc_loads", "static")).lower()
        _shape = str(model_config.get("lulc_loads_dynamic_shape", "uniform")).lower()
        _climate_dep = bool(model_config.get("climate_dependency", False))
        # Single source: prefer the singular `lulc_source`; tolerate a legacy
        # `lulc_sources` list (show its first entry).
        _lulc_src = model_config.get("lulc_source",
                                     model_config.get("lulc_sources", "copernicus"))
        if isinstance(_lulc_src, (list, tuple)):
            _lulc_src = (str(_lulc_src[0]) if _lulc_src else "copernicus")
        rows.append(("&#8627; LULC source", _module_badge(_lulc_src)))
        rows.append(("&#8627; LULC loads", _module_badge(_lulc_loads)))
        if _lulc_loads == "dynamic":
            rows.append(("&#8627; Within-year shape", _module_badge(_shape)))
        rows.append(("&#8627; Species dependency",
                     _module_badge("per species"
                                   if model_config.get("species_dependency", True)
                                   else "shared (all species)")))
        # the generator applies the climate weighting to dynamic loads only
        _uses_climate = _climate_dep and _lulc_loads == "dynamic"
        if _climate_dep and not _uses_climate:
            rows.append(("&#8627; Climate dependency",
                         _module_badge("ignored")
                         + " &mdash; static loads are never climate weighted; "
                           "set lulc_loads = \"dynamic\" to use it"))
        if _uses_climate:
            _cdt = model_config.get("ss_climate_data_type", "fixed_parameters")
            _cdt_label = ("time series &mdash; adjusted every time step"
                          if _cdt == "time_series"
                          else "fixed hand-typed monthly values")
            rows.append(("&#8627; Climate data type",
                         _module_badge(_cdt) + f" &mdash; {_cdt_label}"))
            if _cdt == "time_series":
                # How often the climate re-scales the SS load = how many SS
                # entries get written (and thus file size + solver cost).  Spell
                # it out: "daily" balloons the SS ~30x vs "monthly".
                _res = model_config.get(
                    "ss_climate_data_source_adjusting_resolution")
                if _res:
                    _res_map = {
                        "monthly": "one SS load entry per month",
                        "daily": "one SS load entry per day (large file)",
                        "hourly": "one SS load entry per hour (very large file)",
                        "native": "climate file&rsquo;s native step (largest)",
                    }
                    rows.append((
                        "&#8627; Adjusting resolution",
                        _module_badge(_res)
                        + f" &mdash; {_res_map.get(str(_res).lower(), str(_res))}"))
                _src = model_config.get("ss_climate_data_source") or {}
                for _var in ("precip", "temp"):
                    _spec = _src.get(_var) or {}
                    if _spec:
                        _ft = _spec.get("file_type", "?")
                        _col = _spec.get("nc_key_or_column", "?")
                        _tk = _spec.get("time_key_or_column", "?")
                        _fn = os.path.basename(str(_spec.get("path", ""))) or "?"
                        rows.append((
                            f"&nbsp;&nbsp;&#8226; {_var} source",
                            f'<code>{_ft}</code> &middot; var <code>{_col}</code> '
                            f'&middot; time <code>{_tk}</code> &middot; '
                            f'<code>{_fn}</code>'))
            else:
                _cd = model_config.get("ss_climate_data") or {}
                if isinstance(_cd, dict) and _cd:
                    _yrs = ", ".join(str(y) for y in sorted(_cd.keys()))
                    rows.append(("&nbsp;&nbsp;&#8226; climate values",
                                 f"hand-typed monthly values &mdash; "
                                 f"{len(_cd)} year(s): {_yrs}"))
                else:
                    rows.append(("&nbsp;&nbsp;&#8226; climate values",
                                 "generic seasonal sine fallback"))
            # Response coefficients that scale the chosen climate into monthly
            # weights — these ARE the calibratable SS_climate_* parameters.
            _coeffs = []
            for _lbl, _k in (("precip_power", "ss_climate_precip_scaling_power"),
                             ("Q10", "ss_climate_temp_q10"),
                             ("T_ref", "ss_climate_temp_reference_c")):
                _cv = model_config.get(_k)
                if _cv is not None:
                    _coeffs.append(f"{_lbl}=<code>{_cv}</code>")
            if _coeffs:
                rows.append(("&nbsp;&nbsp;&#8226; response coeffs",
                             " &middot; ".join(_coeffs)
                             + ' <em style="opacity:.7">(baseline; calibrated)</em>'))

    rows.append(("Chemical Species", species_str))

    table_rows = "".join(
        f"<tr><td><strong>{k}</strong></td><td>{v}</td></tr>"
        for k, v in rows
    )

    ic_value = model_config.get("ic_all_value", "N/A")
    ic_units = model_config.get("ic_all_units", "N/A")

    _tpl_block = ""
    if config_template_path:
        _tp = config_template_path.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        _tpl_block = (
            '<div style="border:1px solid var(--border,#e5e7eb);'
            'border-left:5px solid var(--accent,#ff8c42);'
            'background:rgba(127,127,127,.06);border-radius:8px;'
            'padding:.8rem 1rem;margin:.2rem 0 1rem;">'
            '<div style="font-weight:800;font-size:.78rem;letter-spacing:.04em;'
            'text-transform:uppercase;color:var(--accent,#ff8c42);'
            'margin-bottom:.35rem;">&#128196; Based on config template</div>'
            '<code style="display:block;font-family:ui-monospace,SFMono-Regular,'
            'Menlo,monospace;font-size:.84rem;font-weight:600;'
            'color:var(--text,#1a1a2e);word-break:break-all;line-height:1.45;">'
            + _tp + '</code></div>')

    return f"""
<div class="section" id="model-config">
    <h2>Model Configuration</h2>
    {_tpl_block}
    <div class="card">
        <h3>Module Summary</h3>
        <table class="param-table" style="max-width:700px;">
            <tbody>{table_rows}</tbody>
        </table>
    </div>
    <div class="card">
        <h3>Initial Conditions</h3>
        <p>Uniform IC: <strong>{ic_value} {ic_units}</strong> (all species, all compartments)</p>
    </div>
</div>
"""


def _build_output_config_section(model_config: Dict[str, Any]) -> str:
    """Build the 'Output Configuration' section (what openWQ writes out).

    Standalone (split out of the Module Summary) so reports can place it where
    they want — in the setup report it sits at the END of the Overview tab,
    after Observation Data.
    """
    species = model_config.get("chemical_species", [])
    species_str = ", ".join(species) if isinstance(species, list) else str(species)

    _out_format = model_config.get("output_format", "HDF5")
    _out_units = model_config.get("units", "N/A")
    _nodata = model_config.get("no_water_conc_flag", -9999)
    _exp_sed = model_config.get("export_sediment", False)
    _ts = model_config.get("timestep", [])
    _ts_str = (f"{_ts[0]} {_ts[1]}"
               if isinstance(_ts, (list, tuple)) and len(_ts) == 2 else str(_ts))
    _cc = model_config.get("compartments_and_cells", {})
    if isinstance(_cc, dict) and _cc:
        _cc_parts = []
        for _comp, _cells in _cc.items():
            # _cells = {entry_index: [x, y, z], ...}.  Show the x/y/z cell
            # SELECTOR(s), not the entry keys (which are just 1, 2, 3 …).
            if isinstance(_cells, dict) and _cells:
                _specs = []
                for _sel in _cells.values():
                    if isinstance(_sel, (list, tuple)):
                        if all(str(_x).lower() == "all" for _x in _sel):
                            _specs.append("all cells (x, y, z)")
                        else:
                            _specs.append("[" + ", ".join(map(str, _sel)) + "]")
                    else:
                        _specs.append(str(_sel))
                _cc_parts.append(f"<code>{_comp}</code> &rarr; "
                                 f"{'; '.join(_specs)}")
            else:
                _cc_parts.append(f"<code>{_comp}</code>")
        _cc_str = "<br>".join(_cc_parts)
    else:
        _cc_str = "N/A"

    _fmt_badge = (f'<span class="badge badge-secondary">{_out_format}</span>'
                  if _out_format not in ("NONE", "none", "N/A", "")
                  else f'<span class="badge badge-none">{_out_format}</span>')

    out_rows = [
        ("Output Format", _fmt_badge),
        ("Output Species", species_str),
        ("Units", _out_units),
        ("Output Timestep", _ts_str),
        ("Export Sediment", "Yes" if _exp_sed else "No"),
        ("No-water Conc. Flag", _nodata),
        ("Output Compartments / Cells", _cc_str),
    ]
    out_table_rows = "".join(
        f"<tr><td><strong>{k}</strong></td><td>{v}</td></tr>"
        for k, v in out_rows
    )

    return f"""
<div class="section" id="output-config">
    <h2>Output Configuration</h2>
    <div class="card">
        <table class="param-table" style="max-width:700px;">
            <tbody>{out_table_rows}</tbody>
        </table>
    </div>
</div>
"""


def _candidate_bgc_data_sources(
    model_config: Dict[str, Any]
) -> List[str]:
    """Return BGC source-file candidates in priority order.

    Handles BOTH ``NATIVE_BGC_FLEX`` (JSON) and ``PHREEQC`` (``.pqi``)
    modules so the calibratability check and the diagram work for any
    template the user selects.

    Order:
      1. The *runtime* combined BGC JSON at
         ``<exe_dir>/openwq_in/openWQ_MODULE_NATIVE_BGC_FLEX.json`` —
         present after the user has run ``Gen_Input_Driver``.
      2. The user's individual NATIVE_BGC_FLEX template returned by
         ``config_integration.get_bgc_template_path`` — available
         before the model has been run.
      3. The PHREEQC ``.pqi`` file pointed to by
         ``model_config["phreeqc_input_filepath"]`` (when the user
         selected ``bgc_module_name == "PHREEQC"``).
    """
    out: List[str] = []
    exe_path = model_config.get("executable_path", "")
    if exe_path:
        out.append(os.path.join(
            os.path.dirname(os.path.abspath(exe_path)),
            "openwq_in", "openWQ_MODULE_NATIVE_BGC_FLEX.json",
        ))
    try:
        tpl = _ci.get_bgc_template_path(model_config)
    except Exception:
        tpl = None
    if tpl:
        out.append(tpl)
    # PHREEQC: look up the .pqi file from the model config.  Resolve
    # relative paths the same way get_bgc_template_path does (relative
    # to the model_config dir).
    pqi_path = model_config.get("phreeqc_input_filepath", "") or \
               model_config.get("phreeqc_pqi_path", "")
    if pqi_path:
        if not os.path.isabs(pqi_path):
            # Try relative to executable_path's grandparent, mirroring
            # the layout used by Gen_Input_Driver.
            if exe_path:
                _candidate = os.path.join(
                    os.path.dirname(os.path.abspath(exe_path)),
                    pqi_path,
                )
                if os.path.isfile(_candidate):
                    out.append(os.path.abspath(_candidate))
                    pqi_path = ""   # mark as handled
            if pqi_path:
                # Try relative to 1_Model_Config (where pqi templates ship)
                _here = os.path.dirname(os.path.abspath(__file__))
                _config_dir = os.path.normpath(
                    os.path.join(_here, "..", "..", "1_Model_Config")
                )
                _candidate = os.path.join(_config_dir, pqi_path)
                if os.path.isfile(_candidate):
                    out.append(os.path.abspath(_candidate))
                    pqi_path = ""
        if pqi_path and os.path.isfile(pqi_path):
            out.append(os.path.abspath(pqi_path))
    # Deduplicate while preserving order.
    seen: set = set()
    uniq: List[str] = []
    for p in out:
        if p and p not in seen:
            seen.add(p)
            uniq.append(p)
    return uniq


def _parse_bgc_source(path: str) -> Optional[dict]:
    """Dispatch a BGC source path to the right parser based on extension.

    * ``.json`` → :func:`report_helpers.safe_load_bgc_json` →
      :func:`extract_bgc_network`.
    * ``.pqi``  → :func:`report_helpers.extract_bgc_network_from_pqi`
      (PHREEQC).

    Returns the network dict (``{"species": [...], "frameworks": ...}``)
    or ``None`` when the file is unreadable / produces an empty network.
    Centralising the dispatch here means ``_resolve_bgc_data_source``,
    ``_load_bgc_network`` and ``_build_bgc_diagram`` cannot disagree
    about which path is "usable".
    """
    if not path:
        return None
    ext = os.path.splitext(path)[1].lower()
    try:
        if ext == ".pqi":
            net = rh.extract_bgc_network_from_pqi(path)
        else:
            data = rh.safe_load_bgc_json(path)
            net = rh.extract_bgc_network(data) if data is not None else None
    except Exception:
        return None
    if not net or not net.get("frameworks"):
        return None
    return net


def _resolve_bgc_data_source(
    model_config: Dict[str, Any]
) -> Optional[str]:
    """Return the first candidate path whose contents actually PARSE.

    Before this used to return the first candidate that merely existed
    on disk — which broke on the runtime JSON because it begins with a
    ``// ...`` comment header that vanilla ``json.load`` rejects.  Now
    each candidate is round-tripped through :func:`_parse_bgc_source`
    so PHREEQC ``.pqi`` files are also accepted and an unparseable
    runtime JSON falls through to the user's template.
    """
    for path in _candidate_bgc_data_sources(model_config):
        if _parse_bgc_source(path) is not None:
            return path
    return None


def _load_bgc_network(
    model_config: Dict[str, Any],
) -> Optional[dict]:
    """Parse the best available BGC source (JSON or PHREEQC) into a
    network dict.

    Walks the candidate list and returns the first one that yields a
    non-empty network.  Format dispatch lives in
    :func:`_parse_bgc_source`.
    """
    for path in _candidate_bgc_data_sources(model_config):
        net = _parse_bgc_source(path)
        if net:
            return net
    return None


def _build_bgc_diagram(
    model_config: Dict[str, Any],
    species_obs_availability: Optional[Dict[str, Dict[str, Any]]] = None,
) -> str:
    """Build the BGC reaction network diagram HTML.

    Uses :func:`_resolve_bgc_data_source` to find the best source file
    (runtime combined JSON, NATIVE_BGC_FLEX template, or PHREEQC
    ``.pqi``) and routes it to the right
    :func:`report_helpers.generate_bgc_reaction_diagram` argument so
    BOTH file formats render.
    """
    path = _resolve_bgc_data_source(model_config)
    if not path:
        return ""
    try:
        kwargs: Dict[str, Any] = dict(
            module_name=model_config.get("bgc_module_name", ""),
            species_obs_availability=species_obs_availability,
        )
        if path.lower().endswith(".pqi"):
            kwargs["pqi_filepath"] = path
        else:
            kwargs["bgc_template_path"] = path
        return rh.generate_bgc_reaction_diagram(**kwargs)
    except Exception:
        return ""


def _build_observations_section(obs_config: Dict[str, Any]) -> str:
    """Build the observation data section."""

    source = obs_config.get("source", "skip")

    if source == "skip":
        return f"""
<div class="section" id="observations">
    <h2>Observation Data</h2>
    {rh.build_highlight_box(
        "Observation data is set to <strong>skip</strong>. "
        "No model-observation comparison will be performed.",
        "warning"
    )}
</div>
"""

    rows = [("Source", source.upper())]

    if source == "grqa":
        grqa_path = obs_config.get("grqa_local_data_path", "N/A")
        buffer_km = obs_config.get("grqa_buffer_km", 100)
        rows.append(("GRQA Data Path", str(grqa_path)))
        rows.append(("Buffer Distance", f"{buffer_km} km"))
    elif source == "user_csv":
        csv_path = obs_config.get("user_observation_csv", "N/A")
        rows.append(("CSV Path", str(csv_path)))

    species = obs_config.get("chemical_species", [])
    if isinstance(species, list) and species:
        rows.append(("Species", ", ".join(species)))

    table_rows = "".join(
        f"<tr><td><strong>{k}</strong></td><td>{v}</td></tr>"
        for k, v in rows
    )

    return f"""
<div class="section" id="observations">
    <h2>Observation Data</h2>
    <div class="card">
        <table class="param-table" style="max-width:600px;">
            <tbody>{table_rows}</tbody>
        </table>
    </div>
</div>
"""


def _build_run_commands_section(
    model_config: Dict[str, Any],
    container_config: Dict[str, Any],
    calibration_settings: Dict[str, Any]
) -> str:
    """Build the run commands section with code snippets."""
    import platform

    # Prefix the long-running commands (calibration, resume, and the
    # influential-parameters / sensitivity run) with the OS-native keep-awake
    # wrapper so the machine doesn't sleep / throttle Docker mid-run.  Fast
    # validation/inspection commands are left un-prefixed.
    #   macOS  : caffeinate -i -s        Linux: systemd-inhibit …
    #   Windows: none (no per-command wrapper) — see report note
    _sys = platform.system()
    if _sys == "Darwin":
        _wake = "caffeinate -i -s "
    elif _sys == "Linux":
        _wake = 'systemd-inhibit --what=idle:sleep --why="OpenWQ calibration run" '
    else:  # Windows
        _wake = ""

    # Determine the calibration command
    run_cmd = f"{_wake}python calibration_config_template.py"
    resume_cmd = f"{_wake}python calibration_config_template.py --resume"
    sa_cmd = f"{_wake}python calibration_config_template.py --sensitivity-only"
    dry_run_cmd = "python calibration_config_template.py --dry-run"
    show_params_cmd = "python calibration_config_template.py --show-parameters"

    # Docker model execution info
    exe_path = container_config.get("executable_path", "")
    file_mgr = container_config.get("file_manager_path", "")
    mpi_np = container_config.get("mpi_np", 2)

    run_code = f"""# Run calibration
{run_cmd}

# Resume from checkpoint (if interrupted)
{resume_cmd}

# Run sensitivity analysis only
{sa_cmd}

# Dry run (validate configuration)
{dry_run_cmd}

# Show auto-extracted parameters
{show_params_cmd}"""

    # Best-params application snippet
    best_params_code = """# After calibration completes, the best parameters are saved in:
#   <calibration_work_dir>/results/best_parameters.json
#
# To apply best parameters to your model configuration:
import json
with open("results/best_parameters.json") as f:
    best_params = json.load(f)
print("Best parameters:", best_params)"""

    return f"""
<div class="section" id="run-commands">
    <h2>Run Commands</h2>
    <div class="card primary">
        <h3>Calibration Commands</h3>
        {rh.build_code_block(run_code)}
    </div>
    <div class="card secondary">
        <h3>After Calibration</h3>
        {rh.build_code_block(best_params_code, "python")}
    </div>
</div>
"""


# =========================================================================
# Interactive Setup Report
# =========================================================================

def generate_interactive_setup(
    output_dir: str,
    model_config: Dict[str, Any],
    auto_extracted_parameters: List[Dict],
    observation_config: Dict[str, Any],
    container_config: Dict[str, Any],
    model_config_path: str,
    calibration_work_dir: str,
    calibration_template_path: Optional[str] = None,
    default_calibration_period: Optional[tuple] = None,
    default_spinup_period: Optional[tuple] = None,
    # LISFLOOD (native replay): openWQ state (.npz, replay --state-out) every
    # evaluation starts from (replay --state-in); None = initial conditions.
    default_start_state: Optional[str] = None,
    module_parameters: Optional[Dict[str, List[Dict]]] = None,
    module_selections: Optional[Dict[str, Any]] = None,
    species_obs_availability: Optional[Dict[str, Dict[str, Any]]] = None,
    ss_species_with_loads: Optional[set] = None,
    hpc_settings_path: Optional[str] = None,
    # Chained-model calibration. model_chain_paths = ORDERED list of model
    # config template paths (upstream first, last = validated); the generated
    # run script writes model_chain=[...] and calls run_calibration(model_chain).
    # chain_models = per-model render groups (one per chain entry), each:
    #   {"label": str, "hostmodel": str, "is_target": bool,
    #    "module_parameters": {group: [param,...]}, "model_config": dict}
    # Each param in module_parameters must carry "model_index". When
    # chain_models is None (or 1 model), the report is byte-for-byte single-model.
    model_chain_paths: Optional[List[str]] = None,
    chain_models: Optional[List[Dict[str, Any]]] = None,
) -> Optional[str]:
    """
    Generate an **interactive** calibration setup HTML report.

    The report contains form elements (dropdowns, editable tables,
    checkboxes) that the user adjusts in the browser.  A live-updating
    code block shows the generated Python calibration script.  The user
    clicks "Download Script" to get a ready-to-run ``.py`` file.

    Parameters
    ----------
    output_dir : str
        Directory where the report HTML file will be saved.
    model_config : Dict
        Loaded model configuration variables.
    auto_extracted_parameters : List[Dict]
        Auto-extracted calibration parameters from BGC template.
    observation_config : Dict
        Observation data configuration.
    container_config : Dict
        Container runtime config.
    model_config_path : str
        Absolute path to the user's model_config_template.py.
    calibration_work_dir : str
        Path to the calibration workspace directory.
    module_parameters : Dict[str, List[Dict]], optional
        Parameters grouped by module. If provided, renders collapsible
        module groups instead of a flat parameter table.
    module_selections : Dict[str, Any], optional
        Summary of active modules (from config_integration.get_module_selections).
    species_obs_availability : Dict[str, Dict[str, Any]], optional
        Per-species observation data availability from
        ``config_integration.get_species_observation_availability()``.

    Returns
    -------
    Optional[str]
        Path to the generated HTML report, or None on failure.
    """
    try:
        os.makedirs(output_dir, exist_ok=True)
        # Canonicalise the model-config path to its TRUE on-disk case.  macOS
        # filesystems are case-insensitive, so a path typed with the wrong case
        # (..._mizuRoute_... vs ..._MIZUROUTE_...) works locally but gets baked
        # into the report's HPC snippets + the generated run script — and on a
        # case-sensitive cluster (Linux) the rsync'd file only exists under its
        # real name, so the deploy's sed/open fail with "No such file".
        model_config_path = _true_case_path(model_config_path)
        # Name the setup report after the calibration template that
        # invoked us, e.g. calibration_config_template_X.py ->
        #   <stem>_config_report.html
        # The matching calibration RESULTS report (produced later by the
        # generated run script) becomes <stem>_results_report.html.
        _calib_stem = _caller_template_stem(default="calibration")
        _setup_report_name = f"{_calib_stem}_config_report.html"
        report_path = os.path.join(output_dir, _setup_report_name)

        H = []  # HTML accumulator

        # ── Head (with interactive layout CSS) ──
        H.append(rh.build_html_head(
            "OpenWQ Calibration — Interactive Setup",
            extra_css=rh.get_interactive_layout_css(),
        ))
        H.append("<body>")

        # ── Collect metadata ──
        project_name = model_config.get("project_name", "Calibration Setup")
        total_params = (sum(len(v) for v in module_parameters.values())
                        if module_parameters
                        else len(auto_extracted_parameters))

        # ── Split Layout ──
        H.append('<div class="split-layout">')

        # ── Top Bar ──
        H.append('<div class="top-bar">')
        H.append(rh.build_compact_header(
            title='Open<span style="color:var(--secondary);">WQ</span>'
                  ' &mdash; Interactive Calibration Setup',
            badge_text="INTERACTIVE",
            badge_class="badge-accent",
        ))
        H.append("""
<div class="top-bar-right">
    <span class="progress-heading">Setup checklist</span>
    <div class="progress-segments" id="progressBar"
         title="Configuration completeness: hover each segment for details">
        <span class="progress-seg" data-seg="1" title="Species: at least 1 selected"></span>
        <span class="progress-seg" data-seg="2" title="Algorithm & objective function set"></span>
        <span class="progress-seg" data-seg="3" title="Parameters: at least 1 enabled"></span>
        <span class="progress-seg" data-seg="4" title="Reach IDs specified"></span>
        <span class="progress-seg" data-seg="5" title="Bounds valid (min < max)"></span>
    </div>
    <span class="progress-label" id="progressLabel"
          title="Configuration completeness check"></span>
</div>
""")
        H.append('</div>')  # top-bar

        # ── Panes Row (flex container for left + resizer + right) ──
        H.append('<div class="panes-row">')

        # ── Config Pane (Left) ──
        H.append('<div class="config-pane" id="configPane">')

        # Tab bar
        H.append("""
<div class="tab-bar">
    <button class="tab-btn active" data-tab="overview" onclick="switchTab('overview')">Overview</button>
    <button class="tab-btn" data-tab="settings" onclick="switchTab('settings')">Settings</button>
    <button class="tab-btn" data-tab="targets" onclick="switchTab('targets')">Targets</button>
    <button class="tab-btn" data-tab="parameters" onclick="switchTab('parameters')">Parameters</button>
    <button class="tab-btn" data-tab="ml" onclick="switchTab('ml')">Machine Learning</button>
    <button class="tab-btn" data-tab="execution" onclick="switchTab('execution')">Execution</button>
</div>
""")

        # ── Tab: Overview ──
        H.append('<div class="tab-panel active" data-tab="overview">')
        H.append(_build_interactive_summary(
            auto_extracted_parameters, model_config, observation_config,
            total_params=total_params,
            module_selections=module_selections,
            chain_models=chain_models,
        ))
        # Chained calibration: a prominent Overview banner (ordered model flow +
        # per-model roles) so a multi-host-model calibration never reads as a
        # single-model one. Empty for single-model calibrations (unchanged).
        _is_chain = bool(chain_models and len(chain_models) > 1)
        _chain_banner = _build_chain_overview_banner(chain_models, model_chain_paths)
        if _chain_banner:
            H.append(_chain_banner)
        # Source config template — prominent callout directly under the Summary
        # (critical: this is the file the whole calibration is built on). For a
        # CHAIN the banner above already lists every model template, so this
        # single-model callout is suppressed (it would misread as single-model).
        _mc_tpl = model_config_path or ""
        if _mc_tpl and not _is_chain:
            H.append(
                '<div style="border:1px solid var(--border,#e5e7eb);'
                'border-left:5px solid var(--accent,#ff8c42);'
                'background:rgba(127,127,127,.06);border-radius:8px;'
                'padding:.8rem 1rem;margin:.3rem 0 1.1rem;">'
                '<div style="font-weight:800;font-size:.78rem;letter-spacing:.04em;'
                'text-transform:uppercase;color:var(--accent,#ff8c42);'
                'margin-bottom:.35rem;">&#128196; Based on config template</div>'
                '<code style="display:block;font-family:ui-monospace,SFMono-Regular,'
                'Menlo,monospace;font-size:.84rem;font-weight:600;'
                'color:var(--text,#1a1a2e);word-break:break-all;line-height:1.45;">'
                + _mc_tpl.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                + '</code>' + _tpl_open_button(_mc_tpl) + '</div>')
        # Calibration config template — the file that generated THIS report
        # (rendered right after the model-config-template callout above, so the
        # report records both the model it calibrates and the calibration
        # config it was built from).
        _cal_tpl = calibration_template_path or ""
        if _cal_tpl:
            H.append(
                '<div style="border:1px solid var(--border,#e5e7eb);'
                'border-left:5px solid var(--accent,#ff8c42);'
                'background:rgba(127,127,127,.06);border-radius:8px;'
                'padding:.8rem 1rem;margin:.3rem 0 1.1rem;">'
                '<div style="font-weight:800;font-size:.78rem;letter-spacing:.04em;'
                'text-transform:uppercase;color:var(--accent,#ff8c42);'
                'margin-bottom:.35rem;">&#128196; Calibration config template</div>'
                '<code style="display:block;font-family:ui-monospace,SFMono-Regular,'
                'Menlo,monospace;font-size:.84rem;font-weight:600;'
                'color:var(--text,#1a1a2e);word-break:break-all;line-height:1.45;">'
                + _cal_tpl.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                + '</code>' + _tpl_open_button(_cal_tpl) + '</div>')
        if _is_chain:
            H.append('<div style="font-size:.85rem;color:var(--muted);'
                     'margin:.2rem 0 .4rem">The model configuration below is the '
                     '<strong>calibration target</strong> (the final, validated model in '
                     'the chain). Upstream models are configured in their own templates '
                     '&mdash; see the chain banner above.</div>')
        H.append(_build_model_config_section(
            model_config,
            species_obs_availability=species_obs_availability,
        ))
        H.append(_build_observations_section(observation_config))
        # Output Configuration goes last in the Overview tab, after Observation Data.
        H.append(_build_output_config_section(model_config))
        H.append('</div>')

        # ── Tab: Settings ──
        # Order follows the workflow decision above: the influential-parameters
        # (sensitivity) settings come first, then the calibration settings.
        H.append('<div class="tab-panel" data-tab="settings">')
        H.append(_build_workflow_mode_section())
        H.append(_build_interactive_sensitivity_section())
        # Discover the coupled model's actual (nx, ny, nz) cell structure from
        # its openWQ output so the (ix, iy, iz) selectors size themselves to it
        # (works for any host model; None when the model hasn't been run yet).
        try:
            _cell_dims = _discover_cell_dims(
                model_config.get("dir2save_input_files", ""),
                species_list=(model_config.get("chemical_species") or None))
        except Exception as _e:
            logger.warning(f"Could not discover cell dimensions: {_e}")
            _cell_dims = None
        _rt_default = _runtime_default_for_this_machine(
            container_config.get("container_runtime", "docker"),
            hostmodel=model_config.get("hostmodel", ""))
        H.append(_build_interactive_settings_section(
            _rt_default,
            hostmodel=model_config.get("hostmodel", ""),
            cell_dims=_cell_dims))
        H.append('</div>')

        # ── Tab: Targets ──
        species_list = model_config.get("chemical_species", [])
        if isinstance(species_list, (list, tuple)):
            species_list = list(species_list)
        else:
            species_list = [str(species_list)]
        obs_source = observation_config.get("source", "skip")

        # Host-model-aware reach/HRU + compartment options
        _spatial = _ci.get_spatial_mapping(model_config)
        _hostmodel = (_spatial.get("hostmodel") or "").lower()
        # SUMMA with internally coupled mizuRoute: the selectable features
        # follow where the observations live (reaches for river targets)
        _coupled_target = None
        if _spatial.get("coupled_river") and hasattr(_ci, "coupled_obs_target"):
            _coupled_target = _ci.coupled_obs_target(model_config)
        if _hostmodel == "summa" and _coupled_target != "river":
            _feat_label = "HRU"
            _feat_shp = observation_config.get("basin_shapefile")
            _feat_key = _spatial.get("basin_mapping_key") or "HRU_ID"
        else:
            _feat_label = "Reach"
            _feat_shp = observation_config.get("river_network_shapefile")
            _feat_key = _spatial.get("river_network_mapping_key") or "SegId"
        # NOTE: _available_reaches is built just AFTER the per-reach obs counts
        # below, so reaches/HRUs that actually have observations are force-kept
        # in the selectable list even when a large network is capped.

        # Per-reach/HRU observation counts within the simulated window — shown
        # after each id in the Targets tab so the user can see, at a glance,
        # how much data the metric would actually have to fit at each reach
        # (and avoid picking a reach whose obs fall outside the run period).
        #
        # First-time / from-scratch setup: the counts read the prepared
        # objective CSV (it carries the matched reach/HRU id), which normally
        # only exists after a run.  Prepare it up-front here (best-effort,
        # one-time — skipped if it already exists) by reshaping the GRQA / user
        # observations the model-config step already clipped (no re-download),
        # so the counts + map colouring also work on a brand-new project.
        try:
            _prep_csv = os.path.join(calibration_work_dir or "",
                                     "calibration_observations.csv")
            # also rebuild it when the model config was re-run since (newer
            # clipped observations), so counts, zones and the run use them
            if (calibration_work_dir and obs_source in ("grqa", "user_csv")
                    and (not os.path.isfile(_prep_csv)
                         or _ci.calibration_observations_stale(model_config, _prep_csv))):
                _ci.prepare_calibration_observations_csv(
                    model_config, calibration_work_dir,
                    log=lambda *a, **k: None)
        except Exception as _e:
            logger.warning(f"Could not pre-prepare observations for counts: {_e}")
        _sim_p = _ci.get_model_sim_period(model_config)
        _sim_s = _sim_p.get("sim_start") if _sim_p else None
        _sim_e = _sim_p.get("sim_end") if _sim_p else None
        try:
            _reach_obs_counts = _ci.get_observation_counts_by_reach(
                model_config, work_dir=calibration_work_dir,
                target_species=species_list, sim_start=_sim_s, sim_end=_sim_e)
        except Exception as _e:
            logger.warning(f"Could not compute per-reach obs counts: {_e}")
            _reach_obs_counts = {}
        # Build the selectable reach/HRU list now, forcing in every feature that
        # actually has observations (its id as a priority) so a target reach is
        # never dropped by the large-network display cap (issue: a 9-digit reachID
        # past the first 5000 in file order was missing from the Targets picker).
        _available_reaches = _read_feature_ids(
            _feat_shp, _feat_key, priority_ids=list((_reach_obs_counts or {}).keys()))
        # River/HRU geometry for the interactive selection map (best-effort —
        # the map is simply omitted when the geometry can't be loaded).
        _feat_geojson = _load_targets_geojson(_feat_shp)
        # Observation-station coordinates → dots on the map (best-effort).
        try:
            _station_locs = _ci.get_station_locations(
                model_config, work_dir=calibration_work_dir)
        except Exception as _e:
            logger.warning(f"Could not load station locations: {_e}")
            _station_locs = []
        # Per-reach obs timestamps → the list/map recompute "obs in window"
        # live as the calibration-window slider moves (so the counts reflect the
        # window the metric will actually score, not the full model period).
        try:
            _reach_obs_dates = _ci.get_observation_dates_by_reach(
                model_config, work_dir=calibration_work_dir,
                target_species=species_list)
        except Exception as _e:
            logger.warning(f"Could not load per-reach obs dates: {_e}")
            _reach_obs_dates = {}

        # Compartments: keys defined in the model config are authoritative;
        # fall back to host-aware defaults when not present.
        _cc = model_config.get("compartments_and_cells", {})
        if isinstance(_cc, dict) and _cc:
            _available_compartments = list(_cc.keys())
        elif _hostmodel == "summa":
            _available_compartments = [
                "SCALARCANOPYWAT", "ILAYERVOLFRACWAT_SNOW", "RUNOFF",
                "ILAYERVOLFRACWAT_SOIL", "SCALARAQUIFER",
            ]
        else:
            _available_compartments = ["RIVER_NETWORK_REACHES"]
        if _spatial.get("coupled_river"):
            # river compartment and exported reach fluxes (e.g. Qlocal_out) are targets too
            if "RIVER_NETWORK_REACHES" not in _available_compartments:
                _available_compartments.append("RIVER_NETWORK_REACHES")
            _fx = model_config.get("fluxes_conc_to_print") or {}
            for _fname in (list(_fx.keys()) if isinstance(_fx, dict) else []):
                if _fname not in _available_compartments:
                    _available_compartments.append(_fname)

        # Pre-tick the compartments the user already restricts obs to;
        # otherwise tick all available.
        _obs_comp = model_config.get("observation_compartments") or []
        if isinstance(_obs_comp, str):
            _obs_comp = [_obs_comp]
        _obs_comp_set = set(_obs_comp)
        if _obs_comp_set:
            _selected_compartments = [c for c in _available_compartments
                                      if c in _obs_comp_set] or list(_available_compartments)
        else:
            _selected_compartments = list(_available_compartments)

        H.append('<div class="tab-panel" data-tab="targets">')
        # Sub-basin cascade: delineate the gauged zones from the river network
        # and the prepared observations (best-effort; None without a network).
        _cascade_info = None
        try:
            try:
                from . import wq_zones as _wqz
            except ImportError:                          # pragma: no cover
                import wq_zones as _wqz
            if _wqz.find_topology(model_config) is not None:
                # zones over the calibration window the report opens with (the
                # stations a stage scores are those with observations in it)
                _cascade_info = _wqz.delineate(
                    model_config,
                    os.path.join(str(calibration_work_dir or ""), "calibration_observations.csv"),
                    species_list, min_obs=20,
                    period=(tuple(default_calibration_period)
                            if default_calibration_period else None))
                # per-species observation dates of the card's stations, so the
                # target / validation roles follow the window, the minimum
                # number of observations and the target species live
                _cst = {str(z["station_reach"]) for z in _cascade_info.get("zones", [])}
                _cst |= {str(r["station_reach"]) for r in _cascade_info.get("rejected", [])}
                _cobs = {}
                for _sp in (species_list or []):
                    _d = _ci.get_observation_dates_by_reach(
                        model_config, work_dir=calibration_work_dir,
                        target_species=[_sp], max_per_reach=10 ** 7)
                    _d = {k: v for k, v in _d.items() if k in _cst}
                    if _d:
                        _cobs[str(_sp)] = _d
                _cascade_info["obs_dates_by_species"] = _cobs
        except Exception as _e:
            logger.warning(f"Sub-basin cascade card not built: {_e}")
            _cascade_info = None
        H.append(_build_interactive_targets_section(
            species_list, species_obs_availability or {}, obs_source,
            hostmodel=_hostmodel,
            feature_label=_feat_label,
            available_reaches=_available_reaches,
            available_compartments=_available_compartments,
            selected_compartments=_selected_compartments,
            reach_obs_counts=_reach_obs_counts,
            feature_geojson=_feat_geojson,
            feature_key=_feat_key,
            sim_window=(_sim_s, _sim_e),
            station_locations=_station_locs,
            reach_obs_dates=_reach_obs_dates,
            cascade_info=_cascade_info,
        ))
        H.append('</div>')

        # ── Tab: Parameters ──
        H.append('<div class="tab-panel" data-tab="parameters">')
        # Reaction network diagram (above parameter list)
        _param_diagram = _build_bgc_diagram(
            model_config,
            species_obs_availability=species_obs_availability,
        )
        if _param_diagram:
            H.append('<div class="card" style="margin-bottom:1rem;">')
            H.append('<h3>Reaction Network</h3>')
            H.append(_param_diagram)
            H.append('</div>')
        H.append('<input type="text" class="param-search" id="paramSearch" '
                 'placeholder="Search parameters by name, module, or type..." '
                 'oninput="filterParams(this.value)"/>')
        # Chained calibration: a banner mapping each model's parameter prefix
        # (m0:, m1:, …) to its host model, and marking the validated target.
        # The parameters themselves render in the single combined table below
        # (their names carry the m{i}: prefix, so each row shows its model).
        if chain_models and len(chain_models) > 1:
            import html as _hl
            _leg = []
            for _mi, _cm in enumerate(chain_models):
                _lbl = _hl.escape(str(_cm.get('label', f'Model {_mi + 1}')))
                _tgt = _cm.get('is_target', _mi == len(chain_models) - 1)
                _badge = (' <span style="background:#0a7d33;color:#fff;border-radius:4px;'
                          'padding:1px 6px;font-size:.72rem;font-weight:700">🎯 CALIBRATION '
                          'TARGET — scored vs observations</span>') if _tgt else \
                         (' <span style="color:var(--muted);font-size:.72rem">upstream — '
                          'feeds the target via EWF</span>')
                _leg.append(f'<li><code>m{_mi}:</code> <strong>{_lbl}</strong>{_badge}</li>')
            H.append(
                '<div style="border:1px solid var(--border);border-left:4px solid '
                'var(--primary);border-radius:8px;background:var(--surface);'
                'padding:.7rem 1rem;margin:.3rem 0 1rem">'
                '<div style="font-weight:700;margin-bottom:.3rem">⛓ Chained calibration — '
                f'{len(chain_models)} models run in sequence per evaluation</div>'
                '<div style="font-size:.85rem;color:var(--muted);margin-bottom:.4rem">'
                'Each parameter below is tagged with its model (name prefix '
                '<code>m{i}:</code>). Only the target model\'s output is compared to '
                'observations; upstream models feed it through the coupled flux (EWF).</div>'
                '<ul style="margin:.2rem 0 0 1.1rem;padding:0;font-size:.85rem">'
                + ''.join(_leg) + '</ul></div>')

        if module_parameters:
            # Load BGC network for the calibratability check.  Uses the
            # SAME path resolver as the BGC diagram above so the two
            # sides can never disagree about which frameworks are
            # "active" (have at least one observed species).  Before
            # the helper existed the diagram had a template-fallback
            # but the parameter loader didn't, so on a first-time run
            # every BGC parameter ended up grayed out even though the
            # diagram correctly showed reactions with observed species.
            _bgc_net = (_load_bgc_network(model_config)
                        if species_obs_availability else None)
            H.append(_build_interactive_parameters_section_grouped(
                module_parameters, module_selections or {},
                species_obs_availability=species_obs_availability,
                bgc_network=_bgc_net,
                ss_species_with_loads=ss_species_with_loads,
            ))
        else:
            H.append(_build_interactive_parameters_section(
                auto_extracted_parameters
            ))
        H.append('</div>')

        # ── Tab: Machine Learning (hybrid physics–ML — all optional, OFF by
        # default; with no rows the run script is byte-identical pure physics) ──
        H.append('<div class="tab-panel" data-tab="ml">')
        # The model's species as a LIST (chemical_species may be "all" = every
        # species of the BGC framework -> read from the baseline run).
        try:
            _species_resolved = _ci.resolve_model_species(model_config)
        except Exception:
            _cs = model_config.get("chemical_species", [])
            _species_resolved = list(_cs) if isinstance(_cs, (list, tuple)) else []
        # Layer-1 attribute table: auto-built from the domain's shapefile +
        # attribute rasters (ml_attributes) so a regionalize row is
        # self-service; absent/failed -> the row falls back to manual paths.
        _ml_attr = None
        try:
            try:
                from . import ml_attributes as _mla
            except ImportError:                          # pragma: no cover
                import ml_attributes as _mla
            _ml_attr = _mla.build_attribute_table(
                model_config, os.path.join(str(calibration_work_dir), "ml_attributes"))
        except Exception as _e:
            logger.warning(f"Layer-1 attribute table not built: {_e}")
            _ml_attr = None
        H.append(_build_interactive_ml_section(
            module_parameters, module_selections, ml_attr=_ml_attr,
            chemical_species=_species_resolved))
        H.append('</div>')

        # ── Tab: Execution ──
        # Model-execution backend + HPC/Apptainer settings live here (moved
        # out of Settings).  The HPC card also auto-fills a SLURM sbatch file.
        # HPC fields are pre-filled from hpc_settings.json — the user-provided
        # path (their own copy) if given, else the shipped template.
        _hpc_defaults = _load_hpc_settings(hpc_settings_path)
        H.append('<div class="tab-panel" data-tab="execution">')
        H.append(_build_interactive_execution_section(
            _rt_default,
            hpc_defaults=_hpc_defaults,
            hostmodel=model_config.get("hostmodel", ""),
            native_command=_lisflood_replay_command(
                model_config, start_state=default_start_state)))
        H.append('</div>')

        H.append('</div>')  # config-pane

        # ── Resizer Handle ──
        H.append('<div class="pane-resizer" id="paneResizer"></div>')

        # ── Script Pane (Right) ──
        # Where to save the run-script + SLURM job file: the *calibration working
        # directory* (calibration_work_dir) - the host-model-agnostic folder where
        # evaluations + results also live - NOT inside a specific host-model clone
        # (the shared "3_Calibration" folder can resolve into another model's
        # checkout via a symlink, e.g. mizuRoute's, which is wrong for a SUMMA run).
        # The generated script bakes CALIB_LIB_DIR into sys.path, so
        # `from calibration_lib...` works wherever the script is saved.  Falls back
        # to the 3_Calibration folder only when no work dir is given.  Filename
        # follows the originating template stem.
        cal_script_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        _save_dir = (os.path.abspath(calibration_work_dir)
                     if calibration_work_dir else cal_script_dir)
        _run_script_name = f"{_calib_stem}_run.py"
        save_hint = html_lib.escape(os.path.join(_save_dir, _run_script_name))

        def _step_header(n, title, collapsible=False, body_id=None):
            """Numbered step heading for the flat 'Next Steps'-style guide
            (matches the model-configuration report's step presentation).

            When ``collapsible`` is set (with a ``body_id``) the heading becomes
            a clickable toggle and an opening ``<div id=body_id>`` (collapsed by
            default) is returned with it; that div must be closed (``</div>``)
            before the next step header."""
            circle = (
                '<span style="flex-shrink:0;display:inline-flex;width:1.5rem;'
                'height:1.5rem;border-radius:50%;background:var(--primary);'
                'color:#fff;align-items:center;justify-content:center;'
                f'font-size:.8rem;font-weight:700;">{n}</span>')
            label = ('<span style="font-weight:700;color:var(--text);'
                     f'font-size:.95rem;">{title}</span>')
            if collapsible and body_id:
                return (
                    f'<div onclick="toggleStep(\'{body_id}\', this)" '
                    'title="Click to expand / collapse" '
                    'style="display:flex;align-items:center;gap:.55rem;'
                    'margin:1.15rem 1.2rem .25rem;cursor:pointer;user-select:none;">'
                    + circle + label +
                    '<span class="step-caret" style="margin-left:auto;'
                    'margin-right:1.2rem;color:var(--text3);font-size:.7rem;'
                    'transition:transform .15s;">&#9656;</span></div>'
                    f'<div id="{body_id}" class="step-body" style="display:none;">')
            return (
                '<div style="display:flex;align-items:center;gap:.55rem;'
                'margin:1.15rem 1.2rem .25rem;">'
                + circle + label + '</div>')

        H.append('<div class="script-pane">')
        H.append(f"""
<div class="script-pane-header">
    <h3 title="Save the calibration script, then run it locally (Docker) or on HPC (Apptainer). The script updates live as you change the settings on the left.">
        Let's run the calibration&#8230;</h3>
    <div style="display:flex;gap:.4rem;align-items:center;">
        <button class="copy-btn" id="wrapToggleBtn" style="position:static;font-size:.75rem;padding:.25rem .6rem;
            background:rgba(0,102,204,.1);border:1px solid var(--border);color:var(--primary);
            border-radius:6px;cursor:pointer;"
            onclick="toggleWrap()" title="Toggle line wrapping / horizontal scroll">Wrap: on</button>
        <button class="copy-btn" style="position:static;font-size:.75rem;padding:.25rem .6rem;
            background:rgba(0,102,204,.1);border:1px solid var(--border);color:var(--primary);
            border-radius:6px;cursor:pointer;"
            onclick="copyScript()">Copy</button>
    </div>
</div>
<div style="padding:.5rem 1.2rem .1rem;font-size:.78rem;color:var(--text3);line-height:1.5;">
    You've set things up with the tabs on the left. Now follow these steps &mdash; run the
    calibration <strong>either locally (step&nbsp;2) or on HPC (step&nbsp;3)</strong>.
</div>
{_step_header(1, "Save the calibration script")}
<div style="padding:0 1.2rem;">
    <div style="font-size:.72rem;color:var(--text3);word-break:break-all;line-height:1.45;margin-bottom:.45rem;"
         title="{save_hint}">
        Save to: <code id="saveHint" style="font-size:.68rem;">{save_hint}</code>
        <button id="copyHintBtn" onclick="copySaveHint()" title="Copy path to clipboard"
            style="margin-left:.4rem;font-size:.62rem;padding:.05rem .4rem;
            background:rgba(0,102,204,.1);border:1px solid var(--border);
            color:var(--primary);border-radius:4px;cursor:pointer;
            font-family:inherit;white-space:nowrap;vertical-align:baseline;">Copy</button>
    </div>
    <details class="script-collapse" style="margin:.1rem 0 .7rem;">
      <summary style="cursor:pointer;font-weight:600;padding:.5rem .2rem;
        color:var(--primary);user-select:none;font-size:.8rem;list-style:revert;">
        View the generated calibration script</summary>
      <pre class="code-block" id="scriptBlock" style="margin-top:.4rem;">
<code id="scriptCode">Loading&#8230;</code>
      </pre>
    </details>
    <button id="downloadBtnHeader" onclick="downloadScript()"
        style="font-size:.8rem;padding:.4rem .95rem;font-weight:600;
        background:linear-gradient(135deg,rgba(0,102,204,.18),rgba(0,168,107,.18));
        border:1px solid var(--border);color:var(--secondary);border-radius:7px;
        cursor:pointer;">Save the script</button>
</div>
""")
        # Build the how-to section with OS-aware commands
        import platform
        os_name = platform.system()  # "Darwin", "Linux", "Windows"

        # Containers dir for the local `docker compose up`.  Use the SAME directory
        # the runner resolves (parent of the model's docker_compose_path) so the
        # command matches the runner AND actually exists.  Honors an explicit
        # docker_compose_path in the model config, and the executable's own openWQ.
        # Only fall back to THIS calibration_lib's openWQ/containers if none resolved.
        _dc = (container_config or {}).get("docker_compose_path", "")
        if _dc:
            containers_dir = os.path.dirname(_dc)
        else:
            containers_dir = os.path.normpath(
                os.path.join(cal_script_dir, '..', '..', 'containers'))
        # The run-script is recommended to live in cal_script_dir (the
        # "3_Calibration" folder that contains calibration_lib).  The how-to
        # therefore cd's into that folder first, then runs the script by name
        # so the `from calibration_lib...` import always resolves.
        results_path = os.path.join(calibration_work_dir,
                                    f'{_calib_stem}_results_report.html')

        # Keep the machine awake for the (long) calibration / sensitivity run
        # so it doesn't sleep or throttle Docker mid-run — important for long
        # overnight runs.  The mechanism is OS-specific; the same prefix covers
        # both the influential-parameters and calibration phases (one run
        # command launches whichever workflow mode is selected).  The fast
        # dry-run is left un-prefixed.
        #   macOS  : caffeinate -i -s CMD       (built-in, releases on exit)
        #   Linux  : systemd-inhibit … CMD      (built-in on systemd distros)
        #   Windows: no per-command wrapper     -> guidance note instead
        if os_name == "Darwin":
            _wake = "caffeinate -i -s "
        elif os_name == "Linux":
            _wake = ('systemd-inhibit --what=idle:sleep '
                     '--why="OpenWQ calibration run" ')
        else:  # Windows
            _wake = ""

        if os_name == "Windows":
            docker_cmd = html_lib.escape(
                f'cd /d "{containers_dir}" && docker compose up -d')
            cd_cmd = html_lib.escape(f'cd /d "{_save_dir}"')
            run_cmd = html_lib.escape(f'python "{_run_script_name}"')
            resume_cmd = html_lib.escape(f'python "{_run_script_name}" --resume')
            dryrun_cmd = html_lib.escape(f'python "{_run_script_name}" --dry-run')
            report_cmd = html_lib.escape(
                f'cd /d "{_save_dir}" && python "{_run_script_name}" --report')
            open_cmd = "start"
        else:
            docker_cmd = html_lib.escape(
                f"cd {containers_dir} && docker compose up -d")
            cd_cmd = html_lib.escape(f"cd {_save_dir}")
            run_cmd = html_lib.escape(f"{_wake}python {_run_script_name}")
            resume_cmd = html_lib.escape(f"{_wake}python {_run_script_name} --resume")
            dryrun_cmd = html_lib.escape(f"python {_run_script_name} --dry-run")
            report_cmd = html_lib.escape(
                f"cd {_save_dir} && python {_run_script_name} --report")
            open_cmd = "open" if os_name == "Darwin" else "xdg-open"

        # OS-specific explanatory note appended to the run / resume steps so the
        # reader understands the keep-awake prefix and how to adapt it.
        _note_css = 'color:var(--text3);font-size:.78rem;'
        if os_name == "Darwin":
            _caf_note = (
                f' <span style="{_note_css}">'
                '(the <code>caffeinate&nbsp;-i&nbsp;-s</code> prefix keeps macOS '
                'awake for the whole run &mdash; covers both the influential-'
                'parameters and calibration phases; releases automatically when '
                'it finishes)</span>')
        elif os_name == "Linux":
            _caf_note = (
                f' <span style="{_note_css}">'
                '(the <code>systemd-inhibit&nbsp;&hellip;</code> prefix stops the '
                'machine idle-sleeping for the whole run; needs systemd &mdash; '
                'drop it on non-systemd hosts or HPC schedulers, which don\'t '
                'idle-sleep)</span>')
        else:  # Windows
            _caf_note = (
                f' <span style="{_note_css}">'
                '(Windows has no per-command keep-awake; before a long run '
                'disable sleep with <code>powercfg /change standby-timeout-ac 0'
                '</code> and re-enable it afterwards, or use Settings &rarr; '
                'System &rarr; Power)</span>')

        # Inline CSS for the mini code snippets with copy buttons.
        # align-items:flex-start + wrapping code so the full command is
        # visible (paths can be long) with the copy button pinned top-right.
        snippet_css = (
            "display:flex;align-items:flex-start;"
            "background:var(--code-bg);color:#e2e8f0;"
            "border:1px solid var(--code-border);border-radius:6px;"
            "padding:.35rem .6rem;margin:.3rem 0 .5rem;font-family:'JetBrains Mono',monospace;"
            "font-size:.75rem;line-height:1.4;gap:.5rem;"
        )
        snippet_code_css = (
            "min-width:0;flex:1;white-space:pre-wrap;"
            "overflow-wrap:anywhere;word-break:break-all;"
        )
        copy_btn_css = (
            "flex-shrink:0;background:rgba(255,255,255,.1);"
            "border:1px solid rgba(255,255,255,.2);color:#e2e8f0;"
            "padding:.15rem .4rem;border-radius:4px;font-size:.65rem;"
            "cursor:pointer;font-family:inherit;white-space:nowrap;"
        )
        # Pill-style label used to split a step into "Local (Docker)" vs "HPC".
        _subhdr_css = (
            "display:inline-flex;align-items:center;gap:.4rem;"
            "margin:.2rem 0 .5rem;padding:.18rem .7rem;"
            "font-size:.74rem;font-weight:700;letter-spacing:.02em;"
            "color:var(--primary);background:rgba(0,102,204,.10);"
            "border:1px solid var(--border);border-radius:999px;"
        )

        # Container name + model executable basename for the "manage running
        # simulations" snippets below — model-agnostic: SUMMA resolves to
        # summa_openwq_Release, mizuRoute to its own binary, etc.
        _docker_name = (container_config.get("docker_container_name")
                        or "docker_openwq")
        _exe_base = (os.path.basename(
            (container_config.get("executable_path", "")
             or model_config.get("executable_path", "")).rstrip("/"))
            or "summa_openwq_Release")

        H.append(f"""
{_step_header(2, "Run it locally (Docker)", collapsible=True, body_id="step2body")}
<div style="padding:0 1.2rem;font-size:.82rem;color:var(--text2);line-height:1.6;">
  <p style="margin:.1rem 0 .35rem;"><span id="step3Text">Start the Docker
  container</span>, go to the calibration folder (the one that contains
  <code>calibration_lib</code>), then run the saved script:</p>
  <div id="step3DockerCmd" style="{snippet_css}">
    <code id="cmdDocker" style="{snippet_code_css}">{docker_cmd}</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdDocker').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
  <div style="{snippet_css}">
    <code id="cmdCd" style="{snippet_code_css}">{cd_cmd}</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdCd').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
  <div style="{snippet_css}">
    <code id="cmdRun" style="{snippet_code_css}">{run_cmd}</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdRun').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
  <div style="margin:-.2rem 0 .3rem;">{_caf_note}</div>
  <p style="margin:.5rem 0 .2rem;">Resume if interrupted, or validate the config
  without running (optional dry run):</p>
  <div style="{snippet_css}">
    <code id="cmdResume" style="{snippet_code_css}">{resume_cmd}</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdResume').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
  <div style="{snippet_css}">
    <code id="cmdDryrun" style="{snippet_code_css}">{dryrun_cmd}</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdDryrun').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
  <div style="border-top:1px solid var(--border);margin:.8rem 0 .15rem;"></div>
  <p style="margin:.45rem 0 .2rem;"><strong>Manage running calibrations.</strong>
  List every calibration run currently going on this machine &mdash; any model
  (SUMMA, mizuRoute, &hellip;), including duplicates of the same basin. Each line is
  one run, showing its <strong>PGID</strong> (the kill handle), its
  <strong>start time</strong> (YYYY-MM-DD&nbsp;HH:MM:SS) so you can spot old /
  stalled runs, and the command:</p>
  <div style="{snippet_css}">
    <code id="cmdPsCalib" style="{snippet_code_css}">LC_ALL=C ps -eo pgid,lstart,args | grep "_run.py" | grep -v grep | awk 'BEGIN{{split("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec",M," ");for(i=1;i&lt;=12;i++)mon[M[i]]=sprintf("%02d",i)}} !s[$1]++{{printf "%-8s %s-%s-%02d %s  ",$1,$6,mon[$3],$4,$5;for(i=7;i&lt;=NF;i++)printf "%s ",$i;print ""}}'</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdPsCalib').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
  <p style="margin:.5rem 0 .2rem;">Stop one calibration by its <strong>PGID</strong>
  (first column above). The leading <code>-</code> targets the whole process group,
  so the driver and all its workers go together:</p>
  <div style="margin:.1rem 0 .35rem;">
    <label for="calibKillPgid" style="display:block;margin-bottom:.2rem;font-size:.78rem;color:var(--text2);">Calibration PGID to kill:</label>
    <input type="text" id="calibKillPgid" name="calibKillPgid" value="" placeholder="e.g. 58344"
      oninput="document.getElementById('cmdKillCalib').textContent='kill -9 -'+((this.value||'').trim()||'&lt;pgid&gt;');"
      style="width:100%;box-sizing:border-box;font-size:.78rem;font-family:'JetBrains Mono',monospace;padding:.35rem .5rem;border:1px solid var(--border);border-radius:6px;background:var(--bg,#fff);color:var(--text);"/>
  </div>
  <div style="{snippet_css}">
    <code id="cmdKillCalib" style="{snippet_code_css}">kill -9 -&lt;pgid&gt;</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdKillCalib').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
</div>
""")

        # ── HPC (Apptainer / Singularity) — copy-to-cluster code snippets ──
        # Replace the old "folders to copy" checklist with ready-to-run shell:
        # an auto-generated SLURM sbatch, an rsync copy that preserves the
        # local layout under ONE HPC base dir, a one-time path-remap (so every
        # baked-in absolute path re-points to its HPC copy), and a submit
        # command.  All the local source paths are baked in; the user only
        # edits HPC_USER / HPC_HOST / HPC_BASE / SIF and the SLURM account.
        _supp_dir = os.path.dirname(cal_script_dir)  # supporting_scripts (1_/2_/3_)
        _exe = (container_config.get("executable_path", "")
                or model_config.get("executable_path", ""))
        # The basin's openWQ run dir (e.g. 0_SUMMA_OPENWQ / 0_MIZUROUTE_OPENWQ) —
        # where the master + openwq_in live.  Prefer dir2save_input_files over the
        # EXECUTABLE's dir: the compiled binary sits in a SEPARATE openWQ clone
        # (and is rebuilt on the HPC anyway), so using its path makes the domain
        # commonpath collapse to the whole openwq_code root -> the copy then rsyncs
        # every clone / basin / backup (tens of thousands of files).
        _model_run_dir = (model_config.get("dir2save_input_files", "")
                          or (os.path.dirname(os.path.abspath(_exe)) if _exe else "")
                          or "")
        _river_shp = observation_config.get("river_network_shapefile") or ""
        _basin_shp = observation_config.get("basin_shapefile") or ""
        _shp_dirs = [os.path.dirname(p) for p in (_river_shp, _basin_shp) if p]
        _dom_parts = [d for d in ([_model_run_dir] + _shp_dirs) if d]
        try:
            _domain_dir = (os.path.commonpath(_dom_parts)
                           if len(_dom_parts) > 1
                           else (_dom_parts[0] if _dom_parts else ""))
        except ValueError:
            _domain_dir = _model_run_dir
        _mc_dir = (os.path.dirname(os.path.abspath(model_config_path))
                   if model_config_path else "")
        _run_local = os.path.join(_save_dir, _run_script_name)
        # Source trees to copy + the common local root for the path-remap.
        # (rsync -R with the "/./" marker copies each tree RELATIVE to the common
        # root, so re-pointing is just: <common_root>  ->  $HPC_BASE.)
        # Only the calibration_lib PACKAGE is needed at run time (the run-script
        # does `from calibration_lib import ...`) - NOT the whole supporting_scripts
        # tree (other numbered folders, templates, HTML guides...).
        #
        # Anchor it on the ACTIVE PROJECT folder - the common parent of the model
        # config + domain + work dir (e.g. ".../century_basins_tested") - via the
        # project's OWN "3_Calibration" entry (typically a symlink to the openWQ
        # clone).  This way nothing is pulled from an unrelated host-model clone
        # and every copied path stays under the project (=> clean
        # $HPC_BASE/3_Calibration/calibration_lib).  Falls back to calibration_lib's
        # resolved location only when the project has no 3_Calibration of its own.
        _proj_parts = [os.path.abspath(d) for d in (_mc_dir, _domain_dir, _save_dir) if d]
        try:
            _project_root = (os.path.commonpath(_proj_parts) if len(_proj_parts) > 1
                             else (_proj_parts[0] if _proj_parts else cal_script_dir))
        except ValueError:
            _project_root = cal_script_dir
        _proj_calib_lib = os.path.join(_project_root, "3_Calibration", "calibration_lib")
        if os.path.isdir(_proj_calib_lib):
            _calib_lib_src = _proj_calib_lib                       # project path (often a symlink)
            _calib_lib_dir = os.path.join(_project_root, "3_Calibration")
        else:
            _calib_lib_src = os.path.join(cal_script_dir, "calibration_lib")
            _calib_lib_dir = cal_script_dir
        # calibration_lib is NOT copied: on the HPC it is used from the user's
        # already-cloned openWQ repo (the "openWQ clone path on the HPC" field),
        # via the OWQ_CALIB_LIB_DIR env var the sbatch exports.  We only ship the
        # project's model config + domain inputs + the calibration work dir.
        _src_roots = [os.path.abspath(d) for d in
                      (_mc_dir, _domain_dir, _save_dir) if d]
        # de-dup + drop any root that's a subpath of another (rsync -R of the
        # parent already carries it).
        _src_roots = sorted(set(_src_roots))
        _src_roots = [d for d in _src_roots
                      if not any(d != o and d.startswith(o + os.sep)
                                 for o in _src_roots)]
        try:
            _common_root = (os.path.commonpath(
                _src_roots + [os.path.abspath(_run_local),
                              os.path.abspath(model_config_path or _supp_dir),
                              os.path.abspath(calibration_work_dir or _supp_dir)])
                if _src_roots else "")
        except ValueError:
            _common_root = ""
        # If everything to copy lives inside the project folder, the common root
        # collapses to that folder - which would STRIP it from the HPC layout
        # (giving $HPC_BASE/1_Model_Config...).  Anchor one level UP so the project
        # folder is preserved as a clean top level: $HPC_BASE/<project>/...  (not
        # the full local path, not its bare contents).
        if (_common_root
                and os.path.normpath(_common_root) == os.path.normpath(_project_root)):
            _parent = os.path.dirname(_common_root)
            if _parent and _parent not in ("/", ""):
                _common_root = _parent
        _remap_ok = bool(_common_root) and _common_root not in ("/", "")

        # ── 0. SLURM job file ──
        # The sbatch is built in the browser (Execution tab) from the SLURM
        # form fields + this run-script path, and saved there with the
        # "Save .sbatch" button.  We only need its name + local save path
        # here so the copy snippet can rsync it to the cluster.
        _sbatch_name = f"{_calib_stem}.sbatch"
        _sbatch_local = os.path.join(_save_dir, _sbatch_name)

        # Baked local paths handed to the browser so the "copy & run" block in
        # the HPC section can be assembled (pre-filled) from the Execution-tab
        # fields — the user edits nothing, just pastes & runs.
        # Host-model setup dirs in the domain to KEEP, by basename: the active
        # model-run dir (e.g. 0_SUMMA_OPENWQ) + the calibration work dir.  The copy
        # then drops sibling host-model setups (e.g. 0_MIZUROUTE_OPENWQ) that are
        # irrelevant to THIS run.
        _keep_dirs = []
        for _kd in (_model_run_dir,
                    os.path.abspath(calibration_work_dir) if calibration_work_dir else ""):
            _b = os.path.basename(_kd.rstrip(os.sep)) if _kd else ""
            if _b and _b not in _keep_dirs:
                _keep_dirs.append(_b)
        # CONTAINER prefix the model's config files use for the project (e.g.
        # "/code/openwq_code"), parsed from the fileManager/control file.  The HPC
        # Apptainer bind maps $HPC_BASE -> this prefix so every baked container
        # path (SUMMA fileManager, mizuRoute control, ...) resolves to the copied
        # data - identically for any host-model coupling.
        _container_prefix = ""
        _proj_folder = (os.path.basename(_project_root.rstrip(os.sep))
                        if _project_root else "")
        # SUMMA -> fileManager, mizuRoute -> .control; current templates put
        # either under file_manager_path, but accept control_file_path too.
        _fm = ((container_config.get("file_manager_path")
                or container_config.get("control_file_path") or "")
               if container_config else "")
        if _proj_folder and _fm and os.path.isfile(_fm):
            try:
                import re as _re
                _fm_txt = open(_fm, encoding="utf-8", errors="ignore").read()
                _pm = _re.search(r"(/\S*?)/" + _re.escape(_proj_folder) + r"/", _fm_txt)
                if _pm:
                    _container_prefix = _pm.group(1)   # e.g. /code/openwq_code
            except Exception:
                _container_prefix = ""
        # Also KEEP any domain subdir the control file READS FROM.  mizuRoute
        # routes SUMMA's runoff, so its <input_dir> points into a SIBLING dir
        # (e.g. 0_SUMMA_OPENWQ/summa_out) — that dir must be copied too, or the
        # model can't find its runoff / param.nml and aborts (MPI_ABORT).  Parse
        # the control file's dir entries and keep the component just below the
        # domain folder.
        _domain_b = (os.path.basename(os.path.dirname(_model_run_dir.rstrip(os.sep)))
                     if _model_run_dir else "")
        if _domain_b and _fm and os.path.isfile(_fm):
            try:
                import re as _re3
                _fmtxt2 = open(_fm, encoding="utf-8", errors="ignore").read()
                for _mm in _re3.finditer(
                        r"(?:<(?:input_dir|ancil_dir|output_dir)>\s*|"
                        r"(?:forcingPath|settingsPath|outputPath)\s+')"
                        r"([^\n'!<]+)", _fmtxt2):
                    _pp = _mm.group(1).strip().rstrip('/').split('/')
                    if _domain_b in _pp:
                        _ix = _pp.index(_domain_b)
                        if _ix + 1 < len(_pp) and _pp[_ix + 1] \
                                and _pp[_ix + 1] not in _keep_dirs:
                            _keep_dirs.append(_pp[_ix + 1])
            except Exception:
                pass
        # SUMMA with internally coupled mizuRoute: the TOML names the folders of
        # the routing namelist, hydrofabric and remapping file; keep them too
        _toml_hpc = (container_config or {}).get("mizuroute_config_path") or ""
        if _domain_b and _toml_hpc and os.path.isfile(_toml_hpc):
            try:
                import re as _re4
                _tomltxt = open(_toml_hpc, encoding="utf-8", errors="ignore").read()
                for _mm in _re4.finditer(
                        r"(?:namelist_path|hfabric_path|remap_path)\s*=\s*\"([^\"]+)\"", _tomltxt):
                    _pp = _mm.group(1).strip().rstrip('/').split('/')
                    if _domain_b in _pp:
                        _ix = _pp.index(_domain_b)
                        if _ix + 1 < len(_pp) and _pp[_ix + 1] \
                                and _pp[_ix + 1] not in _keep_dirs:
                            _keep_dirs.append(_pp[_ix + 1])
                _tp = os.path.basename(os.path.dirname(os.path.dirname(os.path.abspath(_toml_hpc))))
                _tsub = os.path.basename(os.path.dirname(os.path.abspath(_toml_hpc)))
                if _tp == _domain_b and _tsub and _tsub not in _keep_dirs:
                    _keep_dirs.append(_tsub)
            except Exception:
                pass
        # Code record: the git state of the openWQ clone whose calibration_lib +
        # config_support_lib this report ships (written into every job's
        # owq_code_version.json). Uncommitted changes make a calibration that
        # cannot be rebuilt from git, so they are named here and in the record.
        def _git_state(_p):
            import subprocess as _sp
            try:
                _h = _sp.run(["git", "-C", _p, "rev-parse", "HEAD"], stdout=_sp.PIPE,
                             stderr=_sp.DEVNULL, universal_newlines=True).stdout.strip()
                if not _h:
                    return {"path": _p, "git": False}
                _br = _sp.run(["git", "-C", _p, "rev-parse", "--abbrev-ref", "HEAD"], stdout=_sp.PIPE,
                              stderr=_sp.DEVNULL, universal_newlines=True).stdout.strip()
                _st = _sp.run(["git", "-C", _p, "status", "--porcelain", "--untracked-files=no"],
                              stdout=_sp.PIPE, stderr=_sp.DEVNULL, universal_newlines=True).stdout
                _dirty = [x[3:] for x in _st.splitlines() if x.strip()]
                return {"path": _p, "commit": _h, "branch": _br, "dirty": bool(_dirty),
                        "dirty_files": _dirty[:50]}
            except Exception:
                return {"path": _p, "git": False}
        _code_versions = {"generated_utc": datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),
                          "openwq_clone": _git_state(os.path.dirname(_supp_dir))}
        if (_code_versions["openwq_clone"] or {}).get("dirty"):
            logger.warning("Code record: the openWQ clone %s has uncommitted changes (%s) - a calibration "
                           "run from this report cannot be rebuilt from git. Commit them first.",
                           os.path.dirname(_supp_dir),
                           ", ".join(_code_versions["openwq_clone"].get("dirty_files", [])[:5]))
        _hpc_baked = {
            "code_versions": _code_versions,
            "src_roots": _src_roots,
            "common_root": _common_root,
            "run_local": _run_local,
            "mc_path": model_config_path or "",
            "local_owq_clone": os.path.dirname(_supp_dir),
            # Hermetic deploy: ship the EXACT calibration_lib + config_support_lib that
            # generated these configs so the HPC run is version-locked to them (not to
            # the git state of a separately-cloned openWQ on the cluster).
            "calib_lib_src": _calib_lib_src,
            "config_support_lib_src": os.path.join(_supp_dir, "1_Model_Config", "config_support_lib"),
            "h5_support_lib_src": os.path.join(_supp_dir, "2_Read_Outputs", "hdf5_support_lib"),
            "sbatch_local": _sbatch_local,
            "sbatch_name": _sbatch_name,
            "work_dir": calibration_work_dir or "",
            "remap_ok": bool(_remap_ok),
            "keep_dirs": _keep_dirs,
            "container_prefix": _container_prefix,
            # LISFLOOD (runtime "native"): the host model + its settings XML,
            # whose OpenWQRecordDir / StepStart the calibration reads (zone
            # topology, model period), so the re-point step rewrites it too.
            "hostmodel": str((model_config or {}).get("hostmodel") or "").strip().lower(),
            "lisflood_xml": (str((model_config or {}).get("file_manager_path") or "")
                             if str((model_config or {}).get("hostmodel") or "").strip().lower()
                             == "lisflood" else ""),
        }

        H.append(f"""
</div>
{_step_header(3, "Run on HPC (Apptainer / Singularity)", collapsible=True, body_id="step3body")}
<div style="padding:0 1.2rem;font-size:.82rem;color:var(--text2);line-height:1.6;">
  <p style="margin:.1rem 0 .5rem;">In the <strong>Execution</strong> tab set
  <strong>Container runtime&nbsp;=&nbsp;apptainer</strong> and fill in the
  <strong>HPC details</strong> + <strong>SLURM</strong> fields. The job file and the
  copy&amp;run commands below fill in automatically from those fields &mdash; no editing
  required.</p>

  <div style="margin:.4rem 0 .9rem;padding:.6rem .8rem;border:1px dashed var(--border);border-radius:8px;">
    <p style="margin:0 0 .35rem;font-weight:600;color:var(--text);">Submission mode &mdash; choose this first</p>
    <label style="display:block;margin:.12rem 0;font-size:.8rem;cursor:pointer;">
      <input type="radio" name="submit_mode" value="single" checked onchange="updateSubmitAll()">
      Single job &mdash; submit only THIS calibration (the <code>.sbatch</code> below).</label>
    <label style="display:block;margin:.12rem 0;font-size:.8rem;cursor:pointer;">
      <input type="radio" name="submit_mode" value="aggregate" onchange="updateSubmitAll()">
      Aggregate &mdash; one command submits this calibration PLUS the ones you list below, each as its
      own independent job (its own wall-time &amp; <code>--resume</code>).</label>
    <label style="display:block;margin:.12rem 0;font-size:.8rem;cursor:pointer;">
      <input type="radio" name="submit_mode" value="pack" onchange="updateSubmitAll()">
      Pack &mdash; ONE job runs this calibration AND the ones you list below side by side on the same
      node, so their runs keep all its cores busy (each uses its own <em>Parallel model runs</em>).</label>
    <div id="packBox" style="display:none;margin-top:.5rem;">
      <p style="margin:.1rem 0 .2rem;font-size:.76rem;color:var(--text2);">
        Run scripts (<code>..._run.py</code>) of the other calibrations to run in this job, one per
        line: the local path you saved each to (auto-mapped to <code>$HPC_BASE</code>), or a path
        already relative to <code>$HPC_BASE</code>. Deploy each one first with steps 3.3 + 3.4 of
        ITS own setup report. Their parallel runs together may exceed the node's cores: the
        operating system shares the cores, so none sits idle while another calibration waits.
        Optional after each path: <code>WORKERS MAX</code> = its parallel runs while the whole pack
        runs, and the most it may use (memory) once others have FINISHED - e.g.
        <code>.../danube/0_LISFLOOD_OPENWQ_calibration/calibration_config_danube_run.py 32 128</code>.
        With numbers, each job gives the cores of the finished calibrations (their run script wrote
        <code>CALIBRATION_COMPLETE.txt</code>) to the ones still running, in proportion to WORKERS,
        up to MAX; finished ones are not started again.</p>
      <label style="display:block;margin:.3rem 0;font-size:.76rem;">This calibration in the pack: max parallel runs once others have finished (memory; blank = its Parallel model runs)
        <input type="number" id="pack_own_max" min="1" step="1" oninput="updateSubmitAll()" style="width:6rem;margin-left:.4rem;"></label>
      <textarea id="sibling_runs" rows="3" oninput="updateSubmitAll()"
        placeholder="/path/to/basins/danube/0_LISFLOOD_OPENWQ_calibration/calibration_config_danube_run.py"
        style="width:100%;box-sizing:border-box;background:var(--code-bg,#1e293b);color:#e2e8f0;
        border:1px solid var(--code-border,#334155);border-radius:6px;padding:.4rem .6rem;
        font-family:'JetBrains Mono',monospace;font-size:.72rem;line-height:1.5;"></textarea>
    </div>
    <div id="submitAllBox" style="display:none;margin-top:.5rem;">
      <p style="margin:.1rem 0 .2rem;font-size:.76rem;color:var(--text2);">
        Other <code>.sbatch</code> files to submit together (one per line). Paste the local path you
        saved each to (auto-mapped to <code>$HPC_BASE</code>), or a path already relative to
        <code>$HPC_BASE</code>. This calibration's own job is always included.</p>
      <textarea id="sibling_sbatches" rows="3" oninput="updateSubmitAll()"
        placeholder="/path/to/.../0_P3C_RNT/..._rnt.sbatch&#10;/path/to/.../0_P3C_EQ/..._eq.sbatch"
        style="width:100%;box-sizing:border-box;background:var(--code-bg,#1e293b);color:#e2e8f0;
        border:1px solid var(--code-border,#334155);border-radius:6px;padding:.4rem .6rem;
        font-family:'JetBrains Mono',monospace;font-size:.72rem;line-height:1.5;"></textarea>
      <p style="margin:.35rem 0 0;font-size:.72rem;color:var(--text3);">
        &#10142;&nbsp;The ready-to-run command that submits all of these is generated below in
        <strong>step 3.5</strong> &mdash; it adapts automatically to the files you list here, so
        there is nothing separate to save.</p>
    </div>
  </div>

  <p style="margin:.5rem 0 .15rem;font-weight:600;color:var(--text);">
    Run these blocks in order. The simplest way is from <strong>your LOCAL terminal</strong>
    &mdash; each one connects to the HPC for you (<code>rsync</code>/<code>ssh</code>), so
    you'll be asked for your HPC password and you don't need to log in first.
    Steps <strong>3.4</strong> and <strong>3.5</strong> <em>also</em> work if you've already
    <code>ssh</code>-ed into the cluster &mdash; they auto-detect that and run there
    directly. (Step <strong>3.3</strong> copies <em>from</em> your laptop, so it always
    runs locally.)</p>

  <p style="margin:.5rem 0 .15rem;font-weight:600;color:var(--text);">
    3.1 &mdash; Save the SLURM job file (<code>{html_lib.escape(_sbatch_name)}</code>) next to your
    run script:</p>
  <div style="font-size:.72rem;color:var(--text3);word-break:break-all;line-height:1.45;margin:.1rem 0 .5rem;"
       title="{html_lib.escape(_sbatch_local)}">
    Save to: <code id="sbatchSaveHint" style="font-size:.68rem;">{html_lib.escape(_sbatch_local)}</code>
    <button id="copySbatchHintBtn" onclick="copySbatchHint()" title="Copy path to clipboard"
        style="margin-left:.4rem;font-size:.62rem;padding:.05rem .4rem;
        background:rgba(0,102,204,.1);border:1px solid var(--border);
        color:var(--primary);border-radius:4px;cursor:pointer;
        font-family:inherit;white-space:nowrap;vertical-align:baseline;">Copy</button>
  </div>
  <details class="owq-hpc-step" style="margin:.1rem 0 .4rem;">
  <summary style="cursor:pointer;font-weight:600;font-size:.8rem;padding:.4rem .2rem;color:var(--text);">
    Generated <code>.sbatch</code> job file &mdash; click to view</summary>
  <div style="margin:.35rem 0 .5rem;">
    <pre id="sbatchPreview" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>
  </details>
  <button id="saveSbatchBtn" onclick="downloadSbatch()"
      style="font-size:.8rem;padding:.4rem .95rem;font-weight:600;
      background:linear-gradient(135deg,rgba(0,102,204,.18),rgba(0,168,107,.18));
      border:1px solid var(--border);color:var(--secondary);border-radius:7px;
      cursor:pointer;margin:.1rem 0 .7rem;">Save .sbatch</button>

  <details class="owq-hpc-step" style="margin:.1rem 0;border-top:1px solid var(--border);">
  <summary style="cursor:pointer;font-weight:600;font-size:.82rem;padding:.45rem .2rem;color:var(--text);">
    3.2 &mdash; Set up the Python environment on the HPC <strong>(one-time)</strong></summary>
  <div style="margin:.15rem 0 .4rem;padding:.4rem .6rem;font-size:.74rem;
       background:rgba(37,99,235,.10);border:1px solid rgba(37,99,235,.40);
       border-left:3px solid #2563eb;border-radius:6px;color:var(--text);line-height:1.5;">
    <strong style="color:#1d4ed8;">&#8505; Do this once.</strong> The calibration
    <strong>driver</strong> runs on the compute node and needs Python packages
    (<code>numpy</code>, <code>scipy</code>, <code>pandas</code>, <code>h5py</code>,
    <code>netCDF4</code>, <code>SALib</code>&hellip;). This block builds a virtual env
    from the <code>requirements.txt</code> already in your cloned openWQ &mdash; on the
    <strong>login node</strong>, because compute nodes usually have no internet for
    <code>pip</code>. It builds <code>$HPC_BASE/calib_venv</code>, which
    <strong>the job auto-activates</strong> when your <em>Modules to load</em> line
    doesn't activate an env of its own &mdash; so once you run this, the job uses the
    exact same env. If the deps are missing at run time the job stops immediately with
    a pointer back to this step (no silent skips, no deep crash).
  </div>
  <div style="position:relative;margin:.2rem 0 .7rem;">
    <button onclick="copyHpcRun(this,'hpcRunEnv')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunEnv" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  </details>
  <details class="owq-hpc-step" style="margin:.1rem 0;border-top:1px solid var(--border);">
  <summary style="cursor:pointer;font-weight:600;font-size:.82rem;padding:.45rem .2rem;color:var(--text);">
    3.3 &mdash; Copy code &amp; inputs to the HPC</summary>
  <div style="margin:.15rem 0 .4rem;padding:.4rem .6rem;font-size:.74rem;
       background:rgba(217,119,6,.10);border:1px solid rgba(217,119,6,.45);
       border-left:3px solid #d97706;border-radius:6px;color:var(--text);line-height:1.5;">
    <strong style="color:#b45309;">&#9888; Note:</strong> the openWQ
    <code>.sif</code> is <strong>not</strong> copied &mdash; you must
    <strong>build it on the HPC</strong> (the copy block below shows the command).
    It is expected at:
    <code id="sifExpectedPath" style="word-break:break-all;">$HPC_BASE/openwq.sif</code>
  </div>
  <div style="position:relative;margin:.2rem 0 .7rem;">
    <button onclick="copyHpcRun(this,'hpcRunCopy')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunCopy" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  </details>
  <details class="owq-hpc-step" style="margin:.1rem 0;border-top:1px solid var(--border);">
  <summary style="cursor:pointer;font-weight:600;font-size:.82rem;padding:.45rem .2rem;color:var(--text);">
    3.4 &mdash; Re-point the absolute paths to the HPC (run once)</summary>
  <div style="position:relative;margin:.2rem 0 .7rem;">
    <button onclick="copyHpcRun(this,'hpcRunRemap')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunRemap" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  </details>
  <details class="owq-hpc-step" style="margin:.1rem 0;border-top:1px solid var(--border);">
  <summary id="hpcSubmitSummary" style="cursor:pointer;font-weight:600;font-size:.82rem;padding:.45rem .2rem;color:var(--text);">
    3.5 &mdash; Submit the SLURM job</summary>
  <div class="owq-single-only" style="margin:.15rem 0 .4rem;padding:.4rem .6rem;font-size:.74rem;
       background:rgba(37,99,235,.10);border:1px solid rgba(37,99,235,.40);
       border-left:3px solid #2563eb;border-radius:6px;color:var(--text);line-height:1.5;">
    <strong style="color:#1d4ed8;">&#8505; This runs on the cluster.</strong>
    Submitting hands the job to the HPC's <strong>SLURM scheduler</strong>, which only
    exists on the cluster &mdash; so the actual <code>sbatch</code> always executes there.
    The block figures out how to reach it: run it <strong>from your laptop</strong> and it
    <code>ssh</code>-es in to submit for you; run it <strong>after logging into the
    HPC</strong> (<code>ssh&nbsp;$HPC_USER@$HPC_HOST</code>) and it calls <code>sbatch</code>
    directly. Either way works &mdash; nothing to edit.
  </div>
  <div class="owq-agg-only" style="display:none;margin:.15rem 0 .4rem;padding:.4rem .6rem;font-size:.74rem;
       background:rgba(37,99,235,.10);border:1px solid rgba(37,99,235,.40);
       border-left:3px solid #2563eb;border-radius:6px;color:var(--text);line-height:1.5;">
    <strong style="color:#1d4ed8;">&#8505; Aggregate.</strong> The command below submits
    <strong>every calibration you listed</strong> in the Submission-mode box (this one + the
    siblings) as independent jobs. Run it <strong>on the HPC login node</strong>
    (<code>ssh&nbsp;$HPC_USER@$HPC_HOST</code> first). Each listed calibration must first be
    deployed with steps <strong>3.3</strong> + <strong>3.4</strong> from <em>its own</em> report;
    any not yet on the HPC are skipped with a note.
  </div>
  <div style="position:relative;margin:.2rem 0 .7rem;">
    <button onclick="copyHpcRun(this,'hpcRunSubmit')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunSubmit" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  </details>
  <details class="owq-hpc-step" style="margin:.1rem 0;border-top:1px solid var(--border);">
  <summary id="hpcContinueSummary" style="cursor:pointer;font-weight:600;font-size:.82rem;padding:.45rem .2rem;color:var(--text);">
    3.6 &mdash; Continue a run that is already on the cluster (optional)</summary>
  <div style="margin:.15rem 0 .4rem;padding:.4rem .6rem;font-size:.74rem;
       background:rgba(37,99,235,.10);border:1px solid rgba(37,99,235,.40);
       border-left:3px solid #2563eb;border-radius:6px;color:var(--text);line-height:1.5;">
    <strong style="color:#1d4ed8;">&#8505; For a run you already submitted.</strong>
    Use this instead of 3.3&ndash;3.5 when the calibration is <strong>already on the cluster</strong>
    and you changed a setting above that a continuation can take: more evaluations, a
    <strong>final polish</strong> added to a finished sub-basin cascade, a longer wall time.
    Save the run script and the job script again first. The block copies <strong>only those two
    files</strong> (the evaluations, results and logs on the cluster stay as they are, and the
    two files it replaces are kept), re-points their paths as step 3.4 does, and submits with
    <code>--resume</code>. Steps 3.3 and 3.5 are for a <em>first</em> submission: 3.3 copies the
    whole local folder over the cluster's and 3.5 starts a fresh run.
  </div>
  <div style="position:relative;margin:.2rem 0 .7rem;">
    <button onclick="copyHpcRun(this,'hpcRunContinue')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunContinue" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  </details>

  <div class="hint" style="margin-top:.3rem;">
    Together these copy your code + inputs + the <code>.sif</code> under one
    <code>$HPC_BASE</code>, re-point every absolute path to the cluster, and submit the
    job. The heavy GRQA / Copernicus processing is <strong>reused</strong> and the
    &gt;1&nbsp;GB raw GRQA database is <strong>not</strong> copied. When the job
    finishes, <strong>fetch and open the results in step&nbsp;4 below</strong>.
  </div>
</div>

</div>
{_step_header(4, "View the results", collapsible=True, body_id="step4body")}
<div style="padding:0 1.2rem .6rem;font-size:.82rem;color:var(--text2);line-height:1.6;">

  <style>summary.owq-sum::after{{content:"▸";font-size:1.2em;}}details[open]>summary.owq-sum::after{{content:"▾";}}</style>
  <details><summary class="owq-sum" style="{_subhdr_css}cursor:pointer;">&#128187;&nbsp;Local (Docker)</summary>
  <p style="margin:.1rem 0 .35rem;">When you run locally (step&nbsp;2) the script
  auto-generates the interactive results report and opens it when the run finishes. To
  watch progress <strong>while it's still running</strong> (e.g. during the long
  influential-parameters screening), open a <em>second</em> terminal and regenerate the
  report from the current on-disk state &mdash; it rebuilds from the newest checkpoint
  with an &ldquo;in&nbsp;progress&rdquo; note until the run completes:</p>
  <div style="{snippet_css}">
    <code id="cmdReport" style="{snippet_code_css}">{report_cmd}</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdReport').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>
  <div style="font-size:.72rem;color:var(--text3);margin:.1rem 0 .3rem;">
    Or just open the last-rendered report file directly (no regeneration):</div>
  <div style="{snippet_css}">
    <code id="cmdResults" style="{snippet_code_css}">{open_cmd} {html_lib.escape(results_path)}</code>
    <button style="{copy_btn_css}"
      onclick="navigator.clipboard.writeText(document.getElementById('cmdResults').textContent);this.textContent='Copied!';setTimeout(()=>this.textContent='Copy',1500)">Copy</button>
  </div>

  </details>

  <details style="margin-top:1.1rem;"><summary class="owq-sum" style="{_subhdr_css}cursor:pointer;">&#128421;&nbsp;On HPC (Apptainer / Singularity)</summary>
  <p style="margin:.1rem 0 .35rem;font-size:.74rem;color:var(--text2);line-height:1.5;">After you submit
  the job (step&nbsp;3), run these from your laptop to monitor it and fetch results &mdash; most work
  <strong>even while the job is still running</strong>.</p>

  <div style="margin:.5rem 0 .12rem;font-size:.74rem;color:var(--text2);line-height:1.5;">
    <strong>1) Check job status</strong> &mdash; every job you have run, oldest&nbsp;&rarr;&nbsp;newest, with its status (PENDING / RUNNING / COMPLETED / FAILED&hellip;); first column is the JOBID.</div>
  <div style="position:relative;margin:.2rem 0 .3rem;">
    <button onclick="copyHpcRun(this,'hpcRunStatus')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunStatus" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  <div style="margin:.6rem 0 .12rem;font-size:.74rem;">
    <label for="slurm_jobid" style="display:block;margin-bottom:.2rem;color:var(--text2);">
      SLURM job ID (from the job list above):</label>
    <input class="form-input" type="text" id="slurm_jobid" name="slurm_jobid"
      value="" placeholder="e.g. 12345678"
      style="width:100%;box-sizing:border-box;font-size:.72rem;font-family:'JetBrains Mono',monospace;"/>
  </div>
  <div style="margin:.15rem 0 .12rem;font-size:.74rem;color:var(--text2);line-height:1.5;">
    <strong>2) Open the SLURM output</strong> (<code>.out</code>) for that job &mdash; pulls it locally and opens it.</div>
  <div style="position:relative;margin:.2rem 0 .3rem;">
    <button onclick="copyHpcRun(this,'hpcRunSlurmOut')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunSlurmOut" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  <details style="margin:.6rem 0 .3rem;"><summary style="font-size:.74rem;color:var(--text2);line-height:1.5;cursor:pointer;">
    <strong>3) Cancel the job</strong> on the cluster (uses the SLURM job ID above).</summary>
  <div style="position:relative;margin:.2rem 0 .3rem;">
    <button onclick="copyHpcRun(this,'hpcRunCancel')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunCancel" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>
  </details>

  <div style="margin:.7rem 0 .12rem;font-size:.74rem;color:var(--text2);line-height:1.5;">
    <strong>4) Build Calibration Results report and pull results.</strong> Rebuilds it on the cluster from the latest
    <code>results/</code> (does <em>not</em> run the model), then pulls the self-contained report to
    your laptop &mdash; works even mid-run, like a local <code>--report</code>.</div>
  <div style="margin:.1rem 0 .35rem;padding:.4rem .6rem;font-size:.72rem;
       background:rgba(37,99,235,.10);border:1px solid rgba(37,99,235,.40);
       border-left:3px solid #2563eb;border-radius:6px;color:var(--text);line-height:1.5;">
    <strong style="color:#1d4ed8;">&#8505; Run anytime, even mid-run.</strong>
    Pulls only the self-contained report (every plot embedded), never the <code>results/</code>
    folder, and asks before overwriting. Set the local save folder below.</div>
  <div style="margin:.15rem 0 .45rem;font-size:.74rem;">
    <label for="fetch_dest" style="display:block;margin-bottom:.2rem;color:var(--text2);">
      Save the report to (local folder):</label>
    <input class="form-input" type="text" id="fetch_dest" name="fetch_dest"
      value="{html_lib.escape(_save_dir)}"
      style="width:100%;box-sizing:border-box;font-size:.72rem;font-family:'JetBrains Mono',monospace;"/>
  </div>
  <div style="position:relative;margin:.2rem 0 .3rem;">
    <button onclick="copyHpcRun(this,'hpcRunFetch')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunFetch" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>
  <div style="margin:.45rem 0 .12rem;font-size:.74rem;color:var(--text2);line-height:1.5;">
    <strong>Open the pulled report</strong> locally.</div>
  <div style="position:relative;margin:.2rem 0 .3rem;">
    <button onclick="copyHpcRun(this,'hpcRunOpen')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunOpen" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  <div style="margin:.7rem 0 .12rem;font-size:.74rem;color:var(--text2);line-height:1.5;">
    <strong>5) Open a shell in this basin folder</strong> on the cluster (browse <code>results/</code>, etc.).</div>
  <div style="position:relative;margin:.2rem 0 .3rem;">
    <button onclick="copyHpcRun(this,'hpcRunOpenFolder')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunOpenFolder" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>

  <details style="margin:.7rem 0 .15rem;">
  <summary style="cursor:pointer;font-size:.74rem;color:var(--text2);font-weight:600;line-height:1.5;">6) Optional &mdash; pull the full <code>results/</code> folder</summary>
  <div style="margin:.3rem 0 .15rem;font-size:.74rem;color:var(--text2);line-height:1.5;">
    Raw best parameters, matched data, convergence &amp; correlation plots, history JSONs.
    It writes into <code>&lt;folder&gt;/results</code> and <strong>asks before
    overwriting</strong> if that folder is not empty &mdash; so it won't silently
    clobber a local run's results.</div>
  <div style="position:relative;margin:.2rem 0 .3rem;">
    <button onclick="copyHpcRun(this,'hpcRunFetchResults')"
      style="position:absolute;top:.4rem;right:.4rem;background:rgba(255,255,255,.12);
      border:1px solid rgba(255,255,255,.25);color:#e2e8f0;padding:.18rem .6rem;
      border-radius:5px;font-size:.66rem;cursor:pointer;font-family:inherit;">Copy</button>
    <pre id="hpcRunFetchResults" style="background:var(--code-bg,#1e293b);color:#e2e8f0;
      border:1px solid var(--code-border,#334155);
      border-radius:8px;padding:.7rem .9rem;margin:0;max-height:300px;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere;
      font-family:'JetBrains Mono',monospace;font-size:.73rem;line-height:1.55;">Loading&#8230;</pre>
  </div>
  </details>
  </details>
</div>
</div>
""")
        H.append('</div>')  # script-pane
        H.append('</div>')  # panes-row

        # ── Action Bar (Bottom) ──
        H.append('<div class="action-bar">')
        H.append('<span class="action-status" id="scriptStatus"></span>')
        H.append("""
<button class="theme-btn-compact" onclick="toggleTheme()" title="Toggle theme">
    <svg width="14" height="14" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2">
        <circle cx="12" cy="12" r="5"/><line x1="12" y1="1" x2="12" y2="3"/>
        <line x1="12" y1="21" x2="12" y2="23"/><line x1="4.22" y1="4.22" x2="5.64" y2="5.64"/>
        <line x1="18.36" y1="18.36" x2="19.78" y2="19.78"/><line x1="1" y1="12" x2="3" y2="12"/>
        <line x1="21" y1="12" x2="23" y2="12"/><line x1="4.22" y1="19.78" x2="5.64" y2="18.36"/>
        <line x1="18.36" y1="5.64" x2="19.78" y2="4.22"/>
    </svg>
</button>
""")
        H.append('</div>')  # action-bar

        H.append('</div>')  # split-layout

        # ── Theme toggle JS ──
        H.append(rh.build_theme_toggle_js())

        # ── Main interactive JS ──
        # Observation + model simulation periods drive the calibration /
        # validation split slider.  Either may be None (no obs data / control
        # file unreadable); the slider JS hides itself gracefully.
        try:
            _obs_period = _ci.get_observation_period(
                model_config, work_dir=calibration_work_dir)
        except Exception:
            _obs_period = None
        try:
            _sim_period = _ci.get_model_sim_period(model_config)
        except Exception:
            _sim_period = None
        try:
            _forcing_period = _ci.get_model_forcing_period(model_config)
        except Exception:
            _forcing_period = None

        H.append(_build_interactive_js(
            model_config_path=model_config_path,
            calibration_work_dir=calibration_work_dir,
            auto_extracted_parameters=auto_extracted_parameters,
            module_parameters=module_parameters,
            module_selections=module_selections,
            container_config=container_config,
            calib_lib_dir=_calib_lib_dir,
            report_stem=_calib_stem,
            observation_period=_obs_period,
            model_sim_period=_sim_period,
            model_forcing_period=_forcing_period,
            hpc_baked=_hpc_baked,
            model_chain_paths=model_chain_paths,
            default_calibration_period=default_calibration_period,
            default_spinup_period=default_spinup_period,
            chemical_species=_species_resolved,
            ml_attr=_ml_attr,
        ))

        H.append("</body></html>")

        with open(report_path, 'w', encoding='utf-8') as f:
            f.write("\n".join(H))

        logger.info(f"Interactive setup report saved to: {report_path}")
        return report_path

    except Exception as e:
        logger.error(f"Failed to generate interactive setup report: {e}")
        import traceback
        logger.debug(traceback.format_exc())
        return None


# =========================================================================
# Interactive Section Builders
# =========================================================================

def _build_interactive_summary(
    parameters: List[Dict],
    model_config: Dict[str, Any],
    observation_config: Dict[str, Any],
    total_params: int = 0,
    module_selections: Optional[Dict[str, Any]] = None,
    chain_models: Optional[List[Dict[str, Any]]] = None,
) -> str:
    """Summary KPIs for the interactive report."""
    if not total_params:
        total_params = len(parameters)
    bgc_template = os.path.basename(
        model_config.get("path2selected_NATIVE_BGC_FLEX_framework", "")
    )
    hostmodel = _ci.host_model_label(model_config) or "N/A"
    hostmodel_label = "Host Model"
    # Chained calibration: the KPI must list EVERY host model in the chain
    # (upstream -> target), not just the validated one — otherwise a chain
    # reads as a single-host-model calibration.
    if chain_models and len(chain_models) > 1:
        _hms = [str(cm.get("hostmodel_label") or cm.get("hostmodel") or cm.get("label") or "").strip()
                for cm in chain_models]
        _hms = [h for h in _hms if h]
        if _hms:
            hostmodel = " → ".join(_hms)   # e.g. summa -> mizuroute
            hostmodel_label = "Host Models (chain)"
    obs_source = observation_config.get("source", "skip").upper()

    # Count active modules
    n_modules = 0
    if module_selections:
        for key in ("bgc_active", "td_active", "ts_active",
                    "le_active", "si_active", "ss_active"):
            if module_selections.get(key):
                n_modules += 1

    kpis = [
        {"icon": "\U0001f4ca", "value": str(total_params), "label": "Calibration Params"},
        {"icon": "\U0001f9ea", "value": str(n_modules) if n_modules else "N/A",
         "label": "Active Modules"},
        {"icon": "\U0001f30a", "value": hostmodel, "label": hostmodel_label},
        {"icon": "\U0001f4c8", "value": obs_source, "label": "Observation Source"},
    ]

    return f"""
<div class="section" id="summary">
    <h2>Summary</h2>
    {rh.build_kpi_grid(kpis)}
    {rh.build_highlight_box(
        "<strong>How to use:</strong> Configure calibration settings using the "
        "tabs, then use the <em>Let's run the calibration&#8230;</em> panel on the "
        "right to save the script and run it locally or on HPC.",
        "info"
    )}
</div>
"""


def _zone_select_options(nz):
    """(value,label) options for the iz/zone dropdown: 'average all' + z1..zN."""
    opts = [("", "average all layers (default)")]
    for k in range(1, int(nz) + 1):
        opts.append((str(k), f"z{k} (layer {k})"))
    return opts


def _discover_cell_dims(output_dir, species_list=None):
    """Discover the coupled model's ACTUAL spatial structure from the openWQ
    output, generically (works for any host model).

    openWQ stores ``xyz_elements`` (shape ``(3, n_cells)``: rows = ix, iy, iz
    per cell) in every output HDF5.  We return ``(nx, ny, nz)`` = the largest
    number of distinct indices found in each dimension across the output
    compartments, so the (ix, iy, iz) selectors can size themselves to the real
    grid.  Returns ``None`` when no output exists yet (e.g. the model hasn't
    been run once) — the caller then falls back to host defaults."""
    import glob
    import os as _os
    try:
        import h5py
        import numpy as _np
    except Exception:
        return None
    h5dir = _os.path.join(output_dir or "", "openwq_out", "HDF5")
    files = (glob.glob(_os.path.join(h5dir, "*-main.h5"))
             or glob.glob(_os.path.join(h5dir, "*.h5")))
    if species_list:
        _sp = [str(s) for s in species_list]
        _pref = [f for f in files
                 if any(("@" + s) in _os.path.basename(f) for s in _sp)]
        files = _pref or files
    if not files:
        return None
    nx = ny = nz = 1
    for f in files[:40]:
        try:
            with h5py.File(f, "r") as hf:
                if "xyz_elements" not in hf:
                    continue
                xyz = _np.asarray(hf["xyz_elements"][:])
        except Exception:
            continue
        if xyz.ndim != 2 or xyz.shape[0] < 3:
            continue
        nx = max(nx, len({int(round(v)) for v in xyz[0]}))
        ny = max(ny, len({int(round(v)) for v in xyz[1]}))
        nz = max(nz, len({int(round(v)) for v in xyz[2]}))
    return (nx, ny, nz)


def _lisflood_replay_command(model_config: Dict[str, Any],
                             start_state: Optional[str] = None) -> str:
    """Default model command of a LISFLOOD-openWQ calibration (runtime
    "native"): one evaluation replays the LISFLOOD fluxes recorded by the
    coupling recorder (``OpenWQRecordDir`` of the LISFLOOD settings XML =
    ``file_manager_path``) through openWQ's Python bridge (``replay.py`` next
    to the fork's ``lisf1.py`` = ``executable_path``), with this evaluation's
    openWQ inputs. ``{eval_dir}`` / ``{master_json}`` are filled per evaluation.
    The Python is the one the openwq_py build was made for: ``OWQ_PYTHON`` if
    set, else a ``python3.X`` (X from the build's file name) of this conda
    installation, else ``python3``. Empty string for other hosts.
    ``start_state`` (calibration config ``start_state``): openWQ state saved by
    a previous replay (``--state-out``, e.g. the end of a spin-up); every
    evaluation then starts from it (``--state-in``) instead of the initial
    conditions."""
    import glob as _glob
    import re as _re
    import shutil as _sh
    import sys as _sys
    from pathlib import Path
    if str(model_config.get("hostmodel") or "").strip().lower() != "lisflood":
        return ""
    exe = str(model_config.get("executable_path") or "")
    replay = os.path.join(os.path.dirname(os.path.abspath(exe)), "lisflood", "openwq", "replay.py") if exe else ""
    record = ""
    xml = str(model_config.get("file_manager_path") or "")
    if xml and os.path.isfile(xml):
        m = _re.search(r'name="OpenWQRecordDir"\s+value="([^"]+)"',
                       open(xml, encoding="utf-8", errors="ignore").read())
        record = m.group(1) if m else ""
    py = os.environ.get("OWQ_PYTHON", "")
    if not py and replay:
        builds = _glob.glob(os.path.join(os.path.dirname(replay), "openwq_py.cpython-3*"
                                         + ("-darwin.so" if _sys.platform == "darwin" else "-linux-gnu.so")))
        m = _re.search(r"cpython-3(\d+)", os.path.basename(builds[0])) if builds else None
        if m:
            minor = m.group(1)
            base = Path(_sys.base_prefix)
            root = base.parent.parent if base.parent.name == "envs" else base
            cands = [str(c) for c in sorted(root.glob(f"envs/*/bin/python3.{minor}"))]
            _w = _sh.which(f"python3.{minor}")
            if _w:
                cands.append(_w)
            # the first one that can load the build (and numpy, which replay.py needs)
            import subprocess as _sp
            _probe = ("import sys; sys.path.insert(0, %r); import numpy, openwq_py"
                      % os.path.dirname(replay))
            for c in cands:
                try:
                    if _sp.run([c, "-c", _probe], capture_output=True, timeout=60).returncode == 0:
                        py = c
                        break
                except Exception:
                    continue
    py = py or "python3"
    state = ""
    if start_state:
        state = os.path.abspath(str(start_state))
        if not os.path.isfile(state):
            logger.warning(f"start_state not found: {state} - every evaluation "
                           "would fail; produce it with replay.py --state-out first")
    # openWQ time steps per LISFLOOD step (model config lisflood_openwq_substeps; None = LISFLOOD's
    # NoRoutSteps, the replay default). An equilibrium PHREEQC model (EQ-Ce) runs its chemistry once per
    # openWQ step: 1 = PHREEQC once per day (EQ-Ce: pH within 0.005, ions within ~2 % of 8 steps per day).
    _sub = model_config.get("lisflood_openwq_substeps")
    sub = f" --substeps {int(_sub)}" if _sub not in (None, "", 0) else ""
    return (f"cd {{eval_dir}} && {py} {replay or '<path to replay.py>'} "
            f"{record or '<OpenWQRecordDir of the LISFLOOD settings>'} "
            "{master_json} --no-budget --diag-dir {eval_dir}" + sub
            + (f" --state-in {state}" if state else ""))


def _runtime_default_for_this_machine(configured: str, hostmodel: str = "") -> str:
    """Container runtime the setup report should pre-select.

    The configured value (model config / HPC settings) is a hint; what
    actually decides is the machine the report is generated on, using the
    SAME rule as the run script's pre-flight check: a machine with `docker`
    and no `apptainer`/`singularity` is a local Docker machine, a machine with
    Apptainer and no Docker is an HPC node. The HPC deploy snippet re-points
    the run script to Apptainer anyway, so a local report never needs to
    pre-select it. Otherwise the saved run script fails its pre-flight check
    with a runtime MISMATCH on the first run.
    """
    import shutil as _sh
    # LISFLOOD-openWQ runs through openWQ's Python bridge on this machine
    # (replay of the recorded LISFLOOD fluxes), not in a container
    if str(hostmodel or "").strip().lower() == "lisflood":
        return "native"
    cfg = str(configured or "docker").strip().lower()
    if cfg not in ("docker", "apptainer"):
        cfg = "docker"
    docker_ok = _sh.which("docker") is not None
    apptainer_ok = (_sh.which("apptainer") or _sh.which("singularity")) is not None
    if cfg == "apptainer" and not apptainer_ok and docker_ok:
        logger.info("Container runtime pre-selected as Docker (this machine has "
                    "`docker` and no `apptainer`/`singularity`; the configured "
                    "default was 'apptainer').")
        return "docker"
    if cfg == "docker" and not docker_ok and apptainer_ok:
        logger.info("Container runtime pre-selected as Apptainer (this machine has "
                    "`apptainer`/`singularity` and no `docker`).")
        return "apptainer"
    return cfg


def _build_interactive_settings_section(container_runtime_default: str = "docker",
                                        hostmodel: str = "",
                                        cell_dims=None) -> str:
    """Calibration settings with interactive form elements.

    ``cell_dims`` = ``(nx, ny, nz)`` discovered from the coupled model's openWQ
    output (or ``None``).  The (ix, iy, iz) selectors size themselves to it, so
    a model with several iy / iz cells gets the corresponding drop-downs; ``ix``
    is always the reach/HRU chosen in the Targets tab."""
    _is_summa = str(hostmodel or "").lower() == "summa"
    _ix_label = "HRU id" if _is_summa else "Reach id"
    _nx, _ny, _nz = (cell_dims if (isinstance(cell_dims, (tuple, list))
                                   and len(cell_dims) == 3) else (None, None, None))

    def _disabled(val, note):
        return ('<input class="form-input" type="text" value="' + str(val)
                + '" disabled style="opacity:.55;cursor:not-allowed;"/>'
                '<div class="hint" style="opacity:.7;">' + note + '</div>')

    # iy — a drop-down only if the model actually has several y-cells.
    if _ny and _ny > 1:
        _iy_inner = _disabled(_ny, f"{_ny} cells in y &mdash; currently "
                              "averaged (per-iy selection not yet a calibration "
                              "target).")
    else:
        _iy_inner = _disabled(1, "Only one &mdash; a single lane in y.")
    _iy_group = '<div class="form-group"><label>iy</label>' + _iy_inner + '</div>'

    # iz — data-driven drop-down sized to the model's real layer count.
    if _nz and _nz > 1:
        _iz_group = rh.build_form_select(
            "zone_select", "iz — vertical zone / layer",
            _zone_select_options(_nz), "",
            f"This model writes {_nz} layers/zones in z. 'average all' uses the "
            "layer mean (default); pick a specific layer to drive the objective "
            "and report from ONLY that layer.")
    elif _nz == 1:
        _iz_group = ('<div class="form-group"><label>iz</label>'
                     + _disabled(1, "Only one &mdash; this model has a single "
                                 "layer in z.") + '</div>')
    elif _is_summa:
        # No output discovered yet (model not run); SUMMA usually has vertical
        # soil layers — offer a generous default the run will trim to the real
        # count.
        _iz_group = rh.build_form_select(
            "zone_select", "iz — vertical zone / soil layer",
            _zone_select_options(8), "",
            "SUMMA writes one value per vertical zone / soil layer. 'average "
            "all' uses the layer mean (default); pick a layer to use ONLY that "
            "layer. Run the model once so this list matches your exact layer "
            "count (extra layers score as no data).")
    else:
        _iz_group = ('<div class="form-group"><label>iz</label>'
                     + _disabled(1, "Only one &mdash; reaches have a single "
                                 "layer in z.") + '</div>')

    _ix_note = ("The reach/HRU(s) chosen as objective targets."
                if not (_nx and _nx > 1) else
                f"This model has {_nx} cells in x; pick the reach/HRU(s) to "
                "calibrate in the Targets tab.")
    _spatial_cell_card = f"""
    <!-- Theme: openWQ spatial cell (ix, iy, iz) addressing -->
    <div class="card">
        <h3>openWQ spatial cell (ix, iy, iz)</h3>
        <p class="hint" style="margin-top:0;">openWQ addresses every cell by
            <strong>(ix,&nbsp;iy,&nbsp;iz)</strong>; these selectors size
            themselves to the coupled model's actual grid. Here
            <strong>ix</strong> is the <strong>{_ix_label}</strong> set by your
            objective targets (see the <em>Targets</em> tab);
            <strong>iy</strong> and <strong>iz</strong> are below.</p>
        <div class="form-row">
            <div class="form-group">
                <label>ix &mdash; {_ix_label}</label>
                <input class="form-input" type="text"
                       value="set in the Targets tab" disabled
                       style="opacity:.55;cursor:not-allowed;"/>
                <div class="hint" style="opacity:.7;">{_ix_note}</div>
            </div>
            {_iy_group}
        </div>
        <div class="form-row">
            {_iz_group}
        </div>
    </div>
"""
    return f"""
<div class="section" id="settings">
    <h2>Calibration Settings</h2>
    <!-- Theme: run mode / output (top — biggest lever on per-eval cost) -->
    <div class="card primary">
        <h3>Run mode &amp; output</h3>
        <div class="form-row">
            {rh.build_form_checkbox(
                "run_mode_debug",
                "Enable openWQ debug mode (RUN_MODE_DEBUG) during calibration",
                checked=False,
                hint="Overrides the model config's run_mode_debug. Debug mode "
                     "writes 5 extra diagnostic HDF5 files per "
                     "species/compartment (chemistry, transport, ewf, ic, ss) "
                     "- handy when configuring/testing the model, but a large "
                     "speed / memory / output drag over many evaluations. "
                     "Leave OFF (recommended): each eval then writes only the "
                     "main concentration output. Tick only if you need the "
                     "diagnostics during calibration.")}
        </div>
        <div style="margin-top:.6rem;padding:.55rem .75rem;border-radius:8px;
             background:rgba(245,158,11,.12);border:1px solid rgba(245,158,11,.45);
             border-left:4px solid #f59e0b;font-size:.8rem;color:var(--text);line-height:1.5;">
            <strong style="color:#d97706;">&#9888;&nbsp;WARNING&nbsp;(!)</strong>
            &mdash; enabling debug mode <strong>significantly slows down the
            calibration</strong> (5 extra diagnostic HDF5 files written per
            species/compartment on <em>every</em> evaluation) and is
            <strong>NOT recommended</strong>. Keep it <strong>OFF</strong> unless
            you specifically need the diagnostics.
        </div>
    </div>

    <!-- Theme: optimization algorithm -->
    <div class="card" id="optCard">
        <h3>Optimization algorithm</h3>
        <div class="form-row">
            {rh.build_form_select("algorithm", "Algorithm",
                [("DDS", "DDS sequential"),
                 ("PDDS", "DDS parallel, shared best (PDDS)"),
                 ("DDS_PARALLEL", "DDS parallel chains"),
                 ("RANDOM", "RANDOM parallel")], "DDS",
                "DDS sequential is the most sample-efficient (1 chain, no "
                "parallelism). DDS parallel, shared best (PDDS) runs n_parallel "
                "model runs at once and every run, when it is scored, perturbs "
                "the CURRENT BEST of the whole search (as OSTRICH's parallel "
                "DDS): one search, many workers - recommended when each model "
                "run is long and you have many cores. DDS parallel chains runs "
                "n_parallel independent DDS chains that never share (each chain "
                "gets max evaluations / n_parallel steps). RANDOM parallel is a "
                "fast but low-efficiency baseline.")}
            {rh.build_form_number("max_evaluations", "Max Evaluations",
                100, min_val=1, step=1,
                hint="Total number of model evaluations")}
        </div>
        <div class="form-row">
            {rh.build_form_select("objective_function", "Objective Function",
                ["KGE", "NSE", "RMSE", "PBIAS"], "KGE",
                "KGE (Kling-Gupta Efficiency) is recommended")}
            {rh.build_form_number("random_seed", "Random Seed",
                42, min_val=0, step=1)}
        </div>
        <div class="form-row">
            {rh.build_form_checkbox(
                "early_stop_enabled",
                "Early stop (DDS patience)",
                checked=False,
                hint="OFF (recommended) = always run the full Max Evaluations "
                     "budget. ON = stop the search as soon as it stalls for "
                     "the number of evaluations set on the right.")}
            {rh.build_form_number("early_stop_patience",
                "Patience (evaluations without improvement)",
                50, min_val=1, step=1,
                hint="Only used when Early stop is ON.")}
        </div>
        <div class="form-row">
            {rh.build_form_checkbox(
                "convergence_enabled",
                "Convergence stop (PDDS)",
                checked=False,
                hint="OFF = run the full Max Evaluations budget. ON = stop when "
                     "the best objective improved by less than the tolerance "
                     "over the last N evaluations (in a separable cascade "
                     "stage: every zone's own objective). Max Evaluations is "
                     "then only a cap.")}
            {rh.build_form_number("convergence_tol",
                "Tolerance (objective units; KGE: 0.01)",
                0.01, min_val=0, step=0.001,
                hint="Only used when Convergence stop is ON.")}
            {rh.build_form_number("convergence_window",
                "Over the last N evaluations (blank = 2 x parallel runs)",
                "", min_val=1, step=1,
                hint="Only used when Convergence stop is ON.")}
        </div>
        <div class="form-row">
            {rh.build_form_checkbox(
                "stop_before_job_end",
                "Start no run that cannot finish before the batch job ends (PDDS)",
                checked=True,
                hint="On SLURM: no evaluation is started when the runs so far say "
                     "it would not finish before the job's time limit (minus 45 "
                     "min for the end-of-stage work). The search stops cleanly, "
                     "writes results/STOPPED_FOR_TIME.txt, and the next job with "
                     "--resume continues it. No effect outside a batch job.")}
        </div>
        <div style="margin-top:.6rem;padding:.55rem .75rem;border-radius:8px;
             background:rgba(59,130,246,.10);border:1px solid rgba(59,130,246,.40);
             border-left:4px solid #3b82f6;font-size:.8rem;color:var(--text);line-height:1.5;">
            <strong style="color:#2563eb;">&#8505;&nbsp;What &ldquo;patience&rdquo; does.</strong>
            DDS proposes one new parameter set per evaluation by perturbing the
            best-so-far and keeps it only if it is <em>strictly</em> better
            (greedy acceptance). With Early stop <strong>ON</strong>, the run is
            terminated as soon as <em>N</em> consecutive evaluations fail to
            improve the best objective &mdash; even if most of the Max
            Evaluations budget is still unspent. With it <strong>OFF</strong> the
            optimiser always uses the whole budget. DDS is designed to run to its
            budget: the perturbation radius shrinks as
            evaluations&nbsp;/&nbsp;max_evaluations grows, so the late
            evaluations do the fine-tuning, and a stall of 50 evaluations is
            common in the middle of a healthy run (in one test a 500-evaluation
            run was cut at evaluation 92 while its twin, which happened to
            escape the rule, kept improving up to evaluation 487). Early stop
            trades completeness for wall-clock time: use it for quick screening
            runs, keep it OFF for a final calibration. Applies to
            <strong>DDS sequential</strong> only &mdash; DDS parallel chains and
            RANDOM always run the full budget. The generated run script exposes
            it as <code>early_stop_patience = None | N</code>.
        </div>
        <script>(function(){{
          var c=document.getElementById('early_stop_enabled'),
              n=document.getElementById('early_stop_patience');
          if(!c||!n) return;
          function u(){{ n.disabled=!c.checked; n.style.opacity=c.checked?'1':'.5'; }}
          c.addEventListener('change',u); u();
        }})();</script>
    </div>

    <!-- Theme: objective metric (how model vs obs is scored) -->
    <div class="card">
        <h3>Objective metric</h3>
        <div class="form-row">
            {rh.build_form_select("temporal_resolution", "Temporal Resolution",
                ["native", "daily", "weekly", "monthly"], "daily",
                "Aggregate obs/model to this scale before computing metrics")}
            {rh.build_form_select("aggregation_method", "Aggregation Method",
                ["mean", "median"], "mean")}
            {rh.build_form_select("station_aggregation", "Combine stations",
                ["pooled", "station_median", "station_mean_bounded"], "pooled",
                "pooled = all stations' samples as ONE series (a better pooled fit can come "
                "from matching the spread between stations while single stations get worse). "
                "station_median = median of the per-station values. station_mean_bounded = "
                "1 - mean of E/(2-E) over stations (E = per-station KGE/NSE): every station "
                "counts, none can dominate.")}
        </div>
        <div class="form-row">
            {rh.build_form_input("shift_bias_species", "KGE bias as a shift (species)", "",
                hint="Species (comma-separated) whose KGE bias term is (mean sim - mean obs) / sd obs "
                     "instead of the ratio of means: for variables on a shifted scale such as pH "
                     "(Phx), where a 0.6-unit offset at pH 8 is only a ratio of 0.93 and the plain "
                     "KGE hardly sees it. Empty = plain KGE for every species.",
                placeholder="Phx")}
        </div>
        <div class="form-row">
            {rh.build_form_select("metric_focus", "Objective focus",
                ["both", "phase", "magnitude"], "both",
                "What the objective rewards (works with any metric above). "
                "both = use the chosen metric as-is. phase = reward timing/shape "
                "(correlation) — use when the model captures the seasonal "
                "pattern but the magnitude is off, so the fit doesn't go "
                "off-phase chasing magnitude. magnitude = reward level + spread, "
                "not timing. phase/magnitude use the correlation vs "
                "(variability+bias) decomposition, since RMSE/PBIAS/NSE can't "
                "separate timing from magnitude on their own.")}
        </div>
        <div class="form-row">
            {rh.build_form_checkbox(
                "use_primary_only",
                "Use only pouring-point (primary) observations in the metric",
                checked=True,
                hint="SUMMA case: only the obs closest to each HRU's outlet "
                     "drives the objective. Secondary (gray) stations still "
                     "appear on the map. For mizuRoute every matched station "
                     "is already primary, so this has no effect on the metric.")}
        </div>
    </div>
    {_spatial_cell_card}

    <div class="card" id="calibPeriodCard">
        <h3>Spin-up / calibration / validation period</h3>
        <p class="hint" style="margin-top:0;">
            Each evaluation simulates <strong>only this window</strong> instead of
            the model's full period &mdash; this keeps runtime and memory low (a
            full multi-year run can exhaust container RAM and be OOM-killed).
            Drag the <strong>three handles</strong> to set:
            (1)&nbsp;the <strong>spin-up</strong> start &mdash; warm-up that runs
            but is <em>not scored</em>, so the model state equilibrates instead of
            starting cold from the initial condition;
            (2)&nbsp;the <strong>calibration</strong> start (= end of spin-up); and
            (3)&nbsp;the calibration&nbsp;/&nbsp;<strong>validation</strong> split.
            By default spin-up uses all available warm-up (back to the simulation
            start), calibration is the first third of the observations and
            validation the rest. The greyed spans have no observations.
        </p>
        <div class="calib-slider-wrap" id="calibSliderWrap">
            <!-- Per-species observation coverage, ABOVE the slider on the same
                 time axis as the track below (one lane per species with data). -->
            <div id="calibSpeciesLanes" style="margin-bottom:.6rem;"></div>
            <!-- Forcing-data availability bar (e.g. mizuRoute runoff file). On
                 the SAME time axis; calibrating outside it yields empty output. -->
            <div id="calibForcingLane" style="margin-bottom:.6rem;"></div>
            <div class="calib-track" id="calibTrack">
                <div class="calib-seg calib-gray"  id="segGrayLeft"></div>
                <div class="calib-seg calib-spinup" id="segSpinup">
                    <span class="calib-seg-label">Spin-up</span></div>
                <div class="calib-seg calib-calib" id="segCalib">
                    <span class="calib-seg-label">Calibration</span></div>
                <div class="calib-seg calib-valid" id="segValid">
                    <span class="calib-seg-label">Validation</span></div>
                <div class="calib-seg calib-gray"  id="segGrayRight"></div>
                <div class="calib-handle" id="calibHandleSpinup"
                     title="Drag to move the SPIN-UP start (model warm-up that runs but is NOT scored)"></div>
                <div class="calib-handle" id="calibHandleStart"
                     title="Drag to move the calibration window START (= end of spin-up)"></div>
                <div class="calib-handle" id="calibHandle"
                     title="Drag to move the calibration / validation split"></div>
            </div>
            <div class="calib-axis">
                <span id="calibAxisStart"></span>
                <span id="calibAxisEnd"></span>
            </div>
            <div class="form-row" style="margin-top:.6rem;">
                <div class="form-group">
                    <label>Spin-up window <span class="calib-swatch calib-sw-s"></span></label>
                    <div class="calib-window-text" id="spinupWindowText">&mdash;</div>
                </div>
                <div class="form-group">
                    <label>Calibration window <span class="calib-swatch calib-sw-c"></span></label>
                    <div class="calib-window-text" id="calibWindowText">&mdash;</div>
                </div>
                <div class="form-group">
                    <label>Validation window <span class="calib-swatch calib-sw-v"></span></label>
                    <div class="calib-window-text" id="valWindowText">&mdash;</div>
                </div>
            </div>
            <div class="form-row">
                {rh.build_form_checkbox(
                    "use_calibration_period",
                    "Restrict each evaluation to the calibration window "
                    "(recommended)",
                    checked=True,
                    hint="When on, the per-evaluation control file is rewritten "
                         "to run only the calibration window. Turn off to run "
                         "the model's full period per evaluation (slow, "
                         "memory-heavy).")}
            </div>
        </div>
        <p class="hint" id="calibNoDataMsg" style="display:none;">
            &#9888; No observation period or model simulation period could be
            detected, so the period cannot be restricted automatically. Each
            evaluation will run the model's full period. To enable this, make
            sure the model config points to valid observation data and a
            readable control file (fileManager / mizuRoute control).
        </p>
        <!-- Hidden fields populated by the slider JS, read by collectFormState. -->
        <input type="hidden" id="spinup_period_start" value="">
        <input type="hidden" id="calibration_period_start" value="">
        <input type="hidden" id="calibration_period_end" value="">
        <input type="hidden" id="validation_period_start" value="">
        <input type="hidden" id="validation_period_end" value="">
        <div style="margin-top:10px">
            <label for="validation_windows" style="font-weight:600">Test windows apart from the calibration window (optional)</label>
            <input type="text" id="validation_windows" style="width:100%" placeholder="2013-03-01..2013-12-31; 2019-03-01..2019-12-31">
            <label for="validation_record_dirs" style="font-weight:600;margin-top:6px;display:block">Their recordings (LISFLOOD replay; optional)</label>
            <input type="text" id="validation_record_dirs" style="width:100%" placeholder="2013-03-01=/path/lisflood/v3_2013/openwq_record; ...">
            <p class="hint" style="font-size:12px;opacity:.8">Held-out test years before, after or apart from the calibration window.
            Each window is its own run from (start &minus; spin-up) to its end with the best parameters and is scored only
            inside the window; replaces the validation split above. A window not inside the calibration recording needs its
            own recording (spin-up start to window end). Run after the calibration with <code>run.py --validate</code>, or at
            its end.</p>
        </div>
    </div>
</div>
"""


# hpc_settings.json uses explicit, self-describing key names; map them to the
# (shorter) internal form-field ids the report/JS use. Unknown keys pass
# through unchanged, so older files using the internal names still work.
_HPC_KEY_ALIASES = {
    "hpc_username":              "hpc_user",
    "hpc_login_hostname":        "hpc_host",
    "hpc_working_dir":           "hpc_base",
    "apptainer_sif_path_on_hpc": "sif_hpc",
    "openwq_repo_path_on_hpc":   "hpc_openwq_dir",
    "executable_path_on_hpc":    "hpc_exe",
    "lisflood_repo_path_on_hpc": "hpc_lisflood_dir",
    "replay_python_on_hpc":      "hpc_replay_python",
    "slurm_walltime":            "slurm_time",
    "slurm_cpus_per_task":       "slurm_cpus",
    "slurm_mem_per_node":        "slurm_mem",
    "slurm_modules_to_load":     "slurm_modules",
}


def _load_hpc_settings(path: Optional[str] = None) -> Dict[str, Any]:
    """Load HPC settings JSON so the HPC fields come pre-filled.

    Tries, in order: the explicit ``path`` (a user's own copy, set in the
    calibration template), then the shipped ``hpc_settings.json`` next to the
    run-script templates.  Returns ``{}`` if none readable.  Keys starting with
    ``_`` (e.g. ``_README``) are ignored, and the explicit JSON key names are
    translated to internal field ids via ``_HPC_KEY_ALIASES`` (unknown keys
    pass through unchanged for backward compatibility).
    """
    _cal_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    _candidates = []
    if path:
        _candidates.append(path)
    _candidates.append(os.path.join(_cal_dir, "hpc_settings.json"))
    for _p in _candidates:
        try:
            if _p and os.path.isfile(_p):
                with open(_p, encoding="utf-8") as _f:
                    _d = json.load(_f)
                if isinstance(_d, dict):
                    return {_HPC_KEY_ALIASES.get(k, k): v
                            for k, v in _d.items()
                            if not str(k).startswith("_")}
        except Exception:
            continue
    return {}


def _build_interactive_execution_section(
        container_runtime_default: str = "docker",
        hpc_defaults: Optional[Dict[str, Any]] = None,
        hostmodel: str = "",
        native_command: str = "") -> str:
    """Model-execution backend + HPC / Apptainer settings (own tab).

    Moved out of the Settings tab so the execution choices live together.
    The HPC card additionally exposes the SLURM directives that auto-fill a
    SLURM job (sbatch) file: the file is assembled in JavaScript from these
    fields plus the baked run-script path, shown as a live preview, and
    written to disk with a Save button (no Copy button - it's a file).

    The HPC fields are pre-filled from ``hpc_settings.json`` (shipped next to
    the run-script templates) when present; the user can still edit them.
    """
    if hpc_defaults is None:
        hpc_defaults = _load_hpc_settings()

    def _hd(key, fallback):
        """String default for an HPC field: JSON value if set, else fallback."""
        v = hpc_defaults.get(key)
        return fallback if v is None or v == "" else str(v)

    try:
        _slurm_cpus_default = int(hpc_defaults.get("slurm_cpus") or 4)
    except (TypeError, ValueError):
        _slurm_cpus_default = 4

    # Container-runtime selector: mutually-exclusive buttons (not a dropdown).
    # A third one, "Native (LISFLOOD replay)", for hosts run through openWQ's
    # Python bridge on this machine (hostmodel "lisflood").
    _is_lisflood = str(hostmodel or "").strip().lower() == "lisflood"
    _rt_choices = ("docker", "apptainer", "native") if _is_lisflood else ("docker", "apptainer")
    _rt = (container_runtime_default
           if container_runtime_default in _rt_choices else "docker")
    _rt_docker_cls = "rt-btn rt-active" if _rt == "docker" else "rt-btn"
    _rt_appt_cls   = "rt-btn rt-active" if _rt == "apptainer" else "rt-btn"
    _rt_native_cls = "rt-btn rt-active" if _rt == "native" else "rt-btn"
    _native_btn = (f"""
                    <button type="button" class="{_rt_native_cls}" data-rt="native"
                        onclick="setRuntime('native')">&#128187;&nbsp;Native (LISFLOOD replay)</button>"""
                   if _is_lisflood else "")
    _native_cmd_html = (f"""
        <div class="form-row" id="nativeCommandRow" style="{'' if _rt == 'native' else 'display:none;'}">
            <div class="form-group" style="flex:1 1 100%;">
                <label for="native_command_template">Model command (Native)</label>
                <input type="text" id="native_command_template" value="{html_lib.escape(native_command, quote=True)}"
                    style="width:100%;font-family:monospace;font-size:.8rem;" oninput="updateScript()">
                <div class="hint" style="margin-top:.3rem;">One evaluation = replay of the LISFLOOD
                    fluxes recorded by the coupling recorder (OpenWQRecordDir of the LISFLOOD settings)
                    with this evaluation's openWQ inputs, through openWQ's Python bridge.
                    <code>{{eval_dir}}</code> and <code>{{master_json}}</code> are filled per evaluation.
                    <code>--state-in</code> (from <code>start_state</code> in the calibration config):
                    every evaluation starts from that saved openWQ state (e.g. the end of a
                    spin-up) instead of the initial conditions.</div>
            </div>
        </div>""" if _is_lisflood else "")
    # Stale-folder handling defaults to the runtime: docker -> prompt (interactive),
    # apptainer -> clean (HPC/batch jobs can't answer an interactive prompt).
    _stale_default = "clean" if _rt == "apptainer" else "prompt"

    return f"""
<div class="section" id="execution">
    <h2>Model execution</h2>

    <!-- Theme: how the models are executed -->
    <div class="card">
        <h3>Execution backend</h3>
        <div class="form-row">
            <div class="form-group">
                <label>Container runtime</label>
                <div id="runtimeToggle" style="display:flex;gap:.4rem;margin-top:.25rem;">
                    <button type="button" class="{_rt_docker_cls}" data-rt="docker"
                        onclick="setRuntime('docker')">&#128051;&nbsp;Docker</button>
                    <button type="button" class="{_rt_appt_cls}" data-rt="apptainer"
                        onclick="setRuntime('apptainer')">&#128230;&nbsp;Apptainer</button>{_native_btn}
                </div>
                <input type="hidden" id="container_runtime" value="{_rt}">
                <div class="hint" style="margin-top:.3rem;">How to run the model:
                    <strong>Docker</strong> (local Docker&nbsp;Desktop) or
                    <strong>Apptainer</strong> (Singularity, typical on HPC clusters).
                    The Apptainer SIF&nbsp;/&nbsp;bind paths and the SLURM job below
                    apply only when Apptainer is selected. Selecting a runtime also
                    sets the stale&#8209;folder default below
                    (<em>prompt</em> for Docker, <em>clean</em> for Apptainer).</div>
            </div>
            {rh.build_form_number(
                "n_parallel", "Parallel model runs", 3, min_val=1, step=1,
                hint="How many model evaluations run at the same time. "
                     "Sensitivity analysis runs that many independent "
                     "evaluations at once; DDS_PARALLEL runs that many DDS "
                     "chains (plain DDS is sequential and uses one). With the "
                     "Native and Apptainer runtimes each chain starts its next "
                     "run as soon as its previous one is scored, without "
                     "waiting for the other chains (same results as rounds). "
                     "On an HPC node set it to the cores you want busy. "
                     "Docker runs are auto-capped to fit container memory.")}
        </div>{_native_cmd_html}
        <div class="form-row">
            {rh.build_form_select(
                "clean_work_dir", "Stale evaluation folders",
                ["prompt", "clean", "keep"], _stale_default,
                "What to do with leftover eval_* folders from a previous run "
                "in the calibration work dir. 'prompt' asks at the terminal "
                "(interactive only). 'clean' always deletes them first - use "
                "this on HPC / batch jobs where you can't answer a prompt. "
                "'keep' leaves them in place. (Resume runs never clean.)")}
            {rh.build_form_select(
                "keep_eval_outputs", "Model output kept",
                ["all", "best 5", "best 10", "best 25"], "all",
                "Which evaluations keep their full model output (HDF5) when "
                "the run ends. 'all' keeps every one. 'best N' keeps the N "
                "best of the calibration (of each stage, in cascade mode) and "
                "removes the others; every evaluation still keeps its "
                "parameters, objective and station series, and the reports "
                "use the best ones. Basins with many output reaches write "
                "~0.2 GB per evaluation.")}
            {rh.build_form_number(
                "model_timeout_hours", "Max time per model run (h)", 2,
                min_val=0.1, step=0.5,
                hint="Wall-clock limit of ONE model run. A run that takes "
                     "longer is stopped and scored as failed (protects "
                     "against hung runs). Set it well above the longest "
                     "expected evaluation: slow set-ups (large basins, "
                     "stiff kinetics, a full year per evaluation) can need "
                     "many hours.")}
        </div>
        <div class="form-row">
            {rh.build_form_checkbox(
                "save_discharge",
                "Save the simulated discharge with the results (discharge_m3s, m3/s)",
                checked=True,
                hint="Adds the column discharge_m3s to results/matched_data.csv, "
                     "validation_matched_data.csv and simulated_data.csv: the host "
                     "model's simulated discharge (m3/s) at the same reach/cell/HRU "
                     "and time as each concentration (daily mean for daily pairs), "
                     "for concentration-discharge (C-Q) analysis. Read from the host "
                     "output (LISFLOOD recording, mizuRoute routed runoff, SUMMA "
                     "Q_reach or runoff x area); never used in the objective.")}
        </div>
    </div>

    <!-- Theme: HPC / Apptainer (optional) -->
    <div class="card" id="hpcCard">
        <h3>HPC/Apptainer Settings</h3>
        <p class="hint" style="margin-top:0;">
            Fill these in to run the calibration on an HPC cluster with
            Apptainer / Singularity. You won't edit any code: the values below
            are dropped straight into the ready-to-run <strong>SLURM job file</strong>
            and <strong>copy&nbsp;&amp;&nbsp;run</strong> commands shown under
            <em>step&nbsp;3 (Run it on HPC)</em> in the script pane &mdash; just
            save the <code>.sbatch</code> and paste the commands into a terminal.
        </p>
        <p class="hint" style="margin-top:.45rem;background:rgba(217,119,6,.07);
            border:1px solid var(--border);border-left:3px solid #d97706;
            border-radius:6px;padding:.5rem .65rem;">
            <strong>&#9881;&nbsp;Build the <code>.sif</code> on the HPC:</strong> the openWQ
            Apptainer image must be built <strong>on the cluster itself</strong> (images are
            architecture-specific, and Deucalion-class systems have ARM and x86 nodes) &mdash; it
            is <strong>not</strong> uploaded. Build it once with
            <code>apptainer build openwq.sif &lt;openwq&gt;/containers/openwq_apptainer.def</code>,
            then put its absolute cluster path in <em>Apptainer image (.sif) on the HPC</em> below.
        </p>
        <p class="hint" style="margin-top:.45rem;background:rgba(0,102,204,.06);
            border:1px solid var(--border);border-left:3px solid var(--primary);
            border-radius:6px;padding:.5rem .65rem;">
            <strong>&#128190;&nbsp;Reuse across runs (recommended):</strong> these fields are
            pre-filled from a <code>hpc_settings.json</code> file. To avoid re-typing your HPC
            details every time, <strong>make a copy</strong> of <code>hpc_settings.json</code>,
            <strong>complete it</strong> with your values, and <strong>point your calibration
            template at it</strong> &mdash; set
            <code>hpc_settings_json&nbsp;=&nbsp;"/path/to/your_copy.json"</code> near the top of
            <code>calibration_config_template.py</code>. Every regenerated report then opens with
            these fields already filled in (you can still tweak them here).
        </p>

        <h4 style="margin:.6rem 0 .3rem;font-size:.92rem;color:var(--text);">
            Your HPC connection</h4>
        <div class="form-row">
            {rh.build_form_input(
                "hpc_user", "HPC username", _hd("hpc_user", ""),
                hint="Your login name on the cluster (the part before @).",
                placeholder="your_username")}
            {rh.build_form_input(
                "hpc_host", "HPC hostname", _hd("hpc_host", ""),
                hint="The cluster you ssh into.",
                placeholder="hpc.your-institution.edu")}
        </div>
        <div class="form-row">
            {rh.build_form_input(
                "hpc_base", "HPC working directory",
                _hd("hpc_base", "/scratch/$USER/openwq_cal"),
                hint="A writable dir on the cluster. Everything is copied "
                     "under here and all paths re-point to it automatically.",
                placeholder="/scratch/$USER/openwq_cal", wrap=True)}
            {rh.build_form_input(
                "sif_hpc", "Apptainer image (.sif) on the HPC", _hd("sif_hpc", ""),
                hint="Absolute path to the openwq .sif ON the cluster. Build the "
                     ".sif on the HPC itself (Apptainer images must be built where "
                     "they run, so the CPU architecture matches the compute nodes) "
                     "- it is NOT uploaded. The model is pointed at this path "
                     "automatically.",
                placeholder="$HPC_BASE/openwq.sif", wrap=True)}
        </div>
        <div class="form-row">
            {rh.build_form_input(
                "apptainer_sif_path", "Apptainer .sif the MODEL runs in (apptainer only)",
                _hd("apptainer_sif_path", ""),
                hint="Absolute path to the .sif the model is launched with "
                     "(apptainer exec). Leave blank to reuse the '.sif on the HPC' "
                     "field above. Only used when container_runtime = apptainer.",
                placeholder="$HPC_BASE/openwq.sif", wrap=True)}
            {rh.build_form_input(
                "apptainer_bind_path", "Apptainer bind path  host[:container]  (apptainer only)",
                _hd("apptainer_bind_path", ""),
                hint="Bind mount for the run as host:container (e.g. "
                     "/scratch/you/openwq_cal:/scratch/you/openwq_cal for an "
                     "identity bind, or .../proj:/code). Leave BLANK and the job "
                     "auto-derives an identity bind of $HPC_BASE at runtime. Only "
                     "used when container_runtime = apptainer.",
                placeholder="$HPC_BASE:$HPC_BASE", wrap=True)}
        </div>
        <div class="form-row">
            {rh.build_form_input(
                "hpc_openwq_dir", "openWQ clone path on the HPC",
                _hd("hpc_openwq_dir", ""),
                hint="Absolute path to the openWQ checkout INSIDE your host-model "
                     "clone on the cluster - the folder that contains "
                     "supporting_scripts/ (the inner '.../openwq/openwq').  Point at "
                     "that folder (or its parent); the sbatch auto-locates "
                     "supporting_scripts/3_Calibration/calibration_lib under it.  The "
                     "code is used FROM there (not copied) - exported as "
                     "OWQ_CALIB_LIB_DIR.",
                placeholder="/home/$USER/.../openwq/openwq", wrap=True)}
        </div>
        <div class="form-row">
            {rh.build_form_input(
                "hpc_exe", "Model executable on the HPC",
                _hd("hpc_exe", ""),
                hint="Absolute path to the host-model binary you COMPILED on the "
                     "cluster (summa / mizuroute / mizuroute_cslm - whichever you "
                     "built).  The .sif is dependency-only, so the binary is run from "
                     "here.  This is the only per-coupling path the tool can't guess; "
                     "everything else (inputs, .sif, calibration_lib) is automatic.  "
                     "Exported as OWQ_EXEC_PATH.  Build with "
                     "-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON so the binary finds its "
                     "own libsumma.so / libPhreeqcRM.so, and keep the build UNDER the "
                     "HPC working dir so those libs are visible inside the .sif (the "
                     "job otherwise auto-discovers and binds them near this path).",
                placeholder="$HPC_BASE/.../bin/summa_openwq_Release", wrap=True)}
        </div>
        <div class="form-row">
            {rh.build_form_input(
                "hpc_lisflood_dir", "LISFLOOD-openWQ clone on the HPC (LISFLOOD only)",
                _hd("hpc_lisflood_dir", ""),
                hint="LISFLOOD (Native runtime) only: absolute path to your clone "
                     "of the LISFLOOD-openWQ fork on the cluster (the folder that "
                     "holds src/), with openwq_py built in src/lisflood/openwq. "
                     "Each evaluation replays the recording with its replay.py "
                     "(exported as LISFLOOD_OPENWQ_REPO), and the model config "
                     "reads the openWQ templates from it (LISFLOOD_OPENWQ_DIR). "
                     "No model binary, .sif or LISFLOOD run is needed on the HPC.",
                placeholder="$HPC_BASE/lisflood-openwq", wrap=True)}
            {rh.build_form_input(
                "hpc_replay_python", "Python with openwq_py on the HPC (LISFLOOD only)",
                _hd("hpc_replay_python", ""),
                hint="LISFLOOD (Native runtime) only: the Python that can import "
                     "openwq_py and numpy, used for the replay (exported as "
                     "OWQ_REPLAY_PY). Leave blank to use the job's own Python.",
                placeholder="(the job's python)", wrap=True)}
        </div>

        <h4 style="margin:1rem 0 .3rem;font-size:.92rem;color:var(--text);">
            SLURM job file (sbatch)</h4>
        <p class="hint" style="margin-top:0;">
            These populate the <code>#SBATCH</code> directives in the job file.
        </p>
        <div class="form-row">
            {rh.build_form_input(
                "slurm_job_name", "Job name", _hd("slurm_job_name", "openwq_calib"),
                hint="SLURM --job-name (also names the .out log).")}
            {rh.build_form_input(
                "slurm_account", "Account / allocation", _hd("slurm_account", ""),
                hint="SLURM --account. Your compute allocation (required on "
                     "most clusters, e.g. Compute Canada / Slurm fairshare).",
                placeholder="e.g. def-yourpi")}
        </div>
        <div class="form-row">
            {rh.build_form_input(
                "slurm_partition", "Partition / queue", _hd("slurm_partition", ""),
                hint="SLURM --partition. Leave blank to use the cluster "
                     "default queue.",
                placeholder="e.g. batch / cpu2023")}
            {rh.build_form_input(
                "slurm_time", "Wall time (HH:MM:SS)", _hd("slurm_time", "48:00:00"),
                hint="SLURM --time. Max run time before the job is killed.",
                placeholder="48:00:00")}
            {rh.build_form_number(
                "chain_jobs", "Automatic follow-up jobs (--resume)", 0,
                min_val=0, step=1,
                hint="0 = off. N = when a job ends before the calibration is "
                     "finished (PDDS stopped before the time limit, or 30 min "
                     "before the limit), it submits ONE follow-up job with "
                     "--resume that starts when it ends - at most N in all. A "
                     "calibration that FAILED is never resubmitted. Each job "
                     "bills its whole wall time: N x wall time is the cap.")}
        </div>
        <div class="form-row">
            {rh.build_form_number(
                "slurm_cpus", "CPUs per task", _slurm_cpus_default,
                min_val=1, step=1,
                hint="SLURM --cpus-per-task. Should be >= parallel model "
                     "runs.")}
            {rh.build_form_input(
                "slurm_mem", "Memory", _hd("slurm_mem", "16G"),
                hint="SLURM --mem (per node). Include the unit, e.g. 16G.",
                placeholder="16G")}
        </div>
        <div class="form-row">
            {rh.build_form_input(
                "slurm_modules",
                "Module load / env activation (optional)", _hd("slurm_modules", ""),
                hint="Command(s) run on the compute node to make Python + "
                     "Apptainer available. Leave blank to insert a commented "
                     "placeholder you can edit later.",
                placeholder="module load apptainer python", wrap=True)}
        </div>
        <p class="hint" style="margin:.6rem 0 0;">
            &#10142;&nbsp;The filled-in <code>.sbatch</code> file and the
            copy&nbsp;&amp;&nbsp;run terminal block are in the
            <em>Run the calibration on HPC</em> section of the script pane.
        </p>
    </div>
</div>
"""


def _norm_feature_id(val) -> str:
    """Normalise a shapefile feature ID to a clean string.

    Float-typed IDs such as ``740457190.0`` become ``"740457190"`` so they
    match the integer-cast IDs OpenWQ writes to HDF5 / the objective uses.
    """
    try:
        f = float(val)
        if f == int(f):
            return str(int(f))
        return str(f)
    except (TypeError, ValueError):
        return str(val).strip()


def _read_feature_ids(shapefile_path: Optional[str],
                      mapping_key: Optional[str],
                      max_features: int = 5000,
                      priority_ids: Optional[List] = None) -> List[str]:
    """Return sorted unique feature IDs from *shapefile_path*'s *mapping_key*
    column (river reaches for mizuRoute, HRUs for SUMMA).

    The whole column is read and sorted FIRST, then capped to *max_features*
    deterministically (lowest ids kept) — never truncated in raw file order.
    Any id in *priority_ids* (e.g. the reaches/HRUs that actually have
    observations) is ALWAYS kept, regardless of the cap, so target features on
    large networks (100k+ reaches) are never dropped from the selectable list.

    Best-effort and dependency-tolerant: returns ``[]`` on any problem
    (missing fiona, missing file, missing column), in which case the UI
    falls back to a free-text reach/HRU input.
    """
    if not shapefile_path or not mapping_key:
        return []
    try:
        import fiona  # noqa: F401
    except Exception:
        return []
    try:
        if not os.path.isfile(shapefile_path):
            return []
        ids = set()
        with fiona.open(shapefile_path) as src:
            for feat in src:
                props = (feat.get("properties", {}) or {})
                if mapping_key in props:
                    val = props[mapping_key]
                else:
                    # case-insensitive fallback
                    lk = {k.lower(): k for k in props}
                    real = lk.get(mapping_key.lower())
                    if real is None:
                        continue
                    val = props[real]
                if val is None:
                    continue
                ids.add(_norm_feature_id(val))
        # numeric sort when every ID is numeric, else lexical
        def _key(x):
            try:
                return (0, float(x))
            except (TypeError, ValueError):
                return (1, str(x))
        ordered = sorted(ids, key=_key)
        # Cap for UI performance, but keep it DETERMINISTIC (sorted, not file
        # order) and always retain the priority ids (observation reaches/HRUs).
        if max_features and len(ordered) > max_features:
            prio = {_norm_feature_id(p) for p in (priority_ids or [])
                    if p is not None} & ids
            budget = max(0, int(max_features) - len(prio))
            rest = [i for i in ordered if i not in prio]
            keep = prio | set(rest[:budget])
            ordered = sorted(keep, key=_key)
            if prio:
                logger.info("Feature list capped to %d of %d ids; %d observation "
                            "feature(s) force-kept.", len(ordered), len(ids), len(prio))
        return ordered
    except Exception as e:  # pragma: no cover - defensive
        logger.warning(f"Could not read feature IDs from {shapefile_path}: {e}")
        return []


def _load_targets_geojson(shapefile_path: Optional[str]):
    """Best-effort load of a reach/HRU shapefile as a WGS84 GeoJSON dict for the
    Targets-tab selection map.  Reuses the results-report converter so the two
    maps stay consistent.  Returns ``None`` on any problem (missing file /
    fiona / shapely) — the caller then renders the list without a map."""
    if not shapefile_path or not os.path.isfile(shapefile_path):
        return None
    try:
        from .Gen_Calibration_Results_Report import _load_shapefile_as_geojson
        gj, _bounds = _load_shapefile_as_geojson(shapefile_path)
        return gj
    except Exception as e:  # pragma: no cover - defensive
        logger.warning(f"Could not load targets map geometry "
                       f"from {shapefile_path}: {e}")
        return None


# Interactive reach/HRU selection map for the Targets tab.  Plain string
# (NOT an f-string) so the embedded JavaScript braces pass through untouched;
# the caller substitutes the __PAYLOAD__ / __LABEL__ tokens.  Styled to match
# the "OpenWQ — Simulation Report" map (Gen_Report.py): Esri/Light/Topo base
# layers, locked-by-default with a lock toggle, a re-center button, scale bar,
# and an L.control.layers legend whose overlay checkboxes show/hide the blue
# (has observations) and grey (no observations) reach layers.  On top of that
# it adds two-way sync with the Target-IDs <select multiple>: click a reach to
# toggle it in the list, and list edits restyle the map.
_TARGETS_MAP_TEMPLATE = """
<link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"/>
<script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js"></script>
<div style="margin:.1rem 0 .4rem;">
  <div class="hint" style="margin:0 0 .45rem;">
    &#128205; Click a __LABEL__ on the map to add/remove it from
    <strong>Target __LABEL__ IDs</strong> &mdash; the map and list stay in
    sync; <strong>click a list row's text</strong> to zoom to it.
    <span style="color:#0066cc;">&#9632;</span> blue = has observations,
    <span style="color:#9aa3ad;">&#9632;</span> grey = none,
    <span style="color:#e63946;">&#9679;</span> red dots = monitoring stations;
    use the legend (top-right) to show/hide each group. Unlock the map
    (&#128274;) to pan/zoom.
  </div>
  <div id="targets-reach-map"
    style="height:280px;border:1px solid var(--border);border-radius:10px;
    overflow:hidden;background:#eef1f4;"></div>
  <div id="targets-map-legend"
    style="margin-top:.5rem;display:flex;flex-wrap:wrap;gap:.35rem 1rem;
    align-items:center;font-size:.8rem;color:var(--text,#1a1a2e);"></div>
</div>
<script>(function(){
  // The Target-IDs <select> is rendered alongside/after this block in the DOM,
  // so defer setup until the document is parsed — otherwise
  // getElementById('reach_ids') is null and the sync wiring never attaches.
  function boot(){
  var P = __PAYLOAD__;
  var MAP_ID = "targets-reach-map";
  var COL_OBS = "#0066cc", COL_NOOBS = "#9aa3ad", COL_SEL = "#ff8c42";
  function normId(v){
    var s = String(v==null?"":v).trim();
    if(/^-?\\d+\\.0+$/.test(s)) return s.replace(/\\.0+$/,"");
    if(/^-?\\d+$/.test(s)) return s;
    var f = parseFloat(s);
    if(!isNaN(f) && f===Math.round(f) && /^-?\\d+(\\.\\d+)?$/.test(s)) return String(Math.round(f));
    return s;
  }
  function whenLeaflet(cb, tries){
    tries = tries||0;
    if(window.L){ cb(); return; }
    if(tries>120) return;
    setTimeout(function(){ whenLeaflet(cb, tries+1); }, 100);
  }
  var sel = document.getElementById("reach_ids");
  if(!sel || sel.tagName.toLowerCase() !== "select") return;  // text fallback: nothing to sync
  function selectedSet(){
    var s = {};
    Array.prototype.forEach.call(sel.options, function(o){
      if(o.selected && o.value!=="all") s[normId(o.value)] = true;
    });
    return s;
  }
  function setOptionSelected(fid, on){
    Array.prototype.forEach.call(sel.options, function(o){
      if(o.value==="all"){ if(on && o.selected) o.selected=false; }
      else if(normId(o.value)===fid){ o.selected=on; }
    });
    var any=false;
    Array.prototype.forEach.call(sel.options, function(o){
      if(o.selected && o.value!=="all") any=true; });
    if(!any){ Array.prototype.forEach.call(sel.options, function(o){
      if(o.value==="all") o.selected=true; }); }
    sel.dispatchEvent(new Event("change", {bubbles:true}));
  }
  var map=null, started=false, fitB=null, allFeatures=[];
  function countOf(fid){
    // Prefer the live calibration-window count (kept in sync with the slider);
    // fall back to the static full-period count baked into the payload.
    var w=window.__ridInWindow;
    if(w && Object.prototype.hasOwnProperty.call(w, fid)) return w[fid];
    var c=P.counts[fid]; return c?c.in_window:0;
  }
  function baseColor(fid){
    if(P.have_counts) return countOf(fid)>0 ? COL_OBS : COL_NOOBS;
    return COL_OBS;
  }
  function styleFeat(l){
    // fillColor / fillOpacity are ignored for line reaches (mizuRoute) but
    // make HRU polygons (SUMMA) read clearly in blue / grey / orange.
    var ss = selectedSet(), fid = l._fid;
    if(ss[fid]) return {color:COL_SEL, weight:5, opacity:1, fillColor:COL_SEL, fillOpacity:0.25};
    var c = baseColor(fid), noobs = (c===COL_NOOBS);
    return {color:c, weight:3, opacity:(noobs?0.6:0.85),
            fillColor:c, fillOpacity:(noobs?0.08:0.18)};
  }
  function restyle(){
    allFeatures.forEach(function(l){ l.setStyle(styleFeat(l)); });
  }
  function makeLayer(keepFn){
    return L.geoJSON(P.geojson, {
      filter: function(f){ return keepFn(normId((f.properties||{})[P.key])); },
      style: function(){ return {weight:3}; },
      onEachFeature: function(f, l){
        var fid = normId((f.properties||{})[P.key]);
        l._fid = fid;
        var c = P.counts[fid];
        var tip = P.label + " " + fid;
        if(P.have_counts){
          tip += " &mdash; " + (c?c.in_window:0) + " obs in window"
              + (c?(" ("+c.total+" total)"):"");
        }
        l.bindTooltip(tip, {sticky:true, opacity:.95});
        l.on("click", function(){
          var ss = selectedSet();
          setOptionSelected(fid, !ss[fid]);
          restyle();
        });
        allFeatures.push(l);
      }
    });
  }
  function buildLegend(baseLayers, overlayDefs){
    var host = document.getElementById("targets-map-legend");
    if(!host) return;
    host.innerHTML = "";
    function mk(tag, css){ var e=document.createElement(tag); if(css) e.style.cssText=css; return e; }
    // Base-map radios (Satellite default).
    var names = Object.keys(baseLayers);
    names.forEach(function(name, i){
      var lab = mk("label","display:inline-flex;gap:.25rem;align-items:center;cursor:pointer;");
      var inp = mk("input"); inp.type="radio"; inp.name="tml-base"; inp.checked=(i===0);
      inp.addEventListener("change", function(){
        names.forEach(function(n){ if(map.hasLayer(baseLayers[n])) map.removeLayer(baseLayers[n]); });
        baseLayers[name].addTo(map); baseLayers[name].bringToBack();
      });
      lab.appendChild(inp); lab.appendChild(document.createTextNode(name));
      host.appendChild(lab);
    });
    host.appendChild(mk("span","width:1px;height:14px;background:var(--border,#ccc);margin:0 .15rem;"));
    // Overlay checkboxes (reach groups + stations), all on by default.
    overlayDefs.forEach(function(o){
      var lab = mk("label","display:inline-flex;gap:.3rem;align-items:center;cursor:pointer;");
      var inp = mk("input"); inp.type="checkbox"; inp.checked=true;
      inp.addEventListener("change", function(){
        if(inp.checked) o.layer.addTo(map); else map.removeLayer(o.layer);
      });
      lab.appendChild(inp);
      if(o.swatch){ var sw=mk("span"); sw.innerHTML=o.swatch; lab.appendChild(sw); }
      lab.appendChild(document.createTextNode(" " + o.label));
      host.appendChild(lab);
    });
  }
  function init(){
    if(started) return; started=true;
    // Locked by default — exactly like the Simulation Report map.
    map = L.map(MAP_ID, {
      zoomControl:false, dragging:false, scrollWheelZoom:false,
      doubleClickZoom:false, touchZoom:false, boxZoom:false, keyboard:false
    });
    var satTile = L.tileLayer('https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}',{
      attribution:'Esri, Maxar, Earthstar Geographics', maxZoom:19}).addTo(map);
    var lightTile = L.tileLayer('https://{s}.basemaps.cartocdn.com/light_all/{z}/{x}/{y}{r}.png',{
      attribution:'&copy; OpenStreetMap &copy; CARTO', maxZoom:19});
    var topoTile = L.tileLayer('https://{s}.tile.opentopomap.org/{z}/{x}/{y}.png',{
      attribution:'OpenTopoMap', maxZoom:17});
    // Lock / unlock control (top-left, locked by default).
    var mapLocked=true;
    var LockCtrl=L.Control.extend({
      options:{position:'topleft'},
      onAdd:function(){
        var btn=L.DomUtil.create('button','leaflet-bar');
        btn.style.cssText='width:34px;height:34px;background:#fff;border:none;'
          +'border-radius:4px;cursor:pointer;font-size:16px;line-height:34px;'
          +'text-align:center;box-shadow:0 1px 5px rgba(0,0,0,.3);';
        btn.title='Unlock map'; btn.innerHTML='&#x1F512;';
        L.DomEvent.disableClickPropagation(btn);
        btn.addEventListener('click',function(){
          mapLocked=!mapLocked;
          if(mapLocked){
            map.dragging.disable();map.scrollWheelZoom.disable();
            map.doubleClickZoom.disable();map.touchZoom.disable();
            map.boxZoom.disable();map.keyboard.disable();
            btn.innerHTML='&#x1F512;';btn.title='Unlock map';
          }else{
            map.dragging.enable();map.scrollWheelZoom.enable();
            map.doubleClickZoom.enable();map.touchZoom.enable();
            map.boxZoom.enable();map.keyboard.enable();
            btn.innerHTML='&#x1F513;';btn.title='Lock map';
          }
        });
        return btn;
      }
    });
    new LockCtrl().addTo(map);
    L.control.zoom({position:'topleft'}).addTo(map);

    // Reach layers + station dots; the legend is built OUTSIDE the map (an
    // HTML panel below it) so it never overlaps the small map.
    var overlayDefs = [];
    var PL = P.label_plural || (P.label + "s");
    if(P.have_counts){
      var obsLayer = makeLayer(function(fid){ return countOf(fid)>0; }).addTo(map);
      var noObsLayer = makeLayer(function(fid){ return countOf(fid)<=0; }).addTo(map);
      overlayDefs.push({layer:obsLayer, label:PL+' with observations',
        swatch:'<span style="color:'+COL_OBS+';">&#9632;</span>'});
      overlayDefs.push({layer:noObsLayer, label:PL+' without observations',
        swatch:'<span style="color:'+COL_NOOBS+';">&#9632;</span>'});
    } else {
      var allLayer = makeLayer(function(){ return true; }).addTo(map);
      overlayDefs.push({layer:allLayer, label:PL, swatch:''});
    }
    if(P.stations && P.stations.length){
      var stnLayer = L.layerGroup(P.stations.map(function(s){
        return L.circleMarker([s.lat, s.lon], {radius:4, fillColor:"#e63946",
          color:"#fff", weight:1, opacity:1, fillOpacity:.9})
          .bindTooltip("Station: " + (s.name || ""),
                       {direction:"top", opacity:.95});
      })).addTo(map);
      overlayDefs.push({layer:stnLayer,
        label:'Observation stations (' + P.stations.length + ')',
        swatch:'<span style="color:#e63946;">&#9679;</span>'});
    }
    buildLegend({Satellite:satTile, Light:lightTile, Topo:topoTile}, overlayDefs);
    try { fitB = L.featureGroup(allFeatures).getBounds(); map.fitBounds(fitB,{padding:[12,12]}); } catch(e){}
    L.control.scale().addTo(map);
    // Re-center control (top-left), matching the Simulation Report glyph.
    var recenterBtn = L.control({position:'topleft'});
    recenterBtn.onAdd = function(){
      var div = L.DomUtil.create('div','leaflet-bar leaflet-control');
      div.innerHTML = '<a href="#" title="Re-center map" style="font-size:18px;'
        +'line-height:30px;width:30px;height:30px;display:block;text-align:center;'
        +'text-decoration:none;color:#333">&#8982;</a>';
      div.firstChild.onclick = function(e){
        e.preventDefault(); e.stopPropagation();
        if(fitB) map.fitBounds(fitB,{padding:[12,12]});
      };
      return div;
    };
    recenterBtn.addTo(map);
    // Zoom-to-selected control (just below re-center): frames the currently
    // ticked reaches/HRUs; falls back to the full extent when "all" is on.
    var zoomSelBtn = L.control({position:'topleft'});
    zoomSelBtn.onAdd = function(){
      var div = L.DomUtil.create('div','leaflet-bar leaflet-control');
      div.innerHTML = '<a href="#" title="Zoom to selected reaches" '
        +'style="font-size:16px;line-height:30px;width:30px;height:30px;'
        +'display:block;text-align:center;text-decoration:none;color:#333">'
        +'&#128269;</a>';
      div.firstChild.onclick = function(e){
        e.preventDefault(); e.stopPropagation();
        var ids = Object.keys(selectedSet());
        if(ids.length){ zoomToFids(ids); }
        else if(fitB){ map.fitBounds(fitB,{padding:[12,12]}); }
      };
      return div;
    };
    zoomSelBtn.addTo(map);
    restyle();
  }
  var el = document.getElementById(MAP_ID);
  function ensure(){ whenLeaflet(function(){
    init();
    if(map) setTimeout(function(){ map.invalidateSize(); restyle(); }, 60);
  }); }
  if(el && "IntersectionObserver" in window){
    var io = new IntersectionObserver(function(ents){
      ents.forEach(function(e){ if(e.isIntersecting) ensure(); });
    });
    io.observe(el);
  } else {
    setTimeout(ensure, 500);
  }
  sel.addEventListener("change", restyle);
  // Let the live recount (calibration-window slider) recolour the map when the
  // in-window counts change.
  window.__ridOnRecount = restyle;
  // Double-click a list entry -> zoom the map to that reach/HRU.
  function zoomToFids(fids){
    var feats = allFeatures.filter(function(l){ return fids.indexOf(l._fid) >= 0; });
    if(!feats.length || !map) return;
    try { map.fitBounds(L.featureGroup(feats).getBounds(),
                        {padding:[20,20], maxZoom:13}); } catch(e){}
  }
  // Single-click a checklist row's text to zoom the map: a specific reach
  // zooms in, the "all" row zooms back out.  Clicking the tick-box itself is
  // ignored here (it only toggles the calibration target).
  var _checklist = document.getElementById("rid-checklist");
  if(_checklist){
    _checklist.addEventListener("click", function(e){
      if(e.target && e.target.classList && e.target.classList.contains("rid-cb")) return;
      ensure();
      var row = e.target && e.target.closest ? e.target.closest("[data-rid]") : null;
      if(!row) return;
      var rid = row.getAttribute("data-rid");
      if(rid === "all"){ if(map && fitB) map.fitBounds(fitB, {padding:[12,12]}); return; }
      zoomToFids([normId(rid)]);
    });
  }
  // Clicking the "all" row's text zooms out to the entire region; clicking
  // its tick-box (the <input>) only ticks every reach (no zoom).
  var _allRow = document.getElementById("rid-all-row");
  if(_allRow){
    _allRow.addEventListener("click", function(e){
      if(e.target && e.target.tagName === "INPUT") return;
      ensure();
      if(map && fitB) map.fitBounds(fitB, {padding:[12,12]});
    });
  }
  }
  if(document.readyState === "loading"){
    document.addEventListener("DOMContentLoaded", boot);
  } else { boot(); }
})();</script>
"""


# Keeps the visible Target-IDs checkbox list in sync with the hidden
# <select id="reach_ids"> that the run-command builder and the map read.  The
# select stays the single source of truth; checking/unchecking a box updates it
# (and fires its change event), and any change to the select (e.g. from a map
# click) re-ticks the boxes.  Plain string — no Python interpolation needed.
_RID_CHECKLIST_SYNC_JS = """
<script>(function(){
  function boot(){
    var sel=document.getElementById('reach_ids');
    var list=document.getElementById('rid-checklist');
    var master=document.getElementById('rid-all');
    if(!sel || !list) return;
    var cbs=[].slice.call(list.querySelectorAll('.rid-cb'));
    function cbFor(rid){ for(var i=0;i<cbs.length;i++){ if(cbs[i].getAttribute('data-rid')===rid) return cbs[i]; } return null; }
    function updateMaster(){
      if(!master) return;
      var n=0; cbs.forEach(function(c){ if(c.checked) n++; });
      master.checked=(n>0 && n===cbs.length);
      master.indeterminate=(n>0 && n<cbs.length);
    }
    // Checked boxes are the calibration targets.  All-checked OR none-checked
    // collapses to "all" (clean run-command, no per-reach map highlight);
    // a strict subset selects exactly those reaches.
    function pushToSelect(){
      var n=0; cbs.forEach(function(c){ if(c.checked) n++; });
      var allChecked=(n===cbs.length && n>0);
      [].forEach.call(sel.options,function(o){
        if(o.value==='all'){ o.selected=allChecked; return; }
        var c=cbFor(o.value); o.selected = allChecked ? false : (c?c.checked:false);
      });
      // n===0 selects nothing; the run-command builder treats an empty
      // selection as "all" (the safe default), and leaving 'all' unselected
      // here avoids re-ticking every box via the change listener below.
      sel.dispatchEvent(new Event('change',{bubbles:true}));
    }
    cbs.forEach(function(c){ c.addEventListener('change',function(){ updateMaster(); pushToSelect(); }); });
    if(master){ master.addEventListener('change',function(){
      var on=master.checked; master.indeterminate=false;
      cbs.forEach(function(c){ c.checked=on; });
      pushToSelect();
    }); }
    // Select changed elsewhere (e.g. a map click) -> reflect into the boxes.
    sel.addEventListener('change', function(){
      var sset={}, allSel=false;
      [].forEach.call(sel.options,function(o){ if(o.selected){ if(o.value==='all') allSel=true; else sset[o.value]=true; } });
      cbs.forEach(function(c){ var rid=c.getAttribute('data-rid');
        c.checked = allSel ? true : !!sset[rid]; });
      updateMaster();
    });
    updateMaster();
  }
  if(document.readyState==='loading') document.addEventListener('DOMContentLoaded',boot); else boot();
})();</script>
"""


# Recomputes each reach/HRU's "obs in window" count LIVE from the calibration-
# window slider (the hidden #calibration_period_start/end fields in Settings),
# so the Targets list + map reflect the window the metric will actually score —
# not the full model period.  Reads window.__ridData (embedded per section) and
# publishes window.__ridInWindow (read by the map's colouring).
_RID_RECOUNT_JS = """
<script>(function(){
  function boot(){
    var D = window.__ridData;
    if(!D || !D.have_counts) return;
    var list=document.getElementById('rid-checklist');
    if(!list) return;
    var rows=[].slice.call(list.querySelectorAll('.rid-row'));
    var masterSpan=document.querySelector('#rid-all-row span');
    var sEl=document.getElementById('calibration_period_start');
    var eEl=document.getElementById('calibration_period_end');
    function parseMs(v){ if(!v) return null;
      var t=Date.parse((''+v).trim().replace(' ','T')); return isNaN(t)?null:t; }
    function countIn(arr, a, b){
      if(!arr || !arr.length) return 0;
      if(a==null || b==null) return arr.length;       // no window → full record
      function lb(x){ var lo=0,hi=arr.length; while(lo<hi){ var m=(lo+hi)>>1;
        if(arr[m]<x) lo=m+1; else hi=m; } return lo; }
      return lb(b+1) - lb(a);
    }
    function recount(){
      var a=parseMs(sEl?sEl.value:null), b=parseMs(eEl?eEl.value:null);
      var inWin={}, totalInwin=0;
      rows.forEach(function(row){
        var rid=row.getAttribute('data-rid');
        var meta=D.meta[rid]||{total:0,ns:0};
        var iw=countIn(D.dates[rid], a, b);
        inWin[rid]=iw; totalInwin+=iw;
        var span=row.querySelector('span'); if(!span) return;
        if(meta.total>0){
          span.textContent = rid+' \\u2014 '+iw+' obs in window ('+meta.total
            +' total) \\u00b7 '+meta.ns+' station'+(meta.ns===1?'':'s');
        } else { span.textContent = rid+' \\u2014 no obs'; }
        row.style.color = iw>0 ? '' : 'var(--text3)';
      });
      window.__ridInWindow = inWin;
      if(masterSpan){
        masterSpan.textContent = '\\u2713 all ('+D.n+' '+D.word+') \\u00b7 '
          +totalInwin+' obs in window ('+D.total_all+' total) \\u00b7 '
          +D.total_stn+' stations';
      }
      if(typeof window.__ridOnRecount==='function'){ try{ window.__ridOnRecount(); }catch(e){} }
    }
    window.__ridRecount = recount;
    var last=null;
    function poll(){
      var key=(sEl?sEl.value:'')+'|'+(eEl?eEl.value:'');
      if(key!==last){ last=key; recount(); }
    }
    recount();
    setInterval(poll, 300);
  }
  if(document.readyState==='loading') document.addEventListener('DOMContentLoaded',boot); else boot();
})();</script>
"""


def _build_interactive_targets_section(
    species_list: List[str],
    species_obs_availability: Dict[str, Dict[str, Any]],
    obs_source: str,
    hostmodel: str = "",
    feature_label: str = "Reach",
    available_reaches: Optional[List[str]] = None,
    available_compartments: Optional[List[str]] = None,
    selected_compartments: Optional[List[str]] = None,
    reach_obs_counts: Optional[Dict[str, Dict[str, int]]] = None,
    feature_geojson: Optional[Dict[str, Any]] = None,
    feature_key: str = "SegId",
    sim_window: Optional[tuple] = None,
    station_locations: Optional[List[Dict[str, Any]]] = None,
    reach_obs_dates: Optional[Dict[str, list]] = None,
    cascade_info: Optional[Dict[str, Any]] = None,
) -> str:
    """Calibration targets with species checkboxes and observation info.

    The reach/compartment selectors are host-model-aware:
      * mizuRoute → river reaches + ``RIVER_NETWORK_REACHES``-style compartments
      * SUMMA     → HRUs + the SUMMA land/soil compartments

    *available_reaches* populates a multi-select scroll list (falls back to a
    free-text field if empty); *available_compartments* renders one checkbox
    per compartment, pre-ticked from *selected_compartments*.
    """

    obs_count = sum(
        1 for sp in species_list
        if species_obs_availability.get(sp, {}).get("has_obs", False)
    )
    total = len(species_list)

    no_obs_count = total - obs_count

    if obs_source == "skip":
        obs_note = rh.build_highlight_box(
            "&#9888; <strong>Observations disabled.</strong> Set "
            "<code>observation_data_source</code> in your model config to "
            "<code>\"grqa\"</code> or <code>\"user_csv\"</code> to enable "
            "calibration against observations.",
            "warning"
        )
    elif obs_count == 0:
        obs_note = rh.build_highlight_box(
            "&#9888; <strong>No observation data found</strong> for any of "
            f"the {total} model species. Calibration requires observations "
            "to compare against. Check your "
            "<code>observation_data_source</code> and GRQA data path "
            "settings.",
            "warning"
        )
    elif obs_count < total:
        obs_note = rh.build_highlight_box(
            f"&#9888; <strong>Observation data available for {obs_count} of "
            f"{total} species</strong> (source: {obs_source.upper()}). "
            f"The remaining {no_obs_count} species are greyed out because "
            f"no observation data was found for them &mdash; they cannot be "
            f"included in calibration.",
            "warning"
        )
    else:
        obs_note = rh.build_highlight_box(
            f"&#10003; <strong>Observation data available for all {total} "
            f"species.</strong> Source: {obs_source.upper()}.",
            "success"
        )

    species_html = rh.build_species_checkboxes(
        species_list, species_obs_availability
    )

    # ── Host-aware reach/HRU + compartment selectors ──
    available_reaches = available_reaches or []
    available_compartments = available_compartments or []
    _sel_comp = set(selected_compartments
                    if selected_compartments is not None
                    else available_compartments)
    feat_lower = (feature_label or "Reach").lower()
    feat_plural = "Reaches" if feature_label == "Reach" else f"{feature_label}s"

    reach_obs_counts = reach_obs_counts or {}
    # Do we have real per-reach counts to show?  (Only after the observations
    # have been spatially matched to reaches — i.e. a prepared CSV exists.)
    _have_counts = bool(reach_obs_counts)
    _total_inwin = sum(int(c.get("in_window", 0))
                       for c in reach_obs_counts.values())

    if available_reaches:
        _n = len(available_reaches)
        # Count-aware word so a single feature reads "1 HRU", not "1 HRUs".
        _word = feature_label if _n == 1 else feat_plural
        # Size the list to its contents (+1 for the "all" row), clamped so it's
        # neither a cramped 1-liner nor a tall box full of empty rows.
        _size = max(3, min(12, _n + 1))
        _total_all = sum(int(c.get("total", 0))
                         for c in reach_obs_counts.values())
        _total_stn = sum(int(c.get("n_stations", 0))
                         for c in reach_obs_counts.values())
        _all_lbl = f'&#10003; all ({_n} {_word})'
        if _have_counts:
            _all_lbl += (f' &middot; {_total_inwin} obs in window '
                         f'({_total_all} total) &middot; {_total_stn} stations')
        # The visible control is a CHECKBOX list (one tick-box per reach/HRU);
        # it drives a hidden <select> that stays the single source of truth for
        # the run-command builder + map.  Each ticked box → a calibration
        # target reach in the objective function.
        # Rows are <div>s (NOT <label>s): clicking the tick-box toggles the
        # calibration target, while clicking the TEXT does not — it's reserved
        # for map interaction (double-click a row's text to zoom to it).
        _rowcss = ('display:flex;align-items:center;gap:.4rem;white-space:nowrap;'
                   'padding:.1rem .25rem;border-radius:4px;')
        _cbcss = 'cursor:pointer;flex:0 0 auto;'
        _txtcss = 'cursor:zoom-in;'
        _opts = [f'<option value="all" selected>all</option>']
        _rows = []
        for _rid in available_reaches:
            _r = html_lib.escape(str(_rid))
            _info = reach_obs_counts.get(str(_rid), {})
            _iw = int(_info.get("in_window", 0))
            _tot = int(_info.get("total", 0))
            if _have_counts:
                _ns = int(_info.get("n_stations", 0))
                if _iw or _tot:
                    # Always show the total so the user can see whether ALL of
                    # a reach's observations fall inside the calibration window
                    # (in-window == total) or only some of them, plus how many
                    # distinct monitoring stations contribute on this reach.
                    _stn = f' &middot; {_ns} station' + ('' if _ns == 1 else 's')
                    _label = (f'{_r} &mdash; {_iw} obs in window '
                              f'({_tot} total){_stn}')
                else:
                    _label = f'{_r} &mdash; no obs'
                # Grey out reaches the metric can't score (no in-window obs).
                _rowextra = '' if _iw > 0 else 'color:var(--text3);'
            else:
                _label = _r
                _rowextra = ''
            _opts.append(
                f'<option value="{_r}" data-inwin="{_iw}" '
                f'data-total="{_tot}">{_r}</option>')
            _rows.append(
                f'<div class="rid-row" data-rid="{_r}" '
                f'style="{_rowcss}{_rowextra}">'
                f'<input type="checkbox" class="rid-cb" data-rid="{_r}" checked '
                f'style="{_cbcss}">'
                f'<span style="{_txtcss}">{_label}</span></div>')
        _avail_badge = (f'{_n} available'
                        + (f' &middot; {_total_inwin} obs in window'
                           if _have_counts else ''))
        _count_hint = (
            ' The counts update live with the calibration-window slider, so '
            'they reflect the window the metric will actually score.'
            if _have_counts else '')
        # Data for the live recount JS: per-reach obs timestamps + per-reach
        # totals/stations + the "all"-row parts.  Guard against "</script>".
        _rid_data = {
            "have_counts": _have_counts,
            "n": _n, "word": _word,
            "total_all": _total_all, "total_stn": _total_stn,
            "dates": {str(k): v for k, v in (reach_obs_dates or {}).items()},
            "meta": {str(_rid): {
                "total": int(reach_obs_counts.get(str(_rid), {}).get("total", 0)),
                "ns": int(reach_obs_counts.get(str(_rid), {}).get("n_stations", 0)),
            } for _rid in available_reaches},
        }
        _rid_data_js = (
            '<script>window.__ridData = '
            + json.dumps(_rid_data).replace("</", "<\\/")
            + ';</script>')
        # openWQ addresses every cell as (ix, iy, iz).  Spell that out right
        # where the target features are picked, host-aware.
        _ix_pill = ('<span style="font-weight:600;font-size:.68rem;'
                    'color:var(--primary);margin-left:.45rem;border:1px solid '
                    'var(--primary);border-radius:10px;padding:.05rem .45rem;'
                    'vertical-align:middle;">= ix</span>')
        if (hostmodel or "").lower() == "summa":
            _iz_nut = ("<strong>iz</strong> = the vertical zone / soil layer "
                       "(z1, z2, &hellip;) &mdash; pick one under "
                       "<em>Settings &rarr; openWQ spatial cell</em>, or leave "
                       "it blank to average all layers")
        else:
            _iz_nut = ("<strong>iz</strong>&nbsp;=&nbsp;1 (mizuRoute reaches "
                       "have a single layer in z)")
        _cell_nut = (
            '<div class="hint" style="margin:.15rem 0 .55rem;line-height:1.55;">'
            '<strong>openWQ cells in a nutshell:</strong> every cell is '
            'addressed by <strong>(ix,&nbsp;iy,&nbsp;iz)</strong>. The '
            f'{feat_lower}(s) you tick below are <strong>ix</strong>; '
            '<strong>iy</strong>&nbsp;=&nbsp;1 (a single lane in y); '
            + _iz_nut + '.</div>')
        reach_field_html = (
            f'<label for="rid-checklist">Target {feature_label} IDs{_ix_pill}'
            f'<span style="font-weight:500;font-size:.68rem;color:var(--text3);'
            f'margin-left:.45rem;background:var(--bg);border:1px solid var(--border);'
            f'border-radius:10px;padding:.05rem .45rem;vertical-align:middle;">'
            f'{_avail_badge}</span></label>'
            f'{_cell_nut}'
            # Hidden source-of-truth select (read by the run-command builder
            # and the map sync); the checkboxes below drive it.
            f'<select id="reach_ids" multiple style="display:none;">'
            f'{"".join(_opts)}</select>'
            # Master "all" tick-box lives ABOVE the list; ticking it checks
            # every reach/HRU box.  The list itself has a distinct (contrasting)
            # background + border + an always-visible scrollbar so the user can
            # see there are more rows below.
            f'<div id="rid-all-row" style="display:flex;align-items:flex-start;'
            f'gap:.45rem;margin:.1rem 0 .45rem;font-weight:700;'
            f'color:var(--primary);font-family:\'JetBrains Mono\',monospace;'
            f'font-size:.8rem;line-height:1.4;">'
            f'<input type="checkbox" id="rid-all" checked '
            f'style="cursor:pointer;flex:0 0 auto;margin-top:.15rem;">'
            f'<span style="cursor:zoom-in;">{_all_lbl}</span></div>'
            f'<style>'
            f'#rid-checklist{{background:var(--bg);'
            f'background:color-mix(in srgb, var(--bg) 30%, var(--surface));'
            f'box-shadow:inset 0 0 0 1px rgba(127,127,127,.05);'
            f'overflow-y:scroll;scrollbar-width:thin;'
            f'scrollbar-color:rgba(127,127,127,.5) transparent;}}'
            f'[data-theme="dark"] #rid-checklist{{background:rgba(255,255,255,.14);}}'
            f'#rid-checklist::-webkit-scrollbar{{width:11px;}}'
            f'#rid-checklist::-webkit-scrollbar-track{{background:rgba(127,127,127,.12);border-radius:6px;}}'
            f'#rid-checklist::-webkit-scrollbar-thumb{{background:rgba(127,127,127,.45);'
            f'border-radius:6px;border:2px solid transparent;background-clip:content-box;}}'
            f'#rid-checklist .rid-row:hover{{background:rgba(127,127,127,.12);}}'
            f'</style>'
            f'<div id="rid-checklist" style="height:auto;'
            f'max-height:13rem;overflow-x:auto;width:100%;max-width:100%;'
            f'box-sizing:border-box;padding:.3rem;border:1px solid var(--border);'
            f'border-radius:8px;'
            f'font-family:\'JetBrains Mono\',monospace;font-size:.8rem;'
            f'line-height:1.55;">{"".join(_rows)}</div>'
            f'{_rid_data_js}'
            f'{_RID_CHECKLIST_SYNC_JS}'
            f'{_RID_RECOUNT_JS}'
            f'<div class="hint">Tick a box to use that {feat_lower} as a '
            f'calibration target; the <strong>all</strong> box above ticks '
            f'every {feat_lower}. Clicking a reach on the map ticks it too, and '
            f'<strong>clicking a row\'s text</strong> zooms the map to '
            f'it.{_count_hint}</div>'
        )
    else:
        reach_field_html = (
            f'<label for="reach_ids">Target {feature_label} IDs</label>'
            f'<input class="form-input" type="text" id="reach_ids" '
            f'value="all" placeholder="all or comma-separated IDs"/>'
            f'<div class="hint">"all" or comma-separated IDs '
            f'(no shapefile found to list {feat_plural.lower()}).</div>'
        )

    if available_compartments:
        # Single-select: exactly ONE compartment can be targeted. Pre-select
        # the first previously-selected compartment, else the first available.
        _default_comp = next((c for c in available_compartments
                              if c in _sel_comp), available_compartments[0])
        _checks = []
        for _comp in available_compartments:
            _c = html_lib.escape(_comp)
            _chk = "checked" if _comp == _default_comp else ""
            _checks.append(
                f'<label class="comp-check" style="display:flex;'
                f'align-items:center;gap:.45rem;padding:.25rem 0;'
                f'cursor:pointer;">'
                f'<input type="radio" name="compartment" class="comp-cb" '
                f'value="{_c}" {_chk}/>'
                f'<code style="font-size:.78rem;">{_c}</code></label>'
            )
        compartment_field_html = (
            f'<label>Compartment</label>'
            f'<div class="compartment-checks" style="border:1px solid '
            f'var(--border);border-radius:8px;padding:.45rem .75rem;'
            f'max-height:9rem;overflow:auto;">{"".join(_checks)}</div>'
            f'<div class="hint">Select <strong>one</strong> compartment to '
            f'target ({hostmodel or "host"} model).</div>'
        )
    else:
        compartment_field_html = (
            '<label for="compartments">Compartments</label>'
            '<input class="form-input" type="text" id="compartments" '
            'value="RIVER_NETWORK_REACHES" '
            'placeholder="Comma-separated compartment names"/>'
            '<div class="hint">Comma-separated (e.g. RIVER_NETWORK_REACHES)</div>'
        )

    # ── Interactive reach/HRU selection map (best-effort) ──
    # Slim the GeoJSON to just the mapping-key property so the embedded payload
    # stays small, then wire it to the Target-IDs <select> for two-way sync.
    map_html = ""
    _slim_feats = []
    if feature_geojson and isinstance(feature_geojson, dict):
        try:
            for _f in feature_geojson.get("features", []):
                _props = _f.get("properties", {}) or {}
                _kv = _props.get(feature_key)
                if _kv is None:
                    _lk = {k.lower(): k for k in _props}
                    _rk = _lk.get(str(feature_key).lower())
                    _kv = _props.get(_rk) if _rk else None
                if _f.get("geometry") is None:
                    continue
                _slim_feats.append({
                    "type": "Feature",
                    "geometry": _f.get("geometry"),
                    "properties": {feature_key: ("" if _kv is None else str(_kv))},
                })
        except Exception:
            _slim_feats = []
    if _slim_feats:
        _payload = {
            "geojson": {"type": "FeatureCollection", "features": _slim_feats},
            "key": feature_key,
            "label": feature_label,
            "label_plural": feat_plural,
            "have_counts": _have_counts,
            "counts": {str(k): {"in_window": int(v.get("in_window", 0)),
                                "total": int(v.get("total", 0)),
                                "n_stations": int(v.get("n_stations", 0))}
                       for k, v in reach_obs_counts.items()},
            "stations": [{"lat": float(s["lat"]), "lon": float(s["lon"]),
                          "name": str(s.get("name", ""))}
                         for s in (station_locations or [])
                         if s.get("lat") is not None and s.get("lon") is not None],
        }
        # Guard against an accidental "</script>" inside the embedded JSON.
        _pj = json.dumps(_payload).replace("</", "<\\/")
        map_html = (_TARGETS_MAP_TEMPLATE
                    .replace("__PAYLOAD__", _pj)
                    .replace("__LABEL__", html_lib.escape(feature_label)))

    # Layout: when a map is available, the selection area is two columns — map
    # (left 50%) and the Target-IDs list + Compartment selector (right 50%),
    # with a draggable splitter between them.  Without a map, fall back to the
    # original reach | compartment row.
    if map_html:
        _selection_body = f"""
        <div id="tgt-split" style="display:flex;align-items:stretch;flex-wrap:nowrap;gap:0;">
            <div id="tgt-split-left" style="flex:1 1 0;min-width:0;">
                {map_html}
            </div>
            <div id="tgt-split-bar" title="Drag to resize"
                 style="flex:0 0 12px;cursor:col-resize;align-self:stretch;
                 display:flex;align-items:center;justify-content:center;">
                <div style="width:3px;height:48px;border-radius:3px;
                     background:var(--border);"></div>
            </div>
            <div id="tgt-split-right" style="flex:1 1 0;min-width:0;
                 display:flex;flex-direction:column;gap:1rem;">
                <div class="form-group" style="min-width:0;">{reach_field_html}</div>
                <div class="form-group" style="min-width:0;">{compartment_field_html}</div>
            </div>
        </div>
        <script>(function(){{
          var C=document.getElementById('tgt-split'),
              Lc=document.getElementById('tgt-split-left'),
              Rc=document.getElementById('tgt-split-right'),
              B=document.getElementById('tgt-split-bar');
          if(!C||!Lc||!Rc||!B) return;
          var dragging=false;
          function onMove(e){{
            if(!dragging) return;
            var rect=C.getBoundingClientRect();
            var x=e.clientX-rect.left, min=200, max=rect.width-212;
            if(x<min)x=min; if(x>max)x=max;
            var pct=(x/rect.width)*100;
            Lc.style.flex='0 0 '+pct+'%';
            Rc.style.flex='1 1 0';
            // keep the Leaflet map sized to its new column width
            window.dispatchEvent(new Event('resize'));
          }}
          B.addEventListener('mousedown',function(e){{
            dragging=true; e.preventDefault();
            document.body.style.userSelect='none';
          }});
          window.addEventListener('mouseup',function(){{
            if(!dragging) return;
            dragging=false; document.body.style.userSelect='';
            window.dispatchEvent(new Event('resize'));
          }});
          window.addEventListener('mousemove',onMove);
        }})();</script>"""
    else:
        _selection_body = f"""
        <div class="form-row">
            <div class="form-group">
                {reach_field_html}
            </div>
            <div class="form-group">
                {compartment_field_html}
            </div>
        </div>"""

    return f"""
<div class="section" id="targets">
    <h2>Calibration Targets</h2>
    {obs_note}
    <div class="card primary">
        <h3>Target Species &amp; Weights</h3>
        <p style="font-size:.85rem;color:var(--text2);margin-bottom:.8rem;">
            Select which species to include in the objective function and set
            their relative weights. Only species with observation data can be
            used for calibration.
        </p>
        {species_html}
    </div>
    <div class="card">
        <h3>{feature_label} &amp; Compartment Selection</h3>
        {_selection_body}
    </div>
    {_build_cascade_card(cascade_info, feature_label)}
</div>
"""


def _build_cascade_card(info: Optional[Dict[str, Any]], feature_label: str = "Reach") -> str:
    """Targets-tab card that switches on the sub-basin cascade calibration.

    ``info`` is the zone delineation computed at report time (see
    ``wq_zones.delineate``); None when the model has no routed river network,
    in which case the card only explains why the option is unavailable."""
    import html as _h
    if not info:
        return """
    <div class="card" id="cascade-card">
        <h3>Sub-basin cascade calibration</h3>
        <p style="font-size:.85rem;color:var(--text2);">
            Calibrates the sub-basins that have observation stations one after the
            other, upstream to downstream, with their own parameter values. It needs a
            routed river network (a mizuRoute topology), which this model does not have,
            so the option is not available here.
        </p>
    </div>"""
    zones = info.get("zones", [])
    rejected = info.get("rejected", [])
    ung = info.get("ungauged", {}) or {}
    rows = []
    for z in zones:
        rows.append(
            f'<tr><td><b>{z["id"]}</b></td><td>{z["station_reach"]}</td>'
            f'<td>{z["n_obs"]}</td><td style="white-space:nowrap">{_h.escape(str(z.get("obs_first","")))} &rarr; {_h.escape(str(z.get("obs_last","")))}</td>'
            f'<td>{z["n_reaches"]}</td><td>{z["area_m2"]/1e6:,.0f}</td><td>{z["drainage_area_m2"]/1e6:,.0f}</td>'
            f'<td>{z["level"]}</td>'
            f'<td><select class="form-select cascade-station-role" data-reach="{z["station_reach"]}" style="min-width:7rem">'
            f'<option value="target" selected>target</option><option value="validation">validation only</option></select></td></tr>')
    for r in rejected:
        rows.append(
            f'<tr style="color:var(--muted)"><td>&ndash;</td><td>{r["station_reach"]}</td><td>{r["n_obs"]}</td>'
            f'<td colspan="5" style="font-size:.78rem">{_h.escape(str(r.get("reason","")))}</td>'
            f'<td><select class="form-select cascade-station-role" data-reach="{r["station_reach"]}" style="min-width:7rem">'
            f'<option value="target">target</option><option value="validation" selected>validation only</option></select></td></tr>')
    if ung:
        rows.append(
            f'<tr style="color:var(--muted)"><td>0</td><td>none (ungauged)</td><td>&ndash;</td><td>&ndash;</td>'
            f'<td>{ung.get("n_reaches",0)}</td><td>{(ung.get("area_m2",0) or 0)/1e6:,.0f}</td><td>&ndash;</td>'
            f'<td>inherits</td><td>&ndash;</td></tr>')
    levels = info.get("levels", [])
    order = " &rarr; ".join("zones " + ", ".join(str(z) for z in lv) for lv in levels) or "none"
    # per-species observation dates of the stations -> roles follow the window
    import json as _json
    _obs_dates = info.get("obs_dates_by_species") or {}
    _roles_js = ("<script>window.__cascadeObs = "
                 + _json.dumps(_obs_dates, separators=(",", ":")) + ";</script>"
                 + _CASCADE_ROLES_JS) if _obs_dates else ""
    return f"""
    <div class="card" id="cascade-card">
        <h3>Sub-basin cascade calibration</h3>
        <p style="font-size:.85rem;color:var(--text2);margin-bottom:.4rem;">
            Calibrate each gauged sub-basin (zone) with its own values of the chosen
            parameters, upstream to downstream. A zone is the set of reaches above a station
            and below the stations further upstream, together with the land units (HRUs)
            draining to those reaches: it is defined by the river network and the stations,
            not by the hydrology sub-basins, so a zone normally holds several reaches and HRUs.
            Reaches below the last station, or on tributaries without a station, form the
            ungauged zone, which inherits its values.
        </p>
        <p style="font-size:.85rem;color:var(--text2);margin-bottom:.4rem;">
            <b>How it runs.</b> The whole model is simulated in every evaluation; what changes
            from stage to stage is which values are free and which station is scored.
            <b>Stage 0 (global):</b> every selected parameter with one value for the whole
            domain, scored at all target stations; baseline and starting values.
            <b>Stage 1:</b> the zone-specific parameters of the zones with no gauged zone
            upstream are free (one value per zone), everything else keeps its global value,
            and only the stations of those zones are scored. <b>Stage 2, 3, ...:</b> the next
            zones downstream, with the upstream zones frozen at their calibrated values.
            A frozen zone keeps its values in every land unit (all land compartments) and
            every reach that drains to its station.
            Zones on separate tributaries with the same position in the network share a stage.
            <b>Optional final polish:</b> every zone value free at once, scored at all stations,
            to redistribute the errors that downstream zones absorb from upstream ones.
        </p>
        <p style="font-size:.85rem;color:var(--text2);margin-bottom:.6rem;">
            Zone values are Layer-1 per-class values on the <code>wq_zone</code> attribute, so
            they combine with the Machine Learning tab (a parameter already regionalized there is
            left to its mapping; Layer-2 closures keep one set of weights for the domain). The
            within-year shape of the loads (monthly multipliers, or the harmonic amplitude and
            phase) is applied to the load rows of each zone's own land units. Each
            stage is a complete calibration folder inside the work directory; <code>--resume</code>
            continues the interrupted stage and <code>--report</code> adds a Sub-basins section.
        </p>
        <label style="display:flex;align-items:center;gap:.5rem;font-weight:600;">
            <input type="checkbox" id="cascade-on" class="form-input" style="width:auto">
            Calibrate sub-basins in cascade (upstream to downstream)
        </label>
        <div id="cascade-body" style="display:none;margin-top:.8rem;">
            <p style="font-size:.82rem;color:var(--text2);">Calibration order (zones built for the window the report opened with): {order}.
               The role of every station follows the calibration window, the minimum number of
               observations and the target species: a station is a target when it has at least that
               many observations of the target species inside the window, and roles are set again
               whenever one of these changes. You can still change a role afterwards.</p>
            <p id="cascade-target-count" style="font-size:.82rem;font-weight:600;margin:.2rem 0 .4rem;"></p>
            <table class="ml-table"><thead><tr>
                <th>Zone</th><th>Station {feature_label.lower()}</th><th>Obs</th><th>Record</th>
                <th>{feature_label}es</th><th>Zone area (km&sup2;)</th><th>Drainage (km&sup2;)</th><th>Level</th><th>Role</th>
            </tr></thead><tbody>{"".join(rows)}</tbody></table>
            <div class="form-row" style="margin-top:.8rem;">
                <div class="form-group"><label for="cascade_min_obs">Min. observations for a target station</label>
                    <input class="form-input" type="number" id="cascade_min_obs" value="{int(info.get("min_obs",20))}" min="2"></div>
                <div class="form-group"><label for="cascade_global_evals">Evaluations, global stage</label>
                    <input class="form-input" type="number" id="cascade_global_evals" value="" placeholder="= max evaluations"></div>
                <div class="form-group"><label for="cascade_stage_evals">Evaluations per level</label>
                    <input class="form-input" type="number" id="cascade_stage_evals" value="" placeholder="= max evaluations"></div>
                <div class="form-group"><label for="cascade_polish_evals">Evaluations, final joint polish (0 = none)</label>
                    <input class="form-input" type="number" id="cascade_polish_evals" value="0" min="0"></div>
                <div class="form-group"><label for="cascade_max_level">Deepest level to calibrate (blank = all, 0 = global stage only)</label>
                    <input class="form-input" type="number" id="cascade_max_level" value="" min="0" placeholder="all levels"></div>
                <div class="form-group"><label for="cascade_inherit">Ungauged zone takes</label>
                    <select class="form-select" id="cascade_inherit">
                        <option value="global" selected>the global value</option>
                        <option value="upstream">the area-weighted value of the zones draining into it</option>
                        <option value="downstream_most">the value of the most downstream zone</option>
                    </select></div>
                <div class="form-group"><label for="cascade_zone_search">Search of a level's zones</label>
                    <select class="form-select" id="cascade_zone_search">
                        <option value="separable" selected>zone by zone: every run tries a value set for every zone of the level, each zone kept by its own station</option>
                        <option value="pooled">one search over all the level's zone values, scored on the level's stations pooled</option>
                    </select></div>
                <div class="form-group"><label for="cascade_load_start">Monthly load multipliers of a zone start from</label>
                    <select class="form-select" id="cascade_load_start">
                        <option value="observed" selected>the observed seasonal cycle at its station</option>
                        <option value="global">the global-stage values</option>
                    </select></div>
            </div>
            <div class="form-group" style="margin-top:.6rem;">
                <label>Zone-specific parameters (reaction rates, the load scale and the within-year load shape selected in the Parameters tab; the others keep one global value). &ldquo;zones only&rdquo;: held at its start value in the global stage and free per zone in the level stages (e.g. the annual load scale, when per-class load coefficients carry the global magnitudes)</label>
                <div id="cascade-param-list" style="display:flex;flex-wrap:wrap;gap:.3rem .9rem;font-size:.82rem;"></div>
                <p id="cascade-param-warn" style="display:none;color:#c2410c;font-size:.82rem;margin-top:.4rem;">
                    Tick at least one parameter: without zone-specific parameters only the global stage runs.</p>
            </div>
        </div>
        <script>
        (function(){{
          var on = document.getElementById('cascade-on');
          var body = document.getElementById('cascade-body');
          var list = document.getElementById('cascade-param-list');
          function sync(){{
            var keep = {{}}, keepZo = {{}};
            list.querySelectorAll('.cascade-param-cb').forEach(function(cb){{ keep[cb.value] = cb.checked; }});
            list.querySelectorAll('.cascade-zoneonly-cb').forEach(function(cb){{ keepZo[cb.value] = cb.checked; }});
            var html = '';
            var nOn = 0;
            document.querySelectorAll('.param-row').forEach(function(row){{
              var cb = row.querySelector('.param-cb'); if(!cb || !cb.checked) return;
              var o = null;
              try {{ o = JSON.parse(row.getAttribute('data-param') || 'null'); }} catch(e) {{ o = null; }}
              if(!o || !o.name) return;
              var ft = String(o.file_type || '');
              // reaction rates, the load scale and the within-year load shape can vary by zone
              var ok = /^(bgc_json|ss_csv_scale|ss_seasonal_)/.test(ft);
              if(!ok) return;
              // default: every eligible parameter, so each zone is calibrated with its own values
              var dflt = true;
              var chk = (o.name in keep) ? keep[o.name] : dflt;
              if(chk) nOn++;
              var zo = (o.name in keepZo) ? keepZo[o.name] : false;
              var nm = o.name.replace(/"/g,'&quot;');
              html += '<span style="display:inline-flex;align-items:center;gap:.3rem"><label style="display:flex;align-items:center;gap:.3rem"><input type="checkbox" class="cascade-param-cb" value="'
                    + nm + '"' + (chk ? ' checked' : '') + '> ' + o.name + '</label>'
                    + '<label title="held at its start value in the global stage, free per zone in the level stages" style="display:flex;align-items:center;gap:.2rem;font-size:.75rem;color:var(--text2)">(<input type="checkbox" class="cascade-zoneonly-cb" value="'
                    + nm + '"' + (zo ? ' checked' : '') + '> zones only)</label></span>';
            }});
            list.innerHTML = html || '<span style="color:var(--muted)">no parameter selected in the Parameters tab</span>';
            var warn = document.getElementById('cascade-param-warn');
            if (warn) warn.style.display = (html && nOn === 0) ? '' : 'none';
            list.querySelectorAll('.cascade-param-cb, .cascade-zoneonly-cb').forEach(function(cb){{
              cb.addEventListener('change', function(){{ if (typeof updateScript === 'function') updateScript(); }});
            }});
          }}
          on.addEventListener('change', function(){{ body.style.display = on.checked ? '' : 'none'; sync(); if (typeof updateScript === 'function') updateScript(); }});
          document.addEventListener('change', function(ev){{ if (ev.target && ev.target.classList && ev.target.classList.contains('param-cb') && on.checked) sync(); }});
          list.addEventListener('change', function(){{
            var n = list.querySelectorAll('.cascade-param-cb:checked').length;
            var warn = document.getElementById('cascade-param-warn'); if (warn) warn.style.display = n ? 'none' : '';
            if (typeof updateScript === 'function') updateScript(); }});
        }})();
        </script>
        {_roles_js}
    </div>"""


# Target / validation roles of the cascade stations, recomputed from the
# per-species observation dates (window.__cascadeObs) whenever the calibration
# window (hidden #calibration_period_start/end), the minimum number of
# observations (#cascade_min_obs) or the ticked target species change, so the
# run script's target list holds the stations a stage can actually score.
_CASCADE_ROLES_JS = """
<script>(function(){
  function boot(){
    var D = window.__cascadeObs;
    if(!D) return;
    var sEl=document.getElementById('calibration_period_start');
    var eEl=document.getElementById('calibration_period_end');
    var mEl=document.getElementById('cascade_min_obs');
    function parseMs(v){ if(!v) return null;
      var t=Date.parse((''+v).trim().replace(' ','T')); return isNaN(t)?null:t; }
    function countIn(arr, a, b){
      if(!arr || !arr.length) return 0;
      if(a==null || b==null) return arr.length;
      function lb(x){ var lo=0,hi=arr.length; while(lo<hi){ var m=(lo+hi)>>1;
        if(arr[m]<x) lo=m+1; else hi=m; } return lo; }
      return lb(b+1) - lb(a);
    }
    function species(){
      var out=[];
      Object.keys(D).forEach(function(sp){
        var cb=document.getElementById('sp_'+sp.replace(/[^A-Za-z0-9]/g,'_'));
        if(!cb || cb.checked) out.push(sp);
      });
      return out;
    }
    function apply(){
      var a=parseMs(sEl?sEl.value:null), b=parseMs(eEl?eEl.value:null);
      var m=parseInt(mEl?mEl.value:'')||20, sps=species(), nT=0;
      document.querySelectorAll('.cascade-station-role').forEach(function(sel){
        var r=sel.getAttribute('data-reach'), n=0;
        sps.forEach(function(sp){ n+=countIn((D[sp]||{})[r], a, b); });
        var role = n>=m ? 'target' : 'validation';
        if(sel.value!==role) sel.value=role;
        if(role==='target') nT++;
      });
      var c=document.getElementById('cascade-target-count');
      if(c) c.textContent = nT+' target station(s): at least '+m+' observations of '
        +(sps.join(', ')||'no species')+' inside the calibration window.';
      if(typeof updateScript==='function') updateScript();
    }
    window.__cascadeApplyRoles = apply;
    var last=null;
    function poll(){
      var key=[sEl?sEl.value:'', eEl?eEl.value:'', mEl?mEl.value:'', species().join(',')].join('|');
      if(key!==last){ last=key; apply(); }
    }
    poll();
    setInterval(poll, 500);
  }
  if(document.readyState==='loading') document.addEventListener('DOMContentLoaded',boot); else boot();
})();</script>
"""


def _build_interactive_parameters_section(parameters: List[Dict]) -> str:
    """Editable parameter table."""
    count = len(parameters)
    if count == 0:
        return f"""
<div class="section" id="parameters">
    <h2>Calibration Parameters</h2>
    {rh.build_highlight_box(
        "<strong>No parameters auto-extracted.</strong> "
        "Your BGC template has no _PARAMETERS_INFO entries.",
        "warning"
    )}
</div>
"""

    return f"""
<div class="section" id="parameters">
    <h2>Calibration Parameters ({count})</h2>
    <p style="color:var(--text2);margin-bottom:1rem;font-size:.9rem;">
        Edit bounds and transform below. Uncheck parameters to exclude them
        from calibration.
    </p>
    {rh.build_editable_param_table(parameters)}
</div>
"""


# Group ordering and display labels
_GROUP_ORDER = [
    "bgc", "transport_dissolved", "sediment_transport",
    "lateral_exchange", "sorption_isotherm", "source_sink",
]
_GROUP_LABELS = {
    "bgc": "BGC Parameters",
    "transport_dissolved": "Transport Dissolved",
    "sediment_transport": "Sediment Transport",
    "lateral_exchange": "Lateral Exchange",
    "sorption_isotherm": "Sorption Isotherm",
    "source_sink": "Source/Sink Loads",
}
_GROUP_MODULE_KEY = {
    "bgc": "bgc_module",
    "transport_dissolved": "td_module",
    "sediment_transport": "ts_module",
    "lateral_exchange": "le_module",
    "sorption_isotherm": "si_module",
    "source_sink": "ss_method",
}


def _build_interactive_parameters_section_grouped(
    module_parameters: Dict[str, List[Dict]],
    module_selections: Dict[str, Any],
    species_obs_availability: Optional[Dict[str, Dict[str, Any]]] = None,
    bgc_network: Optional[dict] = None,
    ss_species_with_loads: Optional[set] = None,
) -> str:
    """Build the parameters section with collapsible module groups.

    *species_obs_availability*: species -> {"has_obs": bool} dict.  When
    provided, parameters that affect only species without observations are
    grayed out.  *bgc_network*: parsed network dict (from
    ``extract_bgc_network``) used to resolve which species each BGC
    reaction touches.  *ss_species_with_loads*: set of model species
    names that have SS load entries (from the generated SS JSON).
    """
    import html as html_lib

    # Pre-compute calibratability per parameter.
    #
    # A reaction is calibratable when tuning its rate can perturb a
    # species that is observed — either directly (its consumed/produced
    # species has obs) OR transitively (the perturbation propagates
    # through one or more downstream/upstream reactions that share a
    # species with the current frontier).
    #
    # Concrete example: a user with NO3 + NH4 observations should be
    # able to calibrate not only the nitrification reaction NH4 -> NO3,
    # but also any upstream reaction A -> NH4 (because the rate of
    # A -> NH4 sets the NH4 pool that drives nitrification, which sets
    # NO3) and any downstream NO3 -> X reaction (because it changes
    # the NO3 concentration the obs are compared against).
    #
    # `compute_obs_reachable` performs the fixed-point species-reaction
    # closure once for the entire network, so per-parameter checks
    # collapse to O(1) set lookups below.
    _reach = rh.compute_obs_reachable(bgc_network, species_obs_availability)
    _active_fws: set = _reach["reachable_frameworks"]
    _active_reactions: set = _reach["reachable_reactions"]   # (fw, rxn_name)

    # Map each reaction to the species it consumes/produces so we can show
    # "A -> B" under every BGC parameter.  Keyed by BOTH (framework, 1-based
    # index) and (framework, reaction name) — mirroring compute_obs_reachable
    # — so it matches whichever tag a parameter carries (_reaction_num /
    # _reaction).  Fully data-driven: works for any NATIVE_BGC_FLEX template.
    _rxn_io_lookup: Dict[tuple, Dict[str, list]] = {}
    if bgc_network:
        for _fw_name, _fw_info in (bgc_network.get("frameworks") or {}).items():
            for _i, _r in enumerate(_fw_info.get("reactions") or []):
                _io = {
                    "consumed": list(rh._yield_species(_r.get("consumed"))),
                    "produced": list(rh._yield_species(_r.get("produced"))),
                }
                _rxn_io_lookup[(_fw_name, str(_i + 1))] = _io
                _nm = _r.get("name") or ""
                if _nm:
                    _rxn_io_lookup[(_fw_name, _nm)] = _io

    # Set of model species that have SS loads (already resolved by the
    # config template, which applied stoichiometric conversions).
    _ss_load_species = ss_species_with_loads or set()

    # Observed model species (species with has_obs=True)
    _observed_species: set = set()
    if species_obs_availability:
        _observed_species = {
            sp for sp, info in species_obs_availability.items()
            if info.get("has_obs", False)
        }

    # SS species that can be calibrated = model species that have both
    # loads in the generated SS JSON AND observation data.
    _ss_calibratable_species = _ss_load_species & _observed_species

    # Chained calibration: parameters carry a differing ``model_index``
    # (m0, m1, …).  Detect it up front — the calibratability gate treats a
    # chain specially (every model's parameters are knobs; see below).
    _model_idxs = sorted({int(p.get("model_index", 0))
                          for plist in module_parameters.values() for p in plist})
    _is_chain = len(_model_idxs) > 1

    def _is_calibratable(p, group_key):
        """Return True if this parameter belongs to an active sub-cycle."""
        # Chained calibration: EVERY parameter from EVERY model is a knob.
        # The obs-reachability / SS-load gating below is a single-model
        # heuristic computed from the VALIDATED (downstream) model's BGC
        # network + observations. It cannot see across the model coupling, so
        # applied to a chain it wrongly disables upstream parameters — e.g.
        # every SUMMA source/sink load when the downstream mizuRoute model has
        # ss_method="none" (empty _ss_calibratable_species), and BGC reactions
        # that are reachable in SUMMA but not in the downstream closure. Only
        # the final model drives the objective, but all params are calibrated.
        if _is_chain:
            return True
        if species_obs_availability is None:
            return True  # no obs info → all calibratable
        if not _observed_species:
            return True  # no obs at all → don't gray everything
        if group_key == "bgc":
            # Active = framework has at least one observed species
            # Per-REACTION gating: only enable the parameter if THIS
            # specific reaction is in the obs-reachable closure.
            # `compute_obs_reachable` stores BOTH the (framework, name)
            # tuple AND the (framework, idx) tuple — we try both
            # because `extract_parameters.py` and `extract_bgc_network`
            # disagree on the `_NAME` fallback when the template
            # doesn't explicitly set one (one uses ``rxn{idx}``, the
            # other uses ``LIST_TRANSFORMATIONS[idx]``).  Matching by
            # idx as a backup makes the check robust across templates.
            fw = p.get("_framework", "")
            rxn = p.get("_reaction", "")
            rxn_num = str(p.get("_reaction_num", "") or "")
            if fw and (rxn or rxn_num):
                if (fw, rxn) in _active_reactions:
                    return True
                if (fw, rxn_num) in _active_reactions:
                    return True
                return False
            if fw:
                # Last-resort framework-level fallback for legacy /
                # hand-written parameters that have no reaction tag at
                # all: treat as calibratable iff the framework has any
                # reachable reaction.
                return fw in _active_fws
            return True  # can't determine → keep
        elif group_key == "source_sink":
            # SS params now use the same model species names as the
            # generated SS JSON (e.g. NH4-N, NO3-N).  A param is
            # calibratable if its species is in _ss_calibratable_species
            # (species with both SS loads AND observation data).
            if not _ss_calibratable_species:
                return False
            path_info = p.get("path", {})
            if isinstance(path_info, dict):
                sp = path_info.get("species", "")
                if sp == "all":
                    return bool(_ss_calibratable_species)
                if sp:
                    return sp in _ss_calibratable_species
            # Climate response params (no species) are calibratable
            # if any SS species is calibratable
            return bool(_ss_calibratable_species)
        else:
            # Transport, LE, sediment → affects all species
            return True

    # Order the module groups BY MODEL so each model's parameters sit in their
    # own block under a clear model header — every model in the chain is
    # calibrated, not just the validated one. (_model_idxs / _is_chain computed
    # above, before the calibratability gate.)

    # Build flat list and track group boundaries
    all_params = []
    group_meta = []  # (group_key, label, start_idx, count, model_index)

    for _mi in (_model_idxs if _is_chain else [None]):
        for group_key in _GROUP_ORDER:
            params = module_parameters.get(group_key, [])
            if _mi is not None:
                params = [p for p in params
                          if int(p.get("model_index", 0)) == _mi]
            if not params:
                continue
            # Build label with model name
            label = _GROUP_LABELS.get(group_key, group_key)
            mod_key = _GROUP_MODULE_KEY.get(group_key, "")
            mod_name = module_selections.get(mod_key, "")
            if mod_name:
                label += f" &mdash; {html_lib.escape(str(mod_name))}"

            start_idx = len(all_params)
            # Annotate each param with calibratability
            annotated = []
            for p in params:
                pp = dict(p)  # shallow copy
                pp["_calibratable"] = _is_calibratable(p, group_key)
                # Attach the reaction's consumed/produced species (BGC params
                # only) so the table can render "A -> B" under the parameter.
                if group_key == "bgc":
                    _fw = pp.get("_framework", "")
                    _rnum = str(pp.get("_reaction_num", "") or "")
                    _rname = str(pp.get("_reaction", "") or "")
                    _io = (_rxn_io_lookup.get((_fw, _rnum))
                           or _rxn_io_lookup.get((_fw, _rname)))
                    if _io and (_io["consumed"] or _io["produced"]):
                        pp["reaction_io"] = _io
                annotated.append(pp)
            all_params.extend(annotated)
            group_meta.append((group_key, label, start_idx, len(annotated), _mi))

    total = len(all_params)

    if total == 0:
        return f"""
<div class="section" id="parameters">
    <h2>Calibration Parameters</h2>
    {rh.build_highlight_box(
        "<strong>No calibration parameters found.</strong> "
        "All modules are set to NONE or have no extractable parameters.",
        "warning"
    )}
</div>
"""

    _intro = ('Edit bounds and transform below. Uncheck parameters to exclude '
              'them from calibration. Parameters are grouped by module.')
    if _is_chain:
        _intro = ('Edit bounds and transform below. Uncheck a parameter to drop '
                  'it. This is a <strong>chained calibration</strong>: the '
                  'optimiser tunes the parameters of <strong>every</strong> model '
                  'below (both the <code>m0</code> and <code>m1</code> sections) '
                  'together. The &#127919; badge marks only the model whose output '
                  'is <em>scored against observations</em> &mdash; it is <strong>not'
                  '</strong> the only model being calibrated. Each parameter name '
                  'is prefixed <code>m{i}:</code> with its model.')
    H = [
        f'<div class="section" id="parameters">',
        f'<h2>Calibration Parameters ({total})</h2>',
        '<p style="color:var(--text2);margin-bottom:1rem;font-size:.9rem;">'
        + _intro + '</p>',
    ]

    _cur_model = "\0"  # sentinel: no real model_index equals this
    for group_key, label, start_idx, count, _mi in group_meta:
        if _is_chain and _mi != _cur_model:
            _cur_model = _mi
            # Per-model header: host model name + role + parameter count, so it
            # is unmistakable which model the groups below belong to.
            _mparams = [p for p in all_params
                        if int(p.get("model_index", -999)) == _mi]
            _mlabel = html_lib.escape(str(
                (_mparams[0].get("model_label") if _mparams else "")
                or ("model %d" % _mi)))
            _is_tgt = (_mi == _model_idxs[-1])
            # Count only the CALIBRATABLE params (grayed-out ones — sub-cycles
            # with no observations — are excluded by default), so the header
            # number matches what actually gets calibrated.
            _mcal = sum(1 for p in _mparams if p.get("_calibratable", True))
            _mcount_txt = (
                ('<strong>' + str(_mcal) + '</strong> parameters calibrated')
                if _mcal == len(_mparams) else
                ('<strong>' + str(_mcal) + '</strong> of ' + str(len(_mparams))
                 + ' parameters calibrated'))
            # Both roles are calibrated; the badge only distinguishes which model
            # is SCORED against observations vs which feeds it upstream.
            _role = ('<span style="background:#0a7d33;color:#fff;border-radius:5px;'
                     'padding:2px 9px;font-size:.72rem;font-weight:700;'
                     'margin-left:.5rem">&#127919; output scored vs observations</span>'
                     ) if _is_tgt else (
                     '<span style="background:var(--surface);border:1px solid '
                     'var(--border);color:var(--muted);border-radius:5px;'
                     'padding:2px 9px;font-size:.72rem;margin-left:.5rem">upstream '
                     '&mdash; output feeds the target via EWF</span>')
            H.append(
                '<div style="margin:1.6rem 0 .5rem;padding:.55rem .9rem;'
                'border-left:5px solid var(--primary);background:rgba(59,117,175,.08);'
                'border-radius:6px;display:flex;align-items:center;flex-wrap:wrap;'
                'gap:.35rem"><span style="font-weight:800;font-size:1.02rem">'
                '<code>m' + str(_mi) + ':</code> ' + _mlabel + '</span>' + _role +
                '<span style="color:var(--muted);font-size:.8rem;margin-left:auto">'
                + _mcount_txt + '</span></div>')
        group_params = all_params[start_idx:start_idx + count]
        has_disabled = any(not p.get("_calibratable", True)
                          for p in group_params)
        H.append(f'<details class="module-group" open>')
        H.append(f'<summary>{label} '
                 f'<span class="group-badge">{count}</span></summary>')
        H.append('<div class="module-content">')
        # Every parameter here is LUMPED: one value for the whole domain,
        # calibrated directly by the optimizer. A per-cell field learned
        # from catchment attributes (Layer 1) is set up in the Machine
        # Learning tab instead, and replaces the lumped value there.
        _note = ('The parameters below are <b>lumped</b>: one value applies '
                 'to the whole domain and is calibrated directly. To let a '
                 'parameter vary in space as a function of catchment '
                 'attributes (regionalization, Layer&nbsp;1), add it in the '
                 '<b>Machine Learning</b> tab instead; a regionalized '
                 'parameter must not also be ticked here.')
        if has_disabled:
            _note += (' Grayed-out parameters belong to sub-cycles for which '
                      'no observation data is available, so they cannot be '
                      'calibrated.')
        H.append(rh.build_highlight_box(_note, 'warning' if has_disabled else 'info'))
        H.append(rh.build_editable_param_table(
            group_params, idx_offset=start_idx))
        H.append('</div></details>')

    H.append('</div>')
    return '\n'.join(H)


def _ml_option_lists(module_parameters, module_selections=None,
                     chemical_species=None):
    """Build the Machine-Learning tab's dropdown options AND the lookup maps the
    run script needs to locate each target in the openWQ JSON. Returns
    ``(param_opts, targets, param_info, target_info)`` where:
      * param_opts  — BGC parameter names (regionalize / runtime dropdowns),
      * targets     — ``FRAMEWORK:REACTION`` closure targets,
      * param_info  — name → {path, model_index} (so ML_RUNTIME injects at the
                      right parameter path),
      * target_info — target → {framework, rxn_num, model_index} (so ML_CLOSURE
                      injects at CYCLING_FRAMEWORKS[framework][rxn_num]).
    Names/targets are model-tagged (``m{i}:``) in a chain, matching the params."""
    module_parameters = module_parameters or {}
    bgc = module_parameters.get("bgc", []) or []

    def _tag(nm):
        head = str(nm).split(":", 1)[0]
        return head + ":" if (":" in str(nm) and head.startswith("m")
                              and head[1:].isdigit()) else ""

    param_opts, targets = [], []
    param_info, target_info = {}, {}
    for p in bgc:
        nm = p.get("name")
        mi = int(p.get("model_index", 0) or 0)
        # Skip already-expanded regionalization sub-params (they carry a parent).
        if nm and not p.get("regionalize_of"):
            param_opts.append(nm)
            _b = p.get("bounds")
            param_info[nm] = {"path": p.get("path"), "model_index": mi,
                              "initial": p.get("initial"),
                              "bounds": (list(_b) if _b is not None else None)}
        # BGC closures attach per TRANSFORMATION.
        fw, rx, rn = p.get("_framework"), p.get("_reaction"), p.get("_reaction_num")
        if fw and rx and rn is not None:
            tk = f"{_tag(nm)}{fw}:{rx}"
            targets.append(tk)
            target_info[tk] = {"kind": "bgc", "framework": fw,
                               "rxn_num": str(rn), "model_index": mi}

    # SI (sorption) + TS (sediment/erosion) closures attach at the MODULE level
    # (openWQ reads ONE ML_CLOSURE at the module JSON's top level). Offer a
    # target for any model whose SI/TS module is active — detected from the
    # extracted params (per-model, chain-safe) and, for the validated model,
    # from module_selections (covers an active-but-uncalibrated module).
    module_selections = module_selections or {}
    _all_idxs = sorted({int(p.get("model_index", 0) or 0)
                        for g in module_parameters.values() for p in g}) or [0]
    _is_chain = len(_all_idxs) > 1
    _validated = _all_idxs[-1]

    def _mtag(i):
        return f"m{i}:" if _is_chain else ""

    def _models_with(group):
        return {int(p.get("model_index", 0) or 0)
                for p in module_parameters.get(group, [])}

    def _active(sel_key):
        return str(module_selections.get(sel_key, "NONE")).upper() not in ("", "NONE")

    # Layer-1 regionalizable params exposed per NON-BGC module (BGC params come
    # from the auto-extraction above; SI uses its own user-declared path). Each
    # entry: (display param, json path in the module file). TD regionalizes the
    # effective dispersion D_eff; LE the exchange coefficient k (entry 1); TS its
    # per-cell erosion factors (table format).
    _TS_HBVSED = ["SOIL_EROSION_FACTOR_LAND_DEPENDENCE",
                  "SOIL_EROSION_FACTOR_SOIL_DEPENDENCE",
                  "SLOPE_EROSION_FACTOR_EXPONENT",
                  "PRECIP_EROSION_FACTOR_EXPONENT",
                  "PARAM_SCALING_EROSION_INDEX"]
    _TS_MMF = ["COHESION", "ERODIBILITY", "SREROEXP", "CROPCOVER",
               "GROUNDCOVER", "TRANSPORT_FACTOR_1", "TRANSPORT_FACTOR_2"]

    def _module_reg_params(kind, sel_key):
        if kind == "td":
            # D_eff exists only in the ADVDISP sub-module (plain ADV has no
            # dispersion), so only offer it there.
            if "ADVDISP" in str(module_selections.get(sel_key, "")).upper():
                return [("D_eff", ["TRANSPORT_CONFIGURATION", "D_EFF_1/S"])]
            return []
        if kind == "le":
            return [("k", ["CONFIGURATION", "1", "K_VAL"])]
        if kind == "ts":
            _tsmod = str(module_selections.get(sel_key, "")).upper()
            names = _TS_MMF if "MMF" in _tsmod else _TS_HBVSED
            return [(n, ["PARAMETERS", n]) for n in names]
        return []   # si handled via its user-declared sorption_regionalize path

    for group, sel_key, kind, label in (
            ("sorption_isotherm", "si_module", "si", "SORPTION_ISOTHERM"),
            ("sediment_transport", "ts_module", "ts", "TRANSPORT_SEDIMENTS"),
            ("transport_dissolved", "td_module", "td", "TRANSPORT_DISSOLVED"),
            ("lateral_exchange", "le_module", "le", "LATERAL_EXCHANGE")):
        models = set(_models_with(group))
        if _active(sel_key):
            models.add(_validated)
        for i in sorted(models):
            tk = f"{_mtag(i)}{label}"
            targets.append(tk)
            target_info[tk] = {"kind": kind, "model_index": i}
            # Layer-1 regionalizable params for this module (TD/LE/TS)
            for pname, ppath in _module_reg_params(kind, sel_key):
                nm = f"{_mtag(i)}{label}:{pname}"
                param_opts.append(nm)
                _pi = {"path": ppath, "model_index": i, "module": kind,
                       "module_key": label}
                if kind == "ts":
                    _pi["ts_param"] = pname
                param_info[nm] = _pi

    # SS (source/sink loads): a module-level closure on the load flux (Layer 2)
    # and a per-cell load-scale regionalization (Layer 1). Both live in the
    # master's OPENWQ_INPUT > SINK_SOURCE_ML section (kind/module "ss"), so no
    # module file path is needed.
    _ss_models = set(_models_with("source_sink"))
    if str(module_selections.get("ss_method", "none")).upper() not in ("", "NONE"):
        _ss_models.add(_validated)
    for i in sorted(_ss_models):
        tk = f"{_mtag(i)}SINK_SOURCE"
        targets.append(tk)
        target_info[tk] = {"kind": "ss", "model_index": i}
        nm = f"{_mtag(i)}SINK_SOURCE:load_scale"
        param_opts.append(nm)
        # per-cell multiplier on every source/sink load: 1 = the configured
        # loads; the bounds give the report's Layer-1 auto-fill a sane range.
        param_info[nm] = {"module": "ss", "model_index": i,
                          "path": ["SINK_SOURCE_ML", "ML_SCALE"],
                          "initial": 1.0, "bounds": [0.1, 10.0]}
        # ... and one per species (its loads only; the all-species scale, if
        # also set, applies to the remaining species). openWQ reads ML_SCALE
        # keyed by species name; the handler merges the groups per evaluation.
        for _sp in (chemical_species or []):
            nm_sp = f"{_mtag(i)}SINK_SOURCE:load_scale:{_sp}"
            param_opts.append(nm_sp)
            param_info[nm_sp] = {"module": "ss", "model_index": i,
                                 "path": ["SINK_SOURCE_ML", "ML_SCALE"],
                                 "species": str(_sp),
                                 "initial": 1.0, "bounds": [0.1, 10.0]}

    param_opts = sorted(dict.fromkeys(param_opts))
    targets = sorted(dict.fromkeys(targets))
    return param_opts, targets, param_info, target_info


def _build_interactive_ml_section(module_parameters, module_selections=None,
                                  ml_attr=None, chemical_species=None):
    """The 'Machine Learning (optional)' tab — all three hybrid physics–ML
    layers, EMPTY (OFF) by default. With no rows added, ``collectFormState``
    returns empty ML config and the generated run script is byte-identical to a
    pure-physics calibration (the intended disabling test). Rows are added by
    the user via JS (``addMlRow``); dropdowns are populated from the extracted
    parameters / reactions so only valid targets can be chosen."""
    _param_opts, _targets, _pinfo, _tinfo = _ml_option_lists(
        module_parameters, module_selections, chemical_species)
    note = rh.build_highlight_box(
        "<strong>Everything here is optional and OFF by default.</strong> "
        "openWQ layers machine learning on top of the physics under your "
        "control; with no rows added below the calibration is byte-identical to "
        "pure physics. Only the parameters/reactions already extracted for this "
        "model appear in the dropdowns. See the readthedocs "
        "<em>Hybrid Physics–ML</em> page for what each layer does.",
        "info")

    # In-report step-by-step guide (plain string, not an f-string, so the HTML
    # braces / JSON examples need no escaping). Rendered above the controls.
    howto = """
    <details class="module-group" open>
      <summary><strong>How to use machine learning &mdash; steps</strong></summary>
      <div class="module-content" style="font-size:.86rem;line-height:1.5;">
        <p style="margin-top:0;">ML is <strong>optional and layered on top of the
        physics you already configured</strong>. Each layer has an <strong>ON/OFF
        toggle</strong> (a grey block = OFF). With both layers OFF &mdash; or any
        closure&rsquo;s <em>Alpha</em> = 0 &mdash; the run is <strong>byte-identical
        pure physics</strong>. The three layers are independent; turn on only what
        you need.</p>

        <div style="border:1px solid var(--border);border-left:3px solid var(--primary);
             border-radius:8px;padding:.5rem .85rem;margin:.7rem 0;background:var(--surface);">
          <div style="font-weight:800;color:var(--primary);margin-bottom:.2rem;">
            &#9889; Quick start &mdash; a learned per-species closure (no training, no files)</div>
          <p style="margin:.2rem 0;color:var(--muted);">Best first choice, and the one
          that needs nothing external. DDS fits the correction during calibration.
          One closure corrects a species&rsquo; net rate of change for a chosen
          <b>internal</b> term (<b>Chem</b> and/or <b>Sorp</b>, both
          mass-conserving). Use only species you have observations for. (Loads
          are corrected with the parametric SS calibration, not here.)</p>
          <ol style="margin:.3rem 0 .2rem 1.1rem;padding:0;">
            <li>Toggle <strong>Layer 2</strong> ON &rarr; click <strong>+ Add a species closure</strong>.</li>
            <li>Pick the <strong>Target species</strong> (the one you observe, e.g.
                <em>NO3-N</em>); leave <strong>Compartment</strong> = <code>ALL</code>.</li>
            <li>Tick the term(s) to correct: <strong>Chem</strong> (reactions)
                and/or <strong>Sorp</strong> (sorption).</li>
            <li>Set <strong>Mode = Calibrated (DDS)</strong> and leave the
                <em>Weights</em> field blank.</li>
            <li>Set <strong>Alpha</strong> = correction strength (e.g. <code>0.3</code>)
                and <strong>Max corr.</strong> = the bound (e.g. <code>0.5</code>, so
                the rate can move &plusmn;50&#37; at most). <em>Alpha&nbsp;=&nbsp;0 is
                pure physics.</em></li>
            <li>Check the <strong>ML activation check</strong> below shows
                <span style="color:#2e7d32;font-weight:700;">&#10003; WILL ACT</span>.</li>
            <li><strong>Download Script</strong> &rarr; run with <code>--clean</code>.
                Each ticked term adds two knobs (<code>cw</code>, <code>cb</code>) to
                DDS &mdash; that is why the parameter count goes up.</li>
          </ol>
        </div>

        <div style="border:1px solid var(--border);border-radius:8px;
             padding:.5rem .85rem;margin:.7rem 0;background:var(--surface);">
          <div style="font-weight:800;margin-bottom:.2rem;">&#127760; Layer&nbsp;1A
            &mdash; regionalize a parameter (per-cell learned field)</div>
          <p style="margin:.2rem 0;color:var(--muted);">Replace one lumped parameter
          with an attribute&rarr;parameter mapping DDS calibrates. Non-regionalized
          parameters stay ordinary lumped scalars.</p>
          <ol style="margin:.3rem 0 .2rem 1.1rem;padding:0;">
            <li>Toggle <strong>Layer 1</strong> ON &rarr; <strong>+ L1</strong>.</li>
            <li>Choose the <strong>Parameter</strong>, a <strong>Rung</strong>
                (<em>per_class</em> or <em>regression</em>) and the
                <strong>Attribute</strong> (e.g. <code>soil_class</code>).</li>
            <li>Point <strong>Attribute table</strong> at a CSV
                (<code>id</code> column + one column per attribute).</li>
            <li>Leave <strong>Mapping source</strong> blank to auto-use the eval&rsquo;s
                <code>openwq_out/HDF5/</code>, or give a specific HDF5.</li>
            <li>Put per-class bounds in <strong>Classes</strong> as JSON,
                e.g. <code>{"sand":[1e-4,1e-2],"clay":[1e-4,1e-2]}</code>.</li>
            <li><strong>Download Script</strong> &rarr; run. Needs
                <strong>&gt;1 mapped cell</strong> to actually vary
                (a lumped 1-cell domain stays effectively uniform).</li>
          </ol>
        </div>

        <div style="border:1px solid var(--border);border-radius:8px;
             padding:.5rem .85rem;margin:.7rem 0;background:var(--surface);">
          <div style="font-weight:800;margin-bottom:.2rem;">&#129504; Layer&nbsp;1B
            &mdash; runtime NN (advanced)</div>
          <p style="margin:.2rem 0;color:var(--muted);">A pretrained network fills a
          per-cell parameter field at start-up. Needs a trained <em>weights</em> file
          and a per-cell <em>attributes</em> file from
          <code>ml_regionalization.py</code>.</p>
        </div>

        <p style="margin:.6rem 0 .2rem;"><strong>Two modes for closures:</strong>
        <em>Calibrated (DDS)</em> = no files, the correction is fit during your
        calibration (easiest). <em>Pretrained</em> = you supply a trained weights file
        from <code>ml_closure_train.py</code>.</p>
        <p style="margin:.2rem 0;color:var(--muted);">Pretrained closures and runtime
        NNs also require the openWQ binary to be built with the ML C++; calibrated
        closures reuse the same binary. Leave the ML tab empty (or all toggles OFF)
        for a pure-physics run.</p>
      </div>
    </details>"""

    def _panel(pid, title, blurb, headers, add_label):
        ths = "".join(f"<th>{h}</th>" for h in headers)
        return f"""
    <details class="module-group">
      <summary>{title}</summary>
      <div class="module-content">
        <p class="hint" style="margin-top:0;">{blurb}</p>
        <table class="ml-table"><thead><tr>{ths}<th></th></tr></thead>
          <tbody id="{pid}-body"></tbody></table>
        <button type="button" class="ml-btn" onclick="addMlRow('{pid}')"
                style="margin-top:.5rem;">+ {add_label}</button>
      </div>
    </details>"""

    # Layer-1 attribute table (auto-built by ml_attributes at report time):
    # status line + a <datalist> so the Attribute cell offers real columns.
    _attr_html, _datalist = "", ""
    if isinstance(ml_attr, dict) and ml_attr.get("path"):
        _cats = ml_attr.get("categorical") or {}
        _nums = ml_attr.get("numeric") or {}
        _parts = []
        for _c, _d in _cats.items():
            _cls = _d.get("classes") or {}
            _lab = ", ".join(
                f"{_k}{(' ' + html_lib.escape(str(_v.get('name')))) if _v.get('name') else ''}"
                f" &times;{_v.get('n', 0)}" for _k, _v in list(_cls.items())[:8])
            _parts.append(f"<code>{_c}</code> ({len(_cls)} class"
                          f"{'es' if len(_cls) != 1 else ''}: {_lab}"
                          f"{', &hellip;' if len(_cls) > 8 else ''})")
        _numcols = [c for c in _nums if not c.endswith("_frac")]
        if _numcols:
            _parts.append("numeric: " + ", ".join(f"<code>{c}</code>" for c in _numcols))
        _n, _nm, _nin = (ml_attr.get("n_units"), ml_attr.get("n_model_units"),
                         ml_attr.get("n_units_in_model_output"))
        _warn = ""
        if _nm == 1:
            _warn = ("<br><strong style=\"color:#d97706;\">&#9888; This model has a "
                     "single spatial unit &mdash; regionalization has no effect "
                     "on this domain.</strong>")
        elif _nin is not None and _nin == 0:
            _warn = ("<br><strong style=\"color:#d97706;\">&#9888; None of the unit "
                     "ids were found in the baseline model output &mdash; check "
                     "the shapefile mapping key.</strong>")
        _notes = "; ".join(html_lib.escape(str(x)) for x in (ml_attr.get("notes") or [])[:3])
        _attr_html = (
            "<br><strong>Attribute table auto-built:</strong> "
            f"{_n} spatial units (id <code>{html_lib.escape(str(ml_attr.get('id_col')))}</code>"
            + (f", {_nin} found in the model output" if _nin is not None else "") + ")"
            + (" &middot; " + " &middot; ".join(_parts) if _parts else "")
            + f"<br><code style=\"font-size:.75rem;\">{html_lib.escape(str(ml_attr['path']))}</code>"
            + (f"<br><span style=\"opacity:.8;\">{_notes}</span>" if _notes else "")
            + _warn
            + "<br>The Attribute / Default / Classes cells of a new row are "
              "<strong>pre-filled</strong> from this table and the parameter's own "
              "bounds &mdash; edit them if you want different classes or ranges.")
        _datalist = ("<datalist id=\"mlAttrList\">" + "".join(
            f"<option value=\"{html_lib.escape(str(c))}\">"
            for c in (ml_attr.get("columns") or []) if not str(c).endswith("_name"))
            + "</datalist>")
    else:
        _attr_html = ("<br><em>No attribute table could be auto-built for this "
                      "domain (needs the basin/catchment shapefile + "
                      "<code>attributes/**/*.tif</code> rasters next to it). Point "
                      "<strong>Attribute table</strong> at your own CSV "
                      "(<code>id</code> column + one column per attribute).</em>")
    reg = _panel(
        "mlreg", "Layer 1A — Parameter regionalization (dPL, DDS-calibrated)",
        "Replace a physical parameter with a low-dimensional "
        "attribute&rarr;parameter mapping that DDS calibrates (expanded to a "
        "per-cell field each evaluation). <em>per_class</em> = one value per "
        "attribute class (e.g. land class); <em>regression</em> = intercept + "
        "coefficients on standardized numeric attributes (z-scored across "
        "cells, so the bounds are comparable). Per-class / coefficient bounds "
        "are the JSON in the last cell. Leave <em>Mapping source</em> blank to "
        "auto-use the eval's <code>openwq_out/HDF5/</code>." + _attr_html + _datalist,
        ["Parameter", "Rung", "Attribute", "Default", "Attribute table",
         "Mapping source (opt.)", "Classes / coeffs (JSON)"],
        "Regionalize a parameter")
    clo = _panel(
        "mlclo", "Layer 2 — Per-species derivative closures (bounded correction)",
        "A bounded correction to a species' net rate of change "
        "<code>dC/dt &rarr; dC/dt &middot;(1 + &alpha;&middot;g)</code>; "
        "<code>&alpha;=0</code> is exact physics. Pick the <b>observed species</b> "
        "and tick which <b>internal</b> derivative term(s) to correct: <b>Chem</b> "
        "(reactions) and/or <b>Sorp</b> (sorption) &mdash; both applied "
        "<b>group-scaled &rarr; mass-conserving</b> (coupled species share the "
        "factor). <b>Calibrated (DDS)</b> mode fits the correction during "
        "calibration (no training / no file); <b>Pretrained</b> reads a weights "
        "file from <code>ml_closure_train.py</code>. Use only species you have "
        "observations for. <em>Source/sink loads are not corrected here &mdash; "
        "use the parametric SS load calibration (constant / harmonic / per-month) "
        "for those.</em>",
        ["Target species", "Compartment", "Chem", "Sorp",
         "Mode", "Alpha", "Max corr.", "Weights (pretrained)"],
        "Add a species closure")
    _rt_files = (ml_attr or {}).get("runtime_files") if isinstance(ml_attr, dict) else None
    _rt_note = ""
    if _rt_files:
        _rt_note = ("<br><strong>Prepared runtime nets found</strong> (a new row is pre-filled "
                    "with the first): " + ", ".join(
                        f"<code>{html_lib.escape(str(r.get('name')))}</code>"
                        f" ({html_lib.escape(', '.join(r.get('features') or []))}"
                        f"{(', R&sup2; %.2f' % r['r2']) if r.get('r2') is not None else ''})"
                        for r in _rt_files[:6]))
    rt = _panel(
        "mlrt", "Layer 1B — Runtime parameter NN (Mode B)",
        "openWQ evaluates a <em>pretrained</em> network at start-up to fill a per-cell "
        "parameter field (fixed during the calibration). Prepare the two files with "
        "<code>ml_regionalization.prepare_runtime_param(attribute_table, targets, "
        "features, reach_mapper, default, out_dir, name)</code> &mdash; it trains a "
        "small net on a per-cell target (typically the field of a Layer-1A "
        "calibration: <code>_ml_regionalize_&lt;param&gt;.json &rarr; cell_values</code>) "
        "and writes <code>_ml_runtime_&lt;name&gt;_weights.json</code> + "
        "<code>_ml_runtime_&lt;name&gt;_attributes.json</code> into this calibration's "
        "<code>ml_attributes/</code> folder; regenerate this report and the row is "
        "pre-filled." + _rt_note,
        ["Parameter", "Weights file", "Attributes file", "Default"],
        "Add a runtime NN")

    _pending = rh.build_highlight_box(
        "Layer 2 closures and Layer 1B runtime NNs reference <em>trained</em> "
        "weight files: the report bakes your choices into the run script, but "
        "the openWQ binary must be rebuilt with the ML C++ for them (and "
        "spatial params) to take effect. With both layers OFF the run is "
        "byte-identical pure physics.",
        "warning")

    def _toggle(tid, body_id, label):
        return (f'<label class="ml-switch"><input type="checkbox" id="{tid}" '
                f'onchange="toggleMlLayer(this,\'{body_id}\')"> '
                f'<span>{label}</span></label>')

    return f"""
<div class="section" id="ml">
    <style>
      .ml-table{{width:100%;border-collapse:collapse;font-size:.82rem;margin-top:.4rem;}}
      .ml-table th{{text-align:left;font-weight:600;color:var(--muted);
        padding:.25rem .4rem;border-bottom:1px solid var(--border);white-space:nowrap;}}
      .ml-table td{{padding:.25rem .4rem;vertical-align:top;}}
      .ml-f{{width:100%;box-sizing:border-box;padding:.25rem .35rem;
        border:1px solid var(--border);border-radius:5px;background:var(--surface);
        color:inherit;font-size:.8rem;font-family:inherit;}}
      .ml-btn{{padding:.3rem .7rem;border:1px solid var(--primary);border-radius:6px;
        background:rgba(0,102,204,.08);color:var(--primary);cursor:pointer;
        font-size:.8rem;font-weight:600;}}
      .ml-btn:hover{{background:rgba(0,102,204,.16);}}
      .ml-layer-hd{{display:flex;align-items:center;justify-content:space-between;
        gap:.6rem;margin:1rem 0 .2rem;font-weight:800;font-size:1.05rem;}}
      .ml-switch{{display:inline-flex;align-items:center;gap:.4rem;font-weight:700;
        font-size:.82rem;color:var(--primary);cursor:pointer;}}
      .ml-block{{border:1px solid var(--border);border-radius:8px;
        padding:.2rem .8rem .5rem;background:var(--surface);}}
      .ml-block.off{{opacity:.45;pointer-events:none;filter:grayscale(.6);}}
    </style>
    <h2>Machine Learning <span style="color:var(--muted);font-weight:400;
        font-size:.8rem;">— hybrid physics–ML (optional)</span></h2>
    {note}
    {howto}
    <details class="module-group" open>
      <summary>Modules in the ML calibration — choose Layer 1 / Layer 2 per module</summary>
      <div class="module-content">
        <p class="hint" style="margin-top:0;">Each active module is a row. Use
        <em>+ L1</em> to regionalize one of its parameters (per-cell learned
        field; the non-regionalized ones stay ordinary lumped scalars), or
        <em>+ L2</em> to add a bounded flux closure — this auto-enables the
        layer below. Nothing is added until you click; both layers OFF =
        byte-identical pure physics.</p>
        <table class="ml-table"><thead><tr><th>Module</th>
          <th>Layer 1 · parameter learning</th>
          <th>Layer 2 · flux closure</th></tr></thead>
          <tbody id="ml-matrix-body"></tbody></table>
      </div>
    </details>

    <div class="ml-layer-hd"><span>Layer 1 · parameter learning
      <span style="color:var(--muted);font-weight:400;font-size:.8rem">
      (regionalization + runtime NN)</span></span>
      {_toggle('ml-on-l1', 'ml-l1-body', 'enable Layer 1')}</div>
    <div class="ml-block off" id="ml-l1-body">
      {reg}
      {rt}
    </div>

    <div class="ml-layer-hd"><span>Layer 2 · flux closures</span>
      {_toggle('ml-on-l2', 'ml-l2-body', 'enable Layer 2')}</div>
    <div class="ml-block off" id="ml-l2-body">
      {clo}
    </div>

    <div id="ml-check" style="margin-top:14px"></div>
    {_pending}
</div>"""


def _build_workflow_mode_section() -> str:
    """Top-of-settings 3-way workflow selector rendered as a segmented control
    (three distinct, clickable options — not a continuous slider):
    Influential parameters (Morris) · Both · Calibration."""
    return """
<div class="section" id="workflow">
    <h2>Workflow</h2>
    <div class="card primary">
        <h3>What to run</h3>
        <p class="hint" style="margin-top:0;">
            Choose <strong>one</strong> of the three options below. The selected
            one is highlighted, and the settings panels update to match it.
        </p>
        <div class="mode-slider-wrap">
            <div class="mode-seg" role="radiogroup" aria-label="Workflow to run">
                <span class="mode-seg-thumb" id="modeThumb" aria-hidden="true"></span>
                <button type="button" class="mode-seg-btn" data-m="0"
                        role="radio" aria-checked="false">
                    <span class="mode-seg-title">Influential parameters</span>
                    <span class="mode-seg-sub">Screening only &mdash; no calibration</span>
                </button>
                <button type="button" class="mode-seg-btn" data-m="1"
                        role="radio" aria-checked="false">
                    <span class="mode-seg-title">Both</span>
                    <span class="mode-seg-sub">Screening first, then calibrate</span>
                </button>
                <button type="button" class="mode-seg-btn" data-m="2"
                        role="radio" aria-checked="true">
                    <span class="mode-seg-title">Calibration</span>
                    <span class="mode-seg-sub">Calibration only</span>
                </button>
            </div>
            <input type="hidden" id="calibration_mode" value="2"/>
            <div class="mode-desc" id="modeDesc"></div>
        </div>
    </div>
</div>
"""


def _build_interactive_sensitivity_section() -> str:
    """Influential-parameters (sensitivity) settings.  Hidden by the workflow
    slider when the user selects 'Calibration' only."""
    return f"""
<div class="section" id="sensitivity">
    <h2>Influential parameters (sensitivity)</h2>
    <div class="card secondary">
        <p class="hint" style="margin-top:0;">
            Morris (or Sobol) screening ranks parameters by how much they move
            the objective. In <strong>Both</strong> mode the least-sensitive
            ones can be fixed during calibration.
        </p>
        <div class="sa-fields" id="saFields">
            <div class="form-row">
                {rh.build_form_select("sensitivity_method", "Method",
                    ["morris", "sobol"], "morris")}
                {rh.build_form_number("sensitivity_threshold", "Threshold",
                    0.1, min_val=0, max_val=1, step=0.01,
                    hint="Parameters below this sensitivity index are fixed")}
            </div>
            <div id="morrisFields">
                <div class="form-row">
                    {rh.build_form_number("sensitivity_morris_trajectories",
                        "Morris Trajectories", 10, min_val=2, step=1)}
                    {rh.build_form_number("sensitivity_morris_levels",
                        "Morris Levels", 4, min_val=2, step=1)}
                </div>
            </div>
            <div id="sobolFields" style="display:none;">
                <div class="form-row">
                    {rh.build_form_number("sensitivity_sobol_samples",
                        "Sobol Samples", 1024, min_val=64, step=64)}
                </div>
            </div>
        </div>
    </div>
</div>
"""


def _build_interactive_script_section() -> str:
    """Generated script code block with download button."""
    return """
<div class="section" id="script">
    <h2>Generated Script</h2>
    <div class="highlight-box info">
        <strong>Live preview:</strong> The script below updates as you change
        settings above. Click <em>Download Script</em> when ready.
    </div>
    <details style="margin-bottom:1rem;border:1px solid var(--border);border-radius:10px;padding:.2rem 1rem;">
      <summary style="cursor:pointer;font-weight:600;padding:.6rem 0;color:var(--primary);user-select:none;">
        How to use this script (step-by-step)
      </summary>
      <div style="padding:.4rem 0 .8rem;font-size:.88rem;line-height:1.7;color:var(--text2);">
        <ol style="margin:0;padding-left:1.4rem;">
          <li><strong>Configure settings above</strong> &mdash; Select calibration
              parameters, adjust bounds, choose the algorithm, objective function,
              and sensitivity analysis options. The script preview below updates
              automatically.</li>
          <li><strong>Download the script</strong> &mdash; Click the
              <em>Download Script</em> button. Save the file (e.g.
              <code>my_calibration_run.py</code>) into the
              <code>supporting_scripts/3_Calibration/</code> directory of your
              OpenWQ build, alongside <code>calibration_config_template.py</code>.</li>
          <li><strong>Ensure the Docker container is running</strong> &mdash; Start
              the container before launching calibration:
              <code style="display:block;margin:.3rem 0 .3rem 0;padding:.3rem .6rem;background:var(--dark);color:#e2e8f0;border-radius:6px;font-size:.82rem;">cd containers &amp;&amp; docker compose up -d</code></li>
          <li><strong>Run the script</strong> &mdash; From the
              <code>3_Calibration/</code> directory:
              <code style="display:block;margin:.3rem 0 .3rem 0;padding:.3rem .6rem;background:var(--dark);color:#e2e8f0;border-radius:6px;font-size:.82rem;">python my_calibration_run.py</code></li>
          <li><strong>Monitor progress</strong> &mdash; The calibration driver
              prints objective-function values after each evaluation. Progress is
              saved to checkpoints automatically.</li>
          <li><strong>Resume if interrupted</strong> &mdash; If calibration stops
              (timeout, crash, etc.), resume from the last checkpoint:
              <code style="display:block;margin:.3rem 0 .3rem 0;padding:.3rem .6rem;background:var(--dark);color:#e2e8f0;border-radius:6px;font-size:.82rem;">python my_calibration_run.py --resume</code></li>
          <li><strong>Review results</strong> &mdash; On completion the script
              generates an interactive HTML results report in your
              <code>calibration_work_dir</code> with convergence plots, parameter
              traces, and best-fit values. It opens automatically in your browser.</li>
        </ol>
      </div>
    </details>
    <pre class="code-block" id="scriptBlock" style="max-height:600px;overflow-y:auto;">
<button class="copy-btn">Copy</button>
<code id="scriptCode">Loading...</code>
    </pre>
    <div style="margin-top:1rem;display:flex;align-items:center;gap:1rem;">
""" + rh.build_download_button() + """
        <span style="font-size:.82rem;color:var(--text3);" id="scriptStatus"></span>
    </div>
</div>
"""


# =========================================================================
# Interactive JavaScript
# =========================================================================

def _build_interactive_js(model_config_path, calibration_work_dir,
                          auto_extracted_parameters,
                          module_parameters=None,
                          module_selections=None,
                          container_config=None,
                          report_stem="calibration",
                          calib_lib_dir="",
                          observation_period=None,
                          model_sim_period=None,
                          model_forcing_period=None,
                          hpc_baked=None,
                          model_chain_paths=None,
                          default_calibration_period=None,
                          default_spinup_period=None,
                          chemical_species=None,
                          ml_attr=None):
    """Build the JavaScript for the interactive setup report."""
    import json as json_mod
    # Absolute path to the openWQ "3_Calibration" folder (the parent of
    # calibration_lib).  Baked into the generated run-script's sys.path so
    # the import works regardless of where the user saves the script.
    if not calib_lib_dir:
        calib_lib_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    # Build flat PARAMS array: use module_parameters if available,
    # otherwise fall back to auto_extracted_parameters only
    if module_parameters:
        flat_params = []
        for gk in _GROUP_ORDER:
            flat_params.extend(module_parameters.get(gk, []))
        params_json = rh._js(flat_params)
    else:
        params_json = rh._js(auto_extracted_parameters)

    # Machine-Learning tab: dropdown option lists (parameter names + closure
    # targets) + the location maps the run script uses to inject each block.
    _ml_param_opts, _ml_targets, _ml_pinfo, _ml_tinfo = \
        _ml_option_lists(module_parameters, module_selections, chemical_species)
    ml_param_opts_json = rh._js(_ml_param_opts)
    ml_targets_json = rh._js(_ml_targets)
    ml_param_info_json = rh._js(_ml_pinfo)
    ml_target_info_json = rh._js(_ml_tinfo)
    # Layer-2 per-species derivative closures target a SPECIES (not a reaction).
    _ml_species = list(chemical_species or [])
    ml_species_json = rh._js(_ml_species)
    # Layer-1 attribute table summary (or null): path, columns, classes per
    # categorical column, numeric ranges, and the attribute a new row starts with.
    _attr_bake = None
    if isinstance(ml_attr, dict) and ml_attr.get("path"):
        _cats = ml_attr.get("categorical") or {}
        _nums = ml_attr.get("numeric") or {}
        _da = (next((c for c, d in _cats.items() if len(d.get("classes") or {}) > 1), None)
               or next(iter(_cats), None)
               or next((c for c in _nums if not str(c).endswith("_frac")), ""))
        _attr_bake = {"path": ml_attr["path"], "columns": ml_attr.get("columns") or [],
                      "mapping_file": ml_attr.get("mapping_file"),
                      "runtime_files": ml_attr.get("runtime_files") or [],
                      "categorical": _cats, "numeric": _nums,
                      "n_units": ml_attr.get("n_units"),
                      "n_model_units": ml_attr.get("n_model_units"),
                      "default_attr": _da}
    ml_attr_json = rh._js(_attr_bake)

    # Observation + model simulation periods → power the calibration /
    # validation split slider in the Settings tab.  Computed by the caller
    # (where model_config is available) and passed in; either may be None
    # (no obs data, or control file unreadable) and the slider JS copes.
    _obs_period = observation_period
    _sim_period = model_sim_period
    _forcing_period = model_forcing_period

    # Escape paths for JS string embedding
    mcp = json_mod.dumps(model_config_path)
    # Ordered model chain (defaults to the single validated model). Embedded as
    # a JS constant so the generated run script writes model_chain=[...].
    mchain = json_mod.dumps(list(model_chain_paths) if model_chain_paths
                            else [model_config_path])
    cwd = json_mod.dumps(calibration_work_dir)
    rstem = json_mod.dumps(report_stem or "calibration")
    clibdir = json_mod.dumps(calib_lib_dir)
    hpc_json = json_mod.dumps(hpc_baked or {})
    obs_period_json = json_mod.dumps(_obs_period)
    sim_period_json = json_mod.dumps(_sim_period)
    forcing_period_json = json_mod.dumps(_forcing_period)
    # Template-locked calibration + spin-up windows (null → slider default).
    lock_calib_json = json_mod.dumps(list(default_calibration_period)
                                     if default_calibration_period else None)
    lock_spinup_json = json_mod.dumps(list(default_spinup_period)
                                      if default_spinup_period else None)

    # Build the JS as a plain string (not f-string) to avoid issues
    # with JS curly braces and Python triple-quote conflicts.
    # Use {0}, {1}, {2} placeholders for the 3 injected values.
    js_template = r'''<script>
(function() {
  'use strict';

  // Data injected from Python
  var MODEL_CONFIG_PATH = ''' + mcp + r''';
  var MODEL_CHAIN = ''' + mchain + r''';
  var CALIBRATION_WORK_DIR = ''' + cwd + r''';
  var REPORT_STEM = ''' + rstem + r''';
  var CALIB_LIB_DIR = ''' + clibdir + r''';
  var HPC = ''' + hpc_json + r''';
  var PARAMS = ''' + params_json + r''';
  var ML_PARAM_OPTS = ''' + ml_param_opts_json + r''';
  var ML_TARGET_OPTS = ''' + ml_targets_json + r''';
  var ML_PARAM_INFO = ''' + ml_param_info_json + r''';
  var ML_TARGET_INFO = ''' + ml_target_info_json + r''';
  var ML_SPECIES_OPTS = ''' + ml_species_json + r''';
  var ML_ATTR_INFO = ''' + ml_attr_json + r''';
  var OBS_PERIOD = ''' + obs_period_json + r''';
  var SIM_PERIOD = ''' + sim_period_json + r''';
  var FORCING_PERIOD = ''' + forcing_period_json + r''';
  var LOCK_CALIB_PERIOD = ''' + lock_calib_json + r''';
  var LOCK_SPINUP_PERIOD = ''' + lock_spinup_json + r''';

  // Helper: Python repr
  function pyRepr(v, indent) {
    indent = indent || 0;
    var pad = '    '.repeat(indent);
    var pad1 = '    '.repeat(indent + 1);
    if (v === true) return 'True';
    if (v === false) return 'False';
    if (v === null || v === undefined) return 'None';
    if (typeof v === 'number') return String(v);
    if (typeof v === 'string') return JSON.stringify(v);
    if (v && v.__tuple__) {
      return '(' + v.items.map(function(x){ return pyRepr(x); }).join(', ') + ')';
    }
    if (Array.isArray(v)) {
      if (v.length === 0) return '[]';
      if (v.length <= 5 && v.every(function(x){ return typeof x !== 'object' || x === null; })) {
        return '[' + v.map(function(x){ return pyRepr(x); }).join(', ') + ']';
      }
      var lines = v.map(function(x){ return pad1 + pyRepr(x, indent+1) + ','; });
      return '[\n' + lines.join('\n') + '\n' + pad + ']';
    }
    if (typeof v === 'object') {
      var keys = Object.keys(v);
      if (keys.length === 0) return '{}';
      if (keys.length <= 3 && keys.every(function(k){ var val = v[k]; return val === null || typeof val !== 'object'; })) {
        return '{' + keys.map(function(k){ return pyRepr(k) + ': ' + pyRepr(v[k]); }).join(', ') + '}';
      }
      var entries = keys.map(function(k) {
        return pad1 + pyRepr(k) + ': ' + pyRepr(v[k], indent+1) + ',';
      });
      return '{\n' + entries.join('\n') + '\n' + pad + '}';
    }
    return String(v);
  }

  // Collect form state
  function collectFormState() {
    var s = {};
    s.model_config_path = MODEL_CONFIG_PATH;
    s.calibration_work_dir = CALIBRATION_WORK_DIR;

    s.algorithm = document.getElementById('algorithm').value;
    s.max_evaluations = parseInt(document.getElementById('max_evaluations').value) || 500;
    s.objective_function = document.getElementById('objective_function').value;
    var _mfEl = document.getElementById('metric_focus');
    s.metric_focus = _mfEl ? _mfEl.value : 'both';
    s.temporal_resolution = document.getElementById('temporal_resolution').value;
    s.aggregation_method = document.getElementById('aggregation_method').value;
    const _saEl = document.getElementById('station_aggregation');
    s.station_aggregation = _saEl ? _saEl.value : 'pooled';
    const _sbEl = document.getElementById('shift_bias_species');
    s.shift_bias_species = _sbEl ? _sbEl.value.split(/[\s,;]+/).filter(function (x) { return x; }) : [];
    s.random_seed = parseInt(document.getElementById('random_seed').value) || 42;
    // DDS early stop (patience): OFF -> null -> `None` (run the full budget).
    var _esEl = document.getElementById('early_stop_enabled');
    var _espEl = document.getElementById('early_stop_patience');
    s.early_stop_patience = (_esEl && _esEl.checked)
      ? ((_espEl && parseInt(_espEl.value)) || 50) : null;
    // PDDS convergence stop: OFF -> null -> `None` (run the full budget).
    var _cvEl = document.getElementById('convergence_enabled');
    var _ctolEl = document.getElementById('convergence_tol');
    var _cwinEl = document.getElementById('convergence_window');
    s.convergence_tol = (_cvEl && _cvEl.checked)
      ? ((_ctolEl && parseFloat(_ctolEl.value)) || 0.01) : null;
    var _cwin = _cwinEl ? parseInt(_cwinEl.value) : NaN;
    s.convergence_window = (s.convergence_tol && !isNaN(_cwin) && _cwin > 0) ? _cwin : null;
    var _sjEl = document.getElementById('stop_before_job_end');
    s.stop_before_job_end = _sjEl ? !!_sjEl.checked : true;
    var _sqEl = document.getElementById('save_discharge');
    s.save_discharge = _sqEl ? !!_sqEl.checked : true;
    // Container runtime: 'docker' or 'apptainer' (Singularity).
    var _crEl = document.getElementById('container_runtime');
    s.container_runtime = _crEl ? _crEl.value : 'docker';
    // Native runtime (LISFLOOD replay): the model command run per evaluation.
    var _ncEl = document.getElementById('native_command_template');
    s.command_template = (s.container_runtime === 'native' && _ncEl) ? _ncEl.value : null;
    // Number of parallel model runs (sensitivity stage).
    var _npEl = document.getElementById('n_parallel');
    s.n_parallel = _npEl ? (parseInt(_npEl.value) || 1) : 1;
    if (s.n_parallel < 1) s.n_parallel = 1;
    // Stale-folder handling: 'prompt' | 'clean' | 'keep'.
    var _cwdEl = document.getElementById('clean_work_dir');
    s.clean_work_dir_mode = _cwdEl ? _cwdEl.value : 'prompt';
    // Model output kept after the run: 'all' | 'best N'.
    var _keoEl = document.getElementById('keep_eval_outputs');
    s.keep_eval_outputs = _keoEl ? _keoEl.value : 'all';
    // Wall-clock limit of one model run (hours; default 2 h).
    var _mtoEl = document.getElementById('model_timeout_hours');
    s.model_timeout_hours = _mtoEl ? (parseFloat(_mtoEl.value) || 2) : 2;
    if (s.model_timeout_hours <= 0) s.model_timeout_hours = 2;
    // openWQ debug-mode override (default OFF — diagnostics are a drag here).
    var _rmdEl = document.getElementById('run_mode_debug');
    s.run_mode_debug = _rmdEl ? !!_rmdEl.checked : false;
    // Calibration / validation period split (from the slider).  The hidden
    // inputs are populated by the slider JS in 'YYYY-MM-DD HH:MM' format.
    var _ucpEl = document.getElementById('use_calibration_period');
    s.use_calibration_period = _ucpEl ? !!_ucpEl.checked : false;
    var _sups = document.getElementById('spinup_period_start');
    var _cps = document.getElementById('calibration_period_start');
    var _cpe = document.getElementById('calibration_period_end');
    var _vps = document.getElementById('validation_period_start');
    var _vpe = document.getElementById('validation_period_end');
    s.spinup_period_start      = (_sups && _sups.value) ? _sups.value : null;
    s.calibration_period_start = (_cps && _cps.value) ? _cps.value : null;
    s.calibration_period_end   = (_cpe && _cpe.value) ? _cpe.value : null;
    s.validation_period_start  = (_vps && _vps.value) ? _vps.value : null;
    s.validation_period_end    = (_vpe && _vpe.value) ? _vpe.value : null;
    var _vws = document.getElementById('validation_windows');
    var _vrd = document.getElementById('validation_record_dirs');
    s.validation_windows       = (_vws && _vws.value.trim()) ? _vws.value.trim() : null;
    s.validation_record_dirs   = (_vrd && _vrd.value.trim()) ? _vrd.value.trim() : null;
    // Spatial-matching + HPC options (these are optional — the form
    // fields may not exist on older / customised reports so guard them).
    var _upoEl = document.getElementById('use_primary_only');
    s.use_primary_only = _upoEl ? !!_upoEl.checked : true;
    var _zsEl = document.getElementById('zone_select');
    s.zone_select = (_zsEl && _zsEl.value && _zsEl.value.trim())
        ? _zsEl.value.trim() : null;
    var _sifEl = document.getElementById('apptainer_sif_path');
    var _sifHpcEl = document.getElementById('sif_hpc');
    // Dedicated field wins; otherwise reuse the ".sif on the HPC" field so the
    // user does not have to type the image path twice.
    s.apptainer_sif_path = (_sifEl && _sifEl.value.trim())
        ? _sifEl.value.trim()
        : ((_sifHpcEl && _sifHpcEl.value.trim()) ? _sifHpcEl.value.trim() : null);
    var _bindEl = document.getElementById('apptainer_bind_path');
    s.apptainer_bind_path = _bindEl ? (_bindEl.value.trim() || null) : null;
    // Multi-job submission (submit-all wrapper): 'single' | 'aggregate' + the
    // sibling .sbatch paths to co-submit (one per line).
    var _smEl = document.querySelector('input[name="submit_mode"]:checked');
    s.submit_mode = _smEl ? _smEl.value : 'single';
    var _sibEl = document.getElementById('sibling_sbatches');
    s.sibling_sbatches = _sibEl ? _sibEl.value : '';
    var _srEl = document.getElementById('sibling_runs');
    s.sibling_runs = _srEl ? _srEl.value : '';
    var _pomEl = document.getElementById('pack_own_max');
    s.pack_own_max = (_pomEl && parseInt(_pomEl.value) > 0) ? parseInt(_pomEl.value) : null;
    var _cjEl = document.getElementById('chain_jobs');
    s.chain_jobs = (_cjEl && parseInt(_cjEl.value) > 0) ? parseInt(_cjEl.value) : 0;
    // SLURM directives -> auto-filled sbatch (Execution tab). All optional;
    // guarded so older/customised reports without these fields still work.
    function _gv(id, dflt) {
      var el = document.getElementById(id);
      return (el && el.value != null && String(el.value).trim() !== '')
             ? String(el.value).trim() : dflt;
    }
    s.slurm_job_name  = _gv('slurm_job_name', 'openwq_calib');
    s.slurm_account   = _gv('slurm_account', '');
    s.slurm_partition = _gv('slurm_partition', '');
    s.slurm_time      = _gv('slurm_time', '48:00:00');
    s.slurm_cpus      = parseInt(_gv('slurm_cpus', '4')) || 4;
    s.slurm_mem       = _gv('slurm_mem', '16G');
    s.slurm_modules   = _gv('slurm_modules', '');
    // HPC connection (drives the pre-filled copy & run block).
    s.hpc_user  = _gv('hpc_user', 'your_username');
    s.hpc_host  = _gv('hpc_host', 'hpc.your-institution.edu');
    s.hpc_base  = _gv('hpc_base', '/scratch/$USER/openwq_cal');
    s.sif_hpc = _gv('sif_hpc', '$HPC_BASE/openwq.sif');
    s.hpc_openwq_dir = _gv('hpc_openwq_dir', '');
    s.hpc_exe = _gv('hpc_exe', '');
    s.hpc_lisflood_dir = _gv('hpc_lisflood_dir', '');
    s.hpc_replay_python = _gv('hpc_replay_python', '');
    s.fetch_dest = _gv('fetch_dest', '');   // local folder to save the fetched results report (step 4, HPC)
    s.slurm_jobid = _gv('slurm_jobid', '');  // SLURM job id (user types it from the sacct job list) for the .out snippet

    var speciesCbs = document.querySelectorAll('.species-cb');
    var species = [];
    var weights = {};
    speciesCbs.forEach(function(cb) {
      if (cb.checked) {
        var sp = cb.dataset.species;
        species.push(sp);
        var wEl = document.getElementById('w_' + sp.replace(/-/g,'_').replace(/ /g,'_'));
        weights[sp] = parseFloat(wEl ? wEl.value : 1) || 1.0;
      }
    });
    s.species = species;
    s.objective_weights = weights;

    // Target reach/HRU IDs: multi-select scroll list when a shapefile was
    // available, else a free-text field.  Normalised to "all" or a
    // comma-separated string so generateScript() stays format-agnostic.
    var reachEl = document.getElementById('reach_ids');
    if (reachEl && reachEl.tagName === 'SELECT') {
      var picked = Array.prototype.slice.call(reachEl.selectedOptions)
        .map(function(o){ return o.value; });
      if (picked.length === 0 || picked.indexOf('all') >= 0) {
        s.reach_ids = 'all';
      } else {
        s.reach_ids = picked.join(',');
      }
    } else {
      s.reach_ids = reachEl ? reachEl.value.trim() : 'all';
    }

    // Compartments: checkbox list when available, else free-text field.
    var compCbs = document.querySelectorAll('.comp-cb');
    if (compCbs.length) {
      var comps = [];
      compCbs.forEach(function(cb){ if (cb.checked) comps.push(cb.value); });
      s.compartments = comps;
    } else {
      var compEl = document.getElementById('compartments');
      var compVal = compEl ? compEl.value.trim() : '';
      s.compartments = compVal.split(',').map(function(c){ return c.trim(); }).filter(Boolean);
    }

    // Workflow mode slider: 0=influential params only, 1=both, 2=calibration only.
    var _modeEl = document.getElementById('calibration_mode');
    var _modeVal = _modeEl ? (parseInt(_modeEl.value)) : 1;
    s.calibration_mode = (_modeVal === 0) ? 'sensitivity'
                       : (_modeVal === 2) ? 'calibration' : 'both';
    // Legacy flag derived from the mode (sensitivity runs unless 'calibration').
    s.run_sensitivity_first = (s.calibration_mode !== 'calibration');
    s.sensitivity_method = document.getElementById('sensitivity_method').value;
    s.sensitivity_morris_trajectories = parseInt(document.getElementById('sensitivity_morris_trajectories').value) || 10;
    s.sensitivity_morris_levels = parseInt(document.getElementById('sensitivity_morris_levels').value) || 4;
    s.sensitivity_sobol_samples = parseInt(document.getElementById('sensitivity_sobol_samples').value) || 1024;
    s.sensitivity_threshold = parseFloat(document.getElementById('sensitivity_threshold').value) || 0.1;

    var paramRows = document.querySelectorAll('.param-row');
    var params = [];
    paramRows.forEach(function(row) {
      var idx = parseInt(row.dataset.paramIdx);
      var cb = row.querySelector('.param-cb');
      if (!cb || !cb.checked) return;
      var orig = PARAMS[idx];
      if (!orig) return;
      var minVal = parseFloat(row.querySelector('.param-min').value);
      var maxVal = parseFloat(row.querySelector('.param-max').value);
      var transform = row.querySelector('.param-transform').value;
      var p = {};
      p.name = orig.name;
      p.file_type = orig.file_type;
      p.path = orig.path;
      p.initial = orig.initial;
      p.bounds = {__tuple__: true, items: [minVal, maxVal]};
      p.transform = transform;
      if (orig.units) p.units = orig.units;
      if (orig.description) p.description = orig.description;
      params.push(p);
    });
    s.parameters = params;

    // Excluded frameworks (set by obs-only toggle)
    s.excluded_frameworks = window._excludedFrameworks || [];

    // ── Machine Learning (hybrid physics–ML) ── empty {} unless a LAYER is
    // toggled ON and rows added → otherwise byte-identical pure physics. The
    // per-layer ON/OFF switch gates whether its rows are read at all.
    s.ml_regionalize = {}; s.ml_closures = {}; s.ml_runtime = {};
    var _l1on = (document.getElementById('ml-on-l1') || {}).checked;
    var _l2on = (document.getElementById('ml-on-l2') || {}).checked;
    if (_l1on)
    document.querySelectorAll('#mlreg-body tr').forEach(function(r){
      var f = r.querySelectorAll('.ml-f'); var key = (f[0].value||'').trim();
      if (!key) return;
      var spec = {rung: f[1].value, attribute: (f[2].value||'').trim(),
                  default: parseFloat(f[3].value)};
      if ((f[4].value||'').trim()) spec.attribute_table = f[4].value.trim();
      if ((f[5].value||'').trim()) spec.mapping_source = f[5].value.trim();
      var cls = (f[6].value||'').trim();
      if (cls) { try { spec[(spec.rung==='regression')?'coeffs':'classes'] =
                         JSON.parse(cls); } catch(e) { spec._classes_raw = cls; } }
      if (spec.rung === 'regression') {
        // clamp the per-cell value to the parameter's own bounds; the
        // attributes are standardized (z-scored) by the parameter handler.
        var _pb = (ML_PARAM_INFO[key] || {}).bounds;
        if (_pb && _pb.length === 2) { spec.lower = _pb[0]; spec.upper = _pb[1]; }
        spec.attributes = (spec.attribute || '').split(',')
          .map(function(a){ return a.trim(); }).filter(Boolean);
      }
      // Bake the param LOCATION so the run script writes the per-cell map to the
      // right module file (BGC by default; TD/LE/TS carry path + module + key).
      var rpinfo = ML_PARAM_INFO[key] || {};
      if (rpinfo.path) spec.path = rpinfo.path;
      if (rpinfo.module) spec.module = rpinfo.module;
      if (rpinfo.module_key) spec.module_key = rpinfo.module_key;
      if (rpinfo.ts_param) spec.ts_param = rpinfo.ts_param;
      if (rpinfo.species) spec.species = rpinfo.species;   // SS scale of ONE species
      spec.model_index = rpinfo.model_index != null ? rpinfo.model_index : 0;
      s.ml_regionalize[key] = spec;
    });
    if (_l2on)
    document.querySelectorAll('#mlclo-body tr').forEach(function(r){
      var f = r.querySelectorAll('.ml-f');
      var sp = (f[0].value||'').trim(); if (!sp) return;
      var comp = (f[1].value||'').trim() || 'ALL';
      var terms = [];
      if (f[2].checked) terms.push('CHEM');
      if (f[3].checked) terms.push('SORPT');
      // SS is NOT a Layer-2 option: source/sink loads are corrected with the
      // parametric SS load calibration (constant / harmonic / per-month), which
      // is the direct, interpretable tool. Layer 2 is for internal flux forms.
      if (!terms.length) return;
      var mode = f[4].value || 'calibrated';
      var alpha = parseFloat(f[5].value)||0;
      var maxc  = parseFloat(f[6].value)||0;
      var wf    = (f[7].value||'').trim();
      // One closure per (species, ticked term). Key = species:TERM.
      terms.forEach(function(term){
        s.ml_closures[sp + ':' + term] = {
          species: sp, term: term, compartment: comp, mode: mode,
          alpha: alpha, max_correction: maxc, weights_filepath: wf,
          // calibrated closures: how the species' cell mass is fed to the 1x1
          // tanh net -> x = (log1p(m) - log1p(m_ref)) / (decades*ln10): 0 at
          // m_ref, +/-1 at +/-decades around it (raw mass saturates tanh).
          input_transform: 'log1p', input_scale_mass_g: 1000, input_scale_decades: 3,
          model_index: 0};
      });
    });
    if (_l1on)
    document.querySelectorAll('#mlrt-body tr').forEach(function(r){
      var f = r.querySelectorAll('.ml-f'); var key = (f[0].value||'').trim();
      if (!key) return;
      var pinfo = ML_PARAM_INFO[key] || {};
      s.ml_runtime[key] = {weights_filepath: (f[1].value||'').trim(),
        attributes_filepath: (f[2].value||'').trim(),
        default: parseFloat(f[3].value),
        path: pinfo.path,
        module: pinfo.module || 'bgc',
        species: pinfo.species || null,   // SS scale of ONE species (null = all)
        model_index: pinfo.model_index != null ? pinfo.model_index : 0};
    });

    // ── Sub-basin cascade calibration (Targets tab card) ── null = off.
    s.cascade = null;
    var _cOn = document.getElementById('cascade-on');
    if (_cOn && _cOn.checked) {
      var _zp = [];
      document.querySelectorAll('.cascade-param-cb').forEach(function(cb){ if (cb.checked) _zp.push(cb.value); });
      var _zo = [];
      document.querySelectorAll('.cascade-zoneonly-cb').forEach(function(cb){ if (cb.checked && _zp.indexOf(cb.value) >= 0) _zo.push(cb.value); });
      var _tg = [], _ex = [];
      document.querySelectorAll('.cascade-station-role').forEach(function(sel){
        var r = parseInt(sel.dataset.reach);
        if (isNaN(r)) return;
        if (sel.value === 'target') _tg.push(r); else _ex.push(r);
      });
      function _num(id, dflt){ var el = document.getElementById(id); var v = el ? parseInt(el.value) : NaN; return isNaN(v) ? dflt : v; }
      s.cascade = {enabled: true,
        min_obs: _num('cascade_min_obs', 20),
        zone_parameters: _zp,
        target_reaches: _tg,
        excluded_reaches: _ex,
        global_evaluations: _num('cascade_global_evals', s.max_evaluations),
        stage_evaluations: _num('cascade_stage_evals', s.max_evaluations),
        polish_evaluations: _num('cascade_polish_evals', 0),
        inherit: ((document.getElementById('cascade_inherit') || {}).value) || 'global',
        load_shape_start: ((document.getElementById('cascade_load_start') || {}).value) || 'observed',
        zone_search: ((document.getElementById('cascade_zone_search') || {}).value) || 'separable'};
      // zone parameters held at their start value in the global stage (key left out when none)
      if (_zo.length) s.cascade.zone_only = _zo;
      // Deepest level (blank = all levels: key left out, so existing scripts are unchanged)
      var _ml = _num('cascade_max_level', NaN);
      if (!isNaN(_ml) && _ml >= 0) s.cascade.max_level = _ml;
    }

    return s;
  }

  // Generate script text
  function generateScript(s) {
    var lines = [];
    lines.push('#!/usr/bin/env python3');
    lines.push('# Auto-generated calibration script from OpenWQ Interactive Setup Report.');
    lines.push('import sys, os');
    lines.push('# calibration_lib lives in the openWQ "3_Calibration" folder.  Add');
    lines.push('# that folder to sys.path (absolute, baked at generation time) so');
    lines.push('# this script imports calibration_lib no matter where it is saved.');
    lines.push('# calibration_lib location: on HPC the sbatch exports');
    lines.push('# OWQ_CALIB_LIB_DIR (the cloned openWQ 3_Calibration); otherwise fall');
    lines.push('# back to the path baked here at generation time (local runs).');
    lines.push('_CALIB_LIB_DIR = os.environ.get("OWQ_CALIB_LIB_DIR") or ' + pyRepr(CALIB_LIB_DIR));
    lines.push('sys.path.insert(0, _CALIB_LIB_DIR)');
    lines.push('sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))');
    lines.push('');
    lines.push('from calibration_lib.calibration_driver import run_calibration, regenerate_results_report');
    lines.push('from calibration_lib import config_integration');
    lines.push('from calibration_lib import Gen_Calibration_Results_Report');
    lines.push('');
    lines.push('');
    lines.push('# ' + '='.repeat(68));
    lines.push('# Configuration (generated from interactive report)');
    lines.push('# ' + '='.repeat(68));
    lines.push('');
    lines.push('model_config_path = ' + pyRepr(s.model_config_path));
    var _isChain = (typeof MODEL_CHAIN !== 'undefined' && MODEL_CHAIN && MODEL_CHAIN.length > 1);
    if (_isChain) {
      lines.push('');
      lines.push('# Chained models — run SEQUENTIALLY per evaluation (upstream first);');
      lines.push('# the LAST entry is the model VALIDATED against observations.');
      lines.push('model_chain = [');
      MODEL_CHAIN.forEach(function(p){ lines.push('    ' + pyRepr(p) + ','); });
      lines.push(']');
    }
    lines.push('calibration_work_dir = ' + pyRepr(s.calibration_work_dir));
    lines.push('report_stem = ' + pyRepr(REPORT_STEM));
    lines.push('');
    lines.push('algorithm = ' + pyRepr(s.algorithm));
    lines.push('max_evaluations = ' + pyRepr(s.max_evaluations));
    lines.push('objective_function = ' + pyRepr(s.objective_function));
    lines.push('# Objective focus (works with any metric above): "both" = use');
    lines.push('# the chosen metric as-is | "phase" = reward timing/correlation |');
    lines.push('# "magnitude" = reward level+spread. phase/magnitude use the');
    lines.push('# correlation vs (variability+bias) decomposition.');
    lines.push('metric_focus = ' + pyRepr(s.metric_focus || 'both'));
    lines.push('temporal_resolution = ' + pyRepr(s.temporal_resolution));
    lines.push('aggregation_method = ' + pyRepr(s.aggregation_method));
    lines.push('# How stations are combined into the minimized value: "pooled" (all');
    lines.push('# samples as one series), "station_median" or "station_mean_bounded"');
    lines.push('# (1 - mean of E/(2-E) over the per-station efficiencies E).');
    lines.push('station_aggregation = ' + pyRepr(s.station_aggregation || 'pooled'));
    lines.push('# Species whose KGE bias term is a shift, (mean sim - mean obs) / sd obs,');
    lines.push('# instead of the ratio of means (pH: Phx). [] = plain KGE for every species.');
    lines.push('shift_bias_species = ' + pyRepr(s.shift_bias_species || []));
    lines.push('random_seed = ' + pyRepr(s.random_seed));
    lines.push('# DDS early stop ("patience"): None = OFF (run the full max_evaluations');
    lines.push('# budget, recommended); an integer N = stop as soon as N consecutive');
    lines.push('# evaluations fail to improve the best objective (sequential DDS only).');
    lines.push('early_stop_patience = ' + pyRepr(s.early_stop_patience));
    lines.push('# PDDS (and the cascade\'s separable zone search) convergence stop:');
    lines.push('# None = OFF (run the full budget); a number = stop when the best');
    lines.push('# objective (each zone\'s own, in a separable stage) improved by less');
    lines.push('# than it over the last convergence_window evaluations (None = 2 x');
    lines.push('# n_parallel). The budget (max evaluations) is then only a cap.');
    lines.push('convergence_tol = ' + pyRepr(s.convergence_tol));
    lines.push('convergence_window = ' + pyRepr(s.convergence_window));
    lines.push('# PDDS: start no evaluation that would not finish before the batch');
    lines.push('# job\'s time limit (SLURM); the search stops cleanly and --resume');
    lines.push('# continues it in the next job. No effect outside a batch job.');
    lines.push('stop_before_job_end = ' + pyRepr(s.stop_before_job_end !== false));
    lines.push('# Simulated discharge of the host model (m3/s) saved next to each');
    lines.push('# concentration: column discharge_m3s of results/matched_data.csv,');
    lines.push('# validation_matched_data.csv and simulated_data.csv (C-Q analysis).');
    lines.push('# Not used in the objective.');
    lines.push('save_discharge = ' + pyRepr(s.save_discharge !== false));
    lines.push('');
    lines.push('# Container runtime selected in the setup report:');
    lines.push('#   "docker"    — local Docker (docker compose up -d first)');
    lines.push('#   "apptainer" — Singularity/Apptainer (set the SIF + bind paths below)');
    lines.push('#   "native"    — on this machine, no container (LISFLOOD: replay of the');
    lines.push('#                 recorded LISFLOOD fluxes through openWQ\'s Python bridge)');
    lines.push('container_runtime = ' + pyRepr(s.container_runtime || 'docker'));
    lines.push('# Model command of the native runtime ({eval_dir} / {master_json} filled');
    lines.push('# per evaluation); None for docker / apptainer.');
    lines.push('command_template = ' + pyRepr(s.command_template || null));
    lines.push('');
    lines.push('# Number of model evaluations to run concurrently (independent');
    lines.push('# runs; works for Docker and Apptainer). Used by: the sensitivity');
    lines.push('# stage, algorithm "RANDOM" (independent samples), "PDDS" (this');
    lines.push('# many workers sharing one best) and "DDS_PARALLEL" (this many');
    lines.push('# concurrent independent DDS chains). Plain "DDS"');
    lines.push('# is sequential, so n_parallel only affects its sensitivity stage.');
    lines.push('# (a pack job may set OWQ_N_PARALLEL for this calibration: the cores of');
    lines.push('# calibrations of the pack that have finished go to the ones still running)');
    lines.push('n_parallel = int(os.environ.get("OWQ_N_PARALLEL") or ' + pyRepr(s.n_parallel || 1) + ')');
    lines.push('');
    lines.push('# Handling of leftover eval_* folders from a previous run:');
    lines.push('#   None  -> prompt at the terminal (interactive only)');
    lines.push('#   True  -> always delete first (use on HPC / batch jobs)');
    lines.push('#   False -> keep them');
    lines.push('# Overridable at runtime with --clean / --keep.');
    var _cwdMode = s.clean_work_dir_mode || 'prompt';
    var _cwdRepr = (_cwdMode === 'clean') ? 'True'
                 : (_cwdMode === 'keep') ? 'False' : 'None';
    lines.push('clean_work_dir = ' + _cwdRepr);
    lines.push('');
    lines.push('# Model output kept when the run ends: "all", or the number of best');
    lines.push('# evaluations (of each stage, in cascade mode) whose HDF5 output is');
    lines.push('# kept. Every evaluation keeps its parameters, objective and station');
    lines.push('# series.');
    var _keoN = String(s.keep_eval_outputs || 'all').match(/\d+/);
    lines.push('keep_eval_outputs = ' + (_keoN ? _keoN[0] : '"all"'));
    lines.push('');
    lines.push('# Wall-clock limit of ONE model run, in seconds. A run that takes longer');
    lines.push('# is stopped and scored as failed. Keep it well above the longest');
    lines.push('# expected evaluation.');
    lines.push('model_timeout_seconds = ' + Math.round((s.model_timeout_hours || 2) * 3600));
    lines.push('');
    lines.push('# openWQ debug-mode override for calibration. The model config may');
    lines.push('# set run_mode_debug=True (useful when configuring), but it makes');
    lines.push('# openWQ write 5 extra diagnostic HDF5 files per species/compartment');
    lines.push('# - a big speed/memory/output drag. Forced OFF here unless ticked.');
    lines.push('run_mode_debug = ' + pyRepr(!!s.run_mode_debug));
    lines.push('');
    lines.push('# Calibration window (start, end) that each evaluation simulates.');
    lines.push('# Restricting the per-eval period keeps runtime + memory low and');
    lines.push('# avoids out-of-memory kills from full multi-year runs (openWQ');
    lines.push('# holds its output in RAM). The complementary validation window');
    lines.push('# is recorded for a later validation run.');
    lines.push('#   (start, end) -> rewrite simStart/simEnd in each eval control file');
    lines.push('#   None         -> run the model\'s full period per evaluation');
    if (s.use_calibration_period && s.calibration_period_start && s.calibration_period_end) {
      lines.push('calibration_period = (' + pyRepr(s.calibration_period_start) +
                 ', ' + pyRepr(s.calibration_period_end) + ')');
      // an empty validation window (the split at the end of the model period)
      // means no validation: None, so no validation re-run is attempted
      var _vS = Date.parse(String(s.validation_period_start || '').replace(' ', 'T'));
      var _vE = Date.parse(String(s.validation_period_end || '').replace(' ', 'T'));
      if (s.validation_period_start && s.validation_period_end && !isNaN(_vS) && !isNaN(_vE) && _vE > _vS) {
        lines.push('validation_period = (' + pyRepr(s.validation_period_start) +
                   ', ' + pyRepr(s.validation_period_end) + ')');
      } else {
        lines.push('validation_period = None   # empty validation window (split at the end of the model period)');
      }
    } else {
      lines.push('calibration_period = None');
      lines.push('validation_period = None');
    }
    // Held-out test windows apart from the calibration window: each its own run
    // (start - spin-up .. end), scored inside the window; replaces the split.
    var _vw = String(s.validation_windows || '').split(/[;\n]+/).map(function (x) { return x.trim(); })
      .filter(function (x) { return /^\d{4}-\d{2}-\d{2}\s*\.\.\s*\d{4}-\d{2}-\d{2}$/.test(x); });
    if (_vw.length) {
      lines.push('# Held-out test windows (apart from the calibration window): each window is');
      lines.push('# its own run from (start - spin-up) to its end, scored only inside it.');
      lines.push('validation_period = [' + _vw.map(function (x) { var p = x.split('..');
        return '(' + pyRepr(p[0].trim()) + ', ' + pyRepr(p[1].trim()) + ')'; }).join(', ') + ']');
    }
    var _vr = String(s.validation_record_dirs || '').split(/[;\n]+/).map(function (x) { return x.trim(); })
      .filter(function (x) { return x.indexOf('=') > 0; });
    if (_vr.length) {
      lines.push('# Recording of each test window (LISFLOOD replay: spin-up start .. window end)');
      lines.push('validation_record_dirs = {' + _vr.map(function (x) { var i = x.indexOf('=');
        return pyRepr(x.slice(0, i).trim()) + ': ' + pyRepr(x.slice(i + 1).trim()); }).join(', ') + '}');
    } else {
      lines.push('validation_record_dirs = None   # test windows replay the calibration recording');
    }
    lines.push('validation_spinup_days = None   # None = the calibration spin-up length');
    lines.push('');
    lines.push('# Spin-up window: each evaluation SIMULATES from spinup_start');
    lines.push('# through the calibration window, but the warm-up span is NOT');
    lines.push('# scored — it lets soil/in-stream state equilibrate so a cold');
    lines.push('# start from the initial condition does not ruin the early fit.');
    lines.push('#   (spinup_start, calibration_start) -> eval runs from spinup_start');
    lines.push('#   None                              -> no spin-up (cold start)');
    if (s.use_calibration_period && s.spinup_period_start && s.calibration_period_start) {
      lines.push('spinup_period = (' + pyRepr(s.spinup_period_start) +
                 ', ' + pyRepr(s.calibration_period_start) + ')');
    } else {
      lines.push('spinup_period = None');
    }
    lines.push('');
    lines.push('# Spatial-matching: when True the objective uses only the');
    lines.push('# pouring-point observation per HRU (SUMMA case). For');
    lines.push('# mizuRoute every matched station is already primary so this');
    lines.push('# has no effect on the metric — but it still drives the');
    lines.push('# primary/secondary visualisation in the results-report map.');
    lines.push('use_primary_only = ' + pyRepr(s.use_primary_only !== false));
    lines.push('');
    lines.push('# SUMMA vertical zone / soil layer to calibrate.  SUMMA writes');
    lines.push('# one value per zone per HRU (z1, z2, ...).  None = average all');
    lines.push('# zones (default); an integer (1, 2, ...) drives the objective +');
    lines.push('# report from ONLY that layer.  No effect for mizuRoute.');
    (function(){
      var _z = (s.zone_select != null) ? parseInt(s.zone_select, 10) : NaN;
      lines.push('zone_select = ' + (isNaN(_z) ? 'None' : String(_z)));
    })();
    lines.push('');
    lines.push('# HPC defaults (used by the results-report Apptainer / SLURM');
    lines.push('# snippets and forwarded to ModelRunner when running on HPC).');
    lines.push('# Leave as None to fall back to "openwq.sif" + a bind path');
    lines.push('# derived from executable_path.');
    lines.push('apptainer_sif_path = ' + pyRepr(s.apptainer_sif_path || null));
    lines.push('apptainer_bind_path = ' + pyRepr(s.apptainer_bind_path || null));
    lines.push('');

    var reachRepr = s.reach_ids === 'all' ? pyRepr('all') : pyRepr(
      s.reach_ids.split(',').map(function(x){ return parseInt(x.trim()); }).filter(function(x){ return !isNaN(x); })
    );
    lines.push('calibration_targets = {');
    lines.push('    "species": ' + pyRepr(s.species) + ',');
    lines.push('    "reach_ids": ' + reachRepr + ',');
    lines.push('    "compartments": ' + pyRepr(s.compartments) + ',');
    lines.push('}');
    lines.push('');
    lines.push('objective_weights = ' + pyRepr(s.objective_weights));
    lines.push('');
    if (s.cascade && s.cascade.enabled) {
      lines.push('# Sub-basin cascade calibration (Targets tab): the gauged zones are');
      lines.push('# calibrated upstream to downstream, one value per zone for zone_parameters,');
      lines.push('# after a global stage; stages run in sub-folders of the work dir.');
      lines.push('cascade = ' + pyRepr(s.cascade));
      lines.push('');
    }

    lines.push('# Workflow mode (from the report slider):');
    lines.push('#   "sensitivity" -> identify influential parameters only (no calibration)');
    lines.push('#   "both"        -> sensitivity first, then calibration');
    lines.push('#   "calibration" -> calibration only (no sensitivity)');
    lines.push('calibration_mode = ' + pyRepr(s.calibration_mode || 'both'));
    lines.push('');
    lines.push('# Sensitivity analysis');
    lines.push('run_sensitivity_first = ' + pyRepr(s.run_sensitivity_first));
    lines.push('sensitivity_method = ' + pyRepr(s.sensitivity_method));
    lines.push('sensitivity_morris_trajectories = ' + pyRepr(s.sensitivity_morris_trajectories));
    lines.push('sensitivity_morris_levels = ' + pyRepr(s.sensitivity_morris_levels));
    lines.push('sensitivity_sobol_samples = ' + pyRepr(s.sensitivity_sobol_samples));
    lines.push('sensitivity_threshold = ' + pyRepr(s.sensitivity_threshold));
    lines.push('');

    // Excluded frameworks (obs-only filter)
    if (s.excluded_frameworks && s.excluded_frameworks.length > 0) {
      lines.push('# Sub-cycles excluded from calibration (no observation data)');
      lines.push('excluded_frameworks = ' + pyRepr(s.excluded_frameworks));
      lines.push('');
    } else {
      lines.push('excluded_frameworks = []');
      lines.push('');
    }

    lines.push('# Calibration parameters (' + s.parameters.length + ' selected)');
    lines.push('calibration_parameters = [');
    s.parameters.forEach(function(p) {
      var entries = [];
      entries.push('"name": ' + pyRepr(p.name));
      entries.push('"file_type": ' + pyRepr(p.file_type));
      entries.push('"path": ' + pyRepr(p.path));
      entries.push('"initial": ' + pyRepr(p.initial));
      entries.push('"bounds": ' + pyRepr(p.bounds));
      entries.push('"transform": ' + pyRepr(p.transform));
      if (p.units) entries.push('"units": ' + pyRepr(p.units));
      if (p.description) entries.push('"description": ' + pyRepr(p.description));
      // Chained calibration: which model (chain index) this parameter belongs to.
      if (p.model_index != null) entries.push('"model_index": ' + pyRepr(p.model_index));
      lines.push('    {' + entries.join(', ') + '},');
    });
    lines.push(']');
    lines.push('');
    lines.push('');

    // ── Hybrid physics–ML config (chosen in the ML tab). Emitted ONLY when the
    // user added rows — with the ML tab empty NOTHING below is written, so a
    // pure-physics run script is byte-identical to a non-ML report. ──
    var _hasReg = s.ml_regionalize && Object.keys(s.ml_regionalize).length > 0;
    var _hasClo = s.ml_closures   && Object.keys(s.ml_closures).length > 0;
    var _hasRt  = s.ml_runtime    && Object.keys(s.ml_runtime).length > 0;
    if (_hasReg || _hasClo || _hasRt) {
      lines.push('# ' + '='.repeat(68));
      lines.push('# Hybrid physics-ML (activated in the report ML tab)');
      lines.push('# ' + '='.repeat(68));
      if (_hasReg) lines.push('ml_regionalize = ' + pyRepr(s.ml_regionalize));
      if (_hasClo) lines.push('ml_closures = ' + pyRepr(s.ml_closures));
      if (_hasRt)  lines.push('ml_runtime = ' + pyRepr(s.ml_runtime));
      var _hasCalClo = _hasClo && Object.keys(s.ml_closures).some(function(k){
        return s.ml_closures[k].mode === 'calibrated'; });
      if (_hasReg || _hasCalClo)
        lines.push('from calibration_lib import extract_parameters as _ep');
      if (_hasReg) {
        lines.push('# Layer 1A: expand each regionalized parameter into its');
        lines.push('# low-dimensional DDS sub-parameters (per-class / coeffs).');
        lines.push('calibration_parameters = _ep.apply_regionalize_to_params(');
        lines.push('    calibration_parameters, ml_regionalize)');
      }
      if (_hasCalClo) {
        lines.push('# Layer 2 (calibrated): expand each DDS-calibrated closure');
        lines.push('# into its (cw, cb) knobs — no offline training / weights.');
        lines.push('calibration_parameters = _ep.apply_calibrated_closures_to_params(');
        lines.push('    calibration_parameters, ml_closures)');
      }
      lines.push('');
      lines.push('');
    }

    lines.push('# ' + '='.repeat(68));
    lines.push('# Execution');
    lines.push('# ' + '='.repeat(68));
    lines.push('');
    lines.push('if __name__ == "__main__":');
    lines.push('    import argparse');
    lines.push('    import webbrowser');
    lines.push('');
    lines.push('    parser = argparse.ArgumentParser(description="OpenWQ Calibration")');
    lines.push('    parser.add_argument("--resume", action="store_true",');
    lines.push('                        help="Resume from checkpoint")');
    lines.push('    parser.add_argument("--clean", action="store_true",');
    lines.push('                        help="Delete stale eval_* folders before running "');
    lines.push('                             "(no prompt; ideal for HPC/batch jobs)")');
    lines.push('    parser.add_argument("--keep", action="store_true",');
    lines.push('                        help="Keep stale eval_* folders (no prompt)")');
    lines.push('    parser.add_argument("--report", action="store_true",');
    lines.push('                        help="Regenerate the results report from the latest "');
    lines.push('                             "on-disk state and open it, then exit. Works "');
    lines.push('                             "while a run is still going (run in a 2nd terminal).")');
    lines.push('    parser.add_argument("--validate", action="store_true",');
    lines.push('                        help="After the calibration: re-run the best parameters "');
    lines.push('                             "over the validation window(s), no new evaluations "');
    lines.push('                             "(also for a completed calibration).")');
    lines.push('    args = parser.parse_args()');
    lines.push('    if args.validate:');
    lines.push('        args.resume = True');
    lines.push('    # CLI flags override the report default (clean_work_dir).');
    lines.push('    if args.clean:');
    lines.push('        clean_work_dir = True');
    lines.push('    elif args.keep:');
    lines.push('        clean_work_dir = False');
    lines.push('');
    lines.push('    print("\\n" + "=" * 60)');
    lines.push('    print("OPENWQ CALIBRATION")');
    lines.push('    print("=" * 60)');
    lines.push('');
    lines.push('    print("\\nLoading model config...")');
    lines.push('    model_cfg = config_integration.load_model_config(model_config_path)');
    if (_isChain) {
      lines.push('    # Chained calibration: load the full ordered chain (upstream');
      lines.push('    # first; the last == model_cfg, the validated model).');
      lines.push('    model_chain_cfgs = config_integration.load_model_chain(model_chain)');
    }
    lines.push('');
    lines.push('    # Settings echoed into the results report (shared by the final');
    lines.push('    # report and the --report regeneration below).');
    lines.push('    cal_settings = {');
    lines.push('        "algorithm": algorithm, "max_evaluations": max_evaluations,');
    lines.push('        "objective_function": objective_function,');
    lines.push('        "temporal_resolution": temporal_resolution,');
    lines.push('        "aggregation_method": aggregation_method,');
    lines.push('        "station_aggregation": station_aggregation,');
    lines.push('        "shift_bias_species": shift_bias_species,');
    lines.push('        "calibration_targets": calibration_targets,');
    lines.push('        "objective_weights": objective_weights,');
    lines.push('        "random_seed": random_seed,');
    lines.push('        "early_stop_patience": early_stop_patience,');
    lines.push('        "convergence_tol": convergence_tol,');
    lines.push('        "convergence_window": convergence_window,');
    lines.push('        "run_sensitivity_first": run_sensitivity_first,');
    lines.push('        "calibration_mode": calibration_mode,');
    lines.push('        "sensitivity_method": sensitivity_method,');
    lines.push('        # Lets --report estimate Morris/Sobol screening progress.');
    lines.push('        "sensitivity_morris_trajectories": sensitivity_morris_trajectories,');
    lines.push('        # Echo HPC + primary-only choices so the results report\'s');
    lines.push('        # Apptainer / SLURM snippets show the actual user paths.');
    lines.push('        "use_primary_only": use_primary_only,');
    lines.push('        "apptainer_sif_path": apptainer_sif_path,');
    lines.push('        "apptainer_bind_path": apptainer_bind_path,');
    lines.push('    }');
    lines.push('');
    lines.push('    # --report: rebuild the results report from the latest on-disk state');
    lines.push('    #   (works while a run is still going — launch in a 2nd terminal),');
    lines.push('    #   open it, and stop without running any evaluations.');
    lines.push('    if args.report:');
    lines.push('        rp = regenerate_results_report(');
    lines.push('            calibration_work_dir=calibration_work_dir,');
    lines.push('            model_config=model_cfg,');
    lines.push('            calibration_parameters=calibration_parameters,');
    lines.push('            calibration_settings=cal_settings,');
    lines.push('            report_stem=report_stem,');
    lines.push('        )');
    lines.push('        if rp:');
    lines.push('            print(f"Results report (regenerated from latest state): {rp}")');
    lines.push('            webbrowser.open("file://" + os.path.abspath(rp))');
    lines.push('        else:');
    lines.push('            print("No results available yet — nothing to report.")');
    lines.push('        sys.exit(0)');
    lines.push('');
    lines.push('    # A finished calibration leaves CALIBRATION_COMPLETE.txt next to this');
    lines.push('    # script: a --resume (e.g. a chained batch job) then stops at once.');
    lines.push('    _done_marker = os.path.join(os.path.dirname(os.path.abspath(__file__)),');
    lines.push('                                "CALIBRATION_COMPLETE.txt")');
    lines.push('    if os.path.isfile(_done_marker) and not args.validate:');
    lines.push('        if args.resume:');
    lines.push('            print(f"This calibration is complete ({_done_marker}) - nothing to "');
    lines.push('                  "resume. Delete that file to continue it.")');
    lines.push('            sys.exit(0)');
    lines.push('        os.remove(_done_marker)');
    lines.push('    container_config = config_integration.get_container_config(model_cfg)');
    lines.push('    obs_config = config_integration.get_observation_config(model_cfg)');
    lines.push('');
    lines.push('    print(f"Algorithm: {algorithm}")');
    lines.push('    print(f"Max evaluations: {max_evaluations}")');
    lines.push("    print(f\"Early stop patience: {early_stop_patience or 'OFF'}\")");
    lines.push('    print(f"Objective: {objective_function}")');
    lines.push('    print(f"Parameters: {len(calibration_parameters)}")');
    lines.push('    print()');
    lines.push('');
    lines.push('    results = run_calibration(');
    lines.push('        calibration_work_dir=calibration_work_dir,');
    lines.push('        model_config=model_cfg,');
    if (_isChain) lines.push('        model_chain=model_chain_cfgs,');
    lines.push('        calibration_parameters=calibration_parameters,');
    // Layer 2 / Layer 1B hybrid-ML config (only present when activated in the
    // ML tab; injection into per-eval configs is applied inside run_calibration).
    if (_hasClo) lines.push('        ml_closures=ml_closures,');
    if (_hasRt)  lines.push('        ml_runtime=ml_runtime,');
    lines.push('        algorithm=algorithm,');
    lines.push('        max_evaluations=max_evaluations,');
    lines.push('        n_parallel=n_parallel,');
    lines.push('        objective_function=objective_function,');
    lines.push('        # KGE focus: "both" | "phase" | "magnitude".');
    lines.push('        metric_focus=metric_focus,');
    lines.push('        objective_weights=objective_weights,');
    lines.push('        calibration_targets=calibration_targets,');
    if (s.cascade && s.cascade.enabled) lines.push('        cascade=cascade,');
    lines.push('        random_seed=random_seed,');
    lines.push('        # DDS early stop: None = OFF (full budget) | N evaluations.');
    lines.push('        early_stop_patience=early_stop_patience,');
    lines.push('        # PDDS convergence stop + batch-job time limit.');
    lines.push('        convergence_tol=convergence_tol,');
    lines.push('        convergence_window=convergence_window,');
    lines.push('        stop_before_job_end=stop_before_job_end,');
    lines.push('        save_discharge=save_discharge,');
    lines.push('        run_sensitivity_first=run_sensitivity_first,');
    lines.push('        # Workflow: "sensitivity" | "both" | "calibration".');
    lines.push('        calibration_mode=calibration_mode,');
    lines.push('        # Lets the driver refresh the results report mid-run.');
    lines.push('        report_stem=report_stem,');
    lines.push('        sensitivity_method=sensitivity_method,');
    lines.push('        sensitivity_morris_trajectories=sensitivity_morris_trajectories,');
    lines.push('        sensitivity_morris_levels=sensitivity_morris_levels,');
    lines.push('        sensitivity_sobol_samples=sensitivity_sobol_samples,');
    lines.push('        sensitivity_threshold=sensitivity_threshold,');
    lines.push('        resume=args.resume,');
    lines.push('        clean_work_dir=clean_work_dir,');
    lines.push('        keep_eval_outputs=keep_eval_outputs,');
    lines.push('        # Wall-clock limit of one model run (s).');
    lines.push('        model_timeout_seconds=model_timeout_seconds,');
    lines.push('        # Force openWQ debug mode off (default) so evals skip the');
    lines.push('        # 5 diagnostic HDF5 files per species/compartment.');
    lines.push('        run_mode_debug=run_mode_debug,');
    lines.push('        # Per-eval calibration window (None = full model period).');
    lines.push('        calibration_period=calibration_period,');
    lines.push('        # Validation window: when set, the best parameters are');
    lines.push('        # re-run over it once the calibration completes, and the');
    lines.push('        # report adds an Observed vs Simulated (Calibration &');
    lines.push('        # Validation) section.');
    lines.push('        validation_period=validation_period,');
    lines.push('        validation_record_dirs=validation_record_dirs,');
    lines.push('        validation_spinup_days=validation_spinup_days,');
    lines.push('        # --validate: no new evaluations; re-run the best over the');
    lines.push('        # validation window(s) and rebuild the report.');
    lines.push('        validate_only=args.validate,');
    lines.push('        # Spin-up: each eval simulates from spinup_period[0] but');
    lines.push('        # only the calibration window is scored.');
    lines.push('        spinup_period=spinup_period,');
    lines.push('        temporal_resolution=temporal_resolution,');
    lines.push('        aggregation_method=aggregation_method,');
    lines.push('        station_aggregation=station_aggregation,');
    lines.push('        shift_bias_species=shift_bias_species,');
    // Runtime chosen in the setup report (docker / apptainer), overriding
    // whatever the model config defaulted to.
    lines.push('        container_runtime=container_runtime,');
    lines.push('        command_template=command_template,');
    lines.push('        docker_container_name=container_config.get("docker_container_name", "docker_openwq"),');
    lines.push('        docker_compose_path=container_config.get("docker_compose_path", ""),');
    lines.push('        # On HPC the sbatch exports OWQ_EXEC_PATH (the binary you');
    lines.push('        # compiled there); locally fall back to the model config path.');
    lines.push('        executable_full_path=(os.environ.get("OWQ_EXEC_PATH")');
    lines.push('                              or container_config.get("executable_path", "")),');
    lines.push('        file_manager_path=container_config.get("file_manager_path", ""),');
    lines.push('        # SUMMA with internally coupled mizuRoute: TOML passed with -c');
    lines.push('        mizuroute_config_path=container_config.get("mizuroute_config_path", ""),');
    lines.push('        excluded_frameworks=excluded_frameworks,');
    lines.push('        # Spatial-matching options consumed by ObjectiveFunction.');
    lines.push('        # use_primary_only=True restricts the metric to pouring-');
    lines.push('        # point observations (SUMMA case).  For mizuRoute every');
    lines.push('        # matched station is already primary so it has no effect.');
    lines.push('        use_primary_only=use_primary_only,');
    lines.push('        # SUMMA vertical zone / soil layer for the objective');
    lines.push('        # (None = average all zones).');
    lines.push('        zone_select=zone_select,');
    lines.push('        # HPC paths (forwarded to ModelRunner + surfaced in the');
    lines.push('        # results report\'s Apptainer / SLURM snippets).  Defaults');
    lines.push('        # are None — set them in the setup-report HTML form.');
    lines.push('        apptainer_sif_path=apptainer_sif_path,');
    lines.push('        apptainer_bind_path=apptainer_bind_path,');
    lines.push('    )');
    lines.push('');
    lines.push('    # Generate the final results report (cal_settings built above).');
    lines.push('    report_path = Gen_Calibration_Results_Report.generate_results_report(');
    lines.push('        output_dir=calibration_work_dir,');
    lines.push('        model_config=model_cfg,');
    lines.push('        calibration_parameters=calibration_parameters,');
    lines.push('        calibration_settings=cal_settings,');
    lines.push('        calibration_results=results,');
    lines.push('        sensitivity_results=results.get("sensitivity_results"),');
    lines.push('        performance_metrics=results.get("performance_metrics"),');
    lines.push('        matched_data=results.get("matched_data"),');
    lines.push('        report_stem=report_stem,');
    lines.push('    )');
    lines.push('');
    lines.push('    print("\\n" + "=" * 60)');
    lines.push('    _stopped = bool(results.get("stopped_for_time"))');
    lines.push('    if _stopped:');
    lines.push('        # PDDS stopped before the batch job\'s time limit: not finished.');
    lines.push('        print("STOPPED BEFORE THE JOB\'S TIME LIMIT - run again with --resume "');
    lines.push('              "to continue" + (f" (stage {results.get(\'stopped_stage\')})"');
    lines.push('                               if results.get("stopped_stage") else ""))');
    lines.push('    else:');
    lines.push('        print("CALIBRATION COMPLETE")');
    lines.push('    print("=" * 60)');
    lines.push('    best = results.get("best_objective", "N/A")');
    lines.push('    nevals = results.get("n_evaluations", 0)');
    lines.push('    print(f"Best {objective_function}: {best}")');
    lines.push('    print(f"Total evaluations: {nevals}")');
    lines.push('    if report_path:');
    lines.push('        print(f"Results report: {report_path}")');
    lines.push('        webbrowser.open("file://" + os.path.abspath(report_path))');
    lines.push('    if _stopped:');
    lines.push('        # exit code 75 (EX_TEMPFAIL): a chained batch job resumes it');
    lines.push('        sys.exit(75)');
    lines.push('    with open(_done_marker, "w") as _f:');
    lines.push('        _f.write(f"complete: {nevals} evaluations, best {objective_function} {best}\\n")');
    lines.push('');

    return lines.join('\n');
  }

  // ── Syntax highlighting ──
  function highlightPython(code) {
    var escaped = code
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;');
    // Each highlighting pass below wraps tokens in <span class="syn-...">.
    // The trouble: the *next* pass would then re-scan that markup and, e.g.,
    // the keyword pass would match the Python keyword "class" *inside* the
    // class="syn-..." attribute and mangle the tag.  To avoid this entirely
    // we replace every highlighted token with a placeholder made of
    // Private-Use-Area characters (which no later regex can match: they are
    // not \w, not digits, not [a-zA-Z_]) and restore the real spans only at
    // the very end.
    var stash = [];
    // SENT = Private-Use delimiter; built via fromCharCode so this
    // source file stays pure ASCII (no invisible characters).
    var SENT = String.fromCharCode(0xE000);
    function stub(cls, text) {
      var i = stash.length;
      stash.push('<span class="' + cls + '">' + text + '</span>');
      var hi = 0xE001 + Math.floor(i / 6399);
      var lo = 0xE001 + (i % 6399);
      return SENT + String.fromCharCode(hi) + String.fromCharCode(lo) + SENT;
    }
    // Comments and strings together, left-to-right, so a '#' inside a string
    // is not mistaken for a comment (and a quote inside a comment is ignored).
    escaped = escaped.replace(
      /(#[^\n]*)|("(?:[^"\\]|\\.)*"|'(?:[^'\\]|\\.)*')/g,
      function(m, comment, str) {
        return comment ? stub('syn-comment', comment) : stub('syn-str', str);
      });
    // Constants: True, False, None
    escaped = escaped.replace(/\b(True|False|None)\b/g,
      function(m) { return stub('syn-const', m); });
    // Keywords
    escaped = escaped.replace(/\b(import|from|def|if|elif|else|return|as|for|in|not|and|or|class|try|except|finally|with|raise|pass|break|continue|while|yield|lambda|global|nonlocal|assert|del|is)\b/g,
      function(m) { return stub('syn-kw', m); });
    // Numbers (integers and floats)
    escaped = escaped.replace(/\b(\d+\.?\d*(?:[eE][+-]?\d+)?)\b/g,
      function(m) { return stub('syn-num', m); });
    // Function calls
    escaped = escaped.replace(/\b([a-zA-Z_]\w*)\s*\(/g, function(m, fn) {
      if (['if','for','while','return','and','or','not','in','is','import','from','def','class','print'].indexOf(fn) >= 0) return m;
      return stub('syn-fn', fn) + '(';
    });
    // Restore the real <span> markup.
    var RANGE = '[' + String.fromCharCode(0xE001) + '-' +
                String.fromCharCode(0xF8FF) + ']';
    var restoreRe = new RegExp(SENT + '(' + RANGE + ')(' + RANGE + ')' + SENT, 'g');
    escaped = escaped.replace(restoreRe,
      function(m, a, b) {
        return stash[(a.charCodeAt(0) - 0xE001) * 6399 + (b.charCodeAt(0) - 0xE001)];
      });
    return escaped;
  }

  // ── Tab switching ──
  window.switchTab = function(tabName) {
    document.querySelectorAll('.tab-panel').forEach(function(p) {
      p.classList.toggle('active', p.dataset.tab === tabName);
    });
    document.querySelectorAll('.tab-btn').forEach(function(b) {
      b.classList.toggle('active', b.dataset.tab === tabName);
    });
  };

  // ── Progress indicator ──
  function updateProgress() {
    var state = collectFormState();
    var segments = document.querySelectorAll('.progress-seg');
    var count = 0;

    // Seg 1: At least 1 species selected
    var s1 = state.species && state.species.length > 0;
    if (s1) count++;
    if (segments[0]) segments[0].classList.toggle('active', s1);

    // Seg 2: Algorithm and objective set (always true with defaults)
    var s2 = !!state.algorithm && !!state.objective_function;
    if (s2) count++;
    if (segments[1]) segments[1].classList.toggle('active', s2);

    // Seg 3: At least 1 parameter enabled
    var s3 = state.parameters && state.parameters.length > 0;
    if (s3) count++;
    if (segments[2]) segments[2].classList.toggle('active', s3);

    // Seg 4: Reach IDs specified
    var s4 = !!state.reach_ids && state.reach_ids.trim() !== '';
    if (s4) count++;
    if (segments[3]) segments[3].classList.toggle('active', s4);

    // Seg 5: All bounds valid (min < max for each param)
    var s5 = true;
    if (state.parameters && state.parameters.length > 0) {
      state.parameters.forEach(function(p) {
        if (p.bounds && p.bounds.items) {
          if (p.bounds.items[0] >= p.bounds.items[1]) s5 = false;
        }
      });
    } else {
      s5 = false;
    }
    if (s5) count++;
    if (segments[4]) segments[4].classList.toggle('active', s5);

    var label = document.getElementById('progressLabel');
    if (label) {
      if (count === 5) {
        label.textContent = 'Ready \u2714';
        label.style.opacity = '1';
        label.style.color = '#4ade80';
      } else {
        var remaining = 5 - count;
        label.textContent = remaining + (remaining === 1 ? ' step left' : ' steps left');
        label.style.opacity = '.7';
        label.style.color = '';
      }
    }
  }

  // ── Parameter search ──
  window.filterParams = function(query) {
    var q = query.toLowerCase();
    document.querySelectorAll('.param-row').forEach(function(row) {
      var cells = row.querySelectorAll('td');
      var text = '';
      cells.forEach(function(c) { text += ' ' + c.textContent.toLowerCase(); });
      row.style.display = (!q || text.indexOf(q) >= 0) ? '' : 'none';
    });
    // Also filter module group headers
    document.querySelectorAll('.module-group').forEach(function(group) {
      var visibleRows = group.querySelectorAll('.param-row:not([style*="display: none"])');
      if (visibleRows.length === 0 && q) {
        // Check if group title matches
        var title = group.querySelector('summary');
        if (title && title.textContent.toLowerCase().indexOf(q) >= 0) {
          group.style.display = '';
          group.querySelectorAll('.param-row').forEach(function(r) { r.style.display = ''; });
        } else {
          group.style.display = 'none';
        }
      } else {
        group.style.display = '';
      }
    });
  };

  // ── Copy script ──
  window.copyScript = function() {
    var codeEl = document.getElementById('scriptCode');
    navigator.clipboard.writeText(codeEl.textContent.trim());
    // Target the Copy button specifically (not the Wrap toggle, which
    // also carries the .copy-btn class).
    var btn = document.querySelector('.script-pane-header .copy-btn:not(#wrapToggleBtn)');
    if (btn) {
      btn.textContent = 'Copied!';
      setTimeout(function(){ btn.textContent = 'Copy'; }, 2000);
    }
  };

  // Toggle line wrapping vs single-line + horizontal scroll for the
  // generated-script viewer.  Wrapping is ON by default so the whole
  // script is visible without horizontal scrolling.
  window.toggleWrap = function() {
    var pre = document.getElementById('scriptBlock');
    var btn = document.getElementById('wrapToggleBtn');
    if (!pre) return;
    var nowrap = pre.classList.toggle('nowrap');
    if (btn) btn.textContent = nowrap ? 'Wrap: off' : 'Wrap: on';
  };

  // Reflect the selected container runtime in the "How to use this script"
  // steps: Docker shows the `docker compose up -d` command; Apptainer
  // (Singularity) drops it and points the user at the SIF / bind paths.
  // Container-runtime toggle (two buttons, single-select).  Mirrors the choice
  // into the hidden #container_runtime input, flips the active button, and sets
  // the stale-folder default (docker -> prompt, apptainer -> clean).
  window.setRuntime = function(val) {
    if (val !== 'docker' && val !== 'apptainer'
        && !(val === 'native' && document.getElementById('native_command_template'))) val = 'docker';
    var hid = document.getElementById('container_runtime');
    if (hid) hid.value = val;
    var ncr = document.getElementById('nativeCommandRow');
    if (ncr) ncr.style.display = (val === 'native') ? '' : 'none';
    document.querySelectorAll('#runtimeToggle .rt-btn').forEach(function(b) {
      var on = (b.getAttribute('data-rt') === val);
      b.classList.toggle('rt-active', on);
      b.setAttribute('aria-pressed', on ? 'true' : 'false');
    });
    var cwd = document.getElementById('clean_work_dir');
    if (cwd) cwd.value = (val === 'apptainer') ? 'clean' : 'prompt';
    if (typeof updateRuntimeUI === 'function') updateRuntimeUI();
    if (typeof updateScript === 'function') updateScript();
  };

  function updateRuntimeUI() {
    var crEl = document.getElementById('container_runtime');
    var rt = crEl ? crEl.value : 'docker';
    var txt = document.getElementById('step3Text');
    var cmd = document.getElementById('step3DockerCmd');
    if (rt === 'apptainer') {
      if (txt) txt.textContent = 'Apptainer / Singularity: build your openwq ' +
        '.sif image ON the HPC (so it matches the compute-node architecture), ' +
        'fill in the HPC fields in the Execution tab, then use the ' +
        '"Run the calibration on HPC" section below (no "docker compose" needed).';
      if (cmd) cmd.style.display = 'none';
    } else {
      if (txt) txt.textContent = 'Start the Docker container:';
      if (cmd) cmd.style.display = '';
    }
  }

  // "Open" a template file from a config-template callout.  Browsers sandbox
  // local files, so this tries to open the file in a new tab via file://
  // (works in Safari/Firefox; Chrome blocks local-file navigation) and ALWAYS
  // copies the absolute path to the clipboard as the reliable fallback — paste
  // it into your editor / terminal.
  window.owqOpenTemplate = function(p, btn) {
    var copied = false;
    try { navigator.clipboard.writeText(p); copied = true; } catch (e) {}
    try {
      var url = 'file://' + p.split('/').map(function(s){ return encodeURIComponent(s); }).join('/');
      window.open(url, '_blank');
    } catch (e) {}
    if (btn) {
      var prev = btn.getAttribute('data-label');
      if (prev === null) { prev = btn.innerHTML; btn.setAttribute('data-label', prev); }
      btn.innerHTML = copied ? '✓ Path copied' : '✓ Opened';
      setTimeout(function(){ btn.innerHTML = prev; }, 1600);
    }
  };

  // Expand / collapse a numbered run step (steps 2 & 3 start collapsed).
  window.toggleStep = function(id, hdr) {
    var body = document.getElementById(id);
    if (!body) return;
    var hidden = (body.style.display === 'none' || body.style.display === '');
    body.style.display = hidden ? 'block' : 'none';
    var caret = hdr ? hdr.querySelector('.step-caret') : null;
    if (caret) caret.style.transform = hidden ? 'rotate(90deg)' : 'rotate(0deg)';
  };

  // Copy the recommended save path (shown after "Save to:") to the
  // clipboard.  Uses the live text, which the load-time hook refines to
  // wherever the report HTML is actually opened from.
  window.copySaveHint = function() {
    var el = document.getElementById('saveHint');
    var btn = document.getElementById('copyHintBtn');
    if (!el) return;
    navigator.clipboard.writeText(el.textContent.trim());
    if (btn) {
      var prev = btn.textContent;
      btn.textContent = 'Copied!';
      setTimeout(function(){ btn.textContent = prev; }, 1500);
    }
  };

  // Copy the .sbatch save location (next to the run script) to the clipboard.
  window.copySbatchHint = function() {
    var el = document.getElementById('sbatchSaveHint');
    var btn = document.getElementById('copySbatchHintBtn');
    if (!el) return;
    navigator.clipboard.writeText(el.textContent.trim());
    if (btn) {
      var prev = btn.textContent;
      btn.textContent = 'Copied!';
      setTimeout(function(){ btn.textContent = prev; }, 1500);
    }
  };


  // Update script display with syntax highlighting
  function updateScript() {
    var state = collectFormState();
    var script = generateScript(state);
    var codeEl = document.getElementById('scriptCode');
    codeEl.innerHTML = highlightPython(script);
    // Update status bar
    var statusEl = document.getElementById('scriptStatus');
    if (statusEl) {
      statusEl.textContent = state.parameters.length + ' params \u2022 ' +
        state.species.length + ' species \u2022 ' +
        state.algorithm + ' \u2022 ' + state.objective_function;
    }
    updateSbatch(state);
    updateSubmitAll(state);
    updateHpcRun(state);
    updateProgress();
    renderMlCheck(state);
  }

  // P5 activation check: for each ML row that is ON, say plainly whether it
  // WILL act or WON'T (and why), so an inadvertent no-op (pure physics) is
  // caught in the report instead of after a full calibration run.
  function renderMlCheck(state) {
    var el = document.getElementById('ml-check'); if (!el) return;
    var s = state || collectFormState();
    var rows = [];
    function add(ok, label, msg) {
      rows.push('<div style="display:flex;gap:8px;align-items:flex-start;'
        + 'padding:4px 0">'
        + '<span style="font-weight:700;color:' + (ok ? '#2e7d32' : '#c62828')
        + '">' + (ok ? '✓ WILL ACT' : '✗ WON’T ACT') + '</span>'
        + '<span><b>' + label + '</b> &mdash; ' + msg + '</span></div>');
    }
    Object.keys(s.ml_regionalize || {}).forEach(function(k){
      var v = s.ml_regionalize[k];
      var hasCls = v.classes || v.coeffs || v._classes_raw;
      if (!hasCls) add(false, k + ' (L1A)', 'no classes/coeffs bounds set.');
      else if (!v.attribute_table)
        add(false, k + ' (L1A)', 'no attribute table → DEFAULT everywhere.');
      else add(true, k + ' (L1A)',
        'regionalized by <code>' + (v.attribute || '') + '</code>; mapping '
        + (v.mapping_source ? '<code>' + v.mapping_source + '</code>'
           : 'auto (<code>openwq_out/HDF5/</code>). Needs &gt;1 mapped cell to vary.'));
    });
    Object.keys(s.ml_closures || {}).forEach(function(k){
      var v = s.ml_closures[k];
      var cons = (v.term === 'CHEM' || v.term === 'SORPT')
        ? ' (group-scaled → mass-conserving)'
        : (v.term === 'SS' ? ' (external forcing)' : '');
      if ((v.alpha || 0) === 0)
        add(false, k + ' (L2)', 'alpha = 0 → exact physics.');
      else if (v.mode === 'calibrated')
        add(true, k + ' (L2)', 'DDS-calibrated closure on <code>' + v.species
          + '</code> ' + v.term + cons + ' — (cw, cb) fit during calibration, '
          + 'no weights file needed.');
      else if (!v.weights_filepath)
        add(false, k + ' (L2)', 'pretrained mode but no weights file set.');
      else add(true, k + ' (L2)', 'pretrained closure on <code>' + v.species
        + '</code> ' + v.term + cons + ' from <code>' + v.weights_filepath
        + '</code> (must exist at run time).');
    });
    Object.keys(s.ml_runtime || {}).forEach(function(k){
      var v = s.ml_runtime[k];
      if (!v.weights_filepath || !v.attributes_filepath)
        add(false, k + ' (L1B)', 'needs both a weights file and an attributes file.');
      else add(true, k + ' (L1B)', 'runtime NN from <code>'
        + v.weights_filepath + '</code>.');
    });
    if (!rows.length) { el.innerHTML = ''; return; }
    el.innerHTML = '<div class="card"><h3>ML activation check</h3>'
      + '<div style="font-size:.85rem">' + rows.join('') + '</div></div>';
  }

  // \u2500\u2500 SLURM sbatch (Execution tab) \u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500
  // Assemble the SLURM job file from the Execution-tab fields + the baked
  // run-script path.  Kept consistent with the copy & submit snippets:
  // it is parameterised by HPC_BASE (passed at submit time) and runs the
  // generated calibration script with --clean.
  function sbatchName() {
    return (REPORT_STEM ? REPORT_STEM : 'calibration') + '.sbatch';
  }
  // Map a baked LOCAL absolute path to its clean location under $HPC_BASE.
  // Everything is rsync'd RELATIVE to the common local root, so on the cluster
  // it lives at $HPC_BASE/<path-relative-to-common-root> (no /Users/... prefix).
  function _owqRelToRoot(p) {
    var r = (HPC && HPC.common_root) || '';
    return (r && p && p.indexOf(r) === 0) ? p.slice(r.length) : p;
  }
  // Make a user-supplied module/activation block safe for a non-interactive
  // SLURM shell: if it uses "conda activate" but never initialises conda's shell
  // functions, inject  source "$(conda info --base)/etc/profile.d/conda.sh"  right
  // before the first "conda activate" (otherwise conda activate aborts with
  // "Your shell has not been properly configured to use conda activate").
  function _owqCondaSafe(mods) {
    if (!mods) return mods;
    // Inject before the FIRST "conda activate" (works whether it is on its own
    // line, after "&&"/";", or first token - "source ... && conda activate" is
    // valid bash in any of those positions).  Skip if already initialised.
    if (/conda[ \t]+activate/.test(mods) && !/etc\/profile\.d\/conda\.sh/.test(mods)) {
      mods = mods.replace(/conda[ \t]+activate/,
        'source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate');
    }
    return mods;
  }
  function buildSbatch(s) {
    var runLocalAbs = (HPC && HPC.run_local) ? HPC.run_local
                 : (CALIB_LIB_DIR + '/' +
                    (REPORT_STEM ? REPORT_STEM : 'calibration') + '_run.py');
    var runLocal = _owqRelToRoot(runLocalAbs);
    var name = sbatchName();
    var L = [];
    L.push('#!/bin/bash');
    L.push('#SBATCH --job-name=' + (s.slurm_job_name || 'openwq_calib'));
    if (s.slurm_account)   L.push('#SBATCH --account=' + s.slurm_account);
    else L.push('#SBATCH --account=def-YOUR_ACCOUNT      # <-- EDIT: your SLURM allocation');
    if (s.slurm_partition) L.push('#SBATCH --partition=' + s.slurm_partition);
    L.push('#SBATCH --time=' + (s.slurm_time || '48:00:00'));
    L.push('#SBATCH --cpus-per-task=' + (s.slurm_cpus || 4) + '               # >= n_parallel');
    L.push('#SBATCH --mem=' + (s.slurm_mem || '16G'));
    L.push('#SBATCH --output=' + (s.slurm_job_name || 'openwq_calib') + '_%j.out');
    if ((s.chain_jobs || 0) > 0)
      L.push('#SBATCH --signal=B:USR1@1800                  # 30 min before the limit: submit the follow-up job');
    L.push('set -eo pipefail');   // NOT -u: conda/geotiff activation scripts reference unbound vars (e.g. GEOTIFF_CSV)
    L.push('# HPC_BASE = the root every baked path below is relative to.  The submit');
    L.push('# helper passes it (sbatch --export=ALL,HPC_BASE=...).  If you submit this');
    L.push('# file directly WITHOUT it, fall back to the directory you ran sbatch from');
    L.push('# (SLURM_SUBMIT_DIR, = your HPC_BASE as long as you cd there first), else $PWD.');
    L.push('# Override any time by exporting HPC_BASE before/at submit.');
    L.push('HPC_BASE="${HPC_BASE:-${SLURM_SUBMIT_DIR:-$PWD}}"');
    L.push('export HPC_BASE');
    L.push('echo "Using HPC_BASE=$HPC_BASE"');
    L.push('');
    if (s.slurm_modules) {
      L.push('# Make Python + Apptainer available on the compute node:');
      L.push(_owqCondaSafe(s.slurm_modules));
    } else {
      L.push('# --- EDIT (REQUIRED): make Python 3 + Apptainer available on the compute node ---');
      L.push('# Compute nodes start with a bare PATH - without this the job fails with');
      L.push('# "python: command not found".  Find the names with: module avail python apptainer');
      L.push('# Then set the "Modules to load" field, e.g.:');
      L.push('#   module load apptainer python && source $HPC_BASE/calib_venv/bin/activate');
      L.push('#       (calib_venv is created by the one-time setup, step 3.2 in the report), OR');
      L.push('#   module load Anaconda3 && source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate openwq');
      L.push('#       (the source line is REQUIRED before `conda activate` in a batch shell,');
      L.push('#        otherwise conda aborts with "shell not properly configured"), OR');
      L.push('#   source ~/miniconda3/bin/activate openwq   # a conda env with the');
      L.push('#                                              # calibration deps (numpy, scipy, ...)');
    }
    L.push('');
    L.push('# If nothing was activated above, fall back to the venv that step 3.2 built');
    L.push('# at $HPC_BASE/calib_venv (from requirements.txt), so the job uses the SAME');
    L.push('# env the one-time setup created and activation cannot be mis-wired.');
    L.push('# A follow-up job that this job submits itself (sbatch --export=ALL) inherits');
    L.push('# VIRTUAL_ENV but not a working PATH (the module load above puts its own');
    L.push('# python first), so the venv is activated again when VIRTUAL_ENV is this venv.');
    L.push('# The two are compared as real folders: a venv reached through a symbolic link');
    L.push('# or another path (its activate script holds the path it was built at) counts.');
    L.push('if [ -z "${CONDA_PREFIX:-}" ] && [ -f "$HPC_BASE/calib_venv/bin/activate" ] && { [ -z "${VIRTUAL_ENV:-}" ] || [ "$(cd "${VIRTUAL_ENV:-}" 2>/dev/null && pwd -P)" = "$(cd "$HPC_BASE/calib_venv" 2>/dev/null && pwd -P)" ]; }; then');
    L.push('  echo "Activating calibration venv: $HPC_BASE/calib_venv"');
    L.push('  source "$HPC_BASE/calib_venv/bin/activate"');
    L.push('fi');
    L.push('');
    L.push('# calibration_lib + config_support_lib: PREFER the copies shipped with this run');
    L.push('# at $HPC_BASE/_owq_calib_code.  That bundle is created by the copy/deploy step');
    L.push('# (step 3.3 in the setup report, which rsyncs the 3 support libs there) so the');
    L.push('# Python stays version-locked to the configs.  The bundle is OPTIONAL: if it is');
    L.push('# absent the job falls back to your cloned openWQ ($OWQ_REPO) and still runs -');
    L.push('# the message below is INFORMATIONAL, not a failure.');
    L.push('OWQ_BUNDLE="$HPC_BASE/_owq_calib_code"');
    var owqDir = (s.hpc_openwq_dir || '').replace(/\/+$/, '') || '/path/to/openwq';
    L.push('# OWQ_REPO = your cloned openWQ (fallback for the libs + source of the venv).');
    L.push('OWQ_REPO="' + owqDir + '"' + (s.hpc_openwq_dir ? '' : '   # <-- EDIT: your cloned openWQ'));
    L.push('if [ -d "$OWQ_BUNDLE/calibration_lib" ]; then');
    L.push('  export OWQ_CALIB_LIB_DIR="$OWQ_BUNDLE"   # shipped, version-locked to the configs');
    L.push('else');
    L.push('  echo "NOTE (non-fatal): version-locked bundle $OWQ_BUNDLE/calibration_lib not found - using the cloned openWQ at $OWQ_REPO instead (it may be STALE vs these configs).  To ship the bundle, re-run the copy/deploy step (step 3.3)." >&2');
    L.push('  for _c in "$OWQ_REPO/supporting_scripts/3_Calibration" "$OWQ_REPO/openwq/supporting_scripts/3_Calibration"; do');
    L.push('    [ -d "$_c/calibration_lib" ] && export OWQ_CALIB_LIB_DIR="$_c" && break');
    L.push('  done');
    L.push('fi');
    L.push(': "${OWQ_CALIB_LIB_DIR:?calibration_lib not found in $OWQ_BUNDLE or under $OWQ_REPO - run step 3.3 (copy), or check the openWQ clone path}"');
    L.push('# config_support_lib (Gen_Input_Driver) for the model-config templates.');
    L.push('if [ -d "$OWQ_BUNDLE/config_support_lib" ]; then');
    L.push('  export PYTHONPATH="$OWQ_BUNDLE/config_support_lib${PYTHONPATH:+:$PYTHONPATH}"');
    L.push('else');
    L.push('  for _m in "$OWQ_REPO/supporting_scripts/1_Model_Config/config_support_lib" "$OWQ_REPO/openwq/supporting_scripts/1_Model_Config/config_support_lib"; do');
    L.push('    [ -d "$_m" ] && export PYTHONPATH="$_m${PYTHONPATH:+:$PYTHONPATH}" && break');
    L.push('  done');
    L.push('fi');
    L.push('# hdf5_support_lib = spatial_matching (obs<->reach matching at pre-flight) + the');
    L.push('# H5 reader the objective metric uses.  calibration_driver + the obs-prep both');
    L.push('# honor OPENWQ_H5_SUPPORT_LIB, so this makes obs matching + scoring hermetic.');
    L.push('if [ -d "$OWQ_BUNDLE/hdf5_support_lib" ]; then');
    L.push('  export OPENWQ_H5_SUPPORT_LIB="$OWQ_BUNDLE/hdf5_support_lib"');
    L.push('else');
    L.push('  for _h in "$OWQ_REPO/supporting_scripts/2_Read_Outputs/hdf5_support_lib" "$OWQ_REPO/openwq/supporting_scripts/2_Read_Outputs/hdf5_support_lib"; do');
    L.push('    [ -d "$_h" ] && export OPENWQ_H5_SUPPORT_LIB="$_h" && break');
    L.push('  done');
    L.push('fi');
    L.push('');
    var _native = (s.container_runtime === 'native');
    if (_native) {
      // LISFLOOD-openWQ (runtime "native"): every evaluation replays the
      // recorded LISFLOOD fluxes through openwq_py; no binary, no .sif.
      var _lfDir = (s.hpc_lisflood_dir || '').replace(/\/+$/, '');
      L.push('# LISFLOOD-openWQ fork cloned on the HPC, with openwq_py built in');
      L.push('# src/lisflood/openwq (the replay runs from there; the model config reads');
      L.push('# the openWQ templates from LISFLOOD_OPENWQ_DIR).');
      L.push('export LISFLOOD_OPENWQ_REPO="' + (_lfDir || '/path/to/lisflood-openwq') + '"'
             + (_lfDir ? '' : '   # <-- EDIT: your clone of the fork'));
      L.push('export LISFLOOD_OPENWQ_DIR="$LISFLOOD_OPENWQ_REPO/src/lisflood/openwq"');
      L.push('# one thread per replay: the parallel runs are the parallelism');
      L.push('export OMP_NUM_THREADS=1');
      L.push('');
    } else {
    L.push('# Model binary you compiled ON the HPC (the .sif is dependency-only).');
    var _exe = (s.hpc_exe || '').trim();
    if (_exe)
      L.push('export OWQ_EXEC_PATH="' + _exe + '"');
    else
      L.push('export OWQ_EXEC_PATH="/path/to/your/bin/<model>_openwq_Release"   # <-- EDIT: your HPC-compiled binary');
    if (s.sif_hpc) {
      L.push('# Apptainer image for the model container.  model_runner falls back to');
      L.push('# this (and to an HPC_BASE identity bind) when container_runtime=apptainer');
      L.push('# and the run script left apptainer_sif_path / apptainer_bind_path unset.');
      L.push('export OWQ_APPTAINER_SIF="' + s.sif_hpc + '"');
    }
    L.push('');
    L.push('# ── Host libraries the binary links at RUNTIME ───────────────────────');
    L.push('# A host-compiled binary needs host .so files (e.g. libsumma.so,');
    L.push('# libPhreeqcRM.so) that are NOT inside the .sif.  Best practice is to');
    L.push('# build with -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON (the binary then finds');
    L.push('# its own libs) and keep the build UNDER $HPC_BASE so those dirs are');
    L.push('# visible inside the container.  As a safety net the job also auto-finds');
    L.push('# the lib dirs next to the executable; model_runner binds them into the');
    L.push('# .sif.  (Override by exporting OWQ_HOST_LIBS before submitting.)');
    L.push('export OWQ_HOST_LIBS="${OWQ_HOST_LIBS:-}"');
    L.push('if [ -z "$OWQ_HOST_LIBS" ] && [ -n "$OWQ_EXEC_PATH" ] && [ -e "$OWQ_EXEC_PATH" ]; then');
    L.push('  # Auto-discover the .so dirs by searching near the compiled executable');
    L.push('  # (bounded depth).  Duplicate dirs on the path are harmless.');
    L.push('  _owq_exe_dir="$(cd "$(dirname "$OWQ_EXEC_PATH")" && pwd)"');
    L.push('  _owq_libset="$_owq_exe_dir"');
    L.push('  for _so in libsumma.so libPhreeqcRM.so libopenwq.so; do');
    L.push('    _hit="$(find "$_owq_exe_dir/.." -maxdepth 5 -name "$_so" -print -quit 2>/dev/null)"');
    L.push('    [ -n "$_hit" ] && _owq_libset="$_owq_libset:$(cd "$(dirname "$_hit")" && pwd)"');
    L.push('  done');
    L.push('  export OWQ_HOST_LIBS="$_owq_libset"');
    L.push('  echo "[sbatch] auto-discovered OWQ_HOST_LIBS=$OWQ_HOST_LIBS"');
    L.push('fi');
    L.push('if [ -n "$OWQ_HOST_LIBS" ]; then');
    L.push('  export LD_LIBRARY_PATH="$OWQ_HOST_LIBS${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"');
    L.push('  # Mirror into the container (Apptainer/Singularity native injection).');
    L.push('  export SINGULARITYENV_LD_LIBRARY_PATH="$LD_LIBRARY_PATH"');
    L.push('  export APPTAINERENV_LD_LIBRARY_PATH="$LD_LIBRARY_PATH"');
    L.push('fi');
    L.push('');
    }
    L.push('RUN="$HPC_BASE' + runLocal + '"');
    L.push('if [ ! -f "$RUN" ]; then');
    L.push('  echo "ERROR: calibration script not found at: $RUN" >&2');
    L.push('  echo "       HPC_BASE=$HPC_BASE is probably wrong.  Pass it explicitly, e.g.:" >&2');
    L.push('  echo "       sbatch --export=ALL,HPC_BASE=/scratch/YOUR_USER/openwq_cal ' + name + '" >&2');
    L.push('  exit 1');
    L.push('fi');
    L.push('cd "$(dirname "$RUN")"');
    L.push('# Use python3 if present, else fall back to python (conda envs provide both).');
    L.push('PY="$(command -v python3 || command -v python)"');
    L.push(': "${PY:?No python3/python on PATH - load a Python module or activate a conda env above (see the EDIT line near the top)}"');
    L.push('# Fail fast (and legibly) if the calibration Python deps are missing, so');
    L.push('# a broken env stops here with a one-line fix instead of crashing deep in');
    L.push('# the run (geopandas/fiona/SALib power the LULC maps + Morris/Sobol).');
    L.push('if ! "$PY" -c "import importlib.util as u,sys; sys.exit(0 if all(u.find_spec(m) for m in sys.argv[1:]) else 1)" geopandas fiona SALib 2>/dev/null; then');
    L.push('  echo "ERROR: $PY cannot import geopandas/fiona/SALib - your Python env is incomplete." >&2');
    L.push('  echo "       Build it from requirements.txt: run the ONE-TIME env setup (step 3.2 in the" >&2');
    L.push('  echo "       setup report) to create $HPC_BASE/calib_venv, which this job then activates." >&2');
    L.push('  echo "       (If you activate your own env in the Modules-to-load line, install the deps there.)" >&2');
    L.push('  exit 1');
    L.push('fi');
    if (_native) {
      L.push('# Python of the replay (must import openwq_py + numpy); default = this job\'s');
      var _rpy = (s.hpc_replay_python || '').trim();
      L.push('export OWQ_REPLAY_PY="' + (_rpy || '${OWQ_REPLAY_PY:-$PY}') + '"');
      L.push('if ! PYTHONPATH="$LISFLOOD_OPENWQ_DIR${PYTHONPATH:+:$PYTHONPATH}" "$OWQ_REPLAY_PY" -c "import numpy, openwq_py" 2>/dev/null; then');
      L.push('  echo "ERROR: $OWQ_REPLAY_PY cannot import openwq_py from $LISFLOOD_OPENWQ_DIR." >&2');
      L.push('  echo "       Build it there (cmake -DHOST_MODEL_TARGET=python_openwq ...) with this Python," >&2');
      L.push('  echo "       or set \'Python with openwq_py on the HPC\' in the setup report." >&2');
      L.push('  exit 1');
      L.push('fi');
    }
    L.push('# First submission runs fresh (--clean).  To continue after the wall-time');
    L.push('# limit, resubmit the same file with OWQ_RUN_MODE=--resume, e.g.:');
    L.push('#   sbatch --export=ALL,HPC_BASE="$HPC_BASE",OWQ_RUN_MODE=--resume ' + name);
    L.push('RUN_MODE="${OWQ_RUN_MODE:---clean}"');
    // Code record: one entry per job in owq_code_version.json next to each run
    // script - the git state of the clone that generated the configs (baked at
    // report time), the HPC repos, the openWQ build, the shipped calibration
    // code (md5 per file), the Python packages and the config files.
    L.push('# ── Code record (owq_code_version.json next to each run script, one entry per job) ──');
    L.push("export OWQ_CODE_GENERATED='" + JSON.stringify((HPC && HPC.code_versions) || {}).split("'").join("") + "'");
    L.push('owq_code_version() {   # $1 = run script');
    // OWQ_BUNDLE / OWQ_REPO are plain shell variables above: hand them over explicitly
    L.push('  OWQ_BUNDLE="${OWQ_BUNDLE:-}" OWQ_REPO="${OWQ_REPO:-}" "$PY" - "$1" "$RUN_MODE" <<\'PYVER\' || echo "WARNING: code record not written for $1" >&2');
    L.push('import hashlib, json, os, subprocess, sys, datetime, platform, glob');
    L.push('run = os.path.abspath(sys.argv[1]); d = os.path.dirname(run); E = os.environ');
    L.push('def md5(p):');
    L.push('    try:');
    L.push('        h = hashlib.md5()');
    L.push('        with open(p, "rb") as f:');
    L.push('            for blk in iter(lambda: f.read(1 << 22), b""): h.update(blk)');
    L.push('        return h.hexdigest()');
    L.push('    except Exception: return None');
    L.push('def sh(a):');
    L.push('    try: return subprocess.run(a, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True).stdout');
    L.push('    except Exception: return ""');
    L.push('def git(p):');
    L.push('    if not p: return None');
    L.push('    p = p if os.path.isdir(p) else os.path.dirname(p)');
    L.push('    if not p or not os.path.isdir(p): return None');
    L.push('    top = sh(["git", "-C", p, "rev-parse", "--show-toplevel"]).strip()');
    L.push('    if not top: return {"path": p, "git": False}');
    L.push('    st = [x[3:] for x in sh(["git", "-C", top, "status", "--porcelain", "--untracked-files=no"]).splitlines() if x.strip()]');
    L.push('    return {"path": top, "commit": sh(["git", "-C", top, "rev-parse", "HEAD"]).strip(), "dirty": bool(st), "dirty_files": st[:50]}');
    L.push('def tree(p):');
    L.push('    out = {}');
    L.push('    if p and os.path.isdir(p):');
    L.push('        for f in sorted(glob.glob(os.path.join(p, "**", "*.py"), recursive=True)):');
    L.push('            if "__pycache__" not in f: out[os.path.relpath(f, p)] = md5(f)');
    L.push('    return out');
    L.push('mc = ""');
    L.push('try:');
    L.push('    for line in open(run):');
    L.push('        if line.startswith("model_config_path"):');
    L.push('            mc = line.split("=", 1)[1].split("#")[0].strip().strip(chr(34)).strip(chr(39)); break');
    L.push('except Exception: pass');
    L.push('csl = next((x for x in E.get("PYTHONPATH", "").split(os.pathsep) if x.rstrip("/").endswith("config_support_lib")), "")');
    L.push('libs = {"calibration_lib": E.get("OWQ_CALIB_LIB_DIR", ""), "config_support_lib": csl, "hdf5_support_lib": E.get("OPENWQ_H5_SUPPORT_LIB", "")}');
    L.push('code = {k: {"path": v, "files": tree(v)} for k, v in libs.items()}');
    L.push('for v in code.values():');
    L.push('    v["md5_all_files"] = hashlib.md5("".join(k + str(x) for k, x in sorted(v["files"].items())).encode()).hexdigest() if v["files"] else None');
    L.push('ld = E.get("LISFLOOD_OPENWQ_DIR", ""); build = {}');
    L.push('for p in (glob.glob(os.path.join(ld, "openwq_py*.so")) if ld else []): build[p] = md5(p)');
    L.push('exe = E.get("OWQ_EXEC_PATH", "")');
    L.push('if exe and os.path.isfile(exe): build[exe] = md5(exe)');
    L.push('sif = E.get("OWQ_APPTAINER_SIF", "")');
    L.push('if sif and os.path.isfile(sif): build[sif] = md5(sif)');
    L.push('repos, seen = [], set()');
    L.push('for p in (E.get("LISFLOOD_OPENWQ_REPO"), os.path.join(ld, "openwq") if ld else None, E.get("OWQ_REPO"), exe, libs["calibration_lib"]):');
    L.push('    r = git(p)');
    L.push('    if r and r.get("path") not in seen: seen.add(r.get("path")); repos.append(r)');
    L.push('pf = sh([E.get("OWQ_REPLAY_PY") or sys.executable, "-m", "pip", "freeze"])');
    L.push('cmd = ""');
    L.push('for w in sh(["scontrol", "show", "job", str(E.get("SLURM_JOB_ID", ""))]).split():');
    L.push('    if w.startswith("Command="): cmd = w[8:]');
    L.push('try: gen = json.loads(E.get("OWQ_CODE_GENERATED") or "{}")');
    L.push('except Exception: gen = {}');
    L.push('rec = {"job_id": E.get("SLURM_JOB_ID"), "started_utc": datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),');
    L.push('       "host": platform.node(), "hpc_base": E.get("HPC_BASE"), "run_mode": sys.argv[2] if len(sys.argv) > 2 else "",');
    L.push('       "generated_from": gen, "repos": repos, "openwq_build_md5": build, "calibration_code": code,');
    L.push('       "python": sys.version.split()[0], "pip_freeze_md5": hashlib.md5(pf.encode()).hexdigest(), "pip_freeze": pf.splitlines(),');
    L.push('       "config_files_md5": {p: md5(p) for p in (run, mc, cmd) if p and os.path.isfile(p)}}');
    L.push('out = os.path.join(d, "owq_code_version.json")');
    L.push('try: hist = json.load(open(out))');
    L.push('except Exception: hist = []');
    L.push('if not isinstance(hist, list): hist = [hist]');
    L.push('hist.append(rec)');
    L.push('with open(out, "w") as f: json.dump(hist, f, indent=1)');
    L.push('print("code record:", out, [(r.get("path"), (r.get("commit") or "no git")[:10], "DIRTY" if r.get("dirty") else "clean") for r in repos],');
    L.push('      {k: len(v["files"]) for k, v in code.items()})');
    L.push('PYVER');
    L.push('}');
    // exit code 75 of a run script = stopped before the job's time limit (not finished)
    var _chainN = parseInt(s.chain_jobs || 0) || 0;
    if (_chainN > 0) {
      var _sbSelf = '$HPC_BASE' + ((HPC && HPC.sbatch_local)
                     ? _owqRelToRoot(HPC.sbatch_local)
                     : ('/' + ((HPC && HPC.sbatch_name) || 'calibration.sbatch')));
      L.push('# ── Automatic follow-up jobs (at most ' + _chainN + ' in all) ──────────────────────');
      L.push('# When this job ends before the calibration is finished (a run script exits');
      L.push('# 75 = stopped before the time limit, or the limit is 30 min away), ONE');
      L.push('# follow-up job is submitted with --resume; it starts when this one ends.');
      L.push('# A calibration that FAILED is never resubmitted.');
      L.push('SBATCH_SELF="${OWQ_SBATCH_SELF:-' + _sbSelf + '}"');
      L.push('CHAIN_LEFT="${OWQ_CHAIN_LEFT:-' + _chainN + '}"');
      L.push('FOLLOW_UP=""');
      L.push('resubmit() {');
      L.push('  [ -n "$FOLLOW_UP" ] && return 0');
      L.push('  if [ "$CHAIN_LEFT" -le 0 ]; then echo "[chain] no follow-up job left - resubmit by hand with OWQ_RUN_MODE=--resume"; return 0; fi');
      L.push('  FOLLOW_UP=$(sbatch --parsable --dependency=afterany:$SLURM_JOB_ID --export=ALL,HPC_BASE="$HPC_BASE",OWQ_RUN_MODE=--resume,OWQ_CHAIN_LEFT=$((CHAIN_LEFT-1)),OWQ_SBATCH_SELF="$SBATCH_SELF" "$SBATCH_SELF") \\');
      L.push('    && echo "[chain] follow-up job $FOLLOW_UP submitted (--resume; $((CHAIN_LEFT-1)) more allowed)" \\');
      L.push('    || { FOLLOW_UP=""; echo "[chain] follow-up submission FAILED" >&2; }');
      L.push('  return 0');
      L.push('}');
      L.push('trap \'echo "[chain] 30 min to the time limit"; resubmit\' USR1');
    }
    L.push('waitpid() {   # wait for one run (also across a trapped signal); exit code -> WRC');
    L.push('  while :; do');
    L.push('    wait "$1" && WRC=0 || WRC=$?');
    L.push('    if [ "$WRC" -gt 128 ] && kill -0 "$1" 2>/dev/null; then continue; fi');
    L.push('    break');
    L.push('  done');
    L.push('}');
    var _pack = (s.submit_mode === 'pack')
      ? (s.sibling_runs || '').split(/\r?\n/).map(function(x){ return x.trim(); })
          .filter(function(x){ return x; })
      : [];
    if (_pack.length) {
      L.push('# PACK: this calibration and the ones below run side by side on this node.');
      L.push('# Each line: run script | parallel runs while the whole pack runs | the most');
      L.push('# it may use once others have finished (memory). Without numbers a run uses');
      L.push('# the "Parallel model runs" of its own run script. On --resume, calibrations');
      L.push('# that finished (CALIBRATION_COMPLETE.txt) are not started again and their');
      L.push('# cores go to the others in proportion to their numbers. Each log is');
      L.push('# calibration_run.log next to its run script.');
      L.push('NCORES="${SLURM_CPUS_ON_NODE:-$(nproc)}"');
      L.push('ENTRIES=(');
      L.push('  "$RUN|' + (s.n_parallel || 1) + '|' + (s.pack_own_max || s.n_parallel || 1) + '"');
      _pack.forEach(function(p){
        var parts = p.split(/\s+/);
        var r = _toHpcRel(parts[0]);
        var pth = (r.charAt(0) === '/') ? r : ('$HPC_BASE/' + r);
        var w = (parts.length > 1 && parseInt(parts[1]) > 0) ? parseInt(parts[1]) : '';
        var m = (parts.length > 2 && parseInt(parts[2]) > 0) ? parseInt(parts[2]) : '';
        L.push('  "' + pth + '|' + w + '|' + m + '"');
      });
      L.push(')');
      L.push('ACTIVE=(); SUMW=0');
      L.push('for e in "${ENTRIES[@]}"; do');
      L.push('  IFS="|" read -r r w m <<< "$e"');
      L.push('  if [ ! -f "$r" ]; then echo "SKIP (not on the HPC - deploy it with steps 3.3+3.4 of its own report): $r" >&2; continue; fi');
      L.push('  if [ "$RUN_MODE" = "--resume" ] && [ -f "$(dirname "$r")/CALIBRATION_COMPLETE.txt" ]; then echo "complete, not started again: $r"; continue; fi');
      L.push('  ACTIVE+=("$e"); [ -n "$w" ] && SUMW=$((SUMW + w))');
      L.push('done');
      L.push('if [ ${#ACTIVE[@]} -eq 0 ]; then echo "Every calibration of this pack is complete"; exit 0; fi');
      L.push('pids=()');
      L.push('for e in "${ACTIVE[@]}"; do');
      L.push('  IFS="|" read -r r w m <<< "$e"');
      L.push('  n=""');
      L.push('  if [ -n "$w" ] && [ "$SUMW" -gt 0 ]; then');
      L.push('    n=$(( w * NCORES / SUMW )); [ -n "$m" ] && [ "$n" -gt "$m" ] && n=$m; [ "$n" -lt 1 ] && n=1');
      L.push('  fi');
      L.push('  owq_code_version "$r"');
      L.push('  ( cd "$(dirname "$r")" && OWQ_N_PARALLEL="$n" "$PY" "$(basename "$r")" $RUN_MODE ) > "$(dirname "$r")/calibration_run.log" 2>&1 &');
      L.push('  pids+=($!); echo "started $r (pid $!, parallel runs ${n:-as in its run script})"');
      L.push('done');
    } else {
      L.push('owq_code_version "$RUN"');
      L.push('"$PY" "$(basename "$RUN")" $RUN_MODE &');
      L.push('pids=($!)');
    }
    L.push('crash=0; stopped=0');
    L.push('for p in "${pids[@]}"; do');
    L.push('  waitpid "$p"');
    L.push('  case "$WRC" in 0) ;; 75) stopped=1 ;; *) crash=1; echo "run (pid $p) ended with exit code $WRC" >&2 ;; esac');
    L.push('done');
    if (_chainN > 0) {
      L.push('if [ "$crash" = 1 ]; then');
      L.push('  echo "A calibration FAILED - no follow-up job (see its log)" >&2');
      L.push('  [ -n "$FOLLOW_UP" ] && scancel "$FOLLOW_UP" && echo "[chain] follow-up job $FOLLOW_UP cancelled"');
      L.push('  exit 1');
      L.push('fi');
      L.push('if [ "$stopped" = 1 ]; then');
      L.push('  echo "Stopped before the time limit - continuing in a follow-up job (--resume)"');
      L.push('  resubmit');
      L.push('  [ -n "$FOLLOW_UP" ] && exit 0');
      L.push('  exit 75');
      L.push('fi');
      L.push('[ -n "$FOLLOW_UP" ] && scancel "$FOLLOW_UP" && echo "[chain] everything finished: follow-up job $FOLLOW_UP cancelled"');
      L.push('echo "Calibration(s) of this job complete"');
      L.push('exit 0');
    } else {
      L.push('[ "$crash" = 1 ] && exit 1');
      L.push('if [ "$stopped" = 1 ]; then echo "Stopped before the time limit - resubmit with OWQ_RUN_MODE=--resume"; exit 75; fi');
      L.push('exit 0');
    }
    L.push('');
    return L.join('\n');
  }
  function updateSbatch(state) {
    var pre = document.getElementById('sbatchPreview');
    if (!pre) return;            // Execution tab not present
    var s = state || collectFormState();
    pre.textContent = buildSbatch(s);
    var nm = document.getElementById('sbatchName');
    if (nm) nm.textContent = '\u2014 ' + sbatchName();
  }

  // Save the sbatch to disk (Save-As dialog when available).  Deliberately
  // a SAVE (not Copy): it's a file the copy snippet then rsyncs to the HPC.
  window.downloadSbatch = function() {
    var s = collectFormState();
    var text = buildSbatch(s);
    var blob = new Blob([text], {type: 'text/x-sh'});
    var btn = document.getElementById('saveSbatchBtn');
    var sugName = sbatchName();
    function onSaved() {
      if (btn) {
        btn.textContent = '\u2713 Saved!';
        setTimeout(function(){ btn.textContent = 'Save .sbatch'; }, 2000);
      }
    }
    if (window.showSaveFilePicker) {
      window.showSaveFilePicker({
        suggestedName: sugName,
        id: 'owqCalibSave',            // shared dir memory with the run-script save
        startIn: window._owqSaveHandle || 'documents',  // reopen the last-used folder
        types: [{description: 'SLURM job file',
                 accept: {'text/x-sh': ['.sbatch', '.sh']}}],
      }).then(function(handle) {
        window._owqSaveHandle = handle;   // remember this folder for the next save
        return handle.createWritable().then(function(writable) {
          return writable.write(blob).then(function() { return writable.close(); });
        });
      }).then(onSaved).catch(function(err) {
        if (err.name !== 'AbortError') console.error(err);
      });
    } else {
      var url = URL.createObjectURL(blob);
      var a = document.createElement('a');
      a.href = url; a.download = sugName;
      document.body.appendChild(a); a.click(); document.body.removeChild(a);
      URL.revokeObjectURL(url);
      onSaved();
    }
  };

  // ── Submit-all wrapper (Execution tab, "Aggregate" mode) ───────────────
  // Helper used by step 3.5's submit loop: map a path to a CLEAN
  // $HPC_BASE-relative form (no leading
  // slash) when the file is under the common local root; otherwise the path as
  // typed (a true HPC-absolute path, or one already relative to $HPC_BASE).
  // submit() prepends $HPC_BASE only to non-absolute (relative) paths, so the
  // relative ones must NOT start with "/" (unlike _owqRelToRoot's output).
  function _toHpcRel(p) {
    var r = (HPC && HPC.common_root) || '';
    if (r && p && p.indexOf(r) === 0) return p.slice(r.length).replace(/^\/+/, '');
    return p;
  }
  function updateSubmitAll(state) {
    var s = state || collectFormState();
    var agg = (s.submit_mode === 'aggregate');
    var els = document.querySelectorAll('.owq-agg-only'), i;
    for (i = 0; i < els.length; i++) els[i].style.display = agg ? '' : 'none';
    els = document.querySelectorAll('.owq-single-only');
    for (i = 0; i < els.length; i++) els[i].style.display = agg ? 'none' : '';
    var box = document.getElementById('submitAllBox');
    if (box) box.style.display = agg ? 'block' : 'none';
    var pbox = document.getElementById('packBox');
    if (pbox) pbox.style.display = (s.submit_mode === 'pack') ? 'block' : 'none';
    if (typeof updateSbatch === 'function') updateSbatch(s);   // the pack lines live in the .sbatch
    // Step 3.5 (Run-on-HPC) adapts to the mode: single job vs submit-all loop.
    var sumEl = document.getElementById('hpcSubmitSummary');
    if (sumEl) sumEl.textContent = agg
      ? '3.5 — Submit ALL the selected jobs at once (aggregate)'
      : '3.5 — Submit the SLURM job';
    var sub = document.getElementById('hpcRunSubmit');
    if (sub) sub.textContent = buildHpcSubmit(s);
  }
  window.updateSubmitAll = updateSubmitAll;
  // (submit-all is generated entirely in step 3.5; there is no separate
  //  downloadable submit_all.sh wrapper any more.)

  // ── HPC copy & run blocks (Run-on-HPC section) ─────────────────────────
  // Three independently-pasteable blocks, each pre-filled from the
  // Execution-tab HPC fields + the paths baked into HPC.  Each block restates
  // the HPC_USER/HOST/BASE vars so it works on its own (a fresh terminal),
  // and they run in order: (a) copy, (b) re-point paths, (c) submit.
  function _hpcVars(s) {
    return [
      // zsh (macOS default) does NOT treat '#' as a comment when you paste into
      // an interactive shell, so the comment lines below would error.  This line
      // enables it; in bash/sh `setopt` does not exist, so it is a silent no-op.
      'setopt interactive_comments 2>/dev/null || true',
      'HPC_USER=' + (s.hpc_user || 'your_username'),
      'HPC_HOST=' + (s.hpc_host || 'hpc.your-institution.edu'),
      'HPC_BASE=' + (s.hpc_base || '/scratch/$USER/openwq_cal'),
    ];
  }
  // Parent directory of a path (no trailing slash, never returns "").
  function _owqDirOf(p) {
    var q = (p || '').replace(/\/+$/, '');
    var i = q.lastIndexOf('/');
    return i > 0 ? q.slice(0, i) : q;
  }
  function buildHpcEnv(s) {
    var L = _hpcVars(s);
    var owqDir = (s.hpc_openwq_dir || '').replace(/\/+$/, '') || '/path/to/openwq';
    L.push('OWQ_REPO="' + owqDir + '"' + (s.hpc_openwq_dir ? '' : '   # <-- EDIT: your cloned openWQ'));
    L.push('');
    L.push('# 0. ONE-TIME build of the calibration Python env from requirements.txt.');
    L.push('#    Run it on the HPC login node, or from your laptop - it auto-detects.');
    L.push('#    See the report note above for details.');
    L.push('if command -v sbatch >/dev/null 2>&1; then');
    L.push('  owq_login() { HPC_BASE="$HPC_BASE" OWQ_REPO="$OWQ_REPO" bash -l; }');
    L.push('else');
    L.push('  owq_login() { ssh "$HPC_USER@$HPC_HOST" "HPC_BASE=\'$HPC_BASE\' OWQ_REPO=\'$OWQ_REPO\' bash -l -s"; }');
    L.push('fi');
    L.push('owq_login <<\'EOF\'');
    L.push('set -eo pipefail');   // NOT -u: conda/geotiff activation scripts reference unbound vars (e.g. GEOTIFF_CSV)
    L.push('# Remove any stale venv FIRST.  If the modules line below activates an old');
    L.push('# venv (e.g. one built earlier with python 3.6), its python would shadow the');
    L.push('# module python and the version guard would wrongly see the old version.');
    L.push('rm -rf "$HPC_BASE/calib_venv"');
    if (s.slurm_modules) {
      L.push('# Same modules as your job (the Execution-tab "Modules to load") - so the');
      L.push('# venv is built with the SAME python the job uses.  Run tolerantly: the venv');
      L.push('# it activates was just removed above, so that part no-ops here; this block');
      L.push('# rebuilds + activates it below.');
      L.push('set +e');
      L.push(s.slurm_modules);
      L.push('set -e');
    } else {
      L.push('module load python 2>/dev/null || true   # get a python3 (rename via: module avail python)');
    }
    L.push('# These deps need Python >= 3.8.  HPC DEFAULT python modules are often old');
    L.push('# (e.g. 3.6, where the mirror only offers numpy<=1.19 and the install fails).');
    L.push('# Abort early with guidance rather than build a broken venv.');
    L.push('PYV="$(python3 -c \'import sys;print("%d.%d"%sys.version_info[:2])\' 2>/dev/null || echo none)"');
    L.push('echo "Using python3 = $PYV"');
    L.push('case "$PYV" in');
    L.push('  none|2.*|3.[0-7]) echo "ERROR: python $PYV is too old (need >=3.8). Run \'module avail python\', then load a newer one (e.g. python/3.11) and re-run." >&2; exit 1 ;;');
    L.push('esac');
    L.push('# requirements.txt sits one level above 3_Calibration (repo OR its parent).');
    L.push('for _s in "$OWQ_REPO/supporting_scripts" "$OWQ_REPO/openwq/supporting_scripts"; do');
    L.push('  [ -f "$_s/requirements.txt" ] && REQ="$_s/requirements.txt" && break');
    L.push('done');
    L.push(': "${REQ:?requirements.txt not found under $OWQ_REPO - check the openWQ clone path}"');
    L.push('python3 -m venv --clear "$HPC_BASE/calib_venv"   # --clear: rebuild cleanly on re-run');
    L.push('source "$HPC_BASE/calib_venv/bin/activate"');
    L.push('python -m pip install --upgrade pip');
    L.push('python -m pip install -r "$REQ"');
    L.push('echo');
    if (s.slurm_modules) {
      L.push('echo "Env ready: $HPC_BASE/calib_venv built.  Your job already activates it"');
      L.push('echo "via the configured Modules-to-load field - nothing else to set."');
    } else {
      L.push('echo "Env ready.  Set the Modules-to-load field (Execution tab) to e.g.:"');
      L.push('echo "  module load <your python module> && source $HPC_BASE/calib_venv/bin/activate"');
    }
    L.push('');
    L.push('# ── ALTERNATIVE (conda-forge) - copy/uncomment ONLY if the pip install above');
    L.push('#    fails: e.g. the geospatial wheels (geopandas/fiona/rasterio/pyproj) will');
    L.push('#    not build, or the mirror has no numpy for your python.  conda brings its');
    L.push('#    own python + compiled/geo deps, so it sidesteps both.  Needs conda or');
    L.push('#    mamba on PATH (module load it, or source your miniconda).  Package');
    L.push('#    renames vs requirements.txt: netCDF4 -> netcdf4, SALib -> salib.');
    L.push('#  conda create -y -p "$HPC_BASE/calib_env" -c conda-forge python=3.11 numpy pandas scipy xarray h5py netcdf4 imageio geopandas shapely fiona pyproj rasterio pyogrio contextily matplotlib tqdm requests salib jsonschema');
    L.push('#    then set Modules-to-load to (adjust the conda.sh path for your install):');
    L.push('#  module load apptainer && source ~/miniconda3/etc/profile.d/conda.sh && conda activate "$HPC_BASE/calib_env"');
    L.push('EOF');
    return L.join('\n');
  }
  function buildHpcCopy(s) {
    var roots = (HPC && HPC.src_roots) || [];
    var L = _hpcVars(s);
    L.push('SIF_HPC=' + (s.sif_hpc || '$HPC_BASE/openwq.sif'));
    L.push('');
    L.push('# The openwq .sif is NOT uploaded - build it ONCE on the HPC itself,');
    L.push('# so its CPU architecture matches the compute nodes, e.g.:');
    L.push('#   ssh "$HPC_USER@$HPC_HOST"');
    L.push('#   mkdir -p "$(dirname "$SIF_HPC")" && cd "$(dirname "$SIF_HPC")"');
    L.push('#   apptainer build "$SIF_HPC" <openwq>/containers/openwq_apptainer.def');
    L.push('#   # on clusters that ship Singularity instead: swap "apptainer" -> "singularity"');
    L.push('');
    L.push('# Copy your model config + inputs to the HPC, plus a version-locked copy of');
    L.push('# the calibration_lib + config_support_lib that BUILT these configs (shipped to');
    L.push('# $HPC_BASE/_owq_calib_code below), so the run never depends on the git state of');
    L.push('# a separately-cloned openWQ; see the OWQ_BUNDLE/OWQ_CALIB_LIB_DIR in the .sbatch.');
    L.push('# Each tree is dropped straight into $HPC_BASE/<project>/... : only the');
    L.push('# path BELOW your project root is kept, never the local machine prefix.');
    L.push('# -L dereferences any input symlinks to real files.  eval_*/results +');
    L.push('# old HDF5 + __pycache__ are skipped.');
    // Shared rsync filter lines, applied to every source.  None are "/"-anchored,
    // so they match at any depth regardless of which source tree is being copied.
    var FILT = [
      // Calibration leftovers + caches (regenerated on the HPC).
      "  --exclude '0_*_calibration/evaluations' \\",
      "  --exclude '0_*_calibration/results' \\",
      "  --exclude '0_*_calibration/checkpoints' \\",
      "  --exclude '0_*_calibration/logs' \\",
      "  --exclude '__pycache__' \\",
      "  --exclude '.DS_Store' \\",
      "  --exclude '.git' \\",
      // openWQ HDF5 output (regenerated every eval) — large, never an input.
      "  --exclude 'openwq_out' \\",
      "  --exclude '*.h5' \\",
      // mizuRoute history OUTPUT (run_*.h.<date>.nc) — regenerated on the HPC,
      // never an input. Excluding it also avoids rsync's 'failed verification
      // -- update discarded' abort when these files are still being written by
      // a live run during the copy.
      "  --exclude '*.h.*.nc' \\",
      // Compiled model binary: the HPC uses the one you built there (OWQ_EXEC_PATH),
      // so the local copy (often 100s of MB) is never run on the cluster.
      "  --exclude '*_openwq_Release' \\",
      "  --exclude '*_openwq_Debug' \\",
      // Per-eval runoff written during a previous calibration — mizuRoute routes
      // the BASELINE runoff (run_*_timestep.nc), never the per-eval copies.
      "  --exclude '*_eval_*' \\",
      // Build artefacts that sometimes sit in input trees.
      "  --exclude '*.o' \\",
      "  --exclude '*.mod' \\",
      // cascade stage folders of an earlier run (a run on the HPC re-creates them)
      "  --exclude '0_*_calibration/stage_*' \\",
    ];
    if (HPC && HPC.hostmodel === 'lisflood') {
      // LISFLOOD: the calibration replays lisflood/openwq_record only; LISFLOOD's own
      // map outputs and the observation sources' download cache are not needed.
      FILT.push("  --exclude 'lisflood/out' \\");
      FILT.push("  --exclude 'obs_cache' \\");
    }
    // Keep this run's host-model dirs (e.g. 0_SUMMA_OPENWQ + its calibration dir);
    // drop sibling setups for OTHER host models (e.g. 0_MIZUROUTE_OPENWQ).
    ((HPC && HPC.keep_dirs) || []).forEach(function(d){
      FILT.push("  --include '" + d + "/***' \\");
    });
    FILT.push("  --exclude '0_*_OPENWQ' \\");
    FILT.push("  --exclude '0_*_OPENWQ_calibration' \\");
    var _croot = (HPC && HPC.common_root) || '';
    var _clean = !!(HPC && HPC.remap_ok) && !!_croot;
    // Wrap the copy in a function so the "already exists" prompt can abort
    // cleanly (return) without killing an interactive shell.  Creates
    // $HPC_BASE when missing; asks before updating an existing one (rsync
    // overwrites changed files but never deletes extras).
    L.push('owq_copy() {');
    L.push('  if ssh "$HPC_USER@$HPC_HOST" "[ -d \\"$HPC_BASE\\" ]"; then');
    L.push('    printf \'%s\\n\' "WARNING: $HPC_BASE already exists on the HPC." > /dev/tty');
    L.push('    printf \'%s\' "Update/overwrite its contents (rsync; no files are deleted)? [y/N] " > /dev/tty');
    L.push('    read -r _owq_ans </dev/tty || _owq_ans=n');
    L.push('    case "$_owq_ans" in [Yy]*) echo "Updating $HPC_BASE ..." ;; *) echo "Aborted - nothing copied."; return 1 ;; esac');
    L.push('  else');
    L.push('    ssh "$HPC_USER@$HPC_HOST" "mkdir -p \\"$HPC_BASE\\"" && echo "Created $HPC_BASE on the HPC."');
    L.push('  fi');
    if (_clean) {
      // Group sources by the parent dir they share UNDER the common root, then
      // rsync each group (NO -R) straight into $HPC_BASE/<that-parent>/.  macOS
      // ships openrsync, which ignores the "/./" dot-anchor and would otherwise
      // recreate the whole local /Users/... path on the cluster - so we set the
      // destination explicitly and copy each source by its basename instead.
      var groups = {};      // relParent -> [src, ...]
      var order = [];
      roots.forEach(function(r){
        var rel = _owqRelToRoot(_owqDirOf(r));   // e.g. "/century_basins_tested" or ""
        if (!(rel in groups)) { groups[rel] = []; order.push(rel); }
        groups[rel].push(r);
      });
      order.forEach(function(rel){
        var dest = '$HPC_BASE' + rel;
        L.push('ssh "$HPC_USER@$HPC_HOST" "mkdir -p ' + dest + '"');
        L.push('rsync -avzL \\');
        FILT.forEach(function(f){ L.push(f); });
        groups[rel].forEach(function(src){ L.push('  "' + src + '" \\'); });
        L.push('  "$HPC_USER@$HPC_HOST:' + dest + '/"');
      });
    } else {
      // Fallback: no clean common root (inputs span drives).  Copy each tree by
      // its basename into $HPC_BASE and re-point the absolute paths by hand.
      L.push('ssh "$HPC_USER@$HPC_HOST" "mkdir -p $HPC_BASE"');
      L.push('rsync -avzL \\');
      FILT.forEach(function(f){ L.push(f); });
      roots.forEach(function(r){ L.push('  "' + r + '" \\'); });
      L.push('  "$HPC_USER@$HPC_HOST:$HPC_BASE/"');
    }
    // Version-lock: ship the EXACT calibration_lib + config_support_lib that BUILT
    // these configs into $HPC_BASE/_owq_calib_code, so the run uses Python matching
    // the configs - not whatever openWQ happens to be cloned on the cluster.
    // __pycache__/.pyc are excluded so no stale bytecode shadows the fresh source.
    var _calibSrc = (HPC && HPC.calib_lib_src) || '';
    var _cfgSrc   = (HPC && HPC.config_support_lib_src) || '';
    var _h5Src    = (HPC && HPC.h5_support_lib_src) || '';
    var _bundleSrcs = [_calibSrc, _cfgSrc, _h5Src].filter(function(_x){ return _x; });
    if (_bundleSrcs.length) {
      L.push('# Version-lock the Python: ship calibration_lib + config_support_lib +');
      L.push('# hdf5_support_lib into $HPC_BASE/_owq_calib_code in ONE rsync - so a single');
      L.push('# mistyped passphrase can never leave a PARTIAL bundle (which the .sbatch would');
      L.push('# otherwise silently fall back to a stale clone for).  __pycache__/.pyc excluded.');
      L.push('ssh "$HPC_USER@$HPC_HOST" "mkdir -p $HPC_BASE/_owq_calib_code"');
      L.push('rsync -avzL --exclude __pycache__ --exclude "*.pyc" --exclude .DS_Store --exclude .git \\');
      _bundleSrcs.forEach(function(_bs){ L.push('  "' + _bs + '" \\'); });
      L.push('  "$HPC_USER@$HPC_HOST:$HPC_BASE/_owq_calib_code/"');
      L.push('# Confirm the bundle is COMPLETE (must list all 3: calibration_lib config_support_lib hdf5_support_lib):');
      L.push('ssh "$HPC_USER@$HPC_HOST" "ls -1 $HPC_BASE/_owq_calib_code"');
    }
    L.push('}');
    L.push('owq_copy');
    return L.join('\n');
  }
  function buildHpcRemap(s) {
    var L = _hpcVars(s);
    L.push('SIF_HPC=' + (s.sif_hpc || '$HPC_BASE/openwq.sif'));
    L.push('');
    if (HPC && HPC.remap_ok) {
      L.push('# Re-point the absolute paths to their HPC copies (runs once).');
      L.push('# Run this on your LAPTOP or after logging into the HPC - it auto-detects:');
      L.push('# if sbatch is on PATH it edits the files here, else it ssh-es into the HPC.');
      L.push('if command -v sbatch >/dev/null 2>&1; then');
      L.push('  owq_sh() { HPC_BASE="$HPC_BASE" SIF_HPC="$SIF_HPC" bash; }');
      L.push('else');
      L.push('  owq_sh() { ssh "$HPC_USER@$HPC_HOST" "HPC_BASE=\'$HPC_BASE\' SIF_HPC=\'$SIF_HPC\' bash -s"; }');
      L.push('fi');
      L.push('owq_sh <<\'EOF\'');
      L.push('set -eo pipefail');   // NOT -u: conda/geotiff activation scripts reference unbound vars (e.g. GEOTIFF_CSV)
      var _nat = (s.container_runtime === 'native');
      var _xmlLoc = (_nat && HPC.lisflood_xml) ? HPC.lisflood_xml : '';
      var _files = '"$RUN" "$MC"' + (_xmlLoc ? ' "$XML"' : '');
      L.push('ROOT="' + (HPC.common_root || '') + '"');
      L.push('RUN="$HPC_BASE' + _owqRelToRoot(HPC.run_local || '') + '"');
      L.push('MC="$HPC_BASE' + _owqRelToRoot(HPC.mc_path || '') + '"');
      if (_xmlLoc) {
        L.push('# LISFLOOD settings XML: the calibration reads its OpenWQRecordDir (zone');
        L.push('# topology) and StepStart/StepEnd (model period).');
        L.push('XML="$HPC_BASE' + _owqRelToRoot(_xmlLoc) + '"');
      }
      L.push('# Fail loud if a file is missing (copy step not run, or a filename-');
      L.push('# CASE mismatch: Linux is case-sensitive, macOS is not).  Checking BEFORE');
      L.push('# sed keeps the edit atomic - a partial run would re-point some files and');
      L.push('# then wrongly report "Already re-pointed" on the next attempt.');
      L.push('for _f in ' + _files + '; do');
      L.push('  [ -f "$_f" ] || { echo "ERROR: not found on the HPC: $_f"; echo "       Run the copy step (3.3) first; if the file exists under a different name, check the filename CASE matches your local file exactly."; exit 1; }');
      L.push('done');
      var _bindVal = (HPC && HPC.container_prefix) ? ('$HPC_BASE:' + HPC.container_prefix) : '$HPC_BASE';
      L.push('# Idempotent + self-healing: re-point only while local $ROOT paths remain,');
      L.push('# so re-copying fresh inputs later just re-points them again (no stale flag).');
      L.push('if grep -qF "$ROOT" ' + _files + '; then');
      L.push('  # Re-point every baked-in local root ($ROOT) to its clean $HPC_BASE copy.');
      L.push('  sed -i "s#$ROOT#$HPC_BASE#g" ' + _files);
      if (!_nat) {
        L.push('  sed -i "s#^apptainer_sif_path = .*#apptainer_sif_path = \\"$SIF_HPC\\"#" "$RUN"');
        L.push('  sed -i "s#^apptainer_bind_path = .*#apptainer_bind_path = \\"' + _bindVal + '\\"#" "$RUN"');
        L.push('  sed -i "s#^container_runtime = .*#container_runtime = \\"apptainer\\"#" "$RUN"');
      }
      L.push('  echo "Re-pointed absolute paths to $HPC_BASE."');
      L.push('else');
      L.push('  echo "Already re-pointed - no $ROOT paths remain."');
      L.push('fi');
      if (_nat) {
        // the replay command's local Python + fork clone -> the variables the
        // .sbatch exports (OWQ_REPLAY_PY, LISFLOOD_OPENWQ_REPO); bash expands
        // them when each evaluation runs the command
        var _cm = String(s.command_template || '')
          .match(/&&\s*(\S+)\s+(\S*?)\/src\/lisflood\/openwq\/replay\.py/);
        if (_cm) {
          L.push('# Replay command: local Python + fork clone -> the job\'s OWQ_REPLAY_PY /');
          L.push('# LISFLOOD_OPENWQ_REPO (set in the .sbatch from the HPC fields).');
          L.push('LOCAL_PY="' + _cm[1] + '"');
          L.push('LOCAL_LF="' + _cm[2] + '"');
          // a LISFLOOD clone under $ROOT was already re-pointed by the root sed above
          // ($ROOT -> $HPC_BASE), so match that form too: otherwise the local Python
          // stays in the command and every evaluation fails on the HPC
          L.push('LF_HPC="${LOCAL_LF/#$ROOT/$HPC_BASE}"   # the same clone after the root re-point (clone under $ROOT)');
          L.push('for _lf in "$LOCAL_LF" "$LF_HPC"; do');
          L.push('  if grep -qF "$_lf/src/lisflood/openwq/replay.py" "$RUN"; then');
          L.push('    # (unquoted: the command sits inside a Python string; HPC paths have no spaces)');
          L.push('    sed -i "/^command_template = /s#&& $LOCAL_PY #\\&\\& \\$OWQ_REPLAY_PY #" "$RUN"');
          L.push('    sed -i "/^command_template = /s#$_lf/src/lisflood/openwq/replay.py#\\$LISFLOOD_OPENWQ_REPO/src/lisflood/openwq/replay.py#" "$RUN"');
          L.push('    echo "Replay command now uses \\$OWQ_REPLAY_PY and \\$LISFLOOD_OPENWQ_REPO."');
          L.push('  fi');
          L.push('done');
          L.push('if grep -qF "&& $LOCAL_PY " "$RUN"; then echo "ERROR: the replay command still runs the local Python $LOCAL_PY - re-point it by hand"; exit 1; fi');
        } else {
          L.push('# NOTE: could not read the replay command - check command_template in "$RUN".');
        }
        // start state of every evaluation (calibration config start_state ->
        // replay --state-in): shipped with the basin by the copy step
        if (/--state-in\s/.test(String(s.command_template || ''))) {
          L.push('# Start state of every evaluation (replay --state-in), re-pointed above:');
          L.push('STATE=$(grep -o -- \'--state-in [^ "]*\' "$RUN" | head -1 | cut -d" " -f2)');
          L.push('[ -f "$STATE" ] || { echo "ERROR: start state not found on the HPC: $STATE"; echo "       Keep start_state inside the basin folder and run the copy step (3.3)."; exit 1; }');
          L.push('echo "Start state of every evaluation: $STATE"');
        }
      }
      L.push('# Point the model config at the SHIPPED config_support_lib (step 3.3 copied it to');
      L.push('# $HPC_BASE/_owq_calib_code), so Gen_Input_Driver + the BGC/SI templates match');
      L.push('# the configs regardless of any cloned openWQ.  This ONE rewrite covers BOTH the');
      L.push('# sys.path import AND the template paths (all live under config_support_lib).');
      L.push('CFG_SRC="' + (HPC.config_support_lib_src || '') + '"');
      L.push('CFG_DST="$HPC_BASE/_owq_calib_code/config_support_lib"');
      // a clone under $ROOT was already re-pointed by the root sed ($ROOT -> $HPC_BASE):
      // match that form too, else the config keeps a path that does not exist on the HPC
      L.push('for _s in "$CFG_SRC" "${CFG_SRC/#$ROOT/$HPC_BASE}"; do');
      L.push('  if [ -n "$CFG_SRC" ] && [ -d "$CFG_DST" ] && grep -qF "$_s" "$MC" "$RUN" 2>/dev/null; then');
      L.push('    sed -i "s#$_s#$CFG_DST#g" "$MC" "$RUN"');
      L.push('    echo "Pointed model config at the shipped config_support_lib ($CFG_DST)."');
      L.push('  fi');
      L.push('done');
      L.push('# Fallback (only if the bundle was NOT shipped): re-point the baked openWQ-clone');
      L.push('# paths to a clone on the HPC instead.  Must run AFTER the CFG_SRC rewrite above');
      L.push('# so it never turns the config_support_lib path back into a (stale) clone path.');
      L.push('LOCAL_OWQ="' + (HPC.local_owq_clone || '') + '"');
      L.push('OWQ_REPO="' + (s.hpc_openwq_dir || '') + '"');
      L.push('HPC_OWQ=""');
      L.push('for _c in "$OWQ_REPO" "$OWQ_REPO/openwq"; do');
      L.push('  [ -d "$_c/supporting_scripts/1_Model_Config/config_support_lib" ] && HPC_OWQ="$_c" && break');
      L.push('done');
      L.push('for _s in "$LOCAL_OWQ" "${LOCAL_OWQ/#$ROOT/$HPC_BASE}"; do   # (clone under $ROOT: see above)');
      L.push('  if [ -n "$LOCAL_OWQ" ] && [ -n "$HPC_OWQ" ] && grep -qF "$_s" "$MC" "$RUN" 2>/dev/null; then');
      L.push('    sed -i "s#$_s#$HPC_OWQ#g" "$MC" "$RUN"');
      L.push('    echo "Re-pointed residual openWQ-clone paths to $HPC_OWQ (bundle not used)."');
      L.push('  fi');
      L.push('done');
      L.push('if [ ! -d "$CFG_DST" ] && [ -z "$HPC_OWQ" ]; then');
      L.push('  echo "WARN: neither the shipped bundle ($CFG_DST) nor a clone config_support_lib was found - the model config still points at local paths.  Re-run step 3.3 (copy), or set the openWQ clone path."');
      L.push('fi');
      L.push('EOF');
    } else {
      // Inputs span different drives -> no single common root to sed-replace.
      // The copy step landed each source tree at $HPC_BASE/<basename>; spell out
      // every old->new mapping so the by-hand edit is mechanical, not guesswork.
      function _base(p){ return String(p||'').replace(/[\/]+$/,'').split('/').pop(); }
      L.push('# NOTE: your inputs span different drives, so there is no single common');
      L.push('# root to re-point automatically. The copy step placed each source tree at');
      L.push('# $HPC_BASE/<its-folder-name>. Edit the absolute paths in your run script');
      L.push('# and model config by hand using exactly these mappings:');
      L.push('#');
      (HPC && HPC.src_roots ? HPC.src_roots : []).forEach(function(r){
        L.push('#   ' + r + '  ->  $HPC_BASE/' + _base(r));
      });
      if (HPC && HPC.run_local) L.push('#   (edit in: ' + HPC.run_local + ')');
      if (HPC && HPC.mc_path)   L.push('#   (edit in: ' + HPC.mc_path + ')');
      L.push('# Then in the run script set:  container_runtime = "apptainer",');
      L.push('#   apptainer_sif_path = "$SIF_HPC",  apptainer_bind_path = "'
              + ((HPC && HPC.container_prefix) ? ('$HPC_BASE:' + HPC.container_prefix)
                                               : '$HPC_BASE') + '".');
    }
    return L.join('\n');
  }
  function buildHpcSubmit(s) {
    var L = _hpcVars(s);
    L.push('');
    var _sbatchHpc = '$HPC_BASE' + ((HPC && HPC.sbatch_local)
                       ? _owqRelToRoot(HPC.sbatch_local)
                       : ('/' + ((HPC && HPC.sbatch_name) || 'calibration.sbatch')));
    var _agg = (s && s.submit_mode === 'aggregate');
    var _sibs = _agg ? (s.sibling_sbatches || '').split(/\r?\n/)
                        .map(function(x){ return x.trim(); }).filter(function(x){ return x; })
                     : [];
    if (!_agg) {
      L.push('# Submit the SLURM job (it was copied inside the work dir by step 3.3).');
      L.push('# Run this on your LAPTOP or after logging into the HPC - it auto-detects:');
      L.push('# if sbatch is on PATH it submits here, otherwise it ssh-es into the HPC.');
      L.push('SBATCH_FILE="' + _sbatchHpc + '"');
      L.push('if command -v sbatch >/dev/null 2>&1; then');
      L.push('  cd "$HPC_BASE" && sbatch --export=ALL,HPC_BASE="$HPC_BASE" "$SBATCH_FILE"');
      L.push('else');
      L.push('  ssh "$HPC_USER@$HPC_HOST" "cd $HPC_BASE && sbatch --export=ALL,HPC_BASE=$HPC_BASE $SBATCH_FILE"');
      L.push('fi');
      L.push('');
      L.push('# Monitor (on the HPC):  squeue -u $HPC_USER');
      L.push('#       (from laptop):   ssh "$HPC_USER@$HPC_HOST" "squeue -u $HPC_USER"');
      L.push('# When it finishes, fetch + view the results report in step 4 below.');
    } else {
      var _self = (HPC && HPC.sbatch_local) ? _toHpcRel(HPC.sbatch_local)
                  : ((HPC && HPC.sbatch_name) || 'calibration.sbatch');
      var _items = [_self];
      _sibs.forEach(function(p){ _items.push(_toHpcRel(p)); });
      L.push('# AGGREGATE submit: one INDEPENDENT SLURM job per calibration you listed');
      L.push('# (this one + the siblings) - each keeps its own wall-time + --resume.');
      L.push('# FIRST deploy EACH: run steps 3.3 (copy) + 3.4 (re-point) from THAT');
      L.push('# calibration\'s own setup report (every report copies its own inputs).');
      L.push('# Then run this ON the HPC login node (ssh "$HPC_USER@$HPC_HOST" first).');
      L.push('# Jobs not yet on the HPC are skipped with a note.');
      L.push('cd "$HPC_BASE" || exit 1');
      L.push('for f in ' + _items.map(function(it){ return '"' + it + '"'; }).join(' ') + '; do');
      L.push('  case "$f" in /*) ff="$f" ;; *) ff="$HPC_BASE/$f" ;; esac');
      L.push('  if [ ! -f "$ff" ]; then echo "SKIP (not on the HPC yet - deploy it with steps 3.3+3.4): $ff" >&2; continue; fi');
      L.push('  jid=$(sbatch --parsable --export=ALL,HPC_BASE="$HPC_BASE" "$ff") && echo "submitted $ff -> job $jid"');
      L.push('done');
      L.push('');
      L.push('# Monitor:  squeue -u $HPC_USER');
    }
    return L.join('\n');
  }
  // Step 3.6 (HPC): continue a run that is already on the cluster with the run
  // script + job script saved from this report (more evaluations, a final polish
  // added to a finished cascade, ...). Copies ONLY those two files, re-points
  // them with the step-3.4 block, and submits with --resume.
  function buildHpcContinue(s) {
    var L = _hpcVars(s);
    var _runLocal = (HPC && HPC.run_local) || '<your calibration _run.py>';
    var _sbLocal  = (HPC && HPC.sbatch_local) || '<your calibration .sbatch>';
    var _runHpc = '$HPC_BASE' + ((HPC && HPC.run_local) ? _owqRelToRoot(HPC.run_local) : '/<calibration>_run.py');
    var _sbHpc  = '$HPC_BASE' + ((HPC && HPC.sbatch_local) ? _owqRelToRoot(HPC.sbatch_local)
                                : ('/' + ((HPC && HPC.sbatch_name) || 'calibration.sbatch')));
    L.push('');
    L.push('# Continue a run that is ALREADY on the cluster with the run script and the job');
    L.push('# script saved from this report (more evaluations, a final polish stage added to a');
    L.push('# finished sub-basin cascade, a longer wall time ...).');
    L.push('# Unlike step 3.3 it copies ONLY those two files: the folder on the cluster keeps');
    L.push('# its evaluations, results and logs, and the two files it replaces are kept beside');
    L.push('# them as *.before_<date>. Run it on your LAPTOP, and only when NO job of this');
    L.push('# calibration is running or queued (two jobs must never share one folder).');
    L.push('RUN_LOCAL="' + _runLocal + '"');
    L.push('SBATCH_LOCAL="' + _sbLocal + '"');
    L.push('RUN_HPC="' + _runHpc + '"');
    L.push('SBATCH_HPC="' + _sbHpc + '"');
    L.push('STAMP=$(date +%Y%m%d_%H%M)');
    L.push('');
    L.push('# 1) Keep the two files that are on the cluster, then copy the new ones.');
    L.push('if ssh "$HPC_USER@$HPC_HOST" "cp -p $RUN_HPC $RUN_HPC.before_$STAMP && cp -p $SBATCH_HPC $SBATCH_HPC.before_$STAMP" \\');
    L.push('   && scp "$RUN_LOCAL" "$HPC_USER@$HPC_HOST:$RUN_HPC" \\');
    L.push('   && scp "$SBATCH_LOCAL" "$HPC_USER@$HPC_HOST:$SBATCH_HPC"; then');
    L.push('  echo "Copied the run script and the job script (previous ones kept as *.before_$STAMP)."');
    L.push('  OWQ_CONTINUE_OK=1');
    L.push('else');
    L.push('  echo "NOT copied - is this calibration on the cluster? (first submission: steps 3.3 - 3.5)"');
    L.push('  OWQ_CONTINUE_OK=0');
    L.push('fi');
    L.push('');
    L.push('# 2) Re-point the paths of the new run script (the step-3.4 block: it rewrites');
    L.push('#    only the paths that are still local).');
    buildHpcRemap(s).split('\n').slice(_hpcVars(s).length).forEach(function(x){ L.push(x); });
    L.push('');
    L.push('# 3) Submit with --resume. A run that had FINISHED left CALIBRATION_COMPLETE.txt');
    L.push('#    next to its run script: it is moved aside so that the run continues (a new');
    L.push('#    one is written when it finishes again).');
    L.push('if [ "$OWQ_CONTINUE_OK" = 1 ]; then');
    L.push('  ssh "$HPC_USER@$HPC_HOST" "cd $HPC_BASE && D=\\$(dirname $RUN_HPC) && { [ ! -f \\$D/CALIBRATION_COMPLETE.txt ] || mv \\$D/CALIBRATION_COMPLETE.txt \\$D/CALIBRATION_COMPLETE.before_$STAMP.txt; } && sbatch --export=ALL,HPC_BASE=$HPC_BASE,OWQ_RUN_MODE=--resume $SBATCH_HPC"');
    L.push('fi');
    return L.join('\n');
  }
  // Step 4 (HPC): fetch the calibration results report (+ data/plots) HPC -> laptop.
  function buildHpcFetch(s) {
    var L = _hpcVars(s);
    L.push('');
    var _rel = (HPC && HPC.work_dir) ? _owqRelToRoot(HPC.work_dir) : '';
    var _stem = (typeof REPORT_STEM !== 'undefined' && REPORT_STEM) ? REPORT_STEM : 'calibration';
    // Local destination = the "Save results to" field (user-chosen), else the
    // calibration work dir.  Trailing slash stripped for clean path joins.
    var _local = ((s && s.fetch_dest && s.fetch_dest.trim())
                  || (HPC && HPC.work_dir) || '<your calibration work dir>').replace(/\/+$/, '');
    var _job = (s && s.slurm_job_name && String(s.slurm_job_name).trim())
               ? String(s.slurm_job_name).trim() : 'openwq_calib';
    var _report = _stem + '_results_report.html';
    var _run = _stem + '_run.py';
    var _owqDir = (s.hpc_openwq_dir || '').replace(/\/+$/, '') || '/path/to/openwq';
    // Step 1: rebuild the report ON the cluster from the latest on-disk state.
    // It reads results/ and rebuilds the HTML; it does NOT run the model, so it
    // works even while the job is still RUNNING (like a local `--report`).
    L.push('# 1) Rebuild the results report ON the cluster from the latest on-disk state.');
    L.push('#    Works even while the job is still RUNNING (reads results/, does NOT run the');
    L.push('#    model) - just like a local "' + _run + ' --report" in a second terminal.');
    L.push('OWQ_REPO="' + _owqDir + '"' + (s.hpc_openwq_dir ? '' : '   # <-- EDIT: your cloned openWQ'));
    L.push('ssh "$HPC_USER@$HPC_HOST" "HPC_BASE=\'$HPC_BASE\' OWQ_REPO=\'$OWQ_REPO\' bash -l -s" <<\'EOF\'');
    L.push('set -eo pipefail');   // NOT -u: conda/geotiff activation scripts reference unbound vars (e.g. GEOTIFF_CSV)
    if (s.slurm_modules) {
      L.push('# Same python your job uses (Execution-tab "Modules to load"):');
      L.push(_owqCondaSafe(s.slurm_modules));
    } else {
      L.push('# <-- EDIT: load the SAME python your job uses, e.g.');
      L.push('# module load python && source "$HPC_BASE/calib_venv/bin/activate"');
    }
    L.push('# ...and, as the job does, the venv step 3.2 built when nothing else was');
    L.push('# activated (the report needs pandas/numpy/plotly from it).');
    L.push('if [ -z "${VIRTUAL_ENV:-}" ] && [ -z "${CONDA_PREFIX:-}" ] && [ -f "$HPC_BASE/calib_venv/bin/activate" ]; then');
    L.push('  source "$HPC_BASE/calib_venv/bin/activate"');
    L.push('fi');
    L.push('# Use the calibration_lib + config_support_lib SHIPPED with the run (version-');
    L.push('# locked), falling back to your HPC openWQ clone only if the bundle is absent.');
    L.push('OWQ_BUNDLE="$HPC_BASE/_owq_calib_code"');
    L.push('if [ -d "$OWQ_BUNDLE/calibration_lib" ]; then');
    L.push('  export OWQ_CALIB_LIB_DIR="$OWQ_BUNDLE"');
    L.push('else');
    L.push('  for _c in "$OWQ_REPO/supporting_scripts/3_Calibration" "$OWQ_REPO/openwq/supporting_scripts/3_Calibration"; do');
    L.push('    [ -d "$_c/calibration_lib" ] && export OWQ_CALIB_LIB_DIR="$_c" && break');
    L.push('  done');
    L.push('fi');
    L.push(': "${OWQ_CALIB_LIB_DIR:?calibration_lib not found in $OWQ_BUNDLE or under $OWQ_REPO - check the openWQ clone path}"');
    L.push('if [ -d "$OWQ_BUNDLE/config_support_lib" ]; then');
    L.push('  export PYTHONPATH="$OWQ_BUNDLE/config_support_lib${PYTHONPATH:+:$PYTHONPATH}"');
    L.push('else');
    L.push('  for _m in "$OWQ_REPO/supporting_scripts/1_Model_Config/config_support_lib" "$OWQ_REPO/openwq/supporting_scripts/1_Model_Config/config_support_lib"; do');
    L.push('    [ -d "$_m" ] && export PYTHONPATH="$_m${PYTHONPATH:+:$PYTHONPATH}" && break');
    L.push('  done');
    L.push('fi');
    L.push('if [ -d "$OWQ_BUNDLE/hdf5_support_lib" ]; then');
    L.push('  export OPENWQ_H5_SUPPORT_LIB="$OWQ_BUNDLE/hdf5_support_lib"');
    L.push('else');
    L.push('  for _h in "$OWQ_REPO/supporting_scripts/2_Read_Outputs/hdf5_support_lib" "$OWQ_REPO/openwq/supporting_scripts/2_Read_Outputs/hdf5_support_lib"; do');
    L.push('    [ -d "$_h" ] && export OPENWQ_H5_SUPPORT_LIB="$_h" && break');
    L.push('  done');
    L.push('fi');
    if (s.container_runtime === 'native') {
      // LISFLOOD-openWQ: the model config locates the openWQ templates through
      // LISFLOOD_OPENWQ_DIR, which the job script exports; without it the
      // report cannot load the model config on the cluster.
      var _lfDir4 = (s.hpc_lisflood_dir || '').replace(/\/+$/, '');
      L.push('# LISFLOOD-openWQ fork on the HPC, as in the job script (the model config');
      L.push('# reads the openWQ templates from LISFLOOD_OPENWQ_DIR).');
      L.push('export LISFLOOD_OPENWQ_REPO="' + (_lfDir4 || '/path/to/lisflood-openwq') + '"'
             + (_lfDir4 ? '' : '   # <-- EDIT: your clone of the fork'));
      L.push('export LISFLOOD_OPENWQ_DIR="$LISFLOOD_OPENWQ_REPO/src/lisflood/openwq"');
    }
    L.push('cd "$HPC_BASE' + _rel + '"');
    L.push('PY="$(command -v python3 || command -v python)"');
    L.push(': "${PY:?no python3/python on PATH - load a Python module / activate a venv above}"');
    L.push('"$PY" "' + _run + '" --report');
    L.push('EOF');
    L.push('');
    L.push('# 2) Copy the freshly-rebuilt self-contained RESULTS report (interactive HTML, every');
    L.push('# plot embedded) from the HPC to your laptop.  It deliberately does NOT pull the');
    L.push('# results/ folder, so it can never clobber a LOCAL run\'s results/ in this folder.');
    L.push('DEST="' + _local + '"');
    L.push('REPORT="' + _report + '"');
    L.push('SRC="$HPC_USER@$HPC_HOST:$HPC_BASE' + _rel + '/$REPORT"');
    L.push('');
    L.push('# Overwrite check: if a report with that name already exists locally, ASK first.');
    L.push('# (read from /dev/tty so it still prompts when this whole block is pasted at once.)');
    L.push('if [ -e "$DEST/$REPORT" ]; then');
    L.push('  echo "A report named $REPORT already exists in:"');
    L.push('  echo "  $DEST"');
    L.push('  printf "Overwrite it with the HPC copy? [y/N] "');
    L.push('  read -r _ans </dev/tty || _ans=n');
    L.push('else');
    L.push('  _ans=y');
    L.push('fi');
    L.push('case "$_ans" in');
    L.push('  [yY]|[yY][eE][sS])');
    L.push('    rsync -avz "$SRC" "$DEST/" && echo "Saved: $DEST/$REPORT" ;;');
    L.push('  *) echo "Skipped - kept the existing $DEST/$REPORT (nothing was overwritten)." ;;');
    L.push('esac');
    L.push('# then open it locally:');
    L.push('#   open "' + _local + '/' + _report + '"       # macOS');
    L.push('#   xdg-open "' + _local + '/' + _report + '"   # Linux');
    L.push('');
    L.push('# ---- OPTIONAL: only if a run FAILED and you want to diagnose it ----');
    L.push('# Pulls the run logs (+ results/) into a SEPARATE hpc_diagnostics/ subfolder, so it');
    L.push('# never overwrites your local results/.  calibration.log = per-eval objectives +');
    L.push('# "returning penalty" reasons; the SLURM .out = model stdout/stderr (crashes/segfaults).');
    L.push('#   mkdir -p "$DEST/hpc_diagnostics" && rsync -avz \\');
    L.push('#     "$HPC_USER@$HPC_HOST:$HPC_BASE' + _rel + '/calibration.log" \\');
    L.push('#     "$HPC_USER@$HPC_HOST:$HPC_BASE/' + _job + '_*.out" \\');
    L.push('#     "$HPC_USER@$HPC_HOST:$HPC_BASE' + _rel + '/results" \\');
    L.push('#     "$DEST/hpc_diagnostics/"');
    L.push('#   grep -E "penalty|No simulated|No matched|ERROR" "$DEST/hpc_diagnostics/calibration.log" | head');
    // The report built on the cluster offers "Save the calibrated model config"
    // with the cluster's paths. This block writes the same file for THIS
    // computer from a copy of the calibrated values (results/, and wq_zones/
    // of a sub-basin cascade) and the local model config.
    var _mcLocal = (HPC && HPC.mc_path) || '<your model config .py>';
    var _libLocal = ((HPC && HPC.calib_lib_src) || '<openWQ>/supporting_scripts/3_Calibration/calibration_lib')
                    .replace(/\/+$/, '').replace(/\/calibration_lib$/, '');
    L.push('');
    L.push('# ---- OPTIONAL: the calibrated model config on THIS computer ----');
    L.push('# The report above was built on the cluster, so its "Save the calibrated model');
    L.push('# config" carries the cluster\'s paths. To write that file here, copy the calibrated');
    L.push('# values into a SEPARATE hpc_results/ subfolder (your local results/ is not touched)');
    L.push('# and build it from them with your local model config:');
    L.push('#   mkdir -p "$DEST/hpc_results" && rsync -avz --exclude "all_simulated.csv" \\');
    L.push('#     "$HPC_USER@$HPC_HOST:$HPC_BASE' + _rel + '/results" \\');
    L.push('#     "$HPC_USER@$HPC_HOST:$HPC_BASE' + _rel + '/wq_zones" \\');
    L.push('#     "$DEST/hpc_results/"      # wq_zones exists for a sub-basin cascade only');
    L.push('#   ( cd "' + _libLocal + '" && python -m calibration_lib.calibrated_config \\');
    L.push('#       --model-config "' + _mcLocal + '" \\');
    L.push('#       --calibration-dir "$DEST/hpc_results" --run-script "$DEST/' + _run + '" )');
    L.push('# It prints the file it wrote and the command that generates the calibrated inputs.');
    return L.join('\n');
  }
  // Copy the FULL results/ folder HPC -> laptop, asking before overwriting a
  // non-empty destination results/ (so it never silently clobbers local data).
  function buildHpcFetchResults(s) {
    var L = _hpcVars(s);
    L.push('');
    var _rel = (HPC && HPC.work_dir) ? _owqRelToRoot(HPC.work_dir) : '';
    var _local = ((s && s.fetch_dest && s.fetch_dest.trim())
                  || (HPC && HPC.work_dir) || '<your calibration work dir>').replace(/\/+$/, '');
    L.push('# Copy the FULL results/ folder from the HPC (best parameters, matched data,');
    L.push('# convergence/correlation plots, history JSONs) to your laptop.  Run AFTER the');
    L.push('# job finishes.  It lands in <folder>/results.');
    L.push('DEST="' + _local + '"');
    L.push('RESULTS_DIR="$DEST/results"');
    L.push('SRC="$HPC_USER@$HPC_HOST:$HPC_BASE' + _rel + '/results/"');
    L.push('');
    L.push('# Overwrite check: if the destination results/ is NOT empty, ASK first.');
    L.push('# (read from /dev/tty so it still prompts when this whole block is pasted at once.)');
    L.push('if [ -d "$RESULTS_DIR" ] && [ -n "$(ls -A "$RESULTS_DIR" 2>/dev/null)" ]; then');
    L.push('  echo "The destination already contains a results/ folder with files:"');
    L.push('  echo "  $RESULTS_DIR"');
    L.push('  printf "Overwrite its contents with the HPC results? [y/N] "');
    L.push('  read -r _ans </dev/tty || _ans=n');
    L.push('else');
    L.push('  _ans=y');
    L.push('fi');
    L.push('case "$_ans" in');
    L.push('  [yY]|[yY][eE][sS])');
    L.push('    mkdir -p "$RESULTS_DIR" \\');
    L.push('      && rsync -avz "$SRC" "$RESULTS_DIR/" \\');
    L.push('      && echo "Results saved to: $RESULTS_DIR" ;;');
    L.push('  *) echo "Skipped - kept the existing $RESULTS_DIR (nothing was overwritten)." ;;');
    L.push('esac');
    return L.join('\n');
  }
  function buildHpcOpenLocal(s) {
    var _stem = (typeof REPORT_STEM !== 'undefined' && REPORT_STEM) ? REPORT_STEM : 'calibration';
    var _local = ((s && s.fetch_dest && s.fetch_dest.trim())
                  || (HPC && HPC.work_dir) || '<your calibration work dir>').replace(/\/+$/, '');
    var _report = _stem + '_results_report.html';
    return '# Open the report you just pulled (macOS first, else Linux).\n'
         + 'open "' + _local + '/' + _report + '" 2>/dev/null || xdg-open "' + _local + '/' + _report + '"';
  }
  function buildHpcStatus(s) {
    var L = _hpcVars(s);
    L.push('');
    L.push('# Every job you have run on the cluster, oldest -> newest, with its status');
    L.push('# (PENDING / RUNNING / COMPLETED / FAILED / CANCELLED ...).  First column = JOBID;');
    L.push('# paste it into the "SLURM job ID" field below to fetch that job .out.');
    L.push('# (sacct orders by JobID = submission order; widen --starttime to look back further.)');
    L.push('ssh "$HPC_USER@$HPC_HOST" "sacct -u $HPC_USER -X --starttime=now-30days --format=JobID%13,JobName%26,Submit,State%15,Elapsed,End"');
    return L.join('\n');
  }
  function buildHpcSlurmOut(s) {
    var L = _hpcVars(s);
    L.push('');
    var _job = (s && s.slurm_job_name && String(s.slurm_job_name).trim())
               ? String(s.slurm_job_name).trim() : 'openwq_calib';
    var _jid = (s && s.slurm_jobid && String(s.slurm_jobid).trim())
               ? String(s.slurm_jobid).trim() : 'YOUR_JOBID';
    var _local = ((s && s.fetch_dest && s.fetch_dest.trim())
                  || (HPC && HPC.work_dir) || '<your calibration work dir>').replace(/\/+$/, '');
    L.push('# Pull this job SLURM .out (model crashes / python tracebacks) to your laptop + print it.');
    L.push('# Get the JOBID from the job list above and enter it in the "SLURM job ID" field.');
    L.push('DEST="' + _local + '"');
    L.push('OUT="' + _job + '_' + _jid + '.out"');
    L.push('rsync -avz "$HPC_USER@$HPC_HOST:$HPC_BASE/$OUT" "$DEST/" \\');
    L.push('  && { echo "####### START #######"; cat "$DEST/$OUT"; echo "######## END #######"; }');
    return L.join('\n');
  }
  function buildHpcCancel(s) {
    var L = _hpcVars(s);
    L.push('');
    var _jid = (s && s.slurm_jobid && String(s.slurm_jobid).trim())
               ? String(s.slurm_jobid).trim() : 'YOUR_JOBID';
    L.push('# Cancel this job on the cluster (JOBID from the job list / the field above).');
    L.push('ssh "$HPC_USER@$HPC_HOST" "scancel ' + _jid + '"');
    return L.join('\n');
  }
  function buildHpcOpenFolder(s) {
    var L = _hpcVars(s);
    L.push('');
    var _rel = (HPC && HPC.work_dir) ? _owqRelToRoot(HPC.work_dir) : '';
    L.push('# SSH in and drop into this basin calibration folder (ls / cat results/, tail the .out, ...).');
    L.push('# You land in a live shell already in the folder; type  exit  to come back.');
    L.push('ssh -t "$HPC_USER@$HPC_HOST" "cd $HPC_BASE' + _rel + ' && exec bash -l"');
    return L.join('\n');
  }
  function updateHpcRun(state) {
    var s = state || collectFormState();
    var e = document.getElementById('hpcRunEnv');    if (e) e.textContent = buildHpcEnv(s);
    var c = document.getElementById('hpcRunCopy');   if (c) c.textContent = buildHpcCopy(s);
    var r = document.getElementById('hpcRunRemap');  if (r) r.textContent = buildHpcRemap(s);
    var b = document.getElementById('hpcRunSubmit'); if (b) b.textContent = buildHpcSubmit(s);
    var hct = document.getElementById('hpcRunContinue'); if (hct) hct.textContent = buildHpcContinue(s);
    var fch = document.getElementById('hpcRunFetch'); if (fch) fch.textContent = buildHpcFetch(s);
    var frs = document.getElementById('hpcRunFetchResults'); if (frs) frs.textContent = buildHpcFetchResults(s);
    var hop = document.getElementById('hpcRunOpen');       if (hop) hop.textContent = buildHpcOpenLocal(s);
    var hst = document.getElementById('hpcRunStatus');     if (hst) hst.textContent = buildHpcStatus(s);
    var hso = document.getElementById('hpcRunSlurmOut');   if (hso) hso.textContent = buildHpcSlurmOut(s);
    var hcn = document.getElementById('hpcRunCancel');     if (hcn) hcn.textContent = buildHpcCancel(s);
    var hof = document.getElementById('hpcRunOpenFolder'); if (hof) hof.textContent = buildHpcOpenFolder(s);
    // Keep the "expected .sif location" warning in sync with the HPC sif field.
    var sp = document.getElementById('sifExpectedPath');
    if (sp) sp.textContent = (s.sif_hpc && String(s.sif_hpc).trim())
                           ? String(s.sif_hpc).trim() : '$HPC_BASE/openwq.sif';
  }
  window.copyHpcRun = function(btn, targetId) {
    var pre = document.getElementById(targetId);
    if (!pre) return;
    navigator.clipboard.writeText(pre.textContent);
    if (btn) {
      var t = btn.textContent;
      btn.textContent = 'Copied!';
      setTimeout(function(){ btn.textContent = t; }, 1500);
    }
  };

  // Save script — uses Save-As dialog when available.
  // The suggested filename follows the originating template stem
  // (<REPORT_STEM>_run.py).  The recommended location (shown in the status
  // hint below the header) is the openWQ "3_Calibration" folder, where
  // calibration_lib lives — though the script bakes that folder into its
  // sys.path so it runs from anywhere.  Browsers cannot pre-set an
  // arbitrary save directory for security reasons, so the hint tells the
  // user exactly where to save it.
  window.downloadScript = function() {
    var state = collectFormState();
    var script = generateScript(state);
    var blob = new Blob([script], {type: 'text/x-python'});
    var btn = document.getElementById('downloadBtnHeader');
    var sugName = (REPORT_STEM ? REPORT_STEM : 'my_calibration') + '_run.py';

    function onSaved() {
      if (btn) {
        btn.textContent = '\u2713 Saved!';
        setTimeout(function(){ btn.textContent = 'Save the script'; }, 2000);
      }
    }

    // Use File System Access API (Save As dialog) when supported
    if (window.showSaveFilePicker) {
      window.showSaveFilePicker({
        suggestedName: sugName,
        id: 'owqCalibSave',            // shared dir memory with the .sbatch save
        startIn: window._owqSaveHandle || 'documents',  // reopen the last-used folder
        types: [{
          description: 'Python Script',
          accept: {'text/x-python': ['.py']},
        }],
      }).then(function(handle) {
        window._owqSaveHandle = handle;   // remember this folder for the next save
        return handle.createWritable().then(function(writable) {
          return writable.write(blob).then(function() {
            return writable.close();
          });
        });
      }).then(onSaved).catch(function(err) {
        // User cancelled the dialog — do nothing
        if (err.name !== 'AbortError') console.error(err);
      });
    } else {
      // Fallback: standard download
      var url = URL.createObjectURL(blob);
      var a = document.createElement('a');
      a.href = url;
      a.download = sugName;
      document.body.appendChild(a);
      a.click();
      document.body.removeChild(a);
      URL.revokeObjectURL(url);
      onSaved();
    }
  };

  // ── Machine Learning tab: add/remove option rows ──
  function _mlSelect(opts){
    var o = '<option value="">— choose —</option>';
    (opts||[]).forEach(function(v){ o += '<option value="'+v+'">'+v+'</option>'; });
    return '<select class="ml-f">'+o+'</select>';
  }
  function _mlTxt(ph){ return '<input class="ml-f" type="text" placeholder="'+(ph||'')+'">'; }
  // Layer-1 row auto-fill: classes / coefficient bounds from the auto-built
  // attribute table + the parameter's own bounds (user edits are preserved).
  function _mlRegClassesJSON(rung, attr, key){
    var AI = (typeof ML_ATTR_INFO !== 'undefined' && ML_ATTR_INFO) ? ML_ATTR_INFO : {};
    var pi = ML_PARAM_INFO[key] || {};
    var b = pi.bounds, d = (pi.initial != null) ? pi.initial : null, lo, hi;
    if (b && b.length === 2) { lo = b[0]; hi = b[1]; }
    else if (d != null && d !== 0) { lo = d / 10; hi = d * 10; }
    else return '';
    if (rung === 'regression') {
      var span = (hi - lo) / 2, o = {intercept: [lo, hi]};
      (attr || '').split(',').forEach(function(a){ a = a.trim(); if (a) o[a] = [-span, span]; });
      return JSON.stringify(o);
    }
    var cat = ((AI.categorical || {})[(attr || '').trim()] || {}).classes;
    if (!cat) return '';
    var o2 = {}; Object.keys(cat).forEach(function(c){ o2[c] = [lo, hi]; });
    return JSON.stringify(o2);
  }
  function _mlRegAutofill(tr){
    var f = tr.querySelectorAll('.ml-f'); if (f.length < 7) return;
    var key = f[0].value, rung = f[1].value, attr = f[2].value;
    var pi = ML_PARAM_INFO[key] || {};
    if (pi.initial != null && (!f[3].value || f[3].dataset.auto === '1')) {
      f[3].value = pi.initial; f[3].dataset.auto = '1'; }
    if (!f[6].value || f[6].dataset.auto === '1') {
      var j = _mlRegClassesJSON(rung, attr, key);
      if (j) { f[6].value = j; f[6].dataset.auto = '1'; }
    }
  }
  function _mlNum(v,ph){ return '<input class="ml-f" type="number" step="any"'
      + (v!=null?' value="'+v+'"':'') + (ph?' placeholder="'+ph+'"':'') + '>'; }
  // Options filtered to a module (matrix "+ L1/L2" buttons pass the module kind
  // so only that module's params/targets appear in the new row's dropdown).
  function _mlParamsFor(mf){
    if (!mf) return ML_PARAM_OPTS;
    return ML_PARAM_OPTS.filter(function(o){
      return ((ML_PARAM_INFO[o]||{}).module || 'bgc') === mf; });
  }
  function _mlTargetsFor(mf){
    if (!mf) return ML_TARGET_OPTS;
    return ML_TARGET_OPTS.filter(function(o){
      return ((ML_TARGET_INFO[o]||{}).kind || 'bgc') === mf; });
  }
  // Toggle a whole ML layer ON/OFF — grays out its block when off and gates
  // whether its rows are read into the run script (collectFormState).
  window.toggleMlLayer = function(cb, bodyId){
    var b = document.getElementById(bodyId);
    if (b) b.classList.toggle('off', !cb.checked);
    if (typeof updateScript === 'function') updateScript();
  };
  function _enableLayer(pid){
    // adding a row auto-enables the owning layer so its block ungrays
    var id = (pid === 'mlclo') ? 'ml-on-l2' : 'ml-on-l1';
    var cb = document.getElementById(id);
    if (cb && !cb.checked){ cb.checked = true; toggleMlLayer(cb, id.replace('ml-on-','ml-')+'-body'); }
  }
  window.addMlRow = function(pid, moduleFilter){
    _enableLayer(pid);
    var body = document.getElementById(pid+'-body'); if (!body) return;
    var tr = document.createElement('tr'), h = '';
    if (pid === 'mlreg') {
      var AI = (typeof ML_ATTR_INFO !== 'undefined' && ML_ATTR_INFO) ? ML_ATTR_INFO : null;
      h += '<td>'+_mlSelect(_mlParamsFor(moduleFilter))+'</td>';
      h += '<td><select class="ml-f"><option value="per_class">per_class</option>'
         + '<option value="regression">regression</option></select></td>';
      h += '<td><input class="ml-f" type="text" list="mlAttrList" value="'
         + (AI && AI.default_attr ? AI.default_attr : '') + '" placeholder="soil_class"'
         + ' title="pick an attribute column (comma-separate several for regression)"></td>';
      h += '<td>'+_mlNum(null,'0.0003')+'</td>';
      h += '<td><input class="ml-f" type="text" value="' + (AI && AI.path ? AI.path : '')
         + '" placeholder="openwq_in/attributes.csv"></td>';
      h += '<td><input class="ml-f" type="text" value="' + (AI && AI.mapping_file ? AI.mapping_file : '')
         + '" placeholder="openwq_out/HDF5/ (auto)"></td>';
      h += '<td>'+_mlTxt('{"1":[1e-4,1e-2],"10":[1e-4,1e-2]} (auto-filled)')+'</td>';
    } else if (pid === 'mlclo') {
      h += '<td>'+_mlSelect(ML_SPECIES_OPTS)+'</td>';
      h += '<td>'+_mlTxt('ALL')+'</td>';
      h += '<td style="text-align:center"><input class="ml-f" type="checkbox" checked></td>';
      h += '<td style="text-align:center"><input class="ml-f" type="checkbox"></td>';
      h += '<td><select class="ml-f">'
         + '<option value="calibrated">Calibrated (DDS)</option>'
         + '<option value="pretrained">Pretrained (file)</option></select></td>';
      h += '<td>'+_mlNum(0.3)+'</td>';
      h += '<td>'+_mlNum(0.5)+'</td>';
      h += '<td>'+_mlTxt('(calibrated: leave blank)')+'</td>';
    } else {  // mlrt
      var AI2 = (typeof ML_ATTR_INFO !== 'undefined' && ML_ATTR_INFO) ? ML_ATTR_INFO : null;
      var RF = (AI2 && AI2.runtime_files && AI2.runtime_files.length) ? AI2.runtime_files[0] : null;
      h += '<td>'+_mlSelect(_mlParamsFor(moduleFilter))+'</td>';
      h += '<td><input class="ml-f" type="text" value="' + (RF ? RF.weights : '') + '" placeholder="openwq_in/net.json"></td>';
      h += '<td><input class="ml-f" type="text" value="' + (RF ? RF.attributes : '') + '" placeholder="openwq_in/attr.json"></td>';
      h += '<td>'+_mlNum((RF && RF.default != null) ? RF.default : null,'0.0003')+'</td>';
    }
    h += '<td><button type="button" class="ml-btn" title="remove"'
       + ' onclick="removeMlRow(this)">✕</button></td>';
    tr.innerHTML = h;
    body.appendChild(tr);
    if (pid === 'mlreg') {
      // auto-fill Default + Classes from the parameter / attribute choice;
      // typing in those cells switches them to manual.
      var _rf = tr.querySelectorAll('.ml-f');
      [_rf[3], _rf[6]].forEach(function(el){
        el.addEventListener('input', function(){ el.dataset.auto = '0'; }); });
      [_rf[0], _rf[1], _rf[2]].forEach(function(el){
        el.addEventListener('change', function(){ _mlRegAutofill(tr); });
        el.addEventListener('input',  function(){ _mlRegAutofill(tr); }); });
      _mlRegAutofill(tr);
    }
    // Live-preview: new fields refresh the script like the static form inputs.
    tr.querySelectorAll('.ml-f').forEach(function(el){
      el.addEventListener('change', updateScript);
      el.addEventListener('input', updateScript);
    });
    if (typeof updateScript === 'function') updateScript();
  };
  window.removeMlRow = function(btn){
    var tr = btn.closest('tr'); if (tr) tr.remove();
    if (typeof updateScript === 'function') updateScript();
  };

  // Per-module × per-layer matrix: one row per active module, with "+ L1 / + L2"
  // buttons that add a module-scoped detail row below. Built from the same baked
  // option maps, so it always reflects which modules actually support each layer.
  function renderMlMatrix(){
    var body = document.getElementById('ml-matrix-body'); if (!body) return;
    var LABELS = {bgc:'BGC (reactions)', si:'Sorption (SI)', ts:'Sediment (TS)',
                  td:'Dissolved transport (TD)', le:'Lateral exchange (LE)',
                  ss:'Source/Sink loads (SS)'};
    var ORDER = ['bgc','si','ts','td','le','ss'];
    var l1 = {}, l2 = {};
    ML_PARAM_OPTS.forEach(function(o){
      var m = (ML_PARAM_INFO[o]||{}).module || 'bgc'; l1[m] = (l1[m]||0)+1; });
    ML_TARGET_OPTS.forEach(function(o){
      var k = (ML_TARGET_INFO[o]||{}).kind || 'bgc'; l2[k] = (l2[k]||0)+1; });
    var mods = ORDER.filter(function(m){ return l1[m] || l2[m]; });
    var dash = '<span style="color:var(--muted)">— n/a</span>';
    var h = '';
    mods.forEach(function(m){
      var l1c = l1[m]
        ? '<button type="button" class="ml-btn" onclick="addMlRow(\'mlreg\',\''+m+'\')">+ L1'
          + ' ('+l1[m]+' param'+(l1[m]>1?'s':'')+')</button>'
          + (m==='bgc' ? ' <button type="button" class="ml-btn" '
             + 'onclick="addMlRow(\'mlrt\',\'bgc\')">+ runtime NN</button>' : '')
        : dash;
      var l2c = l2[m]
        ? '<button type="button" class="ml-btn" onclick="addMlRow(\'mlclo\',\''+m+'\')">+ L2</button>'
        : dash;
      h += '<tr><td><strong>'+(LABELS[m]||m)+'</strong></td><td>'+l1c+'</td><td>'+l2c+'</td></tr>';
    });
    body.innerHTML = h || '<tr><td colspan="3" style="color:var(--muted)">'
      + 'No ML-capable modules active.</td></tr>';
  }
  renderMlMatrix();

  // Event binding
  var formInputs = document.querySelectorAll(
    '.form-select, .form-input, .species-cb, .weight-input, ' +
    '.param-cb, .inline-input, .inline-select, .comp-cb'
  );
  formInputs.forEach(function(el) {
    el.addEventListener('change', updateScript);
    el.addEventListener('input', updateScript);
  });

  // (early_stop_enabled: the DDS early-stop tick has no form-* class, so bind
  // it here so the script preview refreshes when it is toggled.)
  ['reach_ids', 'compartments', 'early_stop_enabled', 'convergence_enabled',
   'stop_before_job_end', 'save_discharge'].forEach(function(id) {
    var el = document.getElementById(id);
    if (el) {
      // 'change' covers <select multiple>; 'input' covers text fields.
      el.addEventListener('change', updateScript);
      el.addEventListener('input', updateScript);
    }
  });

  // Workflow mode slider (0=influential params, 1=both, 2=calibration).
  // Shows/hides the Sensitivity card and the Optimization card accordingly.
  function updateWorkflowUI() {
    var el = document.getElementById('calibration_mode');
    var m = el ? parseInt(el.value) : 1;
    if (isNaN(m)) m = 1;
    var sensCard = document.getElementById('sensitivity');
    var optCard = document.getElementById('optCard');
    var desc = document.getElementById('modeDesc');
    if (sensCard) sensCard.style.display = (m === 2) ? 'none' : '';
    if (optCard)  optCard.style.display  = (m === 0) ? 'none' : '';
    // The screening method (Morris or Sobol) is chosen later, in the
    // Influential-parameters settings below — so name both here.
    var txt = (m === 0)
        ? 'Only influential parameters will be identified (Morris or Sobol screening). No calibration will run.'
      : (m === 2)
        ? 'Only calibration will run, using the settings you provide. No sensitivity screening.'
        : 'Both, in sequence: influential parameters are identified first (Morris or Sobol screening), then calibration runs.';
    if (desc) desc.textContent = txt;
    document.querySelectorAll('.mode-seg-btn').forEach(function(b) {
      var on = parseInt(b.dataset.m) === m;
      b.classList.toggle('active', on);
      b.setAttribute('aria-checked', on ? 'true' : 'false');
    });
    var thumb = document.getElementById('modeThumb');
    if (thumb) thumb.style.transform = 'translateX(' + (m * 100) + '%)';
  }
  // Each option is a discrete button; clicking sets the hidden value.
  document.querySelectorAll('.mode-seg-btn').forEach(function(b) {
    b.addEventListener('click', function() {
      var el = document.getElementById('calibration_mode');
      if (el) el.value = this.dataset.m;
      updateWorkflowUI();
      updateScript();
    });
  });

  // SA method toggle
  var saMethodEl = document.getElementById('sensitivity_method');
  if (saMethodEl) {
    saMethodEl.addEventListener('change', function() {
      var morrisF = document.getElementById('morrisFields');
      var sobolF = document.getElementById('sobolFields');
      if (morrisF) morrisF.style.display = this.value === 'morris' ? '' : 'none';
      if (sobolF) sobolF.style.display = this.value === 'sobol' ? '' : 'none';
      updateScript();
    });
  }

  // Per-group toggle-all checkboxes
  document.querySelectorAll('.groupToggleAll').forEach(function(toggle) {
    toggle.addEventListener('change', function() {
      var table = this.closest('table');
      if (!table) return;
      var cbs = table.querySelectorAll('.param-cb');
      var checked = this.checked;
      cbs.forEach(function(cb) {
        cb.checked = checked;
        var row = cb.closest('tr');
        if (row) row.classList.toggle('param-disabled', !checked);
      });
      updateScript();
    });
  });

  // Individual param checkboxes
  document.querySelectorAll('.param-cb').forEach(function(cb) {
    cb.addEventListener('change', function() {
      var row = this.closest('tr');
      if (row) row.classList.toggle('param-disabled', !this.checked);
      updateScript();
    });
  });

  // Species toggle-all (only enabled species)
  var speciesToggle = document.getElementById('speciesToggleAll');
  if (speciesToggle) {
    speciesToggle.addEventListener('click', function(e) {
      e.preventDefault();
      var cbs = document.querySelectorAll('.species-cb:not(:disabled)');
      var allChecked = Array.from(cbs).every(function(cb){ return cb.checked; });
      cbs.forEach(function(cb){ cb.checked = !allChecked; });
      this.textContent = allChecked ? 'Select all' : 'Deselect all';
      updateScript();
    });
  }

  // ── Pane resizer drag ──
  (function() {
    var resizer = document.getElementById('paneResizer');
    var configPane = document.getElementById('configPane');
    if (!resizer || !configPane) return;

    var dragging = false;

    resizer.addEventListener('mousedown', function(e) {
      e.preventDefault();
      dragging = true;
      resizer.classList.add('dragging');
      document.body.style.cursor = 'col-resize';
      document.body.style.userSelect = 'none';
    });

    document.addEventListener('mousemove', function(e) {
      if (!dragging) return;
      var container = configPane.parentElement;
      var rect = container.getBoundingClientRect();
      var x = e.clientX - rect.left;
      var pct = (x / rect.width) * 100;
      pct = Math.max(20, Math.min(80, pct));
      configPane.style.width = pct + '%';
    });

    document.addEventListener('mouseup', function() {
      if (!dragging) return;
      dragging = false;
      resizer.classList.remove('dragging');
      document.body.style.cursor = '';
      document.body.style.userSelect = '';
    });
  })();

  // ── "Obs data only" diagram toggle → update script only ──
  // The parameter list is independent of the diagram filter.
  // Non-obs sub-cycle params are always visible but disabled/unchecked
  // (set at render time via _is_calibratable). The diagram toggle only
  // affects the visual diagram, not the parameter table.
  document.addEventListener('obs-filter-changed', function(evt) {
    updateScript();
  });

  // Collect excluded frameworks from the static _is_calibratable flags
  // (these are baked in at report generation time, not driven by the
  // diagram toggle).
  window._excludedFrameworks = (function() {
    var excluded = [];
    document.querySelectorAll('.param-row.param-no-obs').forEach(function(row) {
      var fw = row.getAttribute('data-fw');
      if (fw && excluded.indexOf(fw) === -1) excluded.push(fw);
    });
    return excluded;
  })();

  // ── Calibration / validation period slider ──
  // Greys out the span without observations.  Two draggable handles set the
  // calibration window START (left) and the Calibration / Validation split
  // (right); any data before the start handle is excluded.  Defaults: start at
  // the first observation, split at 1/3 (calibration = first third, validation
  // = last two-thirds).  Populates the hidden period
  // inputs that collectFormState() / generateScript() read.
  (function() {
    var wrap   = document.getElementById('calibSliderWrap');
    var track  = document.getElementById('calibTrack');
    var handle = document.getElementById('calibHandle');
    var handleStart = document.getElementById('calibHandleStart');
    if (!wrap || !track || !handle) return;

    function parseDate(s) {
      if (!s) return null;
      // Accept 'YYYY-MM-DD HH:MM[:SS]' or ISO; normalise space->T (Safari).
      var d = new Date(String(s).trim().replace(' ', 'T'));
      return isNaN(d.getTime()) ? null : d;
    }
    function p2(n) { return (n < 10 ? '0' : '') + n; }
    function fmt(d) {
      if (!d) return '—';
      return d.getFullYear() + '-' + p2(d.getMonth() + 1) + '-' + p2(d.getDate())
           + ' ' + p2(d.getHours()) + ':' + p2(d.getMinutes());
    }

    var simStart = SIM_PERIOD ? parseDate(SIM_PERIOD.sim_start) : null;
    var simEnd   = SIM_PERIOD ? parseDate(SIM_PERIOD.sim_end)   : null;
    var obsStart = OBS_PERIOD ? parseDate(OBS_PERIOD.obs_start) : null;
    var obsEnd   = OBS_PERIOD ? parseDate(OBS_PERIOD.obs_end)   : null;

    // Outer track range [lo, hi] = the model's simulation period (the hard
    // bound — you can't calibrate where the model doesn't run).  The active
    // (calibratable) sub-range [aStart, aEnd] = observations ∩ model period;
    // the rest of the track (model period without obs) is greyed out.
    var haveObs = obsStart && obsEnd && obsEnd > obsStart;
    var haveSim = simStart && simEnd && simEnd > simStart;
    var lo, hi, aStart, aEnd;
    if (haveSim) {
      lo = simStart; hi = simEnd;
      if (haveObs) {
        aStart = (obsStart > simStart) ? obsStart : simStart;
        aEnd   = (obsEnd   < simEnd)   ? obsEnd   : simEnd;
        if (aEnd <= aStart) {        // obs disjoint from model period
          aStart = simStart; aEnd = simEnd;
        }
      } else {
        aStart = simStart; aEnd = simEnd;
      }
    } else if (haveObs) {
      lo = obsStart; hi = obsEnd; aStart = obsStart; aEnd = obsEnd;
    } else {
      wrap.style.display = 'none';
      var msg = document.getElementById('calibNoDataMsg');
      if (msg) msg.style.display = '';
      var ucp0 = document.getElementById('use_calibration_period');
      if (ucp0) ucp0.checked = false;
      return;
    }
    var span = hi.getTime() - lo.getTime();
    if (span <= 0) { wrap.style.display = 'none'; return; }

    function frac(d) { return (d.getTime() - lo.getTime()) / span; }
    function dateAtFrac(f) { return new Date(lo.getTime() + f * span); }
    var aStartF = frac(aStart), aEndF = frac(aEnd);
    // Default the calibration-window START (left handle) to the FORCING-DATA
    // start when it falls inside the active range — so the default window
    // begins where forcing actually exists (calibrating before the forcing
    // produces empty output / "no matched pairs").  Falls back to the active
    // range start when there's no forcing info or it starts earlier.
    var calStartF = aStartF;              // calibration-window START (left handle)
    var _forcStart = FORCING_PERIOD ? parseDate(FORCING_PERIOD.forcing_start) : null;
    if (_forcStart) {
      var _fsf = frac(_forcStart);
      if (_fsf > calStartF && _fsf < aEndF) calStartF = _fsf;
    }
    // Always reserve a spin-up band so it is visible and usable on EVERY basin.
    // The spin-up floor = the simulation start, or the forcing start when
    // forcing begins later (the model can't warm up before forcing exists).
    var ONE_YEAR_MS = 365.25 * 24 * 3600 * 1000;
    var oneYearF = ONE_YEAR_MS / span;
    var spinupFloorF = 0;
    if (_forcStart) {
      var _ff0 = frac(_forcStart);
      if (_ff0 > 0 && _ff0 < aEndF) spinupFloorF = _ff0;
    }
    // If the default calibration start sits within a year of the spin-up floor
    // (e.g. observations begin at/before the model start, leaving no natural
    // pre-calibration gap), push it inward so a full year of warm-up fits before
    // scoring — capped so it never eats more than half the remaining record.
    var minCalStartF = Math.min(spinupFloorF + oneYearF,
                                spinupFloorF + (aEndF - spinupFloorF) * 0.5);
    if (calStartF < minCalStartF) calStartF = minCalStartF;
    // default: calibration = first 1/3 of the window (start handle → end),
    // validation = remaining two-thirds
    var splitF = calStartF + (aEndF - calStartF) / 3;

    // Spin-up START (new left handle): each evaluation SIMULATES from here
    // through the calibration window, but this warm-up span is NOT scored — it
    // just lets the model state (soil pools, in-stream conc.) equilibrate so a
    // cold start from the initial condition doesn't ruin the early fit.
    // Default = 1 year of warm-up ending at the calibration start, so the
    // spin-up band is ALWAYS visible.  Drag the handle LEFT (to the sim/forcing
    // start) for the full available warm-up, or RIGHT to the calibration start
    // for no spin-up.
    var spinupF = Math.max(spinupFloorF, calStartF - oneYearF);
    if (spinupF > calStartF) spinupF = calStartF;

    // Template-LOCKED windows (calibration_config: calibration_period /
    // spinup_period) override the slider defaults so the report opens on the
    // exact configured window and the downloaded run script bakes it. The user
    // can still drag afterwards. Clamped into the model timeline [0,1].
    function _clampF(f){ return Math.max(0, Math.min(1, f)); }
    if (typeof LOCK_CALIB_PERIOD !== 'undefined' && LOCK_CALIB_PERIOD) {
      var _lcs = parseDate(LOCK_CALIB_PERIOD[0]);
      var _lce = parseDate(LOCK_CALIB_PERIOD[1]);
      if (_lcs) calStartF = _clampF(frac(_lcs));
      if (_lce) splitF   = _clampF(frac(_lce));
    }
    if (typeof LOCK_SPINUP_PERIOD !== 'undefined' && LOCK_SPINUP_PERIOD) {
      var _lss = parseDate(LOCK_SPINUP_PERIOD[0]);
      if (_lss) spinupF = _clampF(frac(_lss));
    }
    if (spinupF > calStartF) spinupF = calStartF;
    if (splitF  < calStartF) splitF  = calStartF;
    var handleSpinup = document.getElementById('calibHandleSpinup');

    // Observation timestamps (epoch ms) per species → live in-window count.
    // Counts only the SELECTED target species when any are ticked, else all
    // species present in the obs data.  (Optimistic: spatial / primary-only
    // filtering happens at run time, so this is an upper bound, but it
    // cleanly separates an empty window from a populated one.)
    var OBS_MS = (OBS_PERIOD && OBS_PERIOD.dates_by_species) || {};
    function selectedSpecies() {
      var sel = [];
      document.querySelectorAll('.species-cb:checked').forEach(function(cb) {
        if (cb.dataset && cb.dataset.species) sel.push(cb.dataset.species);
      });
      return sel;
    }
    function countObs(loMs, hiMs) {
      var keys = Object.keys(OBS_MS);
      if (keys.length === 0) return null;   // no per-species obs dates available
      var sp = selectedSpecies();
      var use = sp.length ? keys.filter(function(k){ return sp.indexOf(k) >= 0; }) : keys;
      if (use.length === 0) use = keys;     // selected species absent in obs → count all
      var n = 0;
      use.forEach(function(k) {
        var arr = OBS_MS[k];
        for (var i = 0; i < arr.length; i++) {
          if (arr[i] >= loMs && arr[i] <= hiMs) n++;
        }
      });
      return n;
    }

    function render() {
      var pct = function(f) { return (f * 100) + '%'; };
      var gl = document.getElementById('segGrayLeft');
      var sp = document.getElementById('segSpinup');
      var sc = document.getElementById('segCalib');
      var sv = document.getElementById('segValid');
      var gr = document.getElementById('segGrayRight');
      gl.style.left = '0%';            gl.style.width = pct(spinupF);
      sp.style.left = pct(spinupF);    sp.style.width = pct(calStartF - spinupF);
      sc.style.left = pct(calStartF);  sc.style.width = pct(splitF - calStartF);
      sv.style.left = pct(splitF);     sv.style.width = pct(aEndF - splitF);
      gr.style.left = pct(aEndF);      gr.style.width = pct(1 - aEndF);
      handle.style.left = pct(splitF);
      if (handleStart) handleStart.style.left = pct(calStartF);
      if (handleSpinup) handleSpinup.style.left = pct(spinupF);

      var suStart = dateAtFrac(spinupF);
      var cStart = dateAtFrac(calStartF);
      var cEnd = dateAtFrac(splitF);
      var hasSpinup = (calStartF - spinupF) > 1e-6;
      var cN = countObs(cStart.getTime(), cEnd.getTime());
      var vN = countObs(cEnd.getTime(), aEnd.getTime());
      var cSuf = (cN === null) ? '' : ('  ·  ' + cN + ' obs');
      var vSuf = (vN === null) ? '' : ('  ·  ' + vN + ' obs');
      var cEl = document.getElementById('calibWindowText');
      cEl.textContent = fmt(cStart) + '  →  ' + fmt(cEnd) + cSuf;
      // Flag an empty calibration window (no eligible obs) in red.
      cEl.style.color = (cN === 0) ? 'var(--danger, #dc2626)' : '';
      cEl.style.fontWeight = (cN === 0) ? '700' : '';
      var suEl = document.getElementById('spinupWindowText');
      if (suEl) suEl.textContent = hasSpinup
          ? (fmt(suStart) + '  →  ' + fmt(cStart) + '  ·  not scored') : 'none';
      document.getElementById('valWindowText').textContent   = fmt(cEnd)   + '  →  ' + fmt(aEnd) + vSuf;
      document.getElementById('calibAxisStart').textContent  = fmt(lo);
      document.getElementById('calibAxisEnd').textContent    = fmt(hi);
      var suHid = document.getElementById('spinup_period_start');
      if (suHid) suHid.value = hasSpinup ? fmt(suStart) : '';
      document.getElementById('calibration_period_start').value = fmt(cStart);
      document.getElementById('calibration_period_end').value   = fmt(cEnd);
      document.getElementById('validation_period_start').value  = fmt(cEnd);
      document.getElementById('validation_period_end').value    = fmt(aEnd);
    }

    var active = 'split';   // dragged handle: 'spinup' | 'start' | 'split'
    function setFromClientX(clientX) {
      var rect = track.getBoundingClientRect();
      var f = (clientX - rect.left) / rect.width;
      if (active === 'spinup') {
        spinupF = Math.max(spinupFloorF, Math.min(calStartF, f)); // [floor, cal start]
      } else if (active === 'start') {
        calStartF = Math.max(aStartF, Math.min(splitF, f));   // can't pass the split
        if (spinupF > calStartF) spinupF = calStartF;         // keep spin-up ≤ cal start
      } else {
        splitF = Math.max(calStartF, Math.min(aEndF, f));     // can't pass the start
      }
      render();
      if (typeof updateScript === 'function') updateScript();
    }

    var dragging = false;
    handle.addEventListener('mousedown', function(e) {
      e.preventDefault(); active = 'split'; dragging = true;
      document.body.style.userSelect = 'none';
    });
    if (handleStart) handleStart.addEventListener('mousedown', function(e) {
      e.preventDefault(); active = 'start'; dragging = true;
      document.body.style.userSelect = 'none';
    });
    if (handleSpinup) handleSpinup.addEventListener('mousedown', function(e) {
      e.preventDefault(); active = 'spinup'; dragging = true;
      document.body.style.userSelect = 'none';
    });
    track.addEventListener('mousedown', function(e) {
      // Clicking the track grabs whichever of the 3 handles is nearest.
      var rect = track.getBoundingClientRect();
      var f = (e.clientX - rect.left) / rect.width;
      var dSpin = Math.abs(f - spinupF);
      var dStart = Math.abs(f - calStartF);
      var dSplit = Math.abs(f - splitF);
      active = (dSpin <= dStart && dSpin <= dSplit) ? 'spinup'
             : (dStart <= dSplit) ? 'start' : 'split';
      dragging = true; document.body.style.userSelect = 'none';
      setFromClientX(e.clientX);
    });
    document.addEventListener('mousemove', function(e) {
      if (dragging) setFromClientX(e.clientX);
    });
    document.addEventListener('mouseup', function() {
      if (dragging) { dragging = false; document.body.style.userSelect = ''; }
    });

    // Enable/disable the slider with the "use calibration window" checkbox.
    var ucp = document.getElementById('use_calibration_period');
    if (ucp) {
      ucp.addEventListener('change', function() {
        track.style.opacity = this.checked ? '1' : '.4';
        track.style.pointerEvents = this.checked ? '' : 'none';
        if (typeof updateScript === 'function') updateScript();
      });
    }

    // Per-species observation coverage lanes, drawn ABOVE the track on the
    // SAME time axis [lo, hi].  One lane per species present in the obs data
    // (ALL observations, not just the metric's primary ones) so a species
    // with only secondary obs (e.g. NH4) still shows up — making it obvious
    // why a configured species can contribute nothing to the fit.  Primary
    // (scored) obs are drawn as solid ticks; secondary as faint ticks.
    // Colours deliberately avoid the calibration (blue) / validation (green)
    // hues used by the track below.
    //
    // Robust for ANY number of observations: the COUNTS + date range come from
    // species_summary (true totals computed in Python on the uncapped data),
    // while the ticks are subsampled for display so the DOM stays light even
    // for hundreds of thousands of points.
    var OBS_ALL = (OBS_PERIOD && OBS_PERIOD.dates_by_species_all) || OBS_MS;
    var OBS_SUM = (OBS_PERIOD && OBS_PERIOD.species_summary) || {};
    var LANE_MAX_TICKS = 600;   // max rendered ticks per layer per species
    function renderSpeciesLanes() {
      var host = document.getElementById('calibSpeciesLanes');
      if (!host) return;
      var keys = Object.keys(OBS_ALL).sort();
      if (!keys.length) { host.innerHTML = ''; return; }
      var loMs = lo.getTime(), hiMs = hi.getTime(), rng = hiMs - loMs;
      // Warm / purple palette — distinct from track blue (#2563eb) & green (#10b981).
      var palette = ['#ea580c', '#9333ea', '#db2777', '#ca8a04', '#be123c', '#7c3aed'];
      // The metric scores primary obs only while "use_primary_only" is ON;
      // when it's OFF every observation is scored. Reflect that live.
      var _upo = document.getElementById('use_primary_only');
      var primaryOnly = _upo ? !!_upo.checked : true;
      // Some host models (mizuRoute) have no "secondary" stations — every
      // matched obs is primary. Detect that from the data so the legend +
      // per-species notes don't reference a category that doesn't exist.
      var hasSecondary = keys.some(function(k) {
        var sm = OBS_SUM[k]; return sm ? (sm.n > sm.n_primary) : false;
      });
      var legend;
      if (!hasSecondary) {
        legend = 'all observations are at matched target station(s), scored';
      } else if (primaryOnly) {
        legend = '<span style="opacity:.95;">solid&nbsp;=&nbsp;primary (scored)</span>, '
               + '<span style="opacity:.55;">faint&nbsp;=&nbsp;secondary (not scored)</span>';
      } else {
        legend = '<span style="opacity:.95;">solid&nbsp;=&nbsp;primary</span>, '
               + '<span style="opacity:.55;">faint&nbsp;=&nbsp;secondary</span> &mdash; all scored';
      }
      var html = '<div style="font-size:.62rem;color:var(--text3);margin:.1rem 0 .25rem;">'
               + 'Observations by species (same time axis as the slider below) &mdash; '
               + legend + ':</div>';
      // Build ticks for one layer: filter to the visible axis, subsample to
      // LANE_MAX_TICKS for display, and count the in-window points (fallback).
      function tickLayer(arr, color, opacity, width) {
        var inr = [];
        for (var i = 0; i < arr.length; i++) {
          var t = arr[i];
          if (t >= loMs && t <= hiMs) inr.push(t);
        }
        var draw = inr;
        if (inr.length > LANE_MAX_TICKS) {
          var step = Math.ceil(inr.length / LANE_MAX_TICKS);
          draw = [];
          for (var j = 0; j < inr.length; j += step) draw.push(inr[j]);
        }
        var s = '';
        for (var m = 0; m < draw.length; m++) {
          var f = rng > 0 ? (draw[m] - loMs) / rng : 0;
          s += '<span style="position:absolute;left:' + (f * 100) + '%;top:0;bottom:0;width:'
             + width + 'px;margin-left:-' + (width / 2) + 'px;background:' + color
             + ';opacity:' + opacity + ';"></span>';
        }
        return { html: s, n: inr.length };
      }
      keys.forEach(function(k, idx) {
        var color = palette[idx % palette.length];
        var allT  = tickLayer(OBS_ALL[k] || [], color, 0.28, 2);   // all (faint)
        var primT = tickLayer(OBS_MS[k]  || [], color, 0.95, 2);   // primary (solid)
        // True counts + full date range (accurate for any number of obs);
        // fall back to the in-window tick counts if the summary is missing.
        var sm = OBS_SUM[k] || null;
        var nAll  = sm ? sm.n         : allT.n;
        var nPrim = sm ? sm.n_primary : primT.n;
        var startMs = sm ? sm.start : null, endMs = sm ? sm.end : null;
        var span = '';
        if (startMs !== null && rng > 0) {
          var cs = Math.max(startMs, loMs), ce = Math.min(endMs, hiMs);
          if (ce >= cs) {
            var f0 = (cs - loMs) / rng, f1 = (ce - loMs) / rng;
            span = '<span style="position:absolute;left:' + (f0 * 100) + '%;width:'
                 + ((f1 - f0) * 100) + '%;top:50%;height:2px;transform:translateY(-50%);'
                 + 'background:' + color + ';opacity:.22;"></span>';
          }
        }
        var txt;
        if (nAll > 0) {
          var rangeTxt = (startMs !== null)
            ? (fmt(new Date(startMs)).slice(0, 7) + ' → '
               + fmt(new Date(endMs)).slice(0, 7) + '  ·  ')
            : '';
          if (hasSecondary) {
            txt = rangeTxt + nAll
                + ' obs (' + nPrim
                + ' observations in primary target observation station(s))';
            if (nPrim === 0) {
              txt += primaryOnly
                ? ' <span style="color:var(--danger,#dc2626);font-weight:700;">'
                  + '— secondary only, not scored by the metric</span>'
                : ' <span style="color:var(--text3);">'
                  + '— secondary only (scored, since primary-only is off)</span>';
            }
          } else {
            txt = rangeTxt + nAll + ' obs';
          }
        } else {
          txt = 'no observations';
        }
        html += '<div style="margin:.2rem 0;">'
              + '<div style="font-size:.62rem;color:var(--text2);margin-bottom:2px;">'
              + '<span style="display:inline-block;width:8px;height:8px;border-radius:2px;'
              + 'background:' + color + ';margin-right:.35rem;"></span>'
              + '<strong>' + k + '</strong> '
              + '<span style="color:var(--text3);">' + txt + '</span></div>'
              + '<div style="position:relative;height:9px;background:rgba(127,127,127,.12);'
              + 'border-radius:3px;">' + span
              + (hasSecondary ? (allT.html + primT.html) : (primT.html || allT.html))
              + '</div></div>';
      });
      host.innerHTML = html;
    }

    // Forcing-data availability bar (host-readable runoff/forcing time span),
    // drawn on the SAME axis as the species lanes + slider, BETWEEN them.
    // Where the bar is ABSENT (grey) the model has no forcing, so a
    // calibration window placed there produces empty output — the exact trap
    // that yields "no matched observation-simulation pairs".
    function renderForcingLane() {
      var host = document.getElementById('calibForcingLane');
      if (!host) return;
      var fS = FORCING_PERIOD ? parseDate(FORCING_PERIOD.forcing_start) : null;
      var fE = FORCING_PERIOD ? parseDate(FORCING_PERIOD.forcing_end)   : null;
      if (!fS || !fE || fE <= fS) { host.innerHTML = ''; return; }
      var loMs = lo.getTime(), hiMs = hi.getTime(), rng = hiMs - loMs;
      if (rng <= 0) { host.innerHTML = ''; return; }
      var color = '#0891b2';   // teal — distinct from species (warm) & track (blue/green)
      // Clip the bar to the visible axis; keep the TRUE range for the label.
      var cs = Math.max(fS.getTime(), loMs), ce = Math.min(fE.getTime(), hiMs);
      var bar = '';
      if (ce > cs) {
        var f0 = (cs - loMs) / rng, f1 = (ce - loMs) / rng;
        bar = '<span style="position:absolute;left:' + (f0 * 100) + '%;width:'
            + ((f1 - f0) * 100) + '%;top:0;bottom:0;background:' + color
            + ';opacity:.28;border-left:2px solid ' + color
            + ';border-right:2px solid ' + color + ';"></span>'
            + '<span style="position:absolute;left:' + (f0 * 100) + '%;top:50%;'
            + 'transform:translateY(-50%);margin-left:5px;font-size:.56rem;'
            + 'color:' + color + ';font-weight:700;white-space:nowrap;">forcing data</span>';
      }
      var startsAfter = fS.getTime() > loMs;
      var extendR     = fE.getTime() > hiMs;
      var endsBefore  = fE.getTime() < hiMs;
      var note = '';
      if (startsAfter)
        note += ' <span style="color:var(--danger,#dc2626);font-weight:600;">'
              + '⚠ no forcing before ' + fmt(fS).slice(0, 10) + '</span>';
      if (extendR)
        note += ' <span style="color:var(--text3);">(continues to '
              + fmt(fE).slice(0, 10) + ', beyond model period)</span>';
      else if (endsBefore)
        note += ' <span style="color:var(--danger,#dc2626);font-weight:600;">'
              + '⚠ no forcing after ' + fmt(fE).slice(0, 10) + '</span>';
      // Host-model display name for the label (SUMMA / mizuRoute).
      var _hm = (FORCING_PERIOD && FORCING_PERIOD.hostmodel)
              || (SIM_PERIOD && SIM_PERIOD.hostmodel) || '';
      var _hmDisp = /summa/i.test(_hm) ? 'SUMMA'
                  : (/mizu/i.test(_hm) ? 'mizuRoute' : '');
      var _hmLabel = (_hmDisp ? _hmDisp + ' ' : '') + 'Forcing period';
      var label = '<div style="font-size:.62rem;color:var(--text2);margin-bottom:2px;">'
                + '<span style="display:inline-block;width:8px;height:8px;border-radius:2px;'
                + 'background:' + color + ';margin-right:.35rem;"></span>'
                + '<strong>' + _hmLabel + '</strong> '
                + '<span style="color:var(--text3);">'
                + fmt(fS).slice(0, 10) + ' → ' + fmt(fE).slice(0, 10)
                + (FORCING_PERIOD.source ? ('  ·  ' + FORCING_PERIOD.source) : '')
                + '</span>' + note + '</div>';
      host.innerHTML = label
                + '<div style="position:relative;height:11px;background:rgba(127,127,127,.12);'
                + 'border-radius:3px;overflow:hidden;">' + bar + '</div>';
    }

    // Re-count when the target-species selection changes (Targets tab).
    document.querySelectorAll('.species-cb').forEach(function(cb) {
      cb.addEventListener('change', render);
    });

    // Re-draw the species lanes when "use only primary observations" toggles,
    // so the scored / not-scored wording tracks the actual metric setting.
    var _upoLane = document.getElementById('use_primary_only');
    if (_upoLane) _upoLane.addEventListener('change', renderSpeciesLanes);

    renderSpeciesLanes();
    renderForcingLane();
    render();
  })();

  // Initial render
  updateScript();

  // Workflow mode: reflect the default (Both) — show/hide sensitivity & opt cards.
  updateWorkflowUI();

  // Container-runtime UI: reflect the current choice and update on change.
  updateRuntimeUI();
  var _crEl = document.getElementById('container_runtime');
  if (_crEl) _crEl.addEventListener('change', updateRuntimeUI);

  // Auto-activate "Obs data only" in the diagram on page load
  // (calibration should default to only calibratable sub-cycles)
  setTimeout(function() {
    var obsCb = document.querySelector('.obs-only-cb');
    if (obsCb && !obsCb.checked) {
      obsCb.checked = true;
      obsCb.dispatchEvent(new Event('change', {bubbles: true}));
    }
  }, 100);

})();
</script>
'''
    return js_template
