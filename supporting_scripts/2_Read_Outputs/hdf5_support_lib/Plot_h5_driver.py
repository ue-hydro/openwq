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
OpenWQ Interactive Time-Series Plotting Tool
Generates a self-contained HTML report with interactive Plotly.js charts.
Supports multiple chemical species (all plots in a single HTML file).
"""

import numpy as np
import pandas as pd
import netCDF4
import os
import json
import re
import datetime
import math
from collections import defaultdict

# Shared spatial-matching helpers (single source of truth: also used by the
# calibration prep + results report).  We re-export them under their
# previous underscore-prefixed names so the rest of this file (and any
# external callers that imported them) keep working without changes.
from spatial_matching import (
    haversine as _haversine,
    extract_coords as _extract_coords,
    polygon_rings as _polygon_rings,
    point_in_polygon as _point_in_polygon,
    polygon_centroid as _polygon_centroid,
    river_endpoint_degrees as _river_endpoint_degrees,
    find_basin_outlet as _find_basin_outlet,
    match_stations_to_features as _match_stations_to_features,
    match_stations_to_basins as _match_stations_to_basins,
    match_stations,
)


# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def _sanitize_id(name):
    """Convert a species/extension name to a valid HTML element id."""
    return re.sub(r'[^a-zA-Z0-9_]', '_', str(name))



def _load_observation_data(obs_dir=None, obs_csv=None):
    """Load observation data from a GRQA clipped directory or user CSV.

    Returns
    -------
    obs_by_species : dict or None
        {species_name: list of {station_id, datetime, value}}
    station_locations : dict or None
        {station_id: (lat, lon)}
    """
    obs_by_species = {}
    station_locations = {}

    # An observation DIR may hold either the GRQA clipped format
    # (grqa_clipped_observations.csv) OR the MULTI-SOURCE merged file
    # (observations_all_sources.csv, written by the multi-source obs
    # orchestrator in the harmonized schema station_id/lat/lon/parameter/
    # year/month/day/minute/value/units/source). Resolve which one is present.
    _grqa_obs_path = _grqa_stn_path = None
    # The observation folder name changed when the multi-source pipeline
    # arrived (grqa_clipped_data -> obs_clipped_data). A path baked into an
    # older report snippet may name the other one: look for a sibling folder
    # that actually holds observations before giving up.
    if obs_dir and not os.path.isdir(obs_dir):
        _parent = os.path.dirname(os.path.normpath(obs_dir))
        for _alt in ("obs_clipped_data", "grqa_clipped_data"):
            _cand = os.path.join(_parent, _alt)
            if os.path.isdir(_cand) and (
                    os.path.isfile(os.path.join(_cand, "observations_all_sources.csv"))
                    or os.path.isfile(os.path.join(_cand, "grqa_clipped_observations.csv"))):
                print(f"  Observation dir not found: {obs_dir}\n  -> using {_cand}")
                obs_dir = _cand
                break
    if obs_dir and os.path.isdir(obs_dir):
        _g = os.path.join(obs_dir, 'grqa_clipped_observations.csv')
        _m = os.path.join(obs_dir, 'observations_all_sources.csv')
        if os.path.isfile(_g):
            _grqa_obs_path = _g
            _grqa_stn_path = os.path.join(obs_dir, 'grqa_clipped_stations.csv')
        elif os.path.isfile(_m):
            obs_csv = _m   # harmonized schema → loaded by the CSV branch below
        else:
            print("  No GRQA or multi-source observations file in obs dir.")
            return None, None

    if _grqa_obs_path:
        try:
            df = pd.read_csv(_grqa_obs_path)
            # Station locations
            if os.path.isfile(_grqa_stn_path):
                stn_df = pd.read_csv(_grqa_stn_path)
                for _, row in stn_df.iterrows():
                    sid = str(row.get('site_id', ''))
                    lat = float(row.get('lat_wgs84', 0))
                    lon = float(row.get('lon_wgs84', 0))
                    if sid:
                        station_locations[sid] = (lat, lon)
            else:
                for _, row in df.drop_duplicates('site_id').iterrows():
                    sid = str(row.get('site_id', ''))
                    lat = float(row.get('lat_wgs84', 0))
                    lon = float(row.get('lon_wgs84', 0))
                    if sid:
                        station_locations[sid] = (lat, lon)
            # Group by model_species
            if 'model_species' in df.columns:
                for species, grp in df.groupby('model_species'):
                    records = []
                    for _, row in grp.iterrows():
                        try:
                            records.append({
                                'station_id': str(row['site_id']),
                                'datetime': str(row.get('obs_date', '')),
                                'value': float(row.get('obs_value', 0)),
                            })
                        except (ValueError, TypeError):
                            continue
                    if records:
                        obs_by_species[species] = records
            print(f"  ✓ Loaded GRQA observations: {len(df)} records, "
                  f"{len(obs_by_species)} species, "
                  f"{len(station_locations)} stations")
        except Exception as e:
            print(f"  WARNING: Failed to load GRQA observations: {e}")
            return None, None

    elif obs_csv and os.path.isfile(obs_csv):
        try:
            df = pd.read_csv(obs_csv)
            required = ['station_id', 'lat', 'lon', 'parameter', 'value']
            missing = [c for c in required if c not in df.columns]
            if missing:
                print(f"  WARNING: User CSV missing columns: {missing}")
                return None, None
            for _, row in df.drop_duplicates('station_id').iterrows():
                sid = str(row['station_id'])
                station_locations[sid] = (float(row['lat']), float(row['lon']))
            date_cols = ['year', 'month', 'day']
            if all(c in df.columns for c in date_cols):
                df['_datetime'] = pd.to_datetime(
                    df[date_cols].assign(hour=0,
                                         minute=df.get('minute', 0)),
                    errors='coerce')
            else:
                df['_datetime'] = pd.NaT
            for species, grp in df.groupby('parameter'):
                records = []
                for _, row in grp.iterrows():
                    try:
                        dt = row['_datetime']
                        dt_str = (dt.strftime('%Y-%m-%d')
                                  if pd.notna(dt) else '')
                        records.append({
                            'station_id': str(row['station_id']),
                            'datetime': dt_str,
                            'value': float(row['value']),
                        })
                    except (ValueError, TypeError):
                        continue
                if records:
                    obs_by_species[species] = records
            print(f"  ✓ Loaded user observations: {len(df)} records, "
                  f"{len(obs_by_species)} species, "
                  f"{len(station_locations)} stations")
        except Exception as e:
            print(f"  WARNING: Failed to load user observations: {e}")
            return None, None
    else:
        return None, None

    return obs_by_species, station_locations


def _load_calibration_observations(csv_path):
    """Load the observations exactly as the openWQ calibration used them.

    The calibration driver writes ``<calibration_dir>/calibration_observations.csv``
    (``datetime, reach_id, species, value[, units, source, is_primary]``) —
    every record is already pinned to the model feature (HRU / reach) it was
    compared against, so no station→feature spatial matching (and no
    shapefile) is needed to overlay it on the plots.

    Returns
    -------
    obs_by_species : dict or None
        {species_name: list of {station_id, feature_id, datetime, value,
        is_primary}}
    """
    if not (csv_path and os.path.isfile(csv_path)):
        return None
    try:
        df = pd.read_csv(csv_path)
    except Exception as e:
        print(f"  WARNING: Failed to read calibration observations: {e}")
        return None
    required = ['datetime', 'reach_id', 'species', 'value']
    missing = [c for c in required if c not in df.columns]
    if missing:
        print(f"  WARNING: calibration observations CSV missing columns: "
              f"{missing}")
        return None
    df['_dt'] = pd.to_datetime(df['datetime'], errors='coerce')
    obs_by_species = {}
    for species, grp in df.groupby('species'):
        records = []
        for _, row in grp.iterrows():
            try:
                dt = row['_dt']
                if pd.isna(dt):
                    continue
                fid = row['reach_id']
                # normalise "1.0" → "1" so it matches the plot-space feature ids
                fid = str(int(fid)) if float(fid).is_integer() else str(fid)
                src = row.get('source')
                stn = (str(src) if isinstance(src, str) and src.strip()
                       else f'feature {fid}')
                prim = row.get('is_primary', True)
                if isinstance(prim, str):
                    prim = prim.strip().lower() in ('true', '1', 'yes')
                records.append({
                    'station_id': stn,
                    'feature_id': fid,
                    'datetime': dt.strftime('%Y-%m-%d %H:%M'),
                    'value': float(row['value']),
                    'is_primary': bool(prim) if not pd.isna(prim) else True,
                })
            except (ValueError, TypeError):
                continue
        if records:
            obs_by_species[str(species)] = records
    print(f"  ✓ Loaded calibration observations: {len(df)} records, "
          f"{len(obs_by_species)} species, "
          f"{df['reach_id'].nunique()} feature(s)")
    return obs_by_species or None


def _clip_observations_to_period(observation_data, plots, observation_period):
    """Keep only the observations inside a time window.

    ``observation_period`` = "simulation" (the window is the first to the
    last day of the model time series, i.e. the 'lines' traces of ``plots``)
    or a (start, end) pair of dates. Both ends are whole days (an observation
    taken on the last simulated day is kept). Stations left with no
    observation in the window are dropped; returns None if nothing is left.
    ``observation_data`` is {plot_id: [{'x', 'y', 'station_id',
    'feature_id'}, ...]} as built by Plot_h5_driver."""
    if isinstance(observation_period, str):
        if observation_period.strip().lower() != "simulation":
            raise ValueError(f"observation_period must be None, 'simulation' or "
                             f"(start, end); got {observation_period!r}")
        t0 = t1 = None
        for p in plots:
            for t in p.get('traces', []):
                if t.get('mode') != 'lines' or not t.get('x'):
                    continue
                dts = pd.to_datetime(pd.Series(t['x']), errors='coerce').dropna()
                if dts.empty:
                    continue
                lo, hi = dts.min(), dts.max()
                t0 = lo if t0 is None or lo < t0 else t0
                t1 = hi if t1 is None or hi > t1 else t1
        if t0 is None:
            print("  observation_period='simulation': no model time series "
                  "found — observations not clipped.")
            return observation_data
        _what = "simulated period"
    else:
        t0, t1 = (pd.to_datetime(v) for v in observation_period)
        _what = "observation_period"
    t0 = pd.Timestamp(t0).normalize()
    t_end = pd.Timestamp(t1).normalize() + pd.Timedelta(days=1)   # whole last day
    out, n_all, n_kept, stations = {}, 0, 0, set()
    for pid, obs_list in observation_data.items():
        kept = []
        for od in obs_list:
            dts = pd.to_datetime(pd.Series(od.get('x', [])), errors='coerce')
            mask = ((dts >= t0) & (dts < t_end)).to_numpy()
            n_all += len(mask)
            if not mask.any():
                continue
            n_kept += int(mask.sum())
            stations.add(od.get('station_id'))
            kept.append({**od,
                         'x': [x for x, k in zip(od['x'], mask) if k],
                         'y': [y for y, k in zip(od['y'], mask) if k]})
        if kept:
            out[pid] = kept
    print(f"  Observations clipped to the {_what} {t0.date()} → "
          f"{(t_end - pd.Timedelta(days=1)).date()}: {n_kept} of {n_all} "
          f"record(s) kept, {len(stations)} station(s).")
    return out or None


def _render_static_matrices(plots, openwq_results, mapping_key_values,
                            observation_data, basin_geojson, basin_mapping_key,
                            out_dir, feature_label, separator, extract_features,
                            max_per_fig=30):
    """Save FULL-RESOLUTION static plot matrices — one figure per species /
    compartment, one subplot per reach/HRU, with matched observations overlaid.

    Unlike the interactive HTML report (which decimates long series to stay
    small), this reads the un-decimated model series straight from
    ``openwq_results`` and renders them with matplotlib at full resolution.
    Observations come from ``observation_data`` (already station→reach matched
    by the caller), so no re-matching is needed. Large networks are paginated
    into ``max_per_fig`` subplots per figure.
    """
    import math
    import os as _os
    import re as _re
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except Exception as e:
        print(f"  matplotlib unavailable — static matrices skipped ({e})")
        return []
    import pandas as pd

    _os.makedirs(out_dir, exist_ok=True)

    # Rebuild the SUMMA sequential-id → real-shapefile-id remap (mirrors the
    # interactive path) so model reach labels match the observation feature ids.
    id_remap = {}
    if basin_geojson and basin_geojson.get('features'):
        for i, feat in enumerate(basin_geojson['features']):
            seq = str(i + 1)
            real = str(feat.get('properties', {}).get(basin_mapping_key, seq))
            if real.endswith('.0'):
                real = real[:-2]
            if seq != real:
                id_remap[seq] = real

    def _remap(display_id):
        m = _re.match(r'^(.+?) \((z\d+)\)$', str(display_id))
        if m:
            return f'{id_remap.get(m.group(1), m.group(1))} ({m.group(2)})'
        return id_remap.get(str(display_id), str(display_id))

    saved = []
    for p in plots:
        comp = p.get('compartment', '')
        spec = p.get('species', '')
        # Resolve the result key (mirrors the main plotting loop)
        result_key = None
        for key in openwq_results:
            if key.split('@')[0] != comp:
                continue
            if spec == 'Sediment':
                if key == f'{comp}@Sediment':
                    result_key = key
                    break
            elif spec in key:
                result_key = key
                break
        if result_key is None:
            continue
        main_tt = None
        for ext, dl in openwq_results[result_key]:
            if ext == 'main' and dl:
                _, main_tt, _ = dl[0]
                break
        if main_tt is None:
            continue
        fd, _, _ = extract_features(main_tt, mapping_key_values)
        if not fd:
            continue

        # Group already-matched observations by reach/HRU feature id.
        # Normalise ids so they match the model reach ids regardless of
        # formatting: strip a SUMMA layer suffix " (z1)" and a trailing ".0"
        # from float-formatted shapefile ids.
        def _norm(v):
            s = str(v).strip()
            s = _re.sub(r'\s*\(z\d+\)$', '', s)
            return s[:-2] if s.endswith('.0') else s
        obs_by_reach = {}
        for ob in (observation_data or {}).get(p['id'], []):
            fid = _norm(ob.get('feature_id', ''))
            d = obs_by_reach.setdefault(fid, {'x': [], 'y': []})
            d['x'].extend(ob.get('x', []))
            d['y'].extend(ob.get('y', []))
        _obs_avail = len((observation_data or {}).get(p['id'], []))
        if _obs_avail:
            print(f"  [{comp}/{spec}] {_obs_avail} obs station(s); "
                  f"obs ids e.g. {list(obs_by_reach)[:3]}; "
                  f"reach ids e.g. {[_norm(_remap(r)) for r in list(fd)[:3]]}")
        elif observation_data is None:
            print(f"  [{comp}/{spec}] no observation data available "
                  f"(needs observation_dir/observation_csv + a shapefile)")

        ylabel = p.get('ylabel', spec)
        reach_ids = list(fd.keys())
        n = len(reach_ids)
        pages = max(1, math.ceil(n / max_per_fig))
        for pg in range(pages):
            sub = reach_ids[pg * max_per_fig:(pg + 1) * max_per_fig]
            m = len(sub)
            ncols = max(1, int(math.ceil(math.sqrt(m))))
            nrows = int(math.ceil(m / ncols))
            fig, axes = plt.subplots(nrows, ncols,
                                     figsize=(ncols * 3.4, nrows * 2.4),
                                     squeeze=False)
            for ax in axes.flat:
                ax.axis('off')
            n_obs = 0
            for idx, rid in enumerate(sub):
                ax = axes.flat[idx]
                ax.axis('on')
                ser = fd[rid].dropna()
                if len(ser) > 0:
                    ax.plot(ser.index, ser.values, color='#1f6feb', lw=0.8)
                real = _remap(rid)
                ob = obs_by_reach.get(_norm(real)) or obs_by_reach.get(_norm(rid))
                if ob and ob['x']:
                    try:
                        import numpy as _np
                        ox = _np.asarray(pd.to_datetime(ob['x'], errors='coerce'))
                        oy = _np.asarray(ob['y'], dtype=float)
                        mask = ~pd.isna(ox)
                        if mask.any():
                            ax.scatter(ox[mask], oy[mask], s=18,
                                       color='#e05500', edgecolor='#222',
                                       linewidth=0.4, zorder=5, label='obs')
                            ax.legend(fontsize=6, loc='best', frameon=False)
                            n_obs += int(mask.sum())
                    except Exception as _e_obs:
                        print(f"    obs overlay skipped for reach {real}: {_e_obs}")
                ax.set_title(f'{feature_label or "reach"} {real}', fontsize=8)
                ax.tick_params(labelsize=6)
                for lbl in ax.get_xticklabels():
                    lbl.set_rotation(30)
                    lbl.set_ha('right')
            ttl = f'{comp}{separator}{spec}'
            if pages > 1:
                ttl += f'  (page {pg + 1}/{pages})'
            fig.suptitle(f'{ttl}   [{ylabel}]', fontsize=12)
            fig.tight_layout(rect=[0, 0, 1, 0.96])
            safe = _re.sub(r'[^A-Za-z0-9_.-]', '_', f'{comp}_{spec}')
            fname = _os.path.join(
                out_dir,
                f'{safe}_matrix' + (f'_p{pg + 1}' if pages > 1 else '') + '.png')
            try:
                fig.savefig(fname, dpi=150)
                saved.append(fname)
                print(f"  ✓ static matrix: {fname}  "
                      f"({m} {feature_label or 'reach'}(s), "
                      f"{n_obs} observation point(s) overlaid)")
            finally:
                plt.close(fig)
    print(f"  Static plot matrices saved: {len(saved)} figure(s) → {out_dir}")
    return saved


# ── Time-series decimation ──────────────────────────────────────────────────
# A full multi-year hourly run across many reaches embeds hundreds of MB of
# inline JSON in the report (e.g. 179 reaches x ~120k hourly steps ~= 550 MB),
# which crashes the browser tab.  Decimate each trace to a bounded number of
# points — visually identical at screen resolution while keeping the file
# loadable.  The budget is shared across traces so the TOTAL embedded size is
# bounded no matter how many features are plotted.  The full-resolution data
# always remains in the HDF5 outputs.  Tunable via env vars:
#   OWQ_PLOT_POINT_BUDGET  total points across one plot   (default 500000)
#   OWQ_PLOT_MIN_POINTS / OWQ_PLOT_MAX_POINTS  per-trace clamp
_PLOT_POINT_BUDGET = int(os.environ.get("OWQ_PLOT_POINT_BUDGET", "500000"))
_PLOT_MIN_POINTS = int(os.environ.get("OWQ_PLOT_MIN_POINTS", "1500"))
_PLOT_MAX_POINTS = int(os.environ.get("OWQ_PLOT_MAX_POINTS", "10000"))
_DECIM_LOGGED = set()


def _per_trace_cap(n_features):
    """Per-trace point cap so a whole plot stays within the point budget."""
    n = max(1, int(n_features or 1))
    return max(_PLOT_MIN_POINTS, min(_PLOT_MAX_POINTS, _PLOT_POINT_BUDGET // n))


def _decimate_series(series, max_points):
    """Peak-preserving downsample of a Series to <= max_points points.

    Uses a min/max envelope: the series is split into ``max_points // 2`` equal
    buckets and each bucket contributes BOTH its minimum and maximum sample
    (emitted in time order), so sharp peaks and troughs survive instead of being
    skipped the way plain stride sampling can.  The first and last samples are
    always kept, and an all-NaN bucket keeps one sample so gaps stay visible.
    Returns the series unchanged when it already fits or max_points <= 0; falls
    back to stride sampling if the envelope can't be computed.  Logs once per
    distinct cap.  Full-resolution data always remains in the HDF5 outputs."""
    n = len(series)
    if not max_points or max_points <= 0 or n <= max_points:
        return series
    if max_points not in _DECIM_LOGGED:
        _DECIM_LOGGED.add(max_points)
        print(f"  ℹ Long time series downsampled to ≤{max_points} points/trace "
              f"(peak-preserving min/max envelope) for a browser-loadable "
              f"report (full data stays in the HDF5 outputs).")
    try:
        vals = np.asarray(series.values, dtype='float64')
        n_buckets = max(1, max_points // 2)
        edges = np.linspace(0, n, n_buckets + 1).astype(int)
        keep = {0, n - 1}
        for b in range(n_buckets):
            lo, hi = int(edges[b]), int(edges[b + 1])
            if hi <= lo:
                continue
            seg = vals[lo:hi]
            finite = ~np.isnan(seg)
            if finite.any():
                sub = np.nonzero(finite)[0]
                keep.add(lo + int(sub[np.argmin(seg[sub])]))   # trough
                keep.add(lo + int(sub[np.argmax(seg[sub])]))   # peak
            else:
                keep.add(lo)  # all-NaN bucket → keep one sample so the gap shows
        return series.iloc[sorted(keep)]
    except Exception:
        # Robust fallback: uniform stride, keeping the last sample.
        stride = int(math.ceil(n / max_points))
        decim = series.iloc[::stride]
        if len(decim) and decim.index[-1] != series.index[-1]:
            decim = pd.concat([decim, series.iloc[[-1]]])
        return decim


def _build_traces(feature_data, n_visible=10, feature_label='Feature'):
    """Build Plotly trace dicts from a {fid: pd.Series} dictionary.

    Parameters
    ----------
    feature_data : dict
        {feature_id: pd.Series} — each Series has a time index.
    n_visible : int
        When more than 20 features, only the first *n_visible* are shown
        by default; the rest are set to ``'legendonly'``.
    feature_label : str
        Label prefix for legend entries (e.g. 'SubId', 'SegId').

    Returns
    -------
    list[dict]
        Plotly trace dicts ready for ``json.dumps()``.
    """
    traces = []
    n_features = len(feature_data)
    _cap = _per_trace_cap(n_features)

    for idx, (fid, series) in enumerate(feature_data.items()):
        series = _decimate_series(series, _cap)
        # Convert time index to ISO strings for Plotly
        if isinstance(series.index, pd.DatetimeIndex):
            x_vals = series.index.strftime('%Y-%m-%dT%H:%M:%S').tolist()
        else:
            x_vals = series.index.tolist()

        # Convert NaN to None (JSON null) so Plotly renders gaps
        y_vals = [None if (isinstance(v, float) and np.isnan(v)) else float(v)
                  for v in series.values]

        trace = {
            'x': x_vals,
            'y': y_vals,
            'mode': 'lines',
            'name': f'{feature_label} {fid}',
            'hovertemplate': f'{feature_label} {fid}<br>%{{x}}<br>%{{y:.4g}}<extra></extra>',
        }

        # For >20 features, hide extras behind legend toggle
        if n_features > 20 and idx >= n_visible:
            trace['visible'] = 'legendonly'

        traces.append(trace)

    return traces


# ── Debug-mode helpers ──────────────────────────────────────────────────
# Colorway matching Plotly layout — explicit assignment lets debug traces
# reuse the same colour as their corresponding main trace.
_COLORWAY = ['#0066cc', '#00a86b', '#ff6b35', '#004499', '#34d399', '#fb923c',
             '#667eea', '#764ba2', '#e63946', '#2ec4b6', '#e9c46a', '#264653']

# Metadata for each debug file extension
_DEBUG_EXT_META = {
    'd_output_dt_chemistry': {'label': 'dC/dt chem',   'dash': 'dash'},
    'd_output_dt_sorption': {'label': 'dC/dt sorpt',  'dash': 'dash'},
    'd_output_dt_transport_diss': {'label': 'dC/dt transp diss (water)', 'dash': 'dot'},
    'd_output_dt_transport_part': {'label': 'dC/dt transp part (sediment)', 'dash': 'dot'},
    'd_output_sed_mobilized': {'label': 'dM/dt mobilized (erosion)', 'dash': 'dash'},
    'd_output_sed_transport': {'label': 'dM/dt transport (routing)', 'dash': 'dot'},
    'd_output_ss':           {'label': 'SS',            'dash': 'dashdot'},
    'd_output_ewf':          {'label': 'EWF',           'dash': 'longdash'},
    'd_output_ic':           {'label': 'IC',            'dash': 'longdashdot'},
}


def _hru_from_fid(fid):
    """Extract the HRU/reach ID from a display fid like ``"1 (z1)"`` → ``"1"``."""
    import re
    m = re.match(r'^(.+?) \(z\d+\)$', str(fid))
    return m.group(1) if m else str(fid)


def _build_global_color_map(all_fids):
    """Build a consistent HRU→colour mapping from all fids across all plots.

    Colours are assigned by sorted HRU ID so they stay stable regardless
    of compartment or data type.
    """
    hru_set = set()
    for fid in all_fids:
        hru_set.add(_hru_from_fid(fid))
    hru_sorted = sorted(hru_set)
    hru_color = {hru: _COLORWAY[i % len(_COLORWAY)]
                 for i, hru in enumerate(hru_sorted)}
    # Expand to full fids (with layer suffixes)
    color_map = {}
    for fid in all_fids:
        hru = _hru_from_fid(fid)
        color_map[fid] = hru_color[hru]
    return color_map


def _build_traces_with_colors(feature_data, n_visible=10, feature_label='Feature',
                              global_color_map=None):
    """Like ``_build_traces`` but assigns explicit colours from ``_COLORWAY``.

    Parameters
    ----------
    global_color_map : dict or None
        Pre-built fid→colour mapping.  When provided, colours are taken
        from this map so they stay consistent across all compartments.

    Returns
    -------
    (list[dict], dict)
        (traces, color_map) where *color_map* maps ``fid → hex colour``.
    """
    traces = []
    color_map = {}
    n_features = len(feature_data)
    _cap = _per_trace_cap(n_features)

    for idx, (fid, series) in enumerate(feature_data.items()):
        series = _decimate_series(series, _cap)
        if global_color_map and fid in global_color_map:
            color = global_color_map[fid]
        else:
            color = _COLORWAY[idx % len(_COLORWAY)]
        color_map[fid] = color

        if isinstance(series.index, pd.DatetimeIndex):
            x_vals = series.index.strftime('%Y-%m-%dT%H:%M:%S').tolist()
        else:
            x_vals = series.index.tolist()

        y_vals = [None if (isinstance(v, float) and np.isnan(v)) else float(v)
                  for v in series.values]

        trace = {
            'x': x_vals,
            'y': y_vals,
            'mode': 'lines',
            'name': f'{feature_label} {fid}',
            'hovertemplate': (f'{feature_label} {fid}<br>'
                              f'%{{x}}<br>%{{y:.4g}}<extra></extra>'),
            'line': {'color': color},
        }

        if n_features > 20 and idx >= n_visible:
            trace['visible'] = 'legendonly'

        traces.append(trace)

    return traces, color_map


def _build_debug_traces(feature_data, color_map, ext_label, dash_style,
                        feature_label='Feature'):
    """Build traces for a single debug extension.

    Each trace gets its own legend entry showing the feature ID and the
    derivative label, e.g. ``HRU 1 (z1) dC/dt chem``.  Traces share
    the colour of the matching main-trace but use a different dash pattern.
    They start visible and can be toggled with the Debug button.
    """
    traces = []
    _cap = _per_trace_cap(len(feature_data))

    for fid, series in feature_data.items():
        series = _decimate_series(series, _cap)
        color = color_map.get(fid, '#888')

        if isinstance(series.index, pd.DatetimeIndex):
            x_vals = series.index.strftime('%Y-%m-%dT%H:%M:%S').tolist()
        else:
            x_vals = series.index.tolist()

        y_vals = [None if (isinstance(v, float) and np.isnan(v)) else float(v)
                  for v in series.values]

        trace = {
            'x': x_vals,
            'y': y_vals,
            'mode': 'lines',
            'name': f'{feature_label} {fid} {ext_label}',
            'hovertemplate': (f'{feature_label} {fid} {ext_label}<br>'
                              f'%{{x}}<br>%{{y:.4g}}<extra></extra>'),
            'line': {'color': color, 'dash': dash_style, 'width': 1.5},
            'legendgroup': f'debug_{ext_label}_{fid}',
            'showlegend': True,
            'visible': True,
        }

        traces.append(trace)

    return traces


def _build_html(plots, what2map, hostmodel, river_geojson=None,
                map_center=None, map_bounds=None, mapping_key='SegId',
                observation_data=None, feature_label=None,
                map_geom_type='line', station_locations=None,
                station_to_feature=None,
                pouring_point_stations=None, separator=' | ',
                basin_geojson=None, river_line_geojson=None,
                config_template_path=None, flux_names=None,
                river_mapping_key=None, dual_interactive=False, host_label=None):
    """Build a self-contained HTML string with interactive Plotly.js charts.

    Parameters
    ----------
    plots : list[dict]
        Each dict has keys: id, title, traces, ylabel, xtype, caption.
    what2map : str
        'hostmodel' or 'openwq'.
    hostmodel : str
        Host model name (e.g. 'mizuroute').
    river_geojson : dict or None
        GeoJSON FeatureCollection for the PRIMARY interactive layer
        (the one whose features match plot data and are clickable).
    map_center : list or None
        [lat, lng] for the initial map center.
    map_bounds : tuple or None
        (minx, miny, maxx, maxy) for auto-fitting the map.
    mapping_key : str
        Property name in the GeoJSON features that matches feature IDs in plots.
    feature_label : str or None
        Display label for features in legends, tooltips, etc.
        If None, defaults to mapping_key.
    map_geom_type : str
        'line' for river segments, 'polygon' for basin/HRU areas.
        Describes the geometry type of the PRIMARY interactive layer.
    basin_geojson : dict or None
        GeoJSON FeatureCollection for basin/catchment polygons.
        Always rendered at the back. Interactive if map_geom_type=='polygon'.
    river_line_geojson : dict or None
        GeoJSON FeatureCollection for river network lines.
        Rendered on top of basins. Interactive if map_geom_type=='line'.

    Returns
    -------
    str
        Complete HTML document as a string.
    """
    if feature_label is None:
        feature_label = mapping_key
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    n_plots = len(plots)

    # Build a stable fid → color mapping so map and plots use identical colors.
    _colorway = ['#0066cc','#00a86b','#ff6b35','#004499','#34d399','#fb923c',
                 '#667eea','#764ba2','#e63946','#2ec4b6','#e9c46a','#264653']
    _label_prefix = f'{feature_label} '
    _all_fids_set = set()
    for p in plots:
        for t in p['traces']:
            # Only collect feature IDs from main traces (not debug)
            if t.get('legendgroup', '').startswith('debug_'):
                continue
            fid = t['name'].replace(_label_prefix, '')
            _all_fids_set.add(fid)

    # Detect layers: fids like "1 (z1)", "1 (z2)" have a " (z<n>)" suffix
    _LAYER_RE = re.compile(r'^(.+?) \((z\d+)\)$')

    def _smart_sort_key(s):
        """Sort key that orders pure-numeric IDs numerically.

        With the default lexicographic sort, sequential IDs come back as
        ``['1','10','11','2','3']``, which means the i-th element no longer
        matches the i-th element of a list of real basin IDs (which usually
        are large fixed-width integers and *do* sort consistently).  That
        breaks the position-based plot ↔ map bridge built below.
        """
        s = str(s)
        m = _LAYER_RE.match(s)
        base = m.group(1) if m else s
        try:
            return (0, int(base), s)
        except ValueError:
            return (1, base.lower(), s)

    _all_fids_sorted = sorted(_all_fids_set, key=_smart_sort_key)

    _all_layers = set()
    _all_hru_ids = set()
    for fid in _all_fids_sorted:
        m = _LAYER_RE.match(fid)
        if m:
            _all_layers.add(m.group(2))
            _all_hru_ids.add(m.group(1))
        else:
            _all_hru_ids.add(fid)
    _all_layers_sorted = sorted(_all_layers, key=lambda x: int(x[1:]) if x[1:].isdigit() else x)
    _has_layers = len(_all_layers) > 0

    # Assign colours based on HRU ID (not layer) so same HRU gets same
    # colour across all layers
    _hru_ids_sorted = sorted(_all_hru_ids, key=_smart_sort_key)
    _hru_color = {hid: _colorway[i % len(_colorway)]
                  for i, hid in enumerate(_hru_ids_sorted)}

    # Build the full fid→color mapping.  For layered fids like "1 (z1)",
    # use the HRU ID colour so all layers of the same HRU share the colour.
    _fid_color = {}
    for fid in _all_fids_sorted:
        m = _LAYER_RE.match(fid)
        if m:
            _fid_color[fid] = _hru_color.get(m.group(1), '#888')
        else:
            _fid_color[fid] = _hru_color.get(fid, '#888')

    # Build a separate color mapping for map GeoJSON features.
    # When plot IDs and map IDs are in the same space (mizuRoute),
    # _fid_color already covers them.  When they differ (SUMMA: HDF5
    # uses sequential 1,2,3 but shapefile uses GRU_ID 740457190 etc.),
    # we build an independent map color dict from the GeoJSON features
    # AND a position-based bridge so the same logical HRU lights up in
    # both the map and the plots when clicked.
    _map_fid_color = {}
    _plot_to_map = {}   # plot HRU id  -> map basin id  (position based)
    _map_to_plot = {}   # map basin id -> plot HRU id   (position based)
    if river_geojson and river_geojson.get('features'):
        _map_fid_set = set()
        for feat in river_geojson['features']:
            mfid = str(feat['properties'].get(mapping_key, ''))
            if mfid:
                _map_fid_set.add(mfid)
        _map_fids_sorted = sorted(_map_fid_set, key=_smart_sort_key)
        _ids_overlap = bool(_map_fid_set & (_all_fids_set | _all_hru_ids))
        if _ids_overlap:
            # IDs match (mizuRoute, or SUMMA after a successful remap):
            # reuse the plot-side colors so a basin and its trace are
            # guaranteed identical.
            for mfid in _map_fids_sorted:
                _map_fid_color[mfid] = (_fid_color.get(mfid) or
                                        _hru_color.get(mfid) or '#888')
        else:
            # IDs don't overlap (SUMMA, basin shapefile uses GRU_IDs but
            # plot data still carries sequential indices).  Assign basin
            # colors from the SAME colorway by the SAME sorted position,
            # so the i-th plot-side HRU and the i-th basin polygon get
            # the same swatch.  Then publish a position-based bridge so
            # clicking a basin can filter plot traces that still carry
            # the sequential ID.
            for i, mfid in enumerate(_map_fids_sorted):
                _map_fid_color[mfid] = _colorway[i % len(_colorway)]
            n_bridge = min(len(_hru_ids_sorted), len(_map_fids_sorted))
            for i in range(n_bridge):
                _plot_to_map[_hru_ids_sorted[i]] = _map_fids_sorted[i]
                _map_to_plot[_map_fids_sorted[i]] = _hru_ids_sorted[i]
            if n_bridge:
                print(f"  Plot↔map ID bridge built: {n_bridge} entries "
                      f"(plot IDs and map IDs are in different namespaces; "
                      f"colors and click broadcast aligned by sorted position)")

    # Stamp explicit line colors onto every trace so Plotly matches the map.
    for p in plots:
        for t in p['traces']:
            if t.get('legendgroup', '').startswith('debug_'):
                # Debug trace: extract fid from hovertemplate (format:
                # "{ext}: {feature_label} {fid}<br>...")
                _ht = t.get('hovertemplate', '')
                _after = _ht.split(_label_prefix)[-1] if _label_prefix in _ht else ''
                _dfid = _after.split('<br>')[0] if '<br>' in _after else ''
                if _dfid and _dfid in _fid_color:
                    _existing = t.get('line', {})
                    _existing['color'] = _fid_color[_dfid]
                    t['line'] = _existing
            else:
                fid = t['name'].replace(_label_prefix, '')
                t['line'] = {'color': _fid_color.get(fid, '#888')}

    # --- Merge observation traces (if any) into each plot ---
    _obs_meta = {}       # {div_id: {trace_index_str: feature_id}}
    _obs_secondary = {}  # {div_id: {trace_index_str: True}} for gray (non-pouring-
                          # point) station traces.  Used by the "secondary
                          # stations" toggle to hide/show them in plots in lock-
                          # step with the map markers.
    _has_obs = set()      # div_ids that have observation traces
    _has_any_secondary = False  # at least one secondary station was emitted
    # The toggle UI also needs to know whether ANY station on the MAP is
    # gray — that includes unmatched stations (which never reach the
    # plots because they have no feature_id).  This covers mizuRoute too:
    # any station the matcher couldn't pin to a reach is rendered gray
    # on the map and should be hideable.
    _has_any_gray_station = bool(station_locations) and any(
        (sid not in (pouring_point_stations or set()))
        for sid in (station_locations or {}).keys()
    )
    if observation_data:
        for p in plots:
            plot_obs = observation_data.get(p['id'], [])
            if not plot_obs:
                continue
            div_id = f'{p["id"]}_div'
            p_meta = {}
            p_sec = {}
            base_idx = len(p['traces'])
            _species_name = p.get('species', '')
            for i, od in enumerate(plot_obs):
                fid = str(od['feature_id'])
                _stn_id = od.get('station_id')
                # Pouring-point stations get their basin/reach colour; all
                # other observations (secondary stations inside an HRU, or
                # stations matched only by nearest-distance fallback) are
                # rendered gray so the plot mirrors the map's colour code.
                _is_primary = (not pouring_point_stations
                               or _stn_id in pouring_point_stations)
                if _is_primary:
                    # Colour the observation to match the SIMULATED trace of the
                    # HRU/reach it belongs to. The sim traces are coloured from
                    # `_hru_color` (keyed by HRU id); station_to_feature may hand
                    # back a MAP-space id (SUMMA basins) or a PLOT-space id
                    # (mizuRoute), so bridge map→plot first, then look up the SAME
                    # authoritative colour. This guarantees obs = its HRU line in
                    # every namespace (previously it fell through to _map_fid_color
                    # which is only aligned by coincidence).
                    _pf = _map_to_plot.get(fid, fid)
                    color = (_hru_color.get(_pf)
                             or _fid_color.get(_pf)
                             or _hru_color.get(fid)
                             or _map_fid_color.get(fid)
                             or '#888')
                else:
                    color = '#888'
                trace = {
                    'x': od['x'],
                    'y': od['y'],
                    'mode': 'markers',
                    'name': f'Obs: {od["station_id"]}',
                    'marker': {
                        'color': color,
                        'size': 5,
                        'symbol': 'circle',
                        'line': {'width': 0.5, 'color': '#333'},
                    },
                    'hovertemplate': (
                        f'Station {od["station_id"]}<br>'
                        f'Species: {_species_name}<br>'
                        f'%{{x}}<br>%{{y:.4g}}'
                        f'<extra>\u2192 {feature_label} {fid}</extra>'
                    ),
                    'showlegend': False,
                }
                p['traces'].append(trace)
                _tidx_str = str(base_idx + i)
                p_meta[_tidx_str] = fid
                if not _is_primary:
                    p_sec[_tidx_str] = True
                    _has_any_secondary = True
            if p_meta:
                _obs_meta[div_id] = p_meta
                _has_obs.add(div_id)
            if p_sec:
                _obs_secondary[div_id] = p_sec

    # --- Compute summary stats for header KPI boxes ---
    _species_list = []
    _seen_species = set()
    for p in plots:
        s = p.get('species', p.get('title', ''))
        if s and s not in _seen_species:
            _seen_species.add(s)
            _species_list.append(s)
    _n_features = len(_all_fids_sorted)

    # Time range from traces
    _date_strs = []
    for p in plots:
        for t in p['traces']:
            if t.get('x') and t.get('mode') == 'lines':
                _date_strs.extend([str(x) for x in t['x'] if x])
    if _date_strs:
        _date_strs_sorted = sorted(_date_strs)
        _time_range_str = (f"{_date_strs_sorted[0][:10]} &rarr; "
                           f"{_date_strs_sorted[-1][:10]}")
    else:
        _time_range_str = "N/A"

    # Observation count
    _n_obs_stations = 0
    _n_obs_records = 0
    if observation_data:
        _obs_stn_set = set()
        for plot_obs_list in observation_data.values():
            for od in plot_obs_list:
                _obs_stn_set.add(od.get('station_id'))
                _n_obs_records += len(od.get('y', []))
        _n_obs_stations = len(_obs_stn_set)

    H = []

    # --- HEAD ---
    H.append("""<!DOCTYPE html>
<html lang="en" data-theme="dark">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>OpenWQ &mdash; Simulation Report</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@300;400;500;600;700&family=JetBrains+Mono:wght@400;500&display=swap" rel="stylesheet">
<script src="https://cdn.plot.ly/plotly-basic-2.35.2.min.js" defer></script>
<link rel="stylesheet" href="https://unpkg.com/leaflet@1.9.4/dist/leaflet.css"/>
<script src="https://unpkg.com/leaflet@1.9.4/dist/leaflet.js" defer></script>
<style>
:root,[data-theme="light"]{
  --primary:#0066cc;--primary-dark:#004499;
  --secondary:#00a86b;--accent:#ff6b35;
  --bg:#f0f2f5;--surface:#fff;--text:#2d3436;--text2:#636e72;
  --border:#e2e8f0;--border2:#d0d4da;
  --shadow:0 4px 20px rgba(0,0,0,.06);--shadow-lg:0 10px 40px rgba(0,0,0,.08);
  --glass:rgba(255,255,255,.85);
  --plot-bg:#fff;--plot-grid:#f0f0f0;--plot-font:#333;
}
[data-theme="dark"]{
  --primary:#4d9ee8;--primary-dark:#3a8bd4;
  --secondary:#34d399;--accent:#fb923c;
  --bg:#0f1117;--surface:#1a1b2e;--text:#e2e8f0;--text2:#a0aec0;
  --border:#2a2b3d;--border2:#3a3b4d;
  --shadow:0 4px 20px rgba(0,0,0,.3);--shadow-lg:0 10px 40px rgba(0,0,0,.4);
  --glass:rgba(15,17,23,.92);
  --plot-bg:#1e1f2e;--plot-grid:#2d2e42;--plot-font:#ccc;
}
*{margin:0;padding:0;box-sizing:border-box}
body{font-family:'Inter',-apple-system,BlinkMacSystemFont,sans-serif;background:var(--bg);
  color:var(--text);line-height:1.65}
html,.main{scroll-behavior:smooth}
a{color:var(--primary);text-decoration:none}
.layout{display:flex;height:100vh;overflow:hidden}
.sidebar{width:220px;min-width:120px;max-width:50vw;height:100vh;background:var(--glass);
  backdrop-filter:blur(12px);border-right:none;padding:1.2rem .8rem;
  display:flex;flex-direction:column;z-index:10;overflow-y:auto;flex-shrink:0;
  transition:background .3s;position:relative}
.sidebar-handle{position:absolute;top:0;right:0;width:5px;height:100%;
  cursor:col-resize;background:var(--border);transition:background .15s;z-index:11}
.sidebar-handle:hover,.sidebar-handle.dragging{background:var(--primary);width:5px}
.sidebar .logo{font-weight:700;font-size:1.1rem;margin-bottom:1.2rem;
  padding-left:.7rem;letter-spacing:-.3px;color:var(--text)}
.sidebar .logo span{color:var(--primary)}
.sidebar nav{display:flex;flex-direction:column;gap:2px}
.sidebar nav a{display:block;padding:.4rem .7rem;border-radius:6px;font-size:.82rem;
  color:var(--text2);transition:all .15s;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.sidebar nav a:hover{background:rgba(0,102,204,.06);color:var(--primary)}
.sidebar nav a.active{background:rgba(0,102,204,.1);color:var(--primary);font-weight:600}
.theme-toggle{margin-top:auto;padding-top:1rem;border-top:1px solid var(--border)}
.theme-btn{display:flex;align-items:center;gap:.5rem;width:100%;padding:.45rem .7rem;
  border:1px solid var(--border);border-radius:8px;background:var(--surface);
  color:var(--text2);font-size:.78rem;cursor:pointer;transition:all .15s;font-family:inherit}
.theme-btn:hover{border-color:var(--primary);color:var(--primary)}
.theme-btn svg{width:16px;height:16px;flex-shrink:0}
.main{flex:1;min-width:0;overflow-y:auto;overflow-x:hidden;height:100vh}
.top-fixed{position:sticky;top:0;z-index:20;flex-shrink:0}
.header{background:linear-gradient(135deg,#1a1a2e 0%,#16213e 50%,#0f3460 100%);
  color:#fff;padding:1.2rem 2.5rem 1rem;position:relative;overflow:hidden}
.header::before{content:'';position:absolute;inset:0;
  background:radial-gradient(circle at 80% 20%,rgba(255,255,255,.08) 0%,transparent 60%)}
.header h1{font-size:2rem;font-weight:700;letter-spacing:-.5px;position:relative}
.header h1 span{color:var(--primary)}
.header .subtitle{opacity:.8;font-size:.92rem;margin-top:.4rem;position:relative}
.header .meta{display:flex;gap:1.2rem;margin-top:1rem;font-size:.78rem;opacity:.7;
  flex-wrap:wrap;position:relative}
.header .meta span{background:rgba(255,255,255,.1);padding:.2rem .6rem;border-radius:20px}
.container{max-width:1100px;margin:0 auto;padding:2rem 2rem 3rem}
.section{margin-bottom:2.5rem}
.section h2{font-size:1.2rem;font-weight:700;color:var(--text);margin-bottom:1rem;
  display:flex;align-items:center;gap:.5rem;letter-spacing:-.3px}
.section h2::before{content:'';width:5px;height:1.2em;border-radius:3px;
  background:linear-gradient(180deg,var(--primary),var(--primary-dark));flex-shrink:0}
.card{background:var(--surface);border:1px solid var(--border);border-radius:16px;
  padding:1.5rem;box-shadow:var(--shadow);transition:transform .3s,box-shadow .3s}
.card:hover{box-shadow:var(--shadow-lg);border-color:var(--border2)}
.plot-caption{font-size:.82rem;color:var(--text2);margin-top:.5rem;text-align:right}
.plot-toolbar{display:flex;align-items:center;gap:6px;padding:6px 10px;margin-bottom:4px;
  font-size:.8rem;flex-wrap:wrap}
.plot-toolbar label{color:var(--text2);font-weight:600}
.tb-btn{padding:3px 10px;border:1px solid var(--border);border-radius:4px;
  background:var(--surface);color:var(--text);cursor:pointer;font-size:.78rem;
  transition:background .15s,color .15s}
.tb-btn:hover{background:var(--primary);color:#fff}
.tb-btn.active{background:var(--primary);color:#fff}
.tb-input{width:80px;padding:2px 6px;border:1px solid var(--border);border-radius:4px;
  font-size:.78rem;background:var(--surface);color:var(--text)}
.tb-date{width:120px}
.tb-sep{width:1px;height:18px;background:var(--border);margin:0 4px}
.layer-bar{background:var(--surface);
  border-bottom:1px solid var(--border);padding:6px 12px;display:flex;
  align-items:center;gap:6px;font-size:.82rem;box-shadow:0 2px 8px rgba(0,0,0,.08)}
.layer-bar label{font-weight:700;margin-right:4px;color:var(--text)}
#mapContainer{width:100%;height:420px;border-radius:12px;z-index:1}
.map-legend{background:var(--glass);
  backdrop-filter:blur(8px);border:1px solid var(--border);border-radius:8px;
  padding:.5rem .7rem;font-size:.72rem;overflow-y:auto;
  color:var(--text);min-width:90px}
.map-legend .ml-title{font-weight:600;margin-bottom:.3rem;font-size:.8rem}
.map-legend .ml-item{display:flex;align-items:center;gap:.4rem;padding:2px 4px;
  border-radius:4px;cursor:pointer;transition:background .15s}
.map-legend .ml-item:hover{background:rgba(0,102,204,.08)}
.map-legend .ml-item.active{background:rgba(0,102,204,.18);font-weight:600;border-left:3px solid var(--primary,#0066cc);padding-left:3px}
.map-legend.has-selection .ml-item:not(.active){opacity:.35}
.map-legend .ml-swatch{width:14px;height:4px;border-radius:2px;flex-shrink:0}
.map-legend .ml-toggles{display:flex;flex-direction:column;gap:2px;margin-bottom:2px}
.map-legend .ml-toggle{display:flex;align-items:center;gap:4px;font-size:.72rem;cursor:pointer}
.map-legend .ml-toggle input{margin:0;cursor:pointer}
.map-legend .ml-toggle label{cursor:pointer;user-select:none}
</style>
</head>
<body>""")

    # --- SIDEBAR ---
    H.append('<div class="layout">')
    H.append('<aside class="sidebar">')
    H.append('<div class="logo">Open<span>WQ</span> Simulation Report</div>')
    H.append('<nav>')
    _map_title = 'HRU / Basin Map' if map_geom_type == 'polygon' else 'River Network Map'
    if river_geojson:
        H.append(f'<a href="#rivermap">{_map_title}</a>')
    # Split the nav into a Compartments section and a Fluxes section (the
    # exported FLUXES_CONC_TO_PRINT). A plot whose compartment name is in
    # flux_names is an exported flux; each section gets its own group header.
    _flux_set = set(flux_names or [])
    _comp_plots = [p for p in plots if p.get('compartment', '') not in _flux_set]
    _flux_plots = [p for p in plots if p.get('compartment', '') in _flux_set]

    def _emit_nav_section(_section_title, _section_plots):
        if not _section_plots:
            return
        if _section_title:
            H.append(f'<div style="font-size:.7rem;font-weight:700;letter-spacing:.06em;'
                     f'text-transform:uppercase;color:var(--muted);'
                     f'margin:.9rem 0 .15rem;padding-left:.2rem;'
                     f'border-bottom:1px solid var(--border);padding-bottom:.15rem">'
                     f'{_section_title}</div>')
        _prev = None
        for p in _section_plots:
            _nc = p.get('compartment', '')
            if _nc and _nc != _prev:
                _cid = f'comp_{re.sub(r"[^a-zA-Z0-9]", "_", _nc)}'
                H.append(f'<a href="#{_cid}" style="font-weight:700;'
                         f'margin-top:.35rem;color:var(--text)">{_nc}</a>')
                _prev = _nc
            _nav_label = p.get('nav_title', p['title'])
            H.append(f'<a href="#{p["id"]}" style="padding-left:1.2rem">'
                     f'{_nav_label}</a>')

    # Only show the section headers when BOTH kinds are present, so a
    # compartments-only (or fluxes-only) report keeps its original flat look.
    if _comp_plots and _flux_plots:
        _emit_nav_section('Compartments', _comp_plots)
        _emit_nav_section('Fluxes', _flux_plots)
    else:
        _emit_nav_section(None, plots)
    H.append('</nav>')
    H.append("""<div class="theme-toggle">
<button class="theme-btn" onclick="toggleTheme()">
<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"
  stroke-linecap="round" stroke-linejoin="round">
<circle cx="12" cy="12" r="5"/><line x1="12" y1="1" x2="12" y2="3"/>
<line x1="12" y1="21" x2="12" y2="23"/><line x1="4.22" y1="4.22" x2="5.64" y2="5.64"/>
<line x1="18.36" y1="18.36" x2="19.78" y2="19.78"/><line x1="1" y1="12" x2="3" y2="12"/>
<line x1="21" y1="12" x2="23" y2="12"/><line x1="4.22" y1="19.78" x2="5.64" y2="18.36"/>
<line x1="18.36" y1="5.64" x2="19.78" y2="4.22"/>
</svg>
<span>Toggle Theme</span>
</button>
</div>""")
    H.append('<div class="sidebar-handle" id="sidebarHandle"></div>')
    H.append('</aside>')

    # --- MAIN ---
    H.append('<div class="main">')

    # --- FIXED TOP BAR (header + layer selector, always pinned) ---
    H.append('<div class="top-fixed">')

    # Header
    mode_label = what2map.upper() if what2map else 'N/A'
    host_label = (host_label or hostmodel or 'N/A').upper()
    _obs_label = (f'{_n_obs_stations} station(s), {_n_obs_records} records'
                  if _n_obs_stations else 'None')
    _species_str = ', '.join(_species_list) if _species_list else 'N/A'

    _tpl_p = (config_template_path or "")
    _tpl_callout = (
        '<div style="border:1px solid var(--border,#e5e7eb);'
        'border-left:5px solid var(--accent,#ff8c42);'
        'background:rgba(127,127,127,.06);border-radius:8px;'
        'padding:.8rem 1rem;margin:0 0 1.1rem;">'
        '<div style="font-weight:800;font-size:.78rem;letter-spacing:.04em;'
        'text-transform:uppercase;color:var(--accent,#ff8c42);'
        'margin-bottom:.35rem;">&#128196; Based on config template</div>'
        '<code style="display:block;font-family:ui-monospace,SFMono-Regular,'
        'Menlo,monospace;font-size:.84rem;font-weight:600;'
        'color:var(--text,#1a1a2e);word-break:break-all;line-height:1.45;">'
        + _tpl_p.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        + '</code></div>'
    ) if _tpl_p else ""
    H.append(f"""<div class="header">
<h1>Open<span>WQ</span> &mdash; Simulation Report</h1>
<p class="subtitle">{mode_label} mode &mdash; {n_plots} time-series plot(s)</p>
<div class="meta">
<span>Host Model: {host_label}</span>
<span>Generated: {now}</span>
<span>Species: {_species_str}</span>
<span>{feature_label}s: {_n_features}</span>
<span>Period: {_time_range_str}</span>
<span>Observations: {_obs_label}</span>
</div>
</div>""")

    # Layer selector removed from top bar — now per-plot (see plot toolbar below)

    H.append('</div>')  # close top-fixed

    H.append('<div class="container">')

    # Prominent "Based on config template" callout at the top of the body.
    if _tpl_callout:
        H.append(_tpl_callout)

    # --- RIVER NETWORK MAP ---
    if river_geojson:
        _feat_name = feature_label or mapping_key or 'feature'
        _map_click_hint = f'Click a {_feat_name} to select/deselect it. Selected features are isolated in all plots below.'
        H.append(f"""<div class="section" id="rivermap">
<h2>{_map_title}</h2>
<div class="card" style="padding:0;overflow:hidden;position:relative">
<div id="mapContainer"></div>
</div>
<p class="plot-caption" style="margin-top:.4rem;font-size:.78rem;color:var(--text2)">
{_map_click_hint}</p>
</div>""")

    # --- PLOT SECTIONS (grouped by compartment) ---
    _prev_comp = None
    for p in plots:
        _cur_comp = p.get('compartment', '')
        if _cur_comp and _cur_comp != _prev_comp:
            if _prev_comp is not None:
                H.append('</div>')  # close previous compartment group
            _comp_id = f'comp_{re.sub(r"[^a-zA-Z0-9]", "_", _cur_comp)}'
            H.append(f'<div class="section" id="{_comp_id}">'
                     f'<h2 style="font-size:1.3rem;margin-bottom:.5rem">'
                     f'{_cur_comp}</h2></div>')
            H.append(f'<div style="margin-left:.5rem">')
            _prev_comp = _cur_comp
        div_id = f'{p["id"]}_div'
        # Build second row: "Active:" + Concentrations toggle + per-derivative toggles
        _trace_btns = (
            f'  <button class="tb-btn active" '
            f'data-deriv="conc" data-plot="{div_id}" '
            f'onclick="_owqToggleDeriv(this)">'
            f'Concentrations \u2713</button>'
        )
        for _dlbl in p.get('debug_labels', []):
            _btn_id = f'{div_id}_dbg_{_dlbl.replace("/","").replace(" ","_")}'
            _trace_btns += (
                f'  <button class="tb-btn active" id="{_btn_id}" '
                f'data-deriv="{_dlbl}" data-plot="{div_id}" '
                f'onclick="_owqToggleDeriv(this)">'
                f'{_dlbl} \u2713</button>'
            )
        # Observation toggle button (only shown when obs data exists for this plot)
        if div_id in _has_obs:
            _trace_btns += (
                f'  <span class="tb-sep"></span>'
                f'  <button class="tb-btn active" '
                f'data-obs="1" data-plot="{div_id}" '
                f'onclick="_owqToggleObs(this)">'
                f'Observations \u2713</button>'
            )
        # Layer range selector (per-plot, only when THIS plot has layers)
        _layer_row = ''
        _plot_layers = set()
        for _t in p['traces']:
            _tm = _LAYER_RE.match(
                (_t.get('name', '').replace(_label_prefix, '')))
            if _tm:
                _plot_layers.add(_tm.group(2))
        _plot_layers_sorted = sorted(
            _plot_layers,
            key=lambda x: int(x[1:]) if x[1:].isdigit() else x)
        if len(_plot_layers_sorted) > 1:
            _opts = ''.join(
                f'<option value="{lyr}">{lyr}</option>'
                for lyr in _plot_layers_sorted
            )
            _layer_row = (
                f'<div class="plot-toolbar" data-plot="{div_id}" style="padding-top:0">'
                f'  <label style="font-weight:700">Layers:</label>'
                f'  <select class="tb-input" id="{div_id}_lyrFrom" '
                f'style="width:auto;min-width:60px;padding:2px 4px" '
                f'onchange="_owqApplyLayerRange(\'{div_id}\')">{_opts}</select>'
                f'  <label style="margin:0 2px">to</label>'
                f'  <select class="tb-input" id="{div_id}_lyrTo" '
                f'style="width:auto;min-width:60px;padding:2px 4px" '
                f'onchange="_owqApplyLayerRange(\'{div_id}\')">{_opts}</select>'
                f'  <button class="tb-btn" '
                f'onclick="_owqLayerAll(\'{div_id}\')">All</button>'
                f'</div>'
            )
        # Display title: use short species name when inside a compartment group
        _display_title = p['title']
        _nav_t = p.get('nav_title', '')
        if _nav_t and _cur_comp:
            _display_title = (f'<span style="color:var(--primary);font-weight:400">'
                              f'{separator.strip()}</span> {_nav_t}')
        H.append(f"""<div class="section" id="{p['id']}">
<h2>{_display_title}</h2>
<div class="plot-toolbar" data-plot="{div_id}">
  <button class="tb-btn" onclick="_owqToggleLog('{div_id}',this)">Y Log</button>
  <span class="tb-sep"></span>
  <label>Y:</label>
  <input type="number" class="tb-input" id="{div_id}_ymin" placeholder="min" step="any">
  <input type="number" class="tb-input" id="{div_id}_ymax" placeholder="max" step="any">
  <span class="tb-sep"></span>
  <label>X:</label>
  <input type="date" class="tb-input tb-date" id="{div_id}_xmin">
  <input type="date" class="tb-input tb-date" id="{div_id}_xmax">
  <span class="tb-sep"></span>
  <button class="tb-btn" onclick="_owqApplyRange('{div_id}')">Apply</button>
  <button class="tb-btn" onclick="_owqAxisTight('{div_id}')">Tight</button>
  <button class="tb-btn" onclick="_owqResetRange('{div_id}',this)">Reset</button>
  <span class="tb-sep"></span>
  <label style="display:inline-flex;align-items:center;gap:.3rem;cursor:pointer;user-select:none"
         title="Disable / enable scroll &amp; box zoom">
    <input type="checkbox" class="lock-zoom" data-target="{div_id}" checked> Lock zoom</label>
  <button type="button" class="tb-btn pdf-btn" data-target="{div_id}"
          title="Download this figure as a branded PDF (A4). First click fetches jsPDF from the CDN.">&#128196; PDF</button>
</div>
<div class="plot-toolbar" data-plot="{div_id}" style="padding-top:0">
  <label style="font-weight:700">Active:</label>
{_trace_btns}
</div>
{_layer_row}
<div class="card">
<div id="{div_id}" style="width:100%;min-height:500px"></div>
<p class="plot-caption">{p.get('caption', '')}</p>
</div>
</div>""")

    if _prev_comp is not None:
        H.append('</div>')  # close last compartment group

    H.append('</div>')  # container
    H.append('</div>')  # main
    H.append('</div>')  # layout

    # --- JAVASCRIPT ---
    # Theme restore + sidebar resize run immediately (before deferred scripts)
    H.append("""<script>
(function(){
  var saved = localStorage.getItem('owq_theme');
  if(saved) document.documentElement.setAttribute('data-theme', saved);
})();
// Sidebar drag-to-resize
(function(){
  var handle=document.getElementById('sidebarHandle');
  if(!handle) return;
  var sidebar=handle.parentElement;
  var dragging=false;
  handle.addEventListener('mousedown',function(e){
    e.preventDefault();
    dragging=true;
    handle.classList.add('dragging');
    document.body.style.cursor='col-resize';
    document.body.style.userSelect='none';
  });
  document.addEventListener('mousemove',function(e){
    if(!dragging) return;
    var newW=e.clientX;
    if(newW<120) newW=120;
    if(newW>window.innerWidth*0.5) newW=window.innerWidth*0.5;
    sidebar.style.width=newW+'px';
  });
  document.addEventListener('mouseup',function(){
    if(!dragging) return;
    dragging=false;
    handle.classList.remove('dragging');
    document.body.style.cursor='';
    document.body.style.userSelect='';
  });
})();
</script>""")

    # Everything else waits for deferred scripts via DOMContentLoaded
    H.append('<script>')
    H.append('document.addEventListener("DOMContentLoaded",function(){')

    # Theme toggle
    H.append("""
window.toggleTheme = function(){
  var el = document.documentElement;
  var t = el.getAttribute('data-theme')==='dark' ? 'light' : 'dark';
  el.setAttribute('data-theme', t);
  localStorage.setItem('owq_theme', t);
  _owqRelayoutAll();
};
""")

    # Feature label prefix (from mapping_key) used by JS for name parsing
    H.append(f"\nvar _owqFeatureLabel = '{feature_label} ';\n")

    # Plotly layout helper
    H.append("""
function _owqLayout(extra){
  var t = document.documentElement.getAttribute('data-theme')==='dark';
  var base = {
    margin:{l:60,r:25,t:30,b:45},
    plot_bgcolor: t?'#1e1f2e':'#fff',
    paper_bgcolor: t?'#1e1f2e':'#fff',
    font:{color:t?'#ccc':'#333',family:'Inter,sans-serif',size:12},
    colorway:['#0066cc','#00a86b','#ff6b35','#004499','#34d399','#fb923c',
              '#667eea','#764ba2','#e63946','#2ec4b6','#e9c46a','#264653'],
    xaxis:{gridcolor:t?'#2a2b3d':'#eee'},
    yaxis:{gridcolor:t?'#2a2b3d':'#eee'},
    legend:{font:{size:11}}
  };
  if(extra){for(var k in extra){base[k]=extra[k];}}
  return base;
}

var PCFG = {responsive:true, displayModeBar:true, displaylogo:false, scrollZoom:true,
  modeBarButtonsToRemove:['lasso2d','select2d'],
  toImageButtonOptions:{format:'svg',filename:'openwq_plot'}};

window._owqPlotIds = [];
function _owqRegister(id){ window._owqPlotIds.push(id); }

// ── Per-figure "Lock zoom" + branded PDF export (replicated from FLUXOS) ──
window.__OWQ_PROJECT_NAME = window.__OWQ_PROJECT_NAME || 'OpenWQ — Simulation Report';
window.__OWQ_GENERATED_AT = window.__OWQ_GENERATED_AT || new Date().toISOString();
function _owqAxisKeys(layout){
  var keys=[]; Object.keys(layout||{}).forEach(function(k){ if(/^(x|y)axis(\\d*)$/.test(k)) keys.push(k); });
  if(!keys.length) keys=['xaxis','yaxis']; return keys;
}
function _owqApplyLock(plot, locked){
  plot.dataset.locked = locked?'true':'false';
  var u={}; _owqAxisKeys(plot.layout||{}).forEach(function(k){ u[k+'.fixedrange']=!!locked; });
  try{ Plotly.relayout(plot, u); }catch(e){}
}
function _owqInstallWheel(plot){
  plot.addEventListener('wheel', function(e){
    if(plot.dataset.locked==='true') e.stopImmediatePropagation();
  }, {capture:true, passive:true});
}
var _OWQ_JSPDF_CDN='https://cdn.jsdelivr.net/npm/jspdf@2.5.1/dist/jspdf.umd.min.js';
function _owqLoadJsPDF(){
  if(window.jspdf&&window.jspdf.jsPDF) return Promise.resolve();
  return new Promise(function(res,rej){
    var s=document.createElement('script'); s.src=_OWQ_JSPDF_CDN; s.async=true;
    s.onload=function(){ (window.jspdf&&window.jspdf.jsPDF)?res():rej(new Error('jsPDF global missing')); };
    s.onerror=function(){ rej(new Error('Failed to load jsPDF from CDN')); };
    document.head.appendChild(s);
  });
}
function _owqFigTitle(plot){
  var n=plot.closest('.section')||plot.parentElement;
  while(n&&n!==document.body){ var h=n.querySelector('h1,h2,h3'); if(h&&h.textContent.trim()) return h.textContent.trim(); n=n.parentElement; }
  return plot.id;
}
function _owqSlug(s){ return (s||'').replace(/[^a-z0-9_-]+/gi,'_').replace(/^_+|_+$/g,''); }
var _OPF={BG:'#ffffff',FG:'#1a1a1a',GRID:'#d4d4d4',FONT:'Inter,Helvetica,Arial,sans-serif',BASE:20,TICK:24,AXIS:28,HEAD:30};
function _owqExportLayout(src){
  var L=JSON.parse(JSON.stringify(src||{}));
  L.paper_bgcolor=_OPF.BG; L.plot_bgcolor=_OPF.BG;
  L.font=Object.assign({},L.font||{},{color:_OPF.FG,size:_OPF.BASE,family:_OPF.FONT});
  if(L.title){ if(typeof L.title==='string') L.title={text:L.title}; L.title.font=Object.assign({},L.title.font||{},{color:_OPF.FG,size:_OPF.HEAD,family:_OPF.FONT}); }
  L.margin=Object.assign({},L.margin||{}); L.margin.l=Math.max(L.margin.l||0,95); L.margin.r=Math.max(L.margin.r||0,50); L.margin.t=Math.max(L.margin.t||0,60); L.margin.b=Math.max(L.margin.b||0,95);
  Object.keys(L).forEach(function(k){ if(!/^(x|y)axis\\d*$/.test(k)) return; var ax=L[k]=Object.assign({},L[k]||{});
    ax.color=_OPF.FG; ax.linecolor=_OPF.FG; ax.gridcolor=_OPF.GRID; ax.zerolinecolor=_OPF.GRID; ax.tickcolor=_OPF.FG; ax.automargin=true;
    ax.tickfont=Object.assign({},ax.tickfont||{},{color:_OPF.FG,size:_OPF.TICK,family:_OPF.FONT});
    if(ax.title){ if(typeof ax.title==='string') ax.title={text:ax.title}; ax.title.font=Object.assign({},ax.title.font||{},{color:_OPF.FG,size:_OPF.AXIS,family:_OPF.FONT}); }
  });
  if(L.legend){ L.legend=Object.assign({},L.legend,{bgcolor:_OPF.BG,bordercolor:_OPF.GRID,font:Object.assign({},(L.legend.font||{}),{color:_OPF.FG,size:_OPF.BASE,family:_OPF.FONT})}); }
  return L;
}
async function _owqDownloadPDF(plot, btn){
  if(!window.Plotly){ alert('Plotly not loaded yet — try again.'); return; }
  var orig=btn?btn.innerHTML:null;
  try{
    if(btn){ btn.disabled=true; btn.innerHTML='\\u231B Building\\u2026'; }
    await _owqLoadJsPDF();
    var cssW=Math.max(plot.clientWidth||1000,800), cssH=Math.max(plot.clientHeight||500,460);
    var png=await Plotly.toImage({data:plot.data||[], layout:_owqExportLayout(plot.layout||{}), config:{displayModeBar:false,staticPlot:true}}, {format:'png', width:cssW*2, height:cssH*2});
    var jsPDF=window.jspdf.jsPDF; var landscape=cssW>=cssH;
    var pdf=new jsPDF({unit:'mm',format:'a4',orientation:landscape?'landscape':'portrait',compress:true});
    var pageW=pdf.internal.pageSize.getWidth(), pageH=pdf.internal.pageSize.getHeight(), margin=12;
    var proj=window.__OWQ_PROJECT_NAME||'OpenWQ', fig=_owqFigTitle(plot), gen=window.__OWQ_GENERATED_AT||new Date().toISOString();
    var BR=[0,102,204], INK=[26,26,26], MUT=[110,110,110]; var ly=margin+2;
    pdf.setFont('helvetica','bold'); pdf.setFontSize(20);
    pdf.setTextColor(INK[0],INK[1],INK[2]); pdf.text('open',margin,ly);
    var ow=pdf.getTextWidth('open'); pdf.setTextColor(BR[0],BR[1],BR[2]); pdf.text('WQ',margin+ow,ly);
    pdf.setFont('helvetica','bold'); pdf.setFontSize(12); pdf.setTextColor(INK[0],INK[1],INK[2]); pdf.text(proj,pageW-margin,ly,{align:'right'});
    pdf.setFont('helvetica','normal'); pdf.setFontSize(10); pdf.setTextColor(MUT[0],MUT[1],MUT[2]); pdf.text(fig,pageW-margin,ly+5,{align:'right'});
    pdf.setDrawColor(BR[0],BR[1],BR[2]); pdf.setLineWidth(0.4); var ruleY=margin+9; pdf.line(margin,ruleY,pageW-margin,ruleY);
    var headerH=12, footerH=8, availW=pageW-2*margin, availH=pageH-2*margin-headerH-footerH, ratio=cssW/cssH;
    var iw=availW, ih=availW/ratio; if(ih>availH){ ih=availH; iw=availH*ratio; }
    var ox=margin+(availW-iw)/2, oy=margin+headerH+(availH-ih)/2;
    pdf.addImage(png,'PNG',ox,oy,iw,ih,undefined,'FAST');
    var fY=pageH-margin/2; pdf.setFont('helvetica','bold'); pdf.setFontSize(9); pdf.setTextColor(INK[0],INK[1],INK[2]); pdf.text('open',margin,fY);
    var owf=pdf.getTextWidth('open'); pdf.setTextColor(BR[0],BR[1],BR[2]); pdf.text('WQ',margin+owf,fY);
    pdf.setFont('helvetica','normal'); pdf.setFontSize(8); pdf.setTextColor(MUT[0],MUT[1],MUT[2]);
    pdf.text('  \\u00b7  generated '+gen.slice(0,19).replace('T',' '), margin+owf+pdf.getTextWidth('WQ'), fY);
    pdf.text(plot.id, pageW-margin, fY, {align:'right'});
    pdf.setProperties({title:fig+' \\u2014 '+proj, subject:'OpenWQ figure export', author:proj, creator:'OpenWQ results report'});
    pdf.save((_owqSlug(proj)?_owqSlug(proj)+'_':'')+_owqSlug(plot.id||fig)+'.pdf');
  }catch(e){ console.error('[owq-pdf]',e); alert('Could not export PDF: '+(e.message||e)); }
  finally{ if(btn){ btn.disabled=false; btn.innerHTML=orig; } }
}
function _owqWireFigTools(){
  document.querySelectorAll('.lock-zoom').forEach(function(cb){
    if(cb.__owqWired) return; cb.__owqWired=true;
    var plot=document.getElementById(cb.getAttribute('data-target')); if(!plot) return;
    _owqInstallWheel(plot); _owqApplyLock(plot, cb.checked);
    cb.addEventListener('change', function(){ _owqApplyLock(plot, cb.checked); });
  });
  document.querySelectorAll('.pdf-btn').forEach(function(btn){
    if(btn.__owqWired) return; btn.__owqWired=true;
    btn.addEventListener('click', function(){ var plot=document.getElementById(btn.getAttribute('data-target')); if(plot) _owqDownloadPDF(plot, btn); });
  });
}
if(document.readyState==='loading') document.addEventListener('DOMContentLoaded', function(){ setTimeout(_owqWireFigTools,400); });
else setTimeout(_owqWireFigTools,400);
var _owqObsMeta = """ + json.dumps(_obs_meta) + """;
// Indexed lookup of which obs-trace tidx in each plot is a SECONDARY
// (gray) station observation, so the "Show secondary obs" toggle can
// hide them in the time-series plots in lock-step with the map markers.
var _owqObsSecondary = """ + json.dumps(_obs_secondary) + """;
// Global visibility flag for secondary (gray) station markers + obs
// traces.  Default: visible.  Flipped by the legend checkbox.
window._owqSecondaryStationsVisible = true;

// True when the trace at index `tidx` in plot `plotId` is a secondary-
// station observation (gray marker on map).  Used by every trace-filter
// site so the toggle propagates to all plots.
window._owqIsSecondaryObsTrace = function(plotId, tidx){
  var s = _owqObsSecondary[plotId];
  return !!(s && s[tidx]);
};

// Toggle observation traces on/off for a specific plot
window._owqToggleObs = function(btn){
  var plotId = btn.getAttribute('data-plot');
  var isActive = btn.classList.toggle('active');
  btn.textContent = isActive ? 'Observations \\u2713' : 'Observations';
  var gd = document.getElementById(plotId);
  if(!gd || !gd.data) return;
  var om = _owqObsMeta[plotId] || {};
  var selFids = window._owqSelectedFids || {};
  var hasSel = Object.keys(selFids).length > 0;
  var secOn = window._owqSecondaryStationsVisible !== false;
  var newVis = gd.data.map(function(t, idx){
    if(om[idx] !== undefined){
      if(!isActive) return false;
      // Hide secondary-station obs when their toggle is off
      if(!secOn && window._owqIsSecondaryObsTrace(plotId, idx)) return false;
      if(hasSel) return selFids[om[idx]] ? true : false;
      return true;
    }
    return t.visible === undefined ? true : t.visible;
  });
  Plotly.restyle(gd, {visible: newVis});
};

function _owqRelayoutAll(){
  var t=document.documentElement.getAttribute('data-theme')==='dark';
  window._owqPlotIds.forEach(function(id){
    try{Plotly.relayout(id,{
      'plot_bgcolor':t?'#1e1f2e':'#fff',
      'paper_bgcolor':t?'#1e1f2e':'#fff',
      'font.color':t?'#ccc':'#333',
      'xaxis.gridcolor':t?'#2a2b3d':'#eee',
      'yaxis.gridcolor':t?'#2a2b3d':'#eee'
    });}catch(e){}
  });
}
""")

    # Helper: get active layers for a specific plot (reads its range dropdowns)
    H.append(f"""
var _owqAllLayers={json.dumps(_all_layers_sorted)};
function _owqGetPlotLayers(plotId){{
  var active={{}};
  var fromEl=document.getElementById(plotId+'_lyrFrom');
  var toEl=document.getElementById(plotId+'_lyrTo');
  if(!fromEl||!toEl) return active;
  function _idx(n){{ var m=n.match(/z(\\d+)/); return m?parseInt(m[1],10):0; }}
  var fi=_idx(fromEl.value), ti=_idx(toEl.value);
  var lo=Math.min(fi,ti), hi=Math.max(fi,ti);
  _owqAllLayers.forEach(function(lyr){{ var li=_idx(lyr); if(li>=lo&&li<=hi) active[lyr]=true; }});
  return active;
}}
""")

    # Plot toolbar controls: log scale toggle, axis range, reset
    H.append("""
window._owqToggleLog = function(plotId, btn){
  var gd=document.getElementById(plotId);
  var cur=(gd.layout&&gd.layout.yaxis&&gd.layout.yaxis.type)||'linear';
  var nxt=cur==='log'?'linear':'log';
  Plotly.relayout(plotId,{'yaxis.type':nxt});
  btn.classList.toggle('active',nxt==='log');
  btn.textContent=nxt==='log'?'Y Log \\u2713':'Y Log';
};
window._owqApplyRange = function(plotId){
  var u={};
  var ymin=document.getElementById(plotId+'_ymin').value;
  var ymax=document.getElementById(plotId+'_ymax').value;
  var xmin=document.getElementById(plotId+'_xmin').value;
  var xmax=document.getElementById(plotId+'_xmax').value;
  if(ymin!==''&&ymax!==''){u['yaxis.range']=[parseFloat(ymin),parseFloat(ymax)];u['yaxis.autorange']=false;}
  if(xmin&&xmax){u['xaxis.range']=[xmin,xmax];u['xaxis.autorange']=false;}
  if(Object.keys(u).length)Plotly.relayout(plotId,u);
};
window._owqResetRange = function(plotId,btn){
  Plotly.relayout(plotId,{'yaxis.autorange':true,'xaxis.autorange':true,'yaxis.type':'linear'});
  var tb=btn.parentElement;
  var lb=tb.querySelector('.tb-btn');
  if(lb){lb.classList.remove('active');lb.textContent='Y Log';}
  tb.querySelectorAll('.tb-input').forEach(function(inp){inp.value='';});
};
window._owqAxisTight = function(plotId){
  var gd=document.getElementById(plotId);
  if(!gd||!gd.data) return;
  var xmin=null,xmax=null,ymin=Infinity,ymax=-Infinity;
  gd.data.forEach(function(t){
    if(t.visible==='legendonly'||t.visible===false) return;
    if(!t.x||!t.y) return;
    t.y.forEach(function(v,i){
      if(v===null||v===undefined) return;
      v=parseFloat(v); if(isNaN(v)) return;
      if(v<ymin) ymin=v; if(v>ymax) ymax=v;
      var xv=t.x[i];
      if(xv!==null&&xv!==undefined){
        if(typeof xv==='string'&&xv.match(/^\\d{4}/)){
          if(!xmin||xv<xmin) xmin=xv;
          if(!xmax||xv>xmax) xmax=xv;
        }else{
          var xn=parseFloat(xv);
          if(!isNaN(xn)){if(xmin===null||xn<xmin)xmin=xn;if(xmax===null||xn>xmax)xmax=xn;}
        }
      }
    });
  });
  if(ymin===Infinity) return;
  var ypad=(ymax-ymin)*0.05; if(ypad===0) ypad=Math.abs(ymax)*0.05||1;
  var upd={'yaxis.range':[ymin-ypad,ymax+ypad],'yaxis.autorange':false};
  if(xmin!==null&&xmax!==null){upd['xaxis.range']=[xmin,xmax];upd['xaxis.autorange']=false;}
  Plotly.relayout(plotId,upd);
};
// Per-trace-type toggle: "conc" for concentrations, or a derivative label
// Uses a full-trace restyle (like _owqRefreshSelection) to keep all states consistent.
window._owqToggleDeriv = function(btn){
  var plotId=btn.getAttribute('data-plot');
  var derivLabel=btn.getAttribute('data-deriv');
  var gd=document.getElementById(plotId);
  if(!gd||!gd.data) return;
  var show=!btn.classList.contains('active');
  var displayText=derivLabel==='conc'?'Concentrations':derivLabel;
  btn.classList.toggle('active',show);
  btn.textContent=show?displayText+' \u2713':displayText;
  // Full restyle of ALL traces — respects all button states, feature selection, layers
  var active=_owqGetPlotLayers(plotId);
  var hasActiveLyr=Object.keys(active).length>0;
  var selFids=window._owqSelectedFids||{};
  var hasSel=Object.keys(selFids).length>0;
  var om=_owqObsMeta[plotId]||{};
  var obsBtn=document.querySelector('[data-plot="'+plotId+'"][data-obs]');
  var obsOn=obsBtn?obsBtn.classList.contains('active'):true;
  var derivBtns=document.querySelectorAll('[data-plot="'+plotId+'"][data-deriv]');
  var newVis=gd.data.map(function(t,tidx){
    // Observation traces
    if(om[tidx]!==undefined){
      if(!obsOn) return false;
      if(hasSel) return selFids[om[tidx]]?true:false;
      return true;
    }
    var lg=t.legendgroup||'';
    var isDebug=lg.indexOf('debug_')===0;
    var tname=(t.name||'').replace(_owqFeatureLabel,'');
    // Check trace-type toggle (conc or derivative)
    var typeOn=true;
    if(isDebug){
      typeOn=false;
      derivBtns.forEach(function(b){
        var dd=b.getAttribute('data-deriv');
        if(dd!=='conc' && lg.indexOf('debug_'+dd+'_')===0
           && b.classList.contains('active')) typeOn=true;
      });
    }else{
      var concBtn=document.querySelector('[data-plot="'+plotId+'"][data-deriv="conc"]');
      if(concBtn && !concBtn.classList.contains('active')) typeOn=false;
    }
    if(!typeOn) return false;
    // Feature selection filter
    if(hasSel){
      var info=_owqExtractHru(tname,lg);
      if(!selFids[info.hru]) return false;
    }
    // Layer filter
    if(hasActiveLyr){
      var m=tname.match(/\(z(\d+)\)/);
      if(m && !active['z'+m[1]]) return false;
    }
    return true;
  });
  Plotly.restyle(gd,{visible:newVis});
};
""")

    # Legend click: disabled — the map is the master controller for feature selection.
    # Clicking a legend item in a plot does nothing; use the map or map legend
    # to select/deselect features across all plots.
    H.append("""
function _owqExtractHru(tname, legendgroup){
  // Extract feature ID (hru) and optional layer from trace name.
  // Trace names: "ID", "ID (z1)", "ID dC/dt chem", "ID (z1) dC/dt chem"
  // For debug traces, the fid is embedded in legendgroup: "debug_{label}_{fid}"
  // 1) Try layer pattern first
  var m=tname.match(/^(.+?) \((z\d+)\)/);
  if(m) return {hru:m[1],layer:m[2]};
  // 2) For debug traces, extract fid from legendgroup
  if(legendgroup && legendgroup.indexOf('debug_')===0){
    // legendgroup format: "debug_{derivLabel}_{fid}"
    // derivLabel can contain '/' so we can't just split on '_'
    // Instead, find the fid at the end: it's the last '_'-separated segment
    var lastUs=legendgroup.lastIndexOf('_');
    if(lastUs>6) return {hru:legendgroup.substring(lastUs+1),layer:null};
  }
  return {hru:tname,layer:null};
}
function _owqLegendClick(gd){
  // Disable legend click — map is the master controller
  gd.on('plotly_legendclick',function(e){ return false; });
}
""")

    # Per-plot data — staggered via requestAnimationFrame for responsiveness
    H.append("""
var _owqPlotQueue = [];
function _owqFlushQueue(){
  if(!_owqPlotQueue.length) return;
  var job = _owqPlotQueue.shift();
  var gd = document.getElementById(job.id);
  Plotly.react(gd, job.traces, job.layout, PCFG);
  _owqRegister(job.id);
  _owqLegendClick(gd);
  if(_owqPlotQueue.length) requestAnimationFrame(_owqFlushQueue);
}
""")
    for p in plots:
        div_id = f'{p["id"]}_div'
        traces_json = json.dumps(p['traces'])
        xaxis_cfg = "title:'Time'"
        if p.get('xtype') == 'date':
            xaxis_cfg += ",type:'date'"

        H.append(f"""
_owqPlotQueue.push({{id:'{div_id}',traces:{traces_json},
  layout:_owqLayout({{xaxis:{{{xaxis_cfg}}},yaxis:{{title:'{p["ylabel"]}'}},
    hovermode:'closest'}})}});
""")
    H.append("requestAnimationFrame(_owqFlushQueue);")

    # --- LEAFLET MAP INITIALIZATION ---
    if river_geojson:
        # river_geojson is the primary interactive layer data (used for FID extraction)
        pass
        _fid_color_json = json.dumps(_fid_color)
        _fid_list_json = json.dumps(_all_fids_sorted)
        _hru_color_json = json.dumps(_hru_color)
        _hru_ids_json = json.dumps(_hru_ids_sorted)

        H.append(f"""
// --- River Network Map ---
(function(){{
  var mapEl=document.getElementById('mapContainer');
  if(!mapEl) return;
  // Basemap tile layers (Satellite, Light, Topo)
  var satTile=L.tileLayer('https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{{z}}/{{y}}/{{x}}',{{
    attribution:'Esri, Maxar, Earthstar Geographics',maxZoom:19}});
  var lightTile=L.tileLayer('https://{{s}}.basemaps.cartocdn.com/light_all/{{z}}/{{x}}/{{y}}{{r}}.png',{{
    attribution:'&copy; <a href="https://carto.com">CARTO</a>',maxZoom:18}});
  var topoTile=L.tileLayer('https://{{s}}.tile.opentopomap.org/{{z}}/{{x}}/{{y}}.png',{{
    attribution:'OpenTopoMap',maxZoom:17}});
  // Start with interactions disabled (locked view)
  var map=L.map('mapContainer',{{
    zoomControl:false,dragging:false,scrollWheelZoom:false,
    doubleClickZoom:false,touchZoom:false,boxZoom:false,keyboard:false
  }});
  satTile.addTo(map);  // default basemap
  L.control.layers({{'Satellite':satTile,'Light':lightTile,'Topo':topoTile}},{{}},{{collapsed:true,position:'bottomleft'}}).addTo(map);

  // Lock / unlock control (top-left)
  var mapLocked=true;
  var LockCtrl=L.Control.extend({{
    options:{{position:'topleft'}},
    onAdd:function(){{
      var btn=L.DomUtil.create('button','leaflet-bar');
      btn.style.cssText='width:34px;height:34px;background:var(--surface,#fff);border:none;'
        +'border-radius:4px;cursor:pointer;font-size:16px;line-height:34px;text-align:center;'
        +'box-shadow:0 1px 5px rgba(0,0,0,.3);';
      btn.title='Toggle map lock';
      btn.innerHTML='&#x1F512;';  // locked icon
      L.DomEvent.disableClickPropagation(btn);
      btn.addEventListener('click',function(){{
        mapLocked=!mapLocked;
        if(mapLocked){{
          map.dragging.disable();map.scrollWheelZoom.disable();
          map.doubleClickZoom.disable();map.touchZoom.disable();
          map.boxZoom.disable();map.keyboard.disable();
          btn.innerHTML='&#x1F512;';btn.title='Unlock map';
        }}else{{
          map.dragging.enable();map.scrollWheelZoom.enable();
          map.doubleClickZoom.enable();map.touchZoom.enable();
          map.boxZoom.enable();map.keyboard.enable();
          btn.innerHTML='&#x1F513;';btn.title='Lock map';
        }}
      }});
      return btn;
    }}
  }});
  new LockCtrl().addTo(map);
  // Show-all control (top-right) — restores all features in map + plots
  var ShowAllCtrl=L.Control.extend({{
    options:{{position:'topright'}},
    onAdd:function(){{
      var btn=L.DomUtil.create('button','leaflet-bar');
      btn.style.cssText='padding:4px 10px;background:var(--surface,#fff);border:none;'
        +'border-radius:4px;cursor:pointer;font-size:12px;line-height:20px;text-align:center;'
        +'box-shadow:0 1px 5px rgba(0,0,0,.3);color:var(--text,#333);white-space:nowrap;font-weight:600;';
      btn.title='Restore all {feature_label}s on map and plots';
      btn.innerHTML='Restore All';
      L.DomEvent.disableClickPropagation(btn);
      btn.addEventListener('click',function(){{
        if(typeof _owqSelectFeature==='function') _owqSelectFeature(null);
      }});
      return btn;
    }}
  }});
  new ShowAllCtrl().addTo(map);
  L.control.zoom({{position:'topleft'}}).addTo(map);

  var mapKey='{mapping_key}';
  var riverKey='{river_mapping_key or mapping_key}';
  var dualInteractive={json.dumps(bool(dual_interactive))};
  // plot div -> 'polygon' | 'line' (coupled layout): a reach and a basin may share an id,
  // so selections are kept per layer ('B:'/'R:' keys) and each plot follows its own layer
  var plotGeom={json.dumps({(p.get('id') or '') + '_div': p.get('geom') for p in plots})};
  var fidColor={_fid_color_json};
  var plotFids={_fid_list_json};
  var mapFidColor={json.dumps(_map_fid_color)};
  // Position-based bridges between plot-side HRU IDs (e.g. "1","2","3")
  // and map-side basin IDs (e.g. "740457190",...).  Both objects are
  // empty when the two namespaces already agree (mizuRoute, or SUMMA
  // with successful remap).
  var plotToMap={json.dumps(_plot_to_map)};
  var mapToPlot={json.dumps(_map_to_plot)};

  var featureLayers={{}};  // fid → [{{layer, poly}}] (a basin and a reach may share an id)
  var selectedFids={{}};   // fid → true (multi-select set, map-space IDs)
  window._owqSelectedFids=selectedFids;  // expose for layer selector

  // Has the user clicked anything in *map* space that corresponds to this
  // plot-side HRU?  We accept either a direct match (mizuRoute) or the
  // bridged map-space ID (SUMMA when ID namespaces diverge).
  window._owqIsSelected=function(plotHru,geom){{
    if(plotHru==null) return false;
    // SUMMA HRU with several domains: "<hruId>_d<n>" joins the map by hruId
    var base=String(plotHru).replace(/_d\d+$/,'');
    if(dualInteractive && geom){{
      var pre=(geom==='line')?'R:':'B:';
      if(selectedFids[pre+plotHru] || selectedFids[pre+base]) return true;
      var mid=plotToMap[plotHru]||plotToMap[base];
      return !!(mid && selectedFids[pre+mid]);
    }}
    if(selectedFids[plotHru]) return true;
    var mapId=plotToMap[plotHru];
    if(mapId && selectedFids[mapId]) return true;
    if(base!==String(plotHru) && (selectedFids[base] || (plotToMap[base] && selectedFids[plotToMap[base]]))) return true;
    return false;
  }};

  var isPolygon={json.dumps(map_geom_type == 'polygon')};
  var hasLayers={json.dumps(_has_layers)};
  var allLayers={json.dumps(_all_layers_sorted)};
  var hruColor={json.dumps(_hru_color)};
  var currentLayer=hasLayers&&allLayers.length?allLayers[0]:null;

  // Map color lookup: try map-specific dict first, then plot dicts, then gray
  function _mapColor(fid){{
    return mapFidColor[fid]||fidColor[fid]||hruColor[fid]||'#888';
  }}

  // poly: geometry of the layer being styled (defaults to the primary layer)
  function _defaultStyle(fid,poly){{
    var c=_mapColor(fid); if(poly===undefined) poly=isPolygon;
    if(poly){{
      return {{color:'#444',weight:1.5,opacity:0.7,fillColor:c,fillOpacity:0.5}};
    }}
    return {{color:c,weight:3,opacity:0.85}};
  }}
  function _highlightStyle(fid,poly){{
    var c=_mapColor(fid); if(poly===undefined) poly=isPolygon;
    if(poly){{
      return {{color:'#222',weight:2.5,opacity:1,fillColor:c,fillOpacity:0.75}};
    }}
    return {{color:c,weight:5,opacity:1}};
  }}
  function _dimStyle(fid,poly){{
    var c=_mapColor(fid); if(poly===undefined) poly=isPolygon;
    if(poly){{
      return {{color:'#999',weight:0.5,opacity:0.3,fillColor:c,fillOpacity:0.15}};
    }}
    return {{color:c,weight:1.5,opacity:0.3}};
  }}

  // === LAYER ORDER: Basin (back) → River Network (middle) → Stations (front) ===

  // Helper: make a layer interactive (clickable, with selection logic)
  // key: property holding the feature id; poly: polygon (true) or line (false) styling
  function _makeInteractive(gjData,key,poly){{
    if(key===undefined) key=mapKey; if(poly===undefined) poly=isPolygon;
    return L.geoJSON(gjData,{{
      style:function(feature){{
        var fid=String(feature.properties[key]||'');
        return _defaultStyle(fid,poly);
      }},
      onEachFeature:function(feature,layer){{
        var fid=String(feature.properties[key]||'');
        (featureLayers[fid]=featureLayers[fid]||[]).push({{layer:layer,poly:poly}});
        layer.bindTooltip((poly?_owqFeatureLabel:'reach ')+fid,{{sticky:true,direction:'top',opacity:0.9}});
        layer.on('click',function(){{ _owqToggleFeature(fid,poly); }});
        layer.on('mouseover',function(){{ layer.setStyle(_highlightStyle(fid,poly)); }});
        layer.on('mouseout',function(){{
          var hasSel=Object.keys(selectedFids).length>0;
          if(hasSel&&!selectedFids[fid]){{ layer.setStyle(_dimStyle(fid,poly)); }}
          else{{ layer.setStyle(_defaultStyle(fid,poly)); }}
        }});
      }}
    }});
  }}

  // 1) BASIN layer (always at the back)
  var _basinData={json.dumps(basin_geojson) if basin_geojson else 'null'};
  var _basinLayer=null;
  var _basinVisible=true;
  var _basinIsInteractive=isPolygon||dualInteractive;  // interactive when primary is polygon (SUMMA) or coupled
  if(_basinData){{
    if(_basinIsInteractive){{
      _basinLayer=_makeInteractive(_basinData,mapKey,true);
    }}else{{
      _basinLayer=L.geoJSON(_basinData,{{
        interactive:false,
        style:function(){{
          return {{color:'#555',weight:1.5,opacity:0.7,fillColor:'#b0b0b0',fillOpacity:0.25}};
        }}
      }});
    }}
    _basinLayer.addTo(map);
  }}

  // 2) RIVER NETWORK layer (on top of basins)
  var _riverData={json.dumps(river_line_geojson) if river_line_geojson else 'null'};
  var _riverLayer=null;
  var _riverVisible=true;
  var _riverIsInteractive=!isPolygon||dualInteractive;  // interactive when primary is line (mizuRoute) or coupled
  if(_riverData){{
    if(_riverIsInteractive){{
      _riverLayer=_makeInteractive(_riverData,dualInteractive?riverKey:mapKey,false);
    }}else{{
      _riverLayer=L.geoJSON(_riverData,{{
        interactive:false,
        style:function(){{
          return {{color:'#fff',weight:2.5,opacity:0.9}};
        }}
      }});
    }}
    _riverLayer.addTo(map);
  }}

  // Reference to the primary interactive layer (for fitBounds, bringToFront, etc.)
  var geoLayer=_basinIsInteractive?_basinLayer:_riverLayer;

  // --- Observation station markers ---
  // Colour scheme:
  //   - Primary (pouring-point) station of a basin/reach → matched feature's
  //     colour, full opacity, larger radius.
  //   - Secondary station (inside a basin but not the pouring point) → solid
  //     GRAY so it visually contrasts with the basin's primary marker.
  //   - Unmatched station (outside every basin polygon) → also gray.
  // For line-geometry maps (mizuRoute) every matched station is primary, so
  // the gray secondary branch never fires there.
  var stationData={json.dumps({sid: list(loc) for sid, loc in (station_locations or {}).items()})};
  var stationToFeature={json.dumps(station_to_feature or {})};
  var pouringPointStations={json.dumps({sid: True for sid in (pouring_point_stations or set())})};
  var mapGeomType={json.dumps(map_geom_type or 'line')};
  var SECONDARY_GRAY='#888';
  var stationMarkers={{}};   // sid -> L.circleMarker
  var stationStyles={{}};    // sid -> {{primary, secondary, hidden}} style presets
  var stationLayer=L.layerGroup();
  var stationsVisible=true;
  // Will the "Secondary obs" toggle have anything to do?  Yes when at
  // least one station would render gray — either a SUMMA non-pouring-
  // point station inside a basin or any unmatched station (mizuRoute
  // included).  Drives whether the checkbox appears in the legend.
  var _hasSecondaryStations={json.dumps(_has_any_gray_station)};
  Object.keys(stationData).forEach(function(sid){{
    var ll=stationData[sid];
    var matchedFid=stationToFeature[sid]||null;
    // A station shows its basin/HRU colour when it is the reach's pouring-point
    // station OR — for host models with NO pouring-point concept (e.g. SUMMA
    // HRUs) — whenever it is matched to a feature at all. Only UNMATCHED
    // stations stay gray. This mirrors the time-series colouring so the map and
    // the plots agree (previously every SUMMA station rendered gray on the map).
    var _noPourPoints=(Object.keys(pouringPointStations).length===0);
    var isPrimary=(!!pouringPointStations[sid])||(_noPourPoints && !!matchedFid);
    // Feature colour for primary; gray for everything else (secondary or
    // unmatched).  We resolve the feature colour every time so the marker
    // always exposes its parent basin/reach colour in tooltips/popups.
    var featCol=(matchedFid && mapFidColor[matchedFid]) || SECONDARY_GRAY;
    var primaryStyle={{
      radius:6, fillColor:featCol, color:'#fff',
      weight:1.5, opacity:1, fillOpacity:0.95
    }};
    var secondaryStyle={{
      radius:4, fillColor:SECONDARY_GRAY, color:'#fff',
      weight:1, opacity:0.95, fillOpacity:0.75
    }};
    // Used when another feature is selected and this station belongs to a
    // non-selected one — dim to near-invisible so the focus is clear.
    var hiddenStyle={{
      radius:3, fillColor:SECONDARY_GRAY, color:'#fff',
      weight:0.5, opacity:0.15, fillOpacity:0.08
    }};
    stationStyles[sid]={{
      primary:primaryStyle, secondary:secondaryStyle, hidden:hiddenStyle,
      isPrimary:isPrimary
    }};
    var marker=L.circleMarker([ll[0],ll[1]], isPrimary?primaryStyle:secondaryStyle);
    var popupHtml='<b>Observation Station</b><br>ID: '+sid
      +'<br>Lat: '+ll[0].toFixed(4)+'<br>Lon: '+ll[1].toFixed(4);
    if(matchedFid){{
      popupHtml+='<br>Matched {feature_label}: '+matchedFid;
      popupHtml+=isPrimary
        ? '<br><i>(pouring-point observation)</i>'
        : '<br><i>(secondary \\u2014 inside basin but not pouring point)</i>';
    }}else{{
      popupHtml+='<br><i>(outside every basin polygon)</i>';
    }}
    marker.bindTooltip(
      'Station: '+sid+
      (matchedFid?' \\u2192 {feature_label} '+matchedFid:'')+
      (matchedFid && !isPrimary?' (secondary)':'')+
      (!matchedFid?' (unmatched)':''),
      {{direction:'top',offset:[0,-6]}}
    );
    marker.bindPopup(popupHtml);
    stationMarkers[sid]=marker;
    stationLayer.addLayer(marker);
  }});
  // Filter station markers when a feature is selected.
  //   - No selection: revert to each marker's default (primary/secondary).
  //   - Selection + station's matched fid is selected:
  //        primary  -> full opacity
  //        secondary -> greyed (still visible, signals "within selected basin
  //                    but not its pouring point")
  //   - Selection + station's matched fid is NOT selected: hide (near-zero opacity).
  // A "gone" style used when the secondary-station toggle hides a non-
  // primary marker.  Zero-opacity keeps the marker in the layer (so we
  // can flip it back on without re-adding) but it no longer renders or
  // captures hover events.
  var ZERO_STYLE={{radius:0.001,opacity:0,fillOpacity:0,weight:0}};
  window._owqFilterStations=function(selSet){{
    if(!stationsVisible) return;
    var hasSel=Object.keys(selSet).length>0;
    var secOn=window._owqSecondaryStationsVisible!==false;
    Object.keys(stationMarkers).forEach(function(sid){{
      var mk=stationMarkers[sid];
      var matchedFid=stationToFeature[sid]||null;
      var st=stationStyles[sid];
      if(!st) return;
      // The secondary-station toggle hides ALL non-primary markers
      // (gray inside-basin AND unmatched stations) regardless of which
      // feature is selected.
      if(!st.isPrimary && !secOn){{ mk.setStyle(ZERO_STYLE); return; }}
      if(!hasSel){{
        mk.setStyle(st.isPrimary?st.primary:st.secondary);
      }}else if(matchedFid && selSet[String(matchedFid)]){{
        mk.setStyle(st.isPrimary?st.primary:st.secondary);
      }}else{{
        mk.setStyle(st.hidden);
      }}
    }});
  }};

  // Master toggle for secondary (gray) station observations.  Hides /
  // re-shows them on the MAP and in every species PLOT.  Wired up to
  // the "Show secondary obs" checkbox in the map legend below.
  window._owqToggleSecondaryStations=function(checked){{
    window._owqSecondaryStationsVisible=!!checked;
    // 1) Refresh map markers (uses the current selection set so other
    //    interactions are preserved).
    var selFids=window._owqSelectedFids||{{}};
    if(typeof window._owqFilterStations==='function') window._owqFilterStations(selFids);
    // 2) Restyle every plot's obs traces so the secondary ones appear /
    //    disappear in lock-step with the map.
    var ids=window._owqPlotIds||[];
    var hasSel=Object.keys(selFids).length>0;
    var secOn=window._owqSecondaryStationsVisible;
    ids.forEach(function(plotId){{
      var gd=document.getElementById(plotId);
      if(!gd||!gd.data) return;
      var om=_owqObsMeta[plotId]||{{}};
      var obsBtn=document.querySelector('[data-plot="'+plotId+'"][data-obs]');
      var obsOn=obsBtn?obsBtn.classList.contains('active'):true;
      var newVis=gd.data.map(function(t,tidx){{
        if(om[tidx]===undefined){{
          // Non-observation trace: preserve current visibility.
          return t.visible===undefined?true:t.visible;
        }}
        if(!obsOn) return false;
        if(!secOn && window._owqIsSecondaryObsTrace(plotId,tidx)) return false;
        if(hasSel) return selFids[om[tidx]]?true:false;
        return true;
      }});
      try{{ Plotly.restyle(gd,{{visible:newVis}}); }}catch(e){{}}
    }});
  }};
  if(Object.keys(stationData).length>0){{
    stationLayer.addTo(map);
  }}

  // Fit map tightly to data bounds (zero padding, delayed to ensure container is sized)
  var _fitBounds=null;
  try{{
    _fitBounds=geoLayer.getBounds();
    if(_basinLayer && _basinLayer!==geoLayer){{ _fitBounds.extend(_basinLayer.getBounds()); }}
    if(_riverLayer && _riverLayer!==geoLayer){{ _fitBounds.extend(_riverLayer.getBounds()); }}
    // Delay fitBounds so the map container has its final dimensions
    setTimeout(function(){{
      map.invalidateSize();
      map.fitBounds(_fitBounds,{{padding:[0,0]}});
    }}, 100);
  }}catch(e){{}}

  // Re-center control (top-left)
  var RecenterCtrl=L.Control.extend({{
    options:{{position:'topleft'}},
    onAdd:function(){{
      var btn=L.DomUtil.create('button','leaflet-bar');
      btn.style.cssText='width:34px;height:34px;background:var(--surface,#fff);border:none;'
        +'border-radius:4px;cursor:pointer;font-size:18px;line-height:34px;text-align:center;'
        +'box-shadow:0 1px 5px rgba(0,0,0,.3);color:var(--text,#333);';
      btn.title='Re-center map';
      btn.innerHTML='&#x2316;';  // ⌖ crosshair
      L.DomEvent.disableClickPropagation(btn);
      btn.addEventListener('click',function(){{
        if(_fitBounds) map.fitBounds(_fitBounds,{{padding:[0,0]}});
      }});
      return btn;
    }}
  }});
  new RecenterCtrl().addTo(map);

  // Helper: re-stack layers in correct z-order after toggling
  function _restackLayers(){{
    if(_basinLayer && _basinVisible) _basinLayer.bringToBack();
    if(_riverLayer && _riverVisible) _riverLayer.bringToFront();
    if(stationsVisible && Object.keys(stationData).length>0) stationLayer.bringToFront();
  }}

  // Build map legend as a Leaflet control (top-right, below Restore All)
  var _mapFidsSorted={json.dumps(sorted(_map_fid_color.keys()) if _map_fid_color else [])};
  var legendFids=_mapFidsSorted.length?_mapFidsSorted:(hasLayers?{_hru_ids_json}:plotFids);
  var legendEl=null;
  var LegendCtrl=L.Control.extend({{
    options:{{position:'topright'}},
    onAdd:function(){{
      var div=L.DomUtil.create('div','map-legend');
      L.DomEvent.disableClickPropagation(div);
      L.DomEvent.disableScrollPropagation(div);
      // Compute max-height: from control top to just above attribution (~30px from bottom)
      var mapH=mapEl.offsetHeight||420;
      // Leaflet topright container starts ~10px from top; Restore All is ~30px tall
      // Leave ~40px at bottom for attribution
      div.style.maxHeight=(mapH - 80)+'px';
      var html='';
      // Layer toggles section
      var _toggles=[];
      if(_basinLayer && !_basinIsInteractive){{
        _toggles.push('<div class="ml-toggle" title="Toggle basin polygons">'
          +'<input type="checkbox" checked id="mlChkBasin"><label for="mlChkBasin">Basins</label></div>');
      }}
      if(_riverLayer && !_riverIsInteractive){{
        _toggles.push('<div class="ml-toggle" title="Toggle river network">'
          +'<input type="checkbox" checked id="mlChkRiver"><label for="mlChkRiver">River Network</label></div>');
      }}
      if(Object.keys(stationData).length>0){{
        _toggles.push('<div class="ml-toggle" title="Toggle observation stations">'
          +'<input type="checkbox" checked id="mlChkSta"><label for="mlChkSta">Stations</label></div>');
        // Always expose the secondary-obs toggle whenever there are
        // observation stations.  For SUMMA it hides within-basin non-
        // pouring-point markers; for mizuRoute it hides any station the
        // nearest-reach matcher couldn't pin to a reach (unmatched →
        // gray).  When everything is currently primary the toggle is a
        // no-op until that changes, but keeping the control visible
        // means the UI is the same in both hosts.
        _toggles.push('<div class="ml-toggle" title="Show / hide gray (non-pouring-point or unmatched) stations on the map AND in plots">'
          +'<input type="checkbox" checked id="mlChkSecSta"><label for="mlChkSecSta">Gray obs</label></div>');
      }}
      if(_toggles.length){{
        html+='<div class="ml-toggles">'+_toggles.join('')+'</div>'
             +'<div style="border-top:1px solid var(--border,#ddd);margin:4px 0"></div>';
      }}
      // Feature ID list
      html+='<div class="ml-title">{feature_label}s</div>';
      legendFids.forEach(function(fid){{
        var c=_mapColor(fid);
        html+='<div class="ml-item" data-fid="'+fid+'">'
             +'<span class="ml-swatch" style="background:'+c+';'
             +(isPolygon?'height:10px;width:16px;border-radius:3px;border:1px solid #666':'')
             +'"></span>'
             +'<span>'+fid+'</span></div>';
      }});
      div.innerHTML=html;
      return div;
    }}
  }});
  var _legendCtrl=new LegendCtrl();
  _legendCtrl.addTo(map);
  legendEl=_legendCtrl.getContainer();

  // Bind feature click handlers
  if(legendEl){{
    legendEl.querySelectorAll('.ml-item').forEach(function(el){{
      el.addEventListener('click',function(){{
        var fid=el.getAttribute('data-fid');
        _owqToggleFeature(fid);
      }});
    }});
    // Bind layer toggle handlers
    var chkBasin=document.getElementById('mlChkBasin');
    if(chkBasin){{
      chkBasin.addEventListener('change',function(){{
        _basinVisible=chkBasin.checked;
        if(_basinVisible){{ _basinLayer.addTo(map); _restackLayers(); }}
        else{{ map.removeLayer(_basinLayer); }}
      }});
    }}
    var chkRiver=document.getElementById('mlChkRiver');
    if(chkRiver){{
      chkRiver.addEventListener('change',function(){{
        _riverVisible=chkRiver.checked;
        if(_riverVisible){{ _riverLayer.addTo(map); _restackLayers(); }}
        else{{ map.removeLayer(_riverLayer); }}
      }});
    }}
    var chkSta=document.getElementById('mlChkSta');
    if(chkSta){{
      chkSta.addEventListener('change',function(){{
        stationsVisible=chkSta.checked;
        if(stationsVisible){{ stationLayer.addTo(map); _restackLayers(); }}
        else{{ map.removeLayer(stationLayer); }}
      }});
    }}
    var chkSecSta=document.getElementById('mlChkSecSta');
    if(chkSecSta){{
      chkSecSta.addEventListener('change',function(){{
        window._owqToggleSecondaryStations(chkSecSta.checked);
      }});
    }}
  }}

  // Toggle a feature in/out of the multi-select set
  window._owqToggleFeature=function(fid,poly){{
    if(dualInteractive){{
      // poly given: toggle that layer only; otherwise (legend) toggle both layers
      var keys=(poly===undefined)?['B:'+fid,'R:'+fid]:[(poly?'B:':'R:')+fid];
      var on=!selectedFids[keys[0]];
      keys.forEach(function(k){{ if(on) selectedFids[k]=true; else delete selectedFids[k]; }});
      if(selectedFids['B:'+fid]||selectedFids['R:'+fid]) selectedFids[fid]=true; else delete selectedFids[fid];
    }}else{{
      if(selectedFids[fid]){{ delete selectedFids[fid]; }}
      else{{ selectedFids[fid]=true; }}
    }}
    _owqRefreshSelection();
  }};

  // Clear all selections (called by Restore All)
  window._owqSelectFeature=function(arg){{
    // arg===null means clear all
    if(arg===null||arg===undefined){{
      Object.keys(selectedFids).forEach(function(k){{ delete selectedFids[k]; }});
    }}
    _owqRefreshSelection();
  }};

  // Master refresh — updates map styles, legend, stations, and all plot traces
  var _selTimer=null;
  function _owqRefreshSelection(){{
    var hasSel=Object.keys(selectedFids).length>0;
    // 1) Update map feature styles
    for(var f in featureLayers){{
      featureLayers[f].forEach(function(e){{
        var ly=e.layer;
        var k=dualInteractive?((e.poly?'B:':'R:')+f):f;
        if(!hasSel){{ ly.setStyle(_defaultStyle(f,e.poly)); }}
        else if(selectedFids[k]){{ ly.setStyle(_highlightStyle(f,e.poly)); }}
        else{{ ly.setStyle(_dimStyle(f,e.poly)); }}
      }});
    }}
    // 2) Filter station markers
    if(typeof _owqFilterStations==='function') _owqFilterStations(selectedFids);
    // 3) Update map legend highlights
    if(legendEl){{
      legendEl.classList.toggle('has-selection',hasSel);
      legendEl.querySelectorAll('.ml-item').forEach(function(el){{
        el.classList.toggle('active',!!selectedFids[el.getAttribute('data-fid')]);
      }});
    }}
    // 4) Debounce Plotly restyles (expensive)
    if(_selTimer) cancelAnimationFrame(_selTimer);
    _selTimer=requestAnimationFrame(function(){{
      var ids=window._owqPlotIds, i=0;
      function _nextRestyle(){{
        if(i>=ids.length) return;
        var gd=document.getElementById(ids[i++]);
        if(!gd||!gd.data){{ _nextRestyle(); return; }}
        var om=_owqObsMeta[gd.id]||{{}};
        var obsBtn=document.querySelector('[data-plot="'+gd.id+'"][data-obs]');
        var obsOn=obsBtn?obsBtn.classList.contains('active'):true;
        var secOn=window._owqSecondaryStationsVisible!==false;
        var active=_owqGetPlotLayers(gd.id);
        var hasActiveLyr=Object.keys(active).length>0;
        var derivBtns=document.querySelectorAll('[data-plot="'+gd.id+'"][data-deriv]');
        var newVis=gd.data.map(function(t,tidx){{
          var isDebug=t.legendgroup&&t.legendgroup.indexOf('debug_')===0;
          // Observation traces
          if(om[tidx]!==undefined){{
            if(!obsOn) return false;
            // Secondary-station toggle (off → hide gray obs traces)
            if(!secOn && window._owqIsSecondaryObsTrace(gd.id,tidx)) return false;
            if(!hasSel) return true;
            return window._owqIsSelected(om[tidx],plotGeom[gd.id])?true:false;
          }}
          var lg=t.legendgroup||'';
          var tname=(t.name||'').replace(_owqFeatureLabel,'');
          var info=_owqExtractHru(tname,lg);
          // Hide traces from inactive layers
          if(hasActiveLyr && info.layer && !active[info.layer]) return false;
          // Check trace-type toggle (conc or derivative)
          var typeOn=true;
          if(isDebug){{
            typeOn=false;
            derivBtns.forEach(function(b){{
              var dd=b.getAttribute('data-deriv');
              if(dd!=='conc' && lg.indexOf('debug_'+dd+'_')===0
                 && b.classList.contains('active')) typeOn=true;
            }});
          }}else{{
            var concBtn=document.querySelector('[data-plot="'+gd.id+'"][data-deriv="conc"]');
            if(concBtn && !concBtn.classList.contains('active')) typeOn=false;
          }}
          if(!typeOn) return false;
          if(!hasSel) return true;
          // Multi-select: show only selected features.  _owqIsSelected
          // bridges plot-side HRU IDs to map-side basin IDs when the two
          // namespaces differ (SUMMA).
          return window._owqIsSelected(info.hru,plotGeom[gd.id])?true:false;
        }});
        Plotly.restyle(gd,{{visible:newVis}}).then(_nextRestyle);
      }}
      _nextRestyle();
    }});
  }}

}})();
""")
    else:
        # No map — provide a no-op so legend click broadcasts don't error
        H.append("""
window._owqSelectFeature = window._owqSelectFeature || function(){};
""")

    # --- LAYER SELECTOR LOGIC (per-plot range dropdowns) ---
    H.append(f"""
// Layer selector (SUMMA multi-layer support — per-plot range)
(function(){{

  // Apply layer range for a single plot
  window._owqApplyLayerRange=function(plotId){{
    var active=_owqGetPlotLayers(plotId);
    var gd=document.getElementById(plotId);
    if(!gd||!gd.data) return;
    var btns=document.querySelectorAll('[data-plot="'+plotId+'"][data-deriv]');
    var om=_owqObsMeta[plotId]||{{}};
    var obsBtn=document.querySelector('[data-plot="'+plotId+'"][data-obs]');
    var obsOn=obsBtn?obsBtn.classList.contains('active'):true;
    var secOn=window._owqSecondaryStationsVisible!==false;
    var selFids=window._owqSelectedFids||{{}};
    var hasSel=Object.keys(selFids).length>0;
    var newVis=gd.data.map(function(t,tidx){{
      // Observation traces
      if(om[tidx]!==undefined){{
        if(!obsOn) return false;
        if(!secOn && window._owqIsSecondaryObsTrace(plotId,tidx)) return false;
        if(hasSel) return selFids[om[tidx]]?true:false;
        return true;
      }}
      var lg=t.legendgroup||'';
      var isDebug=lg.indexOf('debug_')===0;
      var tname=(t.name||'').replace(_owqFeatureLabel,'');
      var typeOn=true;
      if(isDebug){{
        typeOn=false;
        btns.forEach(function(b){{
          var d=b.getAttribute('data-deriv');
          if(d!=='conc' && lg.indexOf('debug_'+d+'_')===0
             && b.classList.contains('active')) typeOn=true;
        }});
      }}else{{
        var concBtn=document.querySelector('[data-plot="'+plotId+'"][data-deriv="conc"]');
        if(concBtn && !concBtn.classList.contains('active')) typeOn=false;
      }}
      if(!typeOn) return false;
      // Feature selection filter — bridge plot↔map IDs (SUMMA needs this)
      if(hasSel){{
        var info=_owqExtractHru(tname,lg);
        if(typeof window._owqIsSelected==='function'){{
          if(!window._owqIsSelected(info.hru,(typeof plotGeom!=='undefined')?plotGeom[String(plotId).replace(/_div$/,'')+'_div']:undefined)) return false;
        }}else if(!selFids[info.hru]){{
          return false;
        }}
      }}
      var m=tname.match(/\\(z(\\d+)\\)/);
      if(m){{
        var traceLayer='z'+m[1];
        return active[traceLayer]===true?true:false;
      }}
      return true;
    }});
    Plotly.restyle(gd,{{visible:newVis}});
  }};

  // "All" button — set range to first..last option in this plot's dropdowns
  window._owqLayerAll=function(plotId){{
    var fromEl=document.getElementById(plotId+'_lyrFrom');
    var toEl=document.getElementById(plotId+'_lyrTo');
    if(!fromEl||!toEl) return;
    fromEl.selectedIndex=0;
    toEl.selectedIndex=toEl.options.length-1;
    _owqApplyLayerRange(plotId);
  }};

  // Backwards compat stubs
  window._owqToggleLayer=function(){{}};
  window._owqSelectLayer=function(){{}};
  window._owqActiveLayers={{}};
}})();
""")

    # Sidebar active state on scroll (throttled) + click-to-scroll
    # NOTE: .main is the scroll container (overflow-y:auto), not window.
    H.append("""
(function(){
  var mainEl = document.querySelector('.main');
  if(!mainEl) return;
  var links = document.querySelectorAll('.sidebar nav a');
  // Cache section elements once
  var sectionMap = [];
  links.forEach(function(link){
    var id = link.getAttribute('href');
    if(!id||!id.startsWith('#')) return;
    var sec = document.querySelector(id);
    if(sec) sectionMap.push({link:link, sec:sec});
  });

  // Click handler: smooth-scroll to section inside .main
  links.forEach(function(link){
    link.addEventListener('click', function(e){
      var id = link.getAttribute('href');
      if(!id||!id.startsWith('#')) return;
      e.preventDefault();
      var target = document.querySelector(id);
      if(target){
        var topFixed = document.querySelector('.top-fixed');
        var offset = topFixed ? topFixed.offsetHeight + 10 : 0;
        var y = target.offsetTop - offset;
        mainEl.scrollTo({top: y, behavior: 'smooth'});
      }
    });
  });

  // Throttled scroll listener for active state (on .main, not window)
  var _scrollTick = false;
  mainEl.addEventListener('scroll', function(){
    if(_scrollTick) return;
    _scrollTick = true;
    requestAnimationFrame(function(){
      var topFixed = document.querySelector('.top-fixed');
      var fixedH = topFixed ? topFixed.offsetHeight : 0;
      var fromTop = mainEl.scrollTop + fixedH + 20;
      sectionMap.forEach(function(item){
        // Skip hidden sections (filtered out by layer selector)
        if(item.sec.style.display==='none'||item.link.style.display==='none'){
          item.link.classList.remove('active');
          return;
        }
        var t = item.sec.offsetTop, h = item.sec.offsetHeight;
        if(t <= fromTop && t + h > fromTop){
          item.link.classList.add('active');
        } else {
          item.link.classList.remove('active');
        }
      });
      _scrollTick = false;
    });
  });
})();
""")

    # Auto-apply first layer on page load (after plots are rendered)
    if _has_layers:
        H.append("""
// Auto-apply first layer to plots that have layer dropdowns
setTimeout(function(){
  window._owqPlotIds.forEach(function(id){
    var fromEl=document.getElementById(id+'_lyrFrom');
    var toEl=document.getElementById(id+'_lyrTo');
    if(!fromEl||!toEl) return;  // no layers for this plot
    // Set both dropdowns to the first available option
    fromEl.selectedIndex=0;
    toEl.selectedIndex=0;
    if(typeof _owqApplyLayerRange==='function') _owqApplyLayerRange(id);
  });
}, 500);
""")

    # Close DOMContentLoaded wrapper
    H.append('});')  # end DOMContentLoaded
    H.append('</script>')
    H.append('</body></html>')

    return '\n'.join(H)


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------

def Plot_h5_driver(what2map=None,
                   hostmodel=None,
                   mapping_key_values=None,
                   openwq_results=None,
                   chemSpec=None,
                   hydromodel_info=None,
                   hydromodel_var2print=None,
                   output_path=None,
                   debugmode=False,
                   sediment_as_well=False,
                   combine_features=True,
                   figsize=(12, 6),
                   river_network_shp=None,
                   basin_shapefile=None,
                   basin_mapping_key=None,
                   mapping_key='SegId',
                   feature_label=None,
                   observation_dir=None,
                   observation_csv=None,
                   observation_compartments=None,
                   observation_calibration_csv=None,
                   observation_period=None,
                   separator=' | ',
                   config_template_path=None,
                   static_matrix_dir=None,
                   flux_names=None,
                   river_compartments=None,
                   host_label=None):
    """
    Generate interactive HTML time-series plots (Plotly.js).

    ``host_label`` is the host model name shown in the report header (the
    template's name, e.g. "summa-mizuroute"); defaults to ``hostmodel``.

    ``river_compartments`` (SUMMA with internally coupled mizuRoute; LISFLOOD's
    ``CHANNEL``) names the outputs that live on river reaches
    (``RIVER_NETWORK_REACHES``, ``Qlocal_out``): their traces are joined to the
    river-network shapefile by
    ``mapping_key`` and their stations matched to the nearest reach, while the
    other compartments keep the basin polygons; both map layers are clickable.

    Observations can come from ``observation_dir`` / ``observation_csv``
    (station coordinates → matched to features through the shapefile) or,
    for a calibrated run, from ``observation_calibration_csv`` — the
    ``calibration_observations.csv`` the openWQ calibration driver wrote,
    which already carries the feature id each record was compared against
    (no shapefile needed; takes precedence over the other two).

    Produces a single self-contained HTML file with one interactive chart
    per chemical species (or host-model variable).  The file uses Plotly.js
    loaded from CDN — no extra Python packages are required.

    Parameters
    ----------
    what2map : str
        'hostmodel' or 'openwq'
    hostmodel : str
        'mizuroute' or 'summa'
    mapping_key_values : list
        List of feature IDs to plot (e.g., [200005899, 200002273])
        Use ["all"] to plot every feature in the data.
    openwq_results : dict
        OpenWQ results dictionary from Read_h5_driver.
        Used if what2map='openwq'.
    chemSpec : list or str
        Chemical species to plot (e.g., ['NO3-N', 'NH4-N'] or 'NO3-N').
        Used if what2map='openwq'.
    hydromodel_info : dict
        Dictionary with 'path_to_results' and 'mapping_key'.
        Used if what2map='hostmodel'.
    hydromodel_var2print : str
        Variable to plot (e.g., 'basRunoff', 'DWroutedRunoff').
        Used if what2map='hostmodel'.
    output_path : str
        Path where the HTML file will be saved.
        Legacy .png extensions are automatically converted to .html.
    debugmode : bool
        If True, process all debug extensions in addition to 'main'.
    sediment_as_well : bool
        If True, also plot sediment transport results.
    combine_features : bool
        Kept for backward compatibility (ignored - features are always combined).
    figsize : tuple
        Kept for backward compatibility (ignored - Plotly charts are responsive).
    separator : str
        Separator between compartment and species names in plot titles.
        Default is ' | '. Examples: ' | ', ' - ', ' :: '.
    observation_period : None, "simulation" or (start, end)
        Which observations to overlay (interactive report AND static
        matrices). None (default) overlays every observation of the matched
        stations, whatever its date. "simulation" keeps only the observations
        inside the simulated period (first to last day of the model time
        series), so the time axis spans the run instead of the whole
        observation record. A (start, end) pair of dates keeps that window.

    Returns
    -------
    str or None
        Path to the generated HTML file, or None if no plots were created.
    """
    # Coupled SUMMA + mizuRoute: outputs defined on river reaches
    _river_cmp_set = None
    if river_compartments is not None:
        if isinstance(river_compartments, str):
            river_compartments = [river_compartments]
        _river_cmp_set = {str(c).strip().upper() for c in river_compartments}


    # Default feature_label to mapping_key if not provided
    if feature_label is None:
        feature_label = mapping_key

    print("=" * 70)
    print("TIME-SERIES PLOTTING (Interactive HTML)")
    print(f"Mode: {what2map.upper()}")
    if what2map == 'openwq':
        print(f"Debug mode: {debugmode}")
    print("=" * 70)

    # Validate inputs
    if what2map not in ['hostmodel', 'openwq']:
        print(f"✗ Error: what2map must be 'hostmodel' or 'openwq', got '{what2map}'")
        return None

    if mapping_key_values is None or len(mapping_key_values) == 0:
        print("✗ Error: mapping_key_values must be provided")
        return None

    # Convert to list if single value
    if not isinstance(mapping_key_values, list):
        mapping_key_values = [mapping_key_values]

    print(f"Features to plot: {mapping_key_values}")

    # Resolve output path (.png → .html migration)
    if output_path is None:
        output_path = 'timeseries_results.html'
    else:
        base, ext = os.path.splitext(output_path)
        if ext.lower() == '.png':
            output_path = base + '.html'
            print(f"  NOTE: Output format changed from .png to .html")
            print(f"        Interactive plots are now saved as: {output_path}")
        elif ext.lower() != '.html':
            output_path = base + '.html'

    # Create output directory if needed
    output_dir = os.path.dirname(output_path)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)

    # Collect all plot data
    plots = []

    # =====================================================================
    # HOSTMODEL MODE
    # =====================================================================
    if what2map == 'hostmodel':
        print("\n" + "=" * 70)
        print("Loading hostmodel data...")
        print("=" * 70)

        if hydromodel_info is None:
            print("✗ Error: hydromodel_info must be provided for hostmodel mode")
            return None

        if hydromodel_var2print is None:
            print("✗ Error: hydromodel_var2print must be specified for hostmodel mode")
            return None

        nc_path = hydromodel_info['path_to_results']
        mapping_key = hydromodel_info['mapping_key']

        print(f"  NetCDF: {nc_path}")
        print(f"  Variable: {hydromodel_var2print}")
        print(f"  Mapping key: {mapping_key}")

        nc = netCDF4.Dataset(nc_path, 'r')

        try:
            all_ids = np.array(nc.variables[mapping_key][:])
            print(f"  Total features in file: {len(all_ids)}")

            data_var = nc.variables[hydromodel_var2print]

            # Get time index
            if 'time' in nc.variables:
                time_var = nc.variables['time']
                time_data = time_var[:]
                if hasattr(time_var, 'units'):
                    from netCDF4 import num2date
                    dates = num2date(time_data, time_var.units,
                                     only_use_cftime_datetimes=False)
                    time_index = pd.DatetimeIndex(dates)
                else:
                    time_index = pd.RangeIndex(len(time_data))
            else:
                time_index = pd.RangeIndex(data_var.shape[0])

            print(f"  Time range: {time_index[0]} to {time_index[-1]}")
            print(f"  Time steps: {len(time_index)}")

            units = (nc.variables[hydromodel_var2print].units
                     if hasattr(nc.variables[hydromodel_var2print], 'units')
                     else 'units')

            # Extract feature data
            feature_data = {}
            missing_features = []

            for fid in mapping_key_values:
                idx = np.where(all_ids == fid)[0]
                if len(idx) > 0:
                    data = data_var[:, idx[0]]
                    feature_data[fid] = pd.Series(data, index=time_index)
                    print(f"  ✓ Found data for feature {fid}")
                else:
                    missing_features.append(fid)
                    print(f"  ✗ Feature {fid} not found")

            nc.close()

            if len(feature_data) == 0:
                print("✗ Error: No data found for any requested features")
                return None

            if missing_features:
                print(f"\n⚠ Warning: Missing features: {missing_features}")

            # Build plot entry
            traces = _build_traces(feature_data, feature_label=feature_label)
            plot_id = f'plot_{_sanitize_id(hydromodel_var2print)}'
            time_range = (f'{time_index[0]} to {time_index[-1]}'
                          if len(time_index) > 0 else '')
            plots.append({
                'id': plot_id,
                'title': f'{hostmodel.upper()}{separator}{hydromodel_var2print}',
                'traces': traces,
                'ylabel': f'{hydromodel_var2print} ({units})',
                'xtype': 'date' if isinstance(time_index, pd.DatetimeIndex) else 'linear',
                'caption': f'{len(feature_data)} {feature_label}s | {time_range}',
            })

        except Exception as e:
            print(f"✗ Error loading hostmodel data: {e}")
            nc.close()
            return None

    # =====================================================================
    # OPENWQ MODE
    # =====================================================================
    else:
        print("\n" + "=" * 70)
        print("Loading OpenWQ data...")
        print("=" * 70)

        if openwq_results is None:
            print("✗ Error: openwq_results must be provided for openwq mode")
            return None

        if chemSpec is None:
            print("✗ Error: chemSpec must be specified for openwq mode")
            return None

        if isinstance(chemSpec, str):
            chemSpec = [chemSpec]

        if sediment_as_well and 'Sediment' not in chemSpec:
            chemSpec = list(chemSpec) + ['Sediment']

        # Extensions to process
        if debugmode:
            file_extensions = [
                'main',
                'd_output_dt_chemistry',
                'd_output_dt_sorption',
                'd_output_dt_transport_diss',
                'd_output_dt_transport_part',
                'd_output_sed_mobilized',
                'd_output_sed_transport',
                'd_output_ss',
                'd_output_ewf',
                'd_output_ic'
            ]
        else:
            file_extensions = ['main']

        # Helper: parse column name into (feature_id, layer) tuple.
        # SUMMA columns: "hruId_1_z1" → fid="1", layer="z1"
        # mizuRoute columns: "reachID_740493340" → fid="740493340", layer=None
        def _parse_col(col):
            """Parse a DataFrame column name into (fid, layer).

            For SUMMA-style columns like ``hruId_1_z1`` the value part
            is ``1_z1``.  We detect the ``_z\d+`` suffix to split out
            the layer; everything before it is the feature ID.

            For mizuRoute-style columns like ``reachID_740493340`` there
            is no ``_z\d+`` suffix, so we return ``(740493340, None)``.
            """
            # Strip the mapping-key prefix (e.g. "hruId_" or "reachID_")
            parts = col.split('_', 1)  # ['hruId', '1_z1'] or ['reachID', '740493340']
            if len(parts) < 2:
                return (col, None)
            value = parts[1]  # '1_z1', '1_d2_z1' or '740493340'
            # Check for layer suffix _z<digits>; a domain suffix "_d<n>" (SUMMA
            # HRU with several domains) stays in the feature id for the trace
            # name and is stripped when joining the map (see _owqIsSelected).
            m = re.match(r'^(.+)_(z\d+)$', value)
            if m:
                return (m.group(1), m.group(2))
            return (value, None)

        # Helper: extract feature data from a DataFrame
        def _extract_features(ttdata, mkv):
            """Extract feature data, returning {display_id: Series}.

            For SUMMA (with layers), display_id is ``"{hru} (z{n})"``
            so that each HRU+layer pair gets its own trace with a
            readable legend name.
            For mizuRoute (no layers), display_id is the raw feature ID.

            Also returns a set of unique layers found.
            """
            fd, miss = {}, []
            _layers_found = set()

            want_all = (mkv == ["all"] or mkv == "all")
            targets = None if want_all else set(str(t) for t in mkv)
            seen = set()
            # Iterate by POSITION (iloc), not by column label.  When the model
            # writes non-unique cell ids (e.g. several HRUs per GRU, or an
            # uninitialised id), multiple columns share a label and ``ttdata[col]``
            # returns a DataFrame instead of a Series — which crashed plotting.
            # Positional access always yields a Series; colliding display ids get
            # a positional suffix so every cell is still shown rather than lost.
            for i, col in enumerate(ttdata.columns):
                fid, layer = _parse_col(col)
                if targets is not None:
                    if str(fid) not in targets:
                        continue
                    seen.add(str(fid))
                if layer:
                    _layers_found.add(layer)
                    display_id = f'{fid} ({layer})'
                else:
                    display_id = str(fid)
                if display_id in fd:
                    display_id = f'{display_id}#{i}'
                fd[display_id] = ttdata.iloc[:, i]
            if targets is not None:
                miss = [t for t in mkv if str(t) not in seen]
            return fd, miss, _layers_found

        # ── Discover compartments from openwq_results keys ──────────
        # Keys are "COMPARTMENT@CHEMICAL#UNITS" or "COMPARTMENT@Sediment"
        _compartments_seen = []
        _comp_set = set()
        for key in openwq_results.keys():
            comp = key.split('@')[0]
            if comp not in _comp_set:
                _comp_set.add(comp)
                _compartments_seen.append(comp)

        print(f"  Compartments: {_compartments_seen}")
        print(f"  Chemical species: {chemSpec}")
        print(f"  Extensions: {file_extensions}")
        if debugmode:
            print(f"  Debug mode ON — debug traces overlaid on each plot")

        # ── Pre-pass: collect all fids to build a global colour map ──
        _all_fids_for_colors = set()
        for _pk in openwq_results.keys():
            for _pext, _pdata_list in openwq_results[_pk]:
                if _pext == 'main' and _pdata_list and len(_pdata_list) > 0:
                    _, _ptt, _ = _pdata_list[0]
                    _pfd, _, _ = _extract_features(_ptt, mapping_key_values)
                    _all_fids_for_colors.update(_pfd.keys())
        _global_color_map = _build_global_color_map(_all_fids_for_colors)
        print(f"  Global colour map: {len(_global_color_map)} fids")

        # ── Loop: compartment → species ─────────────────────────────
        for comp in _compartments_seen:

            for spec in chemSpec:
                # Build the result key
                # Normal species: "COMP@CHEM#UNITS"
                # Sediment:       "COMP@Sediment"
                result_key = None
                for key in openwq_results.keys():
                    kcomp = key.split('@')[0]
                    if kcomp != comp:
                        continue
                    if spec == 'Sediment':
                        if key == f'{comp}@Sediment':
                            result_key = key
                            break
                    elif spec in key:
                        result_key = key
                        break

                if result_key is None:
                    continue

                print(f"\n{'=' * 70}")
                print(f"  {comp} / {spec}  (key={result_key})")
                print("=" * 70)

                try:
                    # Parse units & chemical name from key
                    parts = result_key.split('#')
                    units = parts[1] if len(parts) > 1 else (
                        'kg' if 'Sediment' in result_key else 'concentration')
                    chem_parts = result_key.split('@')
                    chem_name = (chem_parts[1].split('#')[0]
                                 if len(chem_parts) > 1 else spec)

                    # ── Extract MAIN data ─────────────────────────
                    main_ttdata = None
                    for ext, data_list in openwq_results[result_key]:
                        if ext == 'main' and data_list and len(data_list) > 0:
                            _, main_ttdata, _ = data_list[0]
                            print(f"  [main] shape={main_ttdata.shape}  "
                                  f"{main_ttdata.index[0]} – "
                                  f"{main_ttdata.index[-1]}")
                            break

                    if main_ttdata is None:
                        print(f"  ✗ No 'main' data — skipped")
                        continue

                    main_fd, main_miss, layers_found = _extract_features(
                        main_ttdata, mapping_key_values)
                    if not main_fd:
                        print(f"  ✗ No feature data — skipped")
                        continue
                    if main_miss:
                        print(f"  ⚠ Missing features: {main_miss}")
                    if layers_found:
                        print(f"  Layers detected: {sorted(layers_found)}")

                    # Build main traces with global colours
                    all_traces, color_map = _build_traces_with_colors(
                        main_fd, feature_label=feature_label,
                        global_color_map=_global_color_map)

                    # ── Overlay debug extensions ──────────────────
                    _debug_labels_found = []  # list of labels present
                    if debugmode:
                        for dbg_ext in file_extensions[1:]:
                            meta = _DEBUG_EXT_META.get(dbg_ext)
                            if meta is None:
                                continue

                            dbg_ttdata = None
                            for ext, data_list in openwq_results[result_key]:
                                if (ext == dbg_ext and data_list
                                        and len(data_list) > 0):
                                    _, dbg_ttdata, _ = data_list[0]
                                    break

                            if dbg_ttdata is None:
                                continue

                            dbg_fd, _, _ = _extract_features(
                                dbg_ttdata, mapping_key_values)
                            dbg_fd = {k: v for k, v in dbg_fd.items()
                                      if k in color_map}
                            if not dbg_fd:
                                continue

                            dbg_traces = _build_debug_traces(
                                dbg_fd, color_map,
                                meta['label'], meta['dash'],
                                feature_label=feature_label)
                            all_traces.extend(dbg_traces)
                            _debug_labels_found.append(meta['label'])
                            print(f"  [debug] {meta['label']}: "
                                  f"{len(dbg_fd)} feature(s)")

                    # ── Append plot entry ─────────────────────────
                    plot_id = (f'plot_{_sanitize_id(comp)}_'
                               f'{_sanitize_id(spec)}_main')
                    time_range = (
                        f'{main_ttdata.index[0]} to '
                        f'{main_ttdata.index[-1]}'
                        if len(main_ttdata.index) > 0 else '')
                    plots.append({
                        'id': plot_id,
                        'title': f'{comp}{separator}{chem_name}',
                        'nav_title': chem_name,
                        'traces': all_traces,
                        'ylabel': f'{chem_name} ({units})',
                        'xtype': ('date'
                                  if isinstance(main_ttdata.index,
                                                pd.DatetimeIndex)
                                  else 'linear'),
                        'caption': (f'{len(main_fd)} {feature_label}s'
                                    f' | {time_range}'),
                        'species': spec,
                        'compartment': comp,
                        'debug_labels': _debug_labels_found,
                        'geom': (None if _river_cmp_set is None else
                                 ('line' if str(comp).upper() in _river_cmp_set else 'polygon')),
                    })

                    print(f"  ✓ Plot: {comp}{separator}{chem_name}"
                          + (f" (+{', '.join(_debug_labels_found)})"
                             if _debug_labels_found else ""))

                except Exception as e:
                    print(f"  ✗ Error: {comp}/{spec}: {e}")
                    import traceback
                    traceback.print_exc()
                    continue

    # =====================================================================
    # BUILD HTML AND WRITE
    # =====================================================================
    if len(plots) == 0:
        print("\n✗ No plots were created.")
        print("  Check that the model has been run and HDF5 output files exist")
        print(f"  for the requested species: {chemSpec}")
        # Remove stale report from a previous run so it cannot be
        # accidentally opened and mistaken for current results.
        if output_path and os.path.isfile(output_path):
            try:
                os.remove(output_path)
                print(f"  Removed stale report: {output_path}")
            except OSError:
                pass
        return None

    print(f"\n{'=' * 70}")
    print(f"Building interactive HTML with {len(plots)} plot(s)...")
    print("=" * 70)

    # Load shapefile for interactive map (optional)
    # For SUMMA: prefer basin_shapefile (HRU polygons) over river_network_shp
    # For mizuRoute: use river_network_shp (line segments)
    _river_geojson = None
    _river_bounds = None
    _basin_geojson = None
    _basin_bounds = None
    _map_center = None
    _map_bounds = None
    _map_geom_type = 'line'  # 'line' for rivers, 'polygon' for basins

    def _load_shapefile(shp_path, label='shapefile'):
        """Load a shapefile and return (geojson_dict, bounds) or (None, None)."""
        try:
            import fiona
            from shapely.geometry import shape, mapping as shp_mapping

            features = []
            src_proj4 = None
            with fiona.open(shp_path) as src:
                if src.crs:
                    if isinstance(src.crs, dict):
                        parts = []
                        for k, v in src.crs.items():
                            parts.append(f'+{k}' if v is True else f'+{k}={v}')
                        src_proj4 = ' '.join(parts)
                    else:
                        try:
                            src_proj4 = src.crs.to_proj4()
                        except Exception:
                            src_proj4 = None
                for feat in src:
                    geom = shape(feat['geometry'])
                    features.append({
                        'type': 'Feature',
                        'geometry': geom,
                        'properties': dict(feat['properties']),
                    })

            if features:
                sb = features[0]['geometry'].bounds
                if (abs(sb[0]) > 360 or abs(sb[1]) > 360) and src_proj4:
                    print(f"  Reprojecting {label} to WGS84...")
                    try:
                        from pyproj import Proj
                        from shapely.ops import transform as shp_transform
                        src_p = Proj(src_proj4)
                        def _to_wgs(x, y):
                            return src_p(x, y, inverse=True)
                        for f in features:
                            f['geometry'] = shp_transform(_to_wgs, f['geometry'])
                    except Exception as _re:
                        print(f"  WARNING: Reprojection failed: {_re}")

                gj_features = []
                for f in features:
                    gj_features.append({
                        'type': 'Feature',
                        'geometry': shp_mapping(f['geometry']),
                        'properties': {k: (str(v) if v is not None else '')
                                       for k, v in f['properties'].items()},
                    })
                geojson = {'type': 'FeatureCollection',
                           'features': gj_features}
                all_b = [f['geometry'].bounds for f in features]
                bounds = (min(b[0] for b in all_b), min(b[1] for b in all_b),
                          max(b[2] for b in all_b), max(b[3] for b in all_b))
                print(f"  ✓ Loaded {label}: {len(gj_features)} features")
                return geojson, bounds
        except ImportError:
            print(f"  WARNING: fiona/shapely not installed — skipping {label}")
        except Exception as _e:
            print(f"  WARNING: Failed to load {label}: {_e}")
        return None, None

    # Load basin shapefile (polygons)
    if basin_shapefile and os.path.isfile(basin_shapefile):
        _basin_geojson, _basin_bounds = _load_shapefile(
            basin_shapefile, 'basin/HRU shapefile')

    # Load river network shapefile (lines)
    if river_network_shp and os.path.isfile(river_network_shp):
        _river_geojson, _river_bounds = _load_shapefile(
            river_network_shp, 'river network')

    # Determine primary interactive layer based on host model
    # mizuRoute: river network is clickable (line)
    # SUMMA: basin is clickable (polygon)
    # Both layers are always shown (when available) in order: basin → river → stations
    _hm = (hostmodel or '').lower()
    if _hm in ('mizuroute', 'mizuroute_cslm'):
        _primary_geojson = _river_geojson or _basin_geojson
        _map_geom_type = 'line' if _river_geojson else 'polygon'
    else:
        _primary_geojson = _basin_geojson or _river_geojson
        _map_geom_type = 'polygon' if _basin_geojson else 'line'
    # Coupled SUMMA + mizuRoute: land plots live on the basin polygons and
    # river plots on the reaches, so both layers are clickable
    _dual_interactive = bool(_river_cmp_set is not None and _basin_geojson and _river_geojson)
    if _dual_interactive:
        print("  Coupled land + river layout: basin polygons and river reaches are both interactive")

    # Compute map bounds from whichever layers are available
    _all_bounds = []
    if _basin_geojson and _basin_bounds:
        _all_bounds.append(_basin_bounds)
    if _river_geojson and _river_bounds:
        _all_bounds.append(_river_bounds)
    if _all_bounds:
        _map_bounds = (min(b[0] for b in _all_bounds),
                       min(b[1] for b in _all_bounds),
                       max(b[2] for b in _all_bounds),
                       max(b[3] for b in _all_bounds))
        _map_center = [(_map_bounds[1]+_map_bounds[3])/2,
                       (_map_bounds[0]+_map_bounds[2])/2]

    # Auto-detect basin mapping key from actual GeoJSON properties.
    # Strategy: find a property whose values overlap with the HRU IDs
    # extracted from the HDF5 data columns.
    _basin_mapping_key = basin_mapping_key or 'HRU_ID'

    # Collect HRU/reach IDs from the plotted traces ONCE — used by BOTH the
    # basin and the river-network mapping-key auto-detection below. Must be
    # computed unconditionally: a run may provide only the river-network layer
    # (no basin GeoJSON), and the river block references _plot_hru_ids.
    _plot_hru_ids = set()
    if plots:
        for p in plots:
            for t in p.get('traces', []):
                if t.get('legendgroup', '').startswith('debug_'):
                    continue
                tname = t.get('name', '')
                if feature_label and tname.startswith(feature_label + ' '):
                    tfid = tname[len(feature_label) + 1:]
                else:
                    tfid = tname
                m = re.match(r'^(.+?) \(z\d+\)$', tfid)
                _plot_hru_ids.add(m.group(1) if m else tfid)

    # Coupled layout: detect the basin key from land plots and the river key
    # from river plots, so a reach id never drives the basin detection
    _plot_ids_land, _plot_ids_river = _plot_hru_ids, _plot_hru_ids
    if _river_cmp_set is not None and plots:
        _plot_ids_land, _plot_ids_river = set(), set()
        for p in plots:
            _tgt = _plot_ids_river if p.get('geom') == 'line' else _plot_ids_land
            for t in p.get('traces', []):
                if t.get('legendgroup', '').startswith('debug_'):
                    continue
                tname = t.get('name', '')
                if feature_label and tname.startswith(feature_label + ' '):
                    tname = tname[len(feature_label) + 1:]
                m = re.match(r'^(.+?) \(z\d+\)$', tname)
                _tgt.add(re.sub(r'_d\d+$', '', m.group(1) if m else tname))
        if not _plot_ids_land:
            _plot_ids_land = _plot_hru_ids
        if not _plot_ids_river:
            _plot_ids_river = _plot_hru_ids

    if _basin_geojson and _basin_geojson.get('features'):
        _props = _basin_geojson['features'][0].get('properties', {})

        # First try the requested key
        _found_match = False
        if _basin_mapping_key in _props:
            _map_vals = set()
            for feat in _basin_geojson['features']:
                _map_vals.add(str(feat['properties'].get(_basin_mapping_key, '')))
            if _plot_ids_land & _map_vals:
                _found_match = True
                print(f"  Basin mapping key '{_basin_mapping_key}' matches plot data ✓")

        # If no match, try all properties to find one that overlaps
        if not _found_match:
            for _try_key in list(_props.keys()):
                _map_vals = set()
                for feat in _basin_geojson['features']:
                    _map_vals.add(str(feat['properties'].get(_try_key, '')))
                if _plot_ids_land and (_plot_ids_land & _map_vals):
                    _basin_mapping_key = _try_key
                    _found_match = True
                    print(f"  Auto-detected basin mapping key: '{_try_key}' "
                          f"(matches plot HRU IDs)")
                    break

            if not _found_match and _basin_mapping_key not in _props:
                # Fallback: use first available property
                for _try_key in ['HRU_ID', 'GRU_ID', 'hru_id', 'gru_id']:
                    if _try_key in _props:
                        _basin_mapping_key = _try_key
                        break
                print(f"  WARNING: No basin property matches plot HRU IDs. "
                      f"Using '{_basin_mapping_key}'. Map colours may be wrong.")

    # Auto-detect / validate the RIVER-NETWORK mapping key.
    # Mirrors the basin block above so the river layer is just as robust:
    #   1) Honour the explicit `mapping_key` argument if it actually matches
    #      reach IDs in the plot data.
    #   2) Otherwise scan the river-network GeoJSON's properties for any
    #      column whose values overlap the plot reach IDs.
    #   3) Otherwise fall back to a short candidate list and warn.
    # Before this block existed the river layer would render entirely gray
    # whenever Gen_Report picked the wrong column (the `_makeInteractive`
    # call in the HTML template uses `feature.properties[mapKey]` and
    # `_mapColor(undefined)` falls through to '#888').
    if _river_geojson and _river_geojson.get('features'):
        _river_props = _river_geojson['features'][0].get('properties', {})

        _found_river_match = False
        # 1) honour explicit mapping_key when it overlaps plot IDs
        if mapping_key and mapping_key in _river_props:
            _river_vals = set()
            for feat in _river_geojson['features']:
                _river_vals.add(str(feat['properties'].get(mapping_key, '')))
            if _plot_ids_river & _river_vals:
                _found_river_match = True
                print(f"  River-network mapping key '{mapping_key}' "
                      f"matches plot data ✓")

        # 2) walk every property looking for overlap
        if not _found_river_match:
            for _try_key in list(_river_props.keys()):
                _rv_vals = set()
                for feat in _river_geojson['features']:
                    _rv_vals.add(str(feat['properties'].get(_try_key, '')))
                if _plot_ids_river and (_plot_ids_river & _rv_vals):
                    mapping_key = _try_key
                    _found_river_match = True
                    print(f"  Auto-detected river-network mapping key: "
                          f"'{_try_key}' (matches plot reach IDs)")
                    break

        # 3) fallback so we still emit *something* sensible
        if not _found_river_match and mapping_key not in _river_props:
            for _try_key in ['reachID', 'REACHID', 'reach_id', 'ReachID',
                             'SegId', 'segId', 'seg_id',
                             'LINKNO', 'COMID']:
                if _try_key in _river_props:
                    mapping_key = _try_key
                    break
            print(f"  WARNING: No river-network property matches plot "
                  f"reach IDs. Using '{mapping_key}'. Map reaches may "
                  f"render gray. Pass an explicit `mapping_key=` (or "
                  f"set `river_network_mapping_key` in the template) "
                  f"to override.")

    # --- Load observation data and match to features ---
    _observation_data = None         # {plot_id: [obs_dict, ...]}
    station_locations = None          # {station_id: (lat, lon)}
    station_to_feature = None         # {station_id: feature_id}
    _pouring_point_stations = set()   # subset of stations flagged as "primary"
    if observation_calibration_csv:
        # Calibration observations: feature ids are pre-resolved, so overlay
        # them directly (no station coordinates → no map markers, no matching).
        print("\n" + "-" * 40)
        print("Loading calibration observation data...")
        _cal_obs = _load_calibration_observations(observation_calibration_csv)
        if _cal_obs:
            _obs_comps = None
            if observation_compartments:
                if isinstance(observation_compartments, str):
                    _obs_comps = {observation_compartments.strip().lower()}
                else:
                    _obs_comps = {c.strip().lower()
                                  for c in observation_compartments}
            _plot_fids = {str(v) for v in (mapping_key_values or [])}
            if any(str(v).strip().lower() == 'all' for v in _plot_fids):
                _plot_fids = set()   # plotting every feature → no filtering
            _observation_data = {}
            station_to_feature = {}
            for p in plots:
                if _obs_comps:
                    p_comp = (p.get('compartment') or '').strip().lower()
                    if p_comp not in _obs_comps:
                        continue
                p_species = p.get('species')
                species_obs = _cal_obs.get(p_species) if p_species else None
                if not species_obs:
                    continue
                stn_groups = defaultdict(lambda: {'x': [], 'y': []})
                stn_fid = {}
                for rec in species_obs:
                    if _plot_fids and rec['feature_id'] not in _plot_fids:
                        continue
                    key = (rec['station_id'], rec['feature_id'])
                    stn_groups[key]['x'].append(rec['datetime'])
                    stn_groups[key]['y'].append(rec['value'])
                    stn_fid[key] = rec['feature_id']
                    if rec.get('is_primary', True):
                        _pouring_point_stations.add(rec['station_id'])
                plot_obs = []
                for (stn_id, fid), data in stn_groups.items():
                    station_to_feature[stn_id] = fid
                    plot_obs.append({
                        'x': data['x'], 'y': data['y'],
                        'station_id': stn_id, 'feature_id': str(fid),
                    })
                if plot_obs:
                    _observation_data[p['id']] = plot_obs
                    print(f"  ✓ {p_species}: {len(plot_obs)} station(s) "
                          f"with calibration observations")
            if not _observation_data:
                _observation_data = None
                station_to_feature = None
                print("  No calibration observations matched any plotted "
                      "species/compartment/feature.")
        print("-" * 40)
    elif (observation_dir or observation_csv) and _primary_geojson:
        print("\n" + "-" * 40)
        print("Loading observation data...")
        obs_by_species, station_locations = _load_observation_data(
            obs_dir=observation_dir, obs_csv=observation_csv)
        if obs_by_species and station_locations:
            _obs_geojson = _primary_geojson
            # The obs mapping key must follow the INTERACTIVE layer, not just
            # "basin if any basin loaded".  Mirrors _map_key logic below so a
            # mizuRoute run with a basin reference layer doesn't mismatch.
            if _map_geom_type == 'polygon':
                _obs_map_key = (_basin_mapping_key
                                if _basin_geojson else mapping_key)
            else:
                _obs_map_key = mapping_key
            _stf_by_geom = {}
            _pp_by_geom = {}

            def _follow_saved_placement(_stf):
                """Station placement by upstream area (model config:
                observation_station_placement). The calibration's observation
                preparation saves its decisions next to the clipped
                observations (openwq_in/station_placement/station_placement.csv);
                when that table exists, the stations of the RIVER layer follow
                it, so the report compares each station with the reach the
                calibration scores it on (stations it left out are not shown).
                Without the table the nearest-reach match is kept."""
                _pcsv = (os.path.join(
                    os.path.dirname(os.path.normpath(str(observation_dir))),
                    'station_placement', 'station_placement.csv')
                    if observation_dir else None)
                if not (_pcsv and os.path.isfile(_pcsv)):
                    return _stf
                try:
                    import csv as _csv
                    with open(_pcsv, newline='', encoding='utf-8') as _pf:
                        _placed = {str(r['station_id']): str(r['reach_id'])
                                   for r in _csv.DictReader(_pf)
                                   if r.get('status') == 'placed' and r.get('reach_id')}
                    _new = {sid: _placed[str(sid)] for sid in station_locations
                            if str(sid) in _placed}
                    print(f"  Station placement by upstream area: {len(_new)} of "
                          f"{len(station_locations)} stations on river reaches ({_pcsv})")
                    return _new
                except Exception as _pe:
                    print(f"  ⚠ station placement table not usable ({_pe}); "
                          f"nearest reach used")
                    return _stf

            if _map_geom_type == 'polygon':
                # SUMMA: match each station to its containing basin via
                # point-in-polygon (with a nearest-basin fallback for
                # stations digitised just outside the polygon).  Then
                # designate the pouring-point station per basin as the
                # one closest to where the river network LEAVES the
                # basin polygon — using _river_geojson when available.
                station_to_feature, _pouring_point_stations = \
                    _match_stations_to_basins(
                        station_locations, _obs_geojson, _obs_map_key,
                        river_geojson=_river_geojson)
                _stf_by_geom['polygon'] = station_to_feature
                _pp_by_geom['polygon'] = _pouring_point_stations
            else:
                # mizuRoute: match to nearest river reach; every matched
                # station is "primary" for the purposes of the JS filter.
                station_to_feature = _match_stations_to_features(
                    station_locations, _obs_geojson, _obs_map_key)
                station_to_feature = _follow_saved_placement(station_to_feature)
                _pouring_point_stations = set(station_to_feature.keys())
                _stf_by_geom['line'] = station_to_feature
                _pp_by_geom['line'] = _pouring_point_stations
            # Coupled layout: river plots get their stations matched to the
            # nearest reach (bounded to 5 km) and land plots to the basins
            if _dual_interactive:
                if 'line' not in _stf_by_geom:
                    _stf_river, _pp_river = match_stations(
                        station_locations, 'summa', river_geojson=_river_geojson,
                        river_mapping_key=mapping_key, log=print,
                        max_distance_km=5.0, target='river')
                    _stf_river = _follow_saved_placement(_stf_river)
                    _pp_river = set(_stf_river.keys())
                    _stf_by_geom['line'] = _stf_river
                    _pp_by_geom['line'] = _pp_river
                if 'polygon' not in _stf_by_geom:
                    _stf_b, _pp_b = _match_stations_to_basins(
                        station_locations, _basin_geojson, _basin_mapping_key,
                        river_geojson=_river_geojson)
                    _stf_by_geom['polygon'] = _stf_b
                    _pp_by_geom['polygon'] = _pp_b
                # Map markers follow the layer the observation compartments live on
                _obs_cmps_upper = {str(c).strip().upper() for c in (
                    [observation_compartments] if isinstance(observation_compartments, str)
                    else (observation_compartments or []))}
                _marker_geom = 'line' if (_obs_cmps_upper and _obs_cmps_upper <= _river_cmp_set) else 'polygon'
                station_to_feature = _stf_by_geom.get(_marker_geom) or station_to_feature
                _pouring_point_stations = _pp_by_geom.get(_marker_geom, _pouring_point_stations)
                print(f"  Station markers follow the {'river reaches' if _marker_geom == 'line' else 'basin polygons'}")
            if station_to_feature:
                print(f"  Matched {len(station_to_feature)} stations to features:")
                for sid, fid in station_to_feature.items():
                    _flag = ('' if sid in _pouring_point_stations
                             else '  [secondary]')
                    print(f"    Station {sid} → Feature {fid}{_flag}")
                _observation_data = {}
                # Normalise compartment filter to a set of lowercase names
                _obs_comps = None
                if observation_compartments:
                    if isinstance(observation_compartments, str):
                        _obs_comps = {observation_compartments.strip().lower()}
                    else:
                        _obs_comps = {c.strip().lower()
                                      for c in observation_compartments}
                for p in plots:
                    # Filter by compartment if specified
                    if _obs_comps:
                        p_comp = (p.get('compartment') or '').strip().lower()
                        if p_comp not in _obs_comps:
                            continue
                    p_species = p.get('species')
                    if not p_species:
                        continue
                    species_obs = obs_by_species.get(p_species)
                    if not species_obs:
                        continue
                    # Group by station
                    stn_groups = defaultdict(lambda: {'x': [], 'y': []})
                    for rec in species_obs:
                        stn_groups[rec['station_id']]['x'].append(rec['datetime'])
                        stn_groups[rec['station_id']]['y'].append(rec['value'])
                    _stf_plot = station_to_feature
                    if _dual_interactive:
                        _stf_plot = _stf_by_geom.get(p.get('geom') or 'polygon') or {}
                    plot_obs = []
                    for stn_id, data in stn_groups.items():
                        fid = _stf_plot.get(stn_id)
                        if fid is None:
                            continue
                        plot_obs.append({
                            'x': data['x'],
                            'y': data['y'],
                            'station_id': stn_id,
                            'feature_id': str(fid),
                        })
                    if plot_obs:
                        _observation_data[p['id']] = plot_obs
                        print(f"  ✓ {p_species}: {len(plot_obs)} station(s) "
                              f"with observations")
                if not _observation_data:
                    _observation_data = None
                    print("  No observations matched any plotted species.")
            else:
                print("  No stations could be matched to features.")
        print("-" * 40)
    elif (observation_dir or observation_csv) and not _primary_geojson:
        print("  WARNING: Observation data provided but no shapefile "
              "loaded — cannot match stations to features.")

    # Optional: keep only the observations inside the simulated period (or a
    # given window) — applies to the interactive report and the static matrices
    if _observation_data and observation_period is not None:
        _observation_data = _clip_observations_to_period(
            _observation_data, plots, observation_period)

    # Determine the map key for the geojson features.
    # CRITICAL: must match the key for the INTERACTIVE layer:
    #   - polygon geometry  (SUMMA):     basin polygons are interactive   → basin key
    #   - line    geometry  (mizuRoute): river polylines are interactive  → river key
    # The previous condition `_basin_mapping_key if _basin_geojson else mapping_key`
    # always picked the basin key whenever ANY basin shapefile was loaded — even
    # in mizuRoute runs where the basin is a background reference and the river
    # is the clickable layer. The result was `feature.properties['HRU_ID']`
    # being looked up on river-network features whose columns are LINKNO/SegId/etc.
    # That returns undefined for every reach, `_mapColor` falls through every
    # dictionary, and the map renders the entire river network in the `'#888'`
    # gray fallback — looking exactly like a data-mapping failure.
    if _map_geom_type == 'polygon':
        _map_key = _basin_mapping_key if _basin_geojson else mapping_key
    else:
        _map_key = mapping_key

    # ── Remap sequential HRU IDs → actual shapefile IDs in traces ──
    # SUMMA HDF5 stores sequential IDs (1, 2, 3...) but the shapefile
    # has the real GRU_IDs (740457190, ...).  Build a lookup from the
    # basin shapefile feature order and rewrite trace names/hovertemplates.
    #
    # GUARD: this position-based remap is ONLY valid when the traces really
    # are in that sequential id-space.  When the model already writes the REAL
    # basin ids (hruId_16_z1, ... i.e. they match the shapefile), remapping by
    # position is destructive: any id that happens to fall inside 1..N is
    # rewritten to a DIFFERENT basin, several ids collide onto the same target
    # and overwrite each other in the fid→series dict, and those features
    # disappear from the report (their polygons then render in the '#888' gray
    # fallback).  So only remap when the trace ids do NOT already match the
    # shapefile ids.
    if _basin_geojson and _basin_geojson.get('features'):
        # Real ids carried by the basin shapefile
        _real_ids = set()
        for feat in _basin_geojson['features']:
            _rid = str(feat['properties'].get(_basin_mapping_key, ''))
            if _rid.endswith('.0'):
                _rid = _rid[:-2]
            if _rid:
                _real_ids.add(_rid)

        # Ids actually present in the traces (strip label prefix + " (z<n>)")
        _fl_probe = feature_label or ''
        _trace_ids = set()
        for _p_probe in plots:
            for _t_probe in _p_probe.get('traces', []):
                _nm = _t_probe.get('name', '')
                if _fl_probe and _nm.startswith(_fl_probe + ' '):
                    _nm = _nm[len(_fl_probe) + 1:]
                _m_probe = re.match(r'^(.+?) \((z\d+)\)$', _nm)
                _trace_ids.add(_m_probe.group(1) if _m_probe else _nm)

        # Decide whether the traces are in the sequential id-space at all.
        # NOTE: "do any trace ids overlap the real ids?" is NOT a safe test —
        # a shapefile whose real ids merely *include* small numbers would then
        # wrongly suppress a remap that IS needed.  The remap is only meaningful
        # when every trace id could be a position index (1..N), so test that.
        _seq_expected = {str(i + 1) for i in range(len(_basin_geojson['features']))}
        _is_sequential = bool(_trace_ids) and _trace_ids <= _seq_expected

        # Build mapping: "1" → first feature's GRU_ID, "2" → second, etc.
        _id_remap = {}
        if not _is_sequential:
            print(f"  ID remapping skipped — trace ids are not sequential "
                  f"1..{len(_seq_expected)} (they are already the real "
                  f"shapefile ids); a position-based remap here would drop "
                  f"features.")
        else:
            for i, feat in enumerate(_basin_geojson['features']):
                seq_id = str(i + 1)
                real_id = str(feat['properties'].get(_basin_mapping_key, seq_id))
                # Strip trailing ".0" from float-converted ints
                if real_id.endswith('.0'):
                    real_id = real_id[:-2]
                if seq_id != real_id:
                    _id_remap[seq_id] = real_id

            # SAFETY NET (project/size agnostic): a remap must be a bijection on
            # the ids actually present.  If two trace ids would land on the same
            # target they overwrite each other in the fid→series dict and those
            # features vanish from the report.  Detect that directly — whatever
            # the cause — and refuse to apply a lossy remap rather than silently
            # dropping basins.
            _mapped = {_id_remap.get(t, t) for t in _trace_ids}
            if len(_mapped) < len(_trace_ids):
                print(f"  WARNING: ID remapping would collapse "
                      f"{len(_trace_ids)} feature ids onto {len(_mapped)} "
                      f"targets — refusing to apply it so no features are "
                      f"lost. Check that the basin shapefile matches the "
                      f"model output ids.")
                _id_remap = {}

        if _id_remap:
            print(f"  ID remapping ({len(_id_remap)} entries): "
                  f"e.g. {list(_id_remap.items())[:3]}")
            _fl = feature_label or ''

            def _remap_fid(display_id):
                """Remap '1 (z1)' → '740457190 (z1)' or '1' → '740457190'."""
                m = re.match(r'^(.+?) \((z\d+)\)$', display_id)
                if m:
                    hru = m.group(1)
                    lyr = m.group(2)
                    return f'{_id_remap.get(hru, hru)} ({lyr})'
                return _id_remap.get(display_id, display_id)

            for p in plots:
                for t in p['traces']:
                    # Rewrite trace name
                    tname = t.get('name', '')
                    if _fl and tname.startswith(_fl + ' '):
                        old_fid = tname[len(_fl) + 1:]
                        new_fid = _remap_fid(old_fid)
                        if new_fid != old_fid:
                            t['name'] = f'{_fl} {new_fid}'
                    elif not _fl:
                        t['name'] = _remap_fid(tname)

                    # Rewrite hovertemplate
                    ht = t.get('hovertemplate', '')
                    if _fl and (_fl + ' ') in ht:
                        # Extract fid from hovertemplate
                        prefix = _fl + ' '
                        idx = ht.index(prefix) + len(prefix)
                        rest = ht[idx:]
                        br = rest.find('<br>')
                        if br >= 0:
                            old_fid = rest[:br]
                            new_fid = _remap_fid(old_fid)
                            if new_fid != old_fid:
                                t['hovertemplate'] = (ht[:idx] + new_fid +
                                                      rest[br:])

    # ── Optional: full-resolution static plot matrices ──
    # One PNG matrix per species/compartment, a subplot per reach/HRU, with
    # observations overlaid — full resolution (the interactive HTML decimates).
    if static_matrix_dir:
        try:
            _render_static_matrices(
                plots, openwq_results, mapping_key_values, _observation_data,
                _basin_geojson, _basin_mapping_key, static_matrix_dir,
                feature_label, separator, _extract_features)
        except Exception as _e_sm:
            print(f"  WARNING: static matrix generation failed: {_e_sm}")
        if not output_path:
            print("  (static_matrix_dir set with no output_path — "
                  "skipping interactive HTML.)")
            return static_matrix_dir

    html_content = _build_html(plots, what2map, hostmodel,
                               river_geojson=_primary_geojson,
                               map_center=_map_center,
                               map_bounds=_map_bounds,
                               mapping_key=_map_key,
                               observation_data=_observation_data,
                               feature_label=feature_label,
                               map_geom_type=_map_geom_type,
                               station_locations=station_locations,
                               station_to_feature=station_to_feature,
                               pouring_point_stations=_pouring_point_stations,
                               separator=separator,
                               basin_geojson=_basin_geojson,
                               river_line_geojson=_river_geojson,
                               config_template_path=config_template_path,
                               flux_names=flux_names,
                               river_mapping_key=mapping_key,
                               dual_interactive=_dual_interactive,
                               host_label=host_label)

    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(html_content)

    # Summary
    print(f"\n{'=' * 70}")
    print("✓ COMPLETE!")
    print("=" * 70)
    print(f"  Plots created: {len(plots)}")
    print(f"  Output: {output_path}")
    for p in plots:
        print(f"    - {p['title']}")
    print("=" * 70)
    print("  Open the HTML file in a browser for interactive charts.")

    return output_path
