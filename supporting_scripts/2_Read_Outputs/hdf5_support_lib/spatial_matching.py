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
Shared spatial-matching helpers for the OpenWQ supporting scripts.

These functions are the single source of truth for matching observation
stations to the model's spatial elements (river reaches for mizuRoute,
basin polygons / HRUs for SUMMA).  They are used by:

* ``2_Read_Outputs/hdf5_support_lib/Plot_h5_driver.py`` — config-side
  interactive viewer (post-run report).
* ``3_Calibration/calibration_lib/observation_data/prepare_calibration_observations.py``
  — bakes ``reach_id`` and ``is_primary`` into the calibration obs CSV.
* ``3_Calibration/calibration_lib/Gen_Calibration_Results_Report.py``
  — renders the same map visualisation on the calibration side.

Keeping a single implementation here means primary-vs-secondary semantics
(pouring-point obs vs. extra-inside-basin obs) and the basin-outlet logic
(river-network leaf nearest the polygon boundary) stay consistent across
the manual, automatic, and report-rendering paths.
"""

from __future__ import annotations

import math
import os
import re
from typing import Dict, Iterable, List, Optional, Set, Tuple


# ---------------------------------------------------------------------------
# Distance + geometry primitives
# ---------------------------------------------------------------------------

def haversine(lat1: float, lon1: float,
              lat2: float, lon2: float) -> float:
    """Great-circle distance in km between two ``(lat, lon)`` points."""
    R = 6371.0
    dlat = math.radians(lat2 - lat1)
    dlon = math.radians(lon2 - lon1)
    a = (math.sin(dlat / 2) ** 2 +
         math.cos(math.radians(lat1)) * math.cos(math.radians(lat2)) *
         math.sin(dlon / 2) ** 2)
    return R * 2 * math.atan2(math.sqrt(a), math.sqrt(1 - a))


def extract_coords(geom: dict) -> List[List[float]]:
    """Flatten every coordinate pair from a GeoJSON geometry."""
    gtype = geom.get('type', '')
    coords = geom.get('coordinates', [])
    if gtype == 'Point':
        return [coords]
    if gtype == 'LineString':
        return coords
    if gtype in ('MultiLineString', 'Polygon'):
        return [c for ring in coords for c in ring]
    if gtype == 'MultiPolygon':
        return [c for poly in coords for ring in poly for c in ring]
    return []


def polygon_rings(geom: dict) -> List[List[List[float]]]:
    """Return outer rings of a Polygon / MultiPolygon as ``[[lon, lat], ...]``.

    GeoJSON Polygon stores its outer ring at index 0 of ``coordinates`` and
    any interior holes at subsequent indices; we ignore holes here.
    """
    gtype = geom.get('type', '')
    coords = geom.get('coordinates', [])
    if gtype == 'Polygon':
        return [coords[0]] if coords else []
    if gtype == 'MultiPolygon':
        return [poly[0] for poly in coords if poly]
    return []


def point_in_polygon(lon: float, lat: float,
                     ring: List[List[float]]) -> bool:
    """Ray-casting point-in-polygon test.

    ``ring`` is a list of ``[lon, lat]`` vertices.  Returns ``False`` for
    degenerate rings of fewer than three vertices.
    """
    n = len(ring)
    if n < 3:
        return False
    inside = False
    j = n - 1
    for i in range(n):
        xi, yi = ring[i][0], ring[i][1]
        xj, yj = ring[j][0], ring[j][1]
        if ((yi > lat) != (yj > lat)) and \
           (lon < (xj - xi) * (lat - yi) / ((yj - yi) or 1e-30) + xi):
            inside = not inside
        j = i
    return inside


def point_to_ring_distance_km(lon: float, lat: float,
                              ring: List[List[float]]) -> float:
    """Minimum distance (km) from a ``(lon, lat)`` point to a polygon ring's
    edges, via a local equirectangular projection — accurate at the sub-100 km
    scale relevant for matching a gauge to its basin boundary."""
    if len(ring) < 2:
        return float('inf')
    klat = 111.32                                  # km per degree latitude
    klon = 111.32 * math.cos(math.radians(lat))    # km per degree longitude
    px, py = lon * klon, lat * klat
    best = float('inf')
    for i in range(len(ring) - 1):
        ax, ay = ring[i][0] * klon, ring[i][1] * klat
        bx, by = ring[i + 1][0] * klon, ring[i + 1][1] * klat
        dx, dy = bx - ax, by - ay
        seg2 = dx * dx + dy * dy
        if seg2 == 0.0:
            d = math.hypot(px - ax, py - ay)
        else:
            t = max(0.0, min(1.0, ((px - ax) * dx + (py - ay) * dy) / seg2))
            d = math.hypot(px - (ax + t * dx), py - (ay + t * dy))
        if d < best:
            best = d
    return best


def polygon_centroid(rings: List[List[List[float]]]
                     ) -> Optional[Tuple[float, float]]:
    """Area-weighted centroid of a ``(Multi)Polygon`` outer rings.

    Falls back to the vertex mean if every ring is degenerate.  Returns
    ``(lon, lat)`` or ``None`` if no vertices exist.
    """
    sx = sy = sa = 0.0
    for ring in rings:
        n = len(ring)
        if n < 3:
            continue
        ring_closed = ring if ring[0] == ring[-1] else ring + [ring[0]]
        for i in range(len(ring_closed) - 1):
            x0, y0 = ring_closed[i][0], ring_closed[i][1]
            x1, y1 = ring_closed[i + 1][0], ring_closed[i + 1][1]
            a = x0 * y1 - x1 * y0
            sa += a
            sx += (x0 + x1) * a
            sy += (y0 + y1) * a
    if sa != 0:
        sa *= 0.5
        return (sx / (6 * sa), sy / (6 * sa))
    pts = [p for ring in rings for p in ring]
    if not pts:
        return None
    return (sum(p[0] for p in pts) / len(pts),
            sum(p[1] for p in pts) / len(pts))


# ---------------------------------------------------------------------------
# River-network endpoint graph (used to locate basin outlets)
# ---------------------------------------------------------------------------

def river_endpoint_degrees(river_geojson: Optional[dict]
                           ) -> Dict[Tuple[float, float], int]:
    """Return ``{(lon, lat)-rounded: degree}`` for the river-network graph.

    Degree = number of LineString segments that share this endpoint.  A
    *leaf* (degree==1) is topologically either a headwater or the basin
    outlet — never an inflow junction.
    """
    if not river_geojson or not river_geojson.get('features'):
        return {}
    deg: Dict[Tuple[float, float], int] = {}

    def _key(pt):
        return (round(float(pt[0]), 7), round(float(pt[1]), 7))

    for feat in river_geojson['features']:
        geom = feat.get('geometry') or {}
        gtype = geom.get('type')
        coords = geom.get('coordinates') or []
        lines = []
        if gtype == 'LineString' and len(coords) >= 2:
            lines = [coords]
        elif gtype == 'MultiLineString':
            lines = [ln for ln in coords if len(ln) >= 2]
        for line in lines:
            for pt in (line[0], line[-1]):
                k = _key(pt)
                deg[k] = deg.get(k, 0) + 1
    return deg


def find_basin_outlet(rings: List[List[List[float]]],
                      river_geojson: Optional[dict],
                      endpoint_deg:
                      Optional[Dict[Tuple[float, float], int]] = None
                      ) -> Optional[Tuple[float, float]]:
    """Return ``(lon, lat)`` of the basin's outlet via the river network.

    Strategy — every river *segment* with one endpoint inside the basin and
    one outside crosses the boundary.  The outside endpoint of that segment
    is a candidate outlet.  We then prefer endpoints that are LEAVES of the
    river graph (degree==1), i.e. terminal nodes that cannot be inflow
    junctions — they're almost always the basin's outlet rather than a
    transient crossing.  Ties broken by southernmost (rough downstream
    proxy for northern-hemisphere basins).

    If no crossing segments are found (lumped basin where the river is
    fully interior), fall back to the river endpoint inside the basin that
    is closest to the polygon boundary — still a better outlet estimate
    than the polygon centroid.
    """
    if not rings or not river_geojson:
        return None
    feats = river_geojson.get('features') or []
    if not feats:
        return None
    if endpoint_deg is None:
        endpoint_deg = river_endpoint_degrees(river_geojson)

    def _in_polygon(lon, lat):
        return any(point_in_polygon(lon, lat, r) for r in rings)

    def _ekey(pt):
        return (round(float(pt[0]), 7), round(float(pt[1]), 7))

    # 1) Crossing segments -> outside endpoint is the candidate outlet.
    crossings = []  # list of (degree, lat, lon)
    for feat in feats:
        geom = feat.get('geometry') or {}
        gtype = geom.get('type')
        coords = geom.get('coordinates') or []
        lines = []
        if gtype == 'LineString' and len(coords) >= 2:
            lines = [coords]
        elif gtype == 'MultiLineString':
            lines = [ln for ln in coords if len(ln) >= 2]
        for line in lines:
            sx, sy = float(line[0][0]), float(line[0][1])
            ex, ey = float(line[-1][0]), float(line[-1][1])
            si = _in_polygon(sx, sy)
            ei = _in_polygon(ex, ey)
            if si == ei:
                continue
            out_pt = (ex, ey) if si else (sx, sy)
            d = endpoint_deg.get(_ekey(out_pt), 0)
            crossings.append((d, out_pt[1], out_pt[0]))

    if crossings:
        leaves = [c for c in crossings if c[0] == 1]
        pool = leaves if leaves else crossings
        pool.sort(key=lambda c: (c[1], c[0]))
        return (pool[0][2], pool[0][1])

    # 2) No crossings — closest-interior-endpoint fallback.
    boundary_pts = [(v[0], v[1]) for r in rings for v in r]
    if not boundary_pts:
        return None
    candidates = []  # (dist_to_boundary_km, degree, lat, lon)
    for (lon, lat), degree in endpoint_deg.items():
        if not _in_polygon(lon, lat):
            continue
        min_d = min(haversine(lat, lon, v[1], v[0]) for v in boundary_pts)
        candidates.append((min_d, degree, lat, lon))
    if not candidates:
        return None
    leaves = [c for c in candidates if c[1] == 1]
    pool = leaves if leaves else candidates
    pool.sort(key=lambda c: (c[0], c[2]))
    return (pool[0][3], pool[0][2])


# ---------------------------------------------------------------------------
# Station ↔ feature matching (the public API)
# ---------------------------------------------------------------------------

def match_stations_to_features(
        station_locations: Dict[str, Tuple[float, float]],
        river_geojson: dict,
        mapping_key: str
) -> Dict[str, str]:
    """Match each station to its NEAREST river reach (mizuRoute case).

    Parameters
    ----------
    station_locations
        ``{station_id: (lat, lon)}``.
    river_geojson
        GeoJSON FeatureCollection for the river network.
    mapping_key
        Property key holding the reach identifier in each feature.

    Returns
    -------
    Dict[str, str]
        ``{station_id: feature_id}``.  Every station is matched (nearest
        wins) as long as the river network has at least one feature with
        coordinates.
    """
    matches: Dict[str, str] = {}
    if not station_locations or not river_geojson:
        return matches
    for stn_id, (slat, slon) in station_locations.items():
        best_fid: Optional[str] = None
        best_dist = float('inf')
        for feat in river_geojson.get('features', []):
            fid = str(feat['properties'].get(mapping_key, ''))
            for c in extract_coords(feat.get('geometry') or {}):
                d = haversine(slat, slon, c[1], c[0])
                if d < best_dist:
                    best_dist = d
                    best_fid = fid
        if best_fid is not None:
            matches[stn_id] = best_fid
    return matches


def match_stations_to_basins(
        station_locations: Dict[str, Tuple[float, float]],
        basin_geojson: dict,
        mapping_key: str,
        river_geojson: Optional[dict] = None,
        log: Optional[callable] = None,
        max_distance_km: Optional[float] = 1.0,
) -> Tuple[Dict[str, str], Set[str]]:
    """Match each station to a basin and designate the pouring-point obs.

    Matching is robust:

    1. Point-in-polygon — for stations actually inside a basin polygon.
    2. Nearest-basin-centroid fallback — for stations digitised just
       outside the polygon boundary (the common reason every observation
       ends up unmatched in practice when the user's basin shapefile is
       coarser than the gauge location).

    The pouring-point station of a basin is the station closest to the
    basin's RIVER-NETWORK OUTLET (see :func:`find_basin_outlet`).  When no
    river network is supplied we fall back to the polygon centroid — less
    accurate but the only sensible default in that case.

    Parameters
    ----------
    station_locations
        ``{station_id: (lat, lon)}``.
    basin_geojson
        GeoJSON FeatureCollection of basin / HRU polygons.
    mapping_key
        Property key holding the basin identifier in each feature.
    river_geojson
        Optional river-network FeatureCollection used to locate the
        outlet of each basin (highly recommended for SUMMA).
    log
        Optional ``print``-like callable used to surface step counts; if
        omitted nothing is printed.

    Returns
    -------
    Tuple[Dict[str, str], Set[str]]
        ``(station_to_basin, pouring_point_stations)``.  The set is
        always a subset of ``station_to_basin.keys()``.
    """
    _log = log or (lambda *a, **kw: None)

    if not station_locations or not basin_geojson:
        return {}, set()

    # Pre-cache per-basin geometry helpers.
    rings_by_fid: Dict[str, List[List[List[float]]]] = {}
    centroids: Dict[str, Tuple[float, float]] = {}
    for feat in basin_geojson.get('features', []):
        fid = str(feat['properties'].get(mapping_key, ''))
        if not fid:
            continue
        rings = polygon_rings(feat.get('geometry') or {})
        if not rings:
            continue
        rings_by_fid[fid] = rings
        c = polygon_centroid(rings)
        if c is not None:
            centroids[fid] = c

    # 1) Point-in-polygon pass.
    station_to_basin: Dict[str, str] = {}
    for fid, rings in rings_by_fid.items():
        for sid, (slat, slon) in station_locations.items():
            if sid in station_to_basin:
                continue
            for ring in rings:
                if point_in_polygon(slon, slat, ring):
                    station_to_basin[sid] = fid
                    break
    _n_pip = len(station_to_basin)
    _log(f"  [match] {_n_pip}/{len(station_locations)} stations matched "
         f"via point-in-polygon")

    # 2) Nearest-basin-BOUNDARY fallback — BOUNDED by max_distance_km.
    # Distance is measured to the polygon EDGE (not the centroid): an outlet
    # gauge a few hundred metres outside a *large* basin sits far from the
    # centroid but right on the boundary, and must still match.  Stations
    # beyond the threshold stay unmatched (gray on the map) — the right
    # behaviour for gauges that sit well outside the modelled domain.  The
    # GRQA clip already filters to within the config buffer of the boundary,
    # so the default cap is small (1 km); ``max_distance_km=None`` reverts to
    # unbounded matching.
    if _n_pip < len(station_locations) and rings_by_fid:
        _n_within = 0
        _n_out = 0
        for sid, (slat, slon) in station_locations.items():
            if sid in station_to_basin:
                continue
            best_fid, best_dist = None, float('inf')
            for fid, rings in rings_by_fid.items():
                d = min((point_to_ring_distance_km(slon, slat, ring)
                         for ring in rings), default=float('inf'))
                if d < best_dist:
                    best_dist = d
                    best_fid = fid
            if best_fid is not None and (
                    max_distance_km is None
                    or best_dist <= max_distance_km):
                station_to_basin[sid] = best_fid
                _n_within += 1
            else:
                _n_out += 1
        _msg = (f"  [match] {_n_within} stations matched via nearest-basin "
                f"BOUNDARY fallback")
        if max_distance_km is not None:
            _msg += f" (within {max_distance_km:.1f} km of the boundary)"
        if _n_out:
            _msg += f"; {_n_out} stations beyond threshold left unmatched"
        _log(_msg)

    # 3) Determine each basin's outlet via the river network.
    endpoint_deg = (river_endpoint_degrees(river_geojson)
                    if river_geojson else {})
    _log(f"  [match] River-network endpoints in graph: {len(endpoint_deg)}")
    basin_outlets: Dict[str, Tuple[float, float]] = {}
    for fid, rings in rings_by_fid.items():
        outlet = find_basin_outlet(rings, river_geojson, endpoint_deg)
        if outlet is None and fid in centroids:
            outlet = centroids[fid]
        if outlet is not None:
            basin_outlets[fid] = outlet
    _n_river_outlets = sum(1 for fid in basin_outlets
                           if fid in rings_by_fid
                           and basin_outlets[fid] != centroids.get(fid))
    _log(f"  [match] Basin outlets via river network: "
         f"{_n_river_outlets}/{len(rings_by_fid)} basins "
         f"(rest fell back to centroid)")

    # 4) Pouring-point designation: closest station to each basin's outlet.
    by_basin: Dict[str, List[str]] = {}
    for sid, fid in station_to_basin.items():
        by_basin.setdefault(fid, []).append(sid)
    pouring: Set[str] = set()
    for fid, sids in by_basin.items():
        if len(sids) == 1:
            pouring.add(sids[0])
            continue
        outlet = basin_outlets.get(fid)
        if outlet is None:
            pouring.add(sids[0])
            continue
        olon, olat = outlet
        best = min(sids, key=lambda s: haversine(
            station_locations[s][0], station_locations[s][1], olat, olon))
        pouring.add(best)

    return station_to_basin, pouring


# ---------------------------------------------------------------------------
# Host-aware top-level dispatcher
# ---------------------------------------------------------------------------

def match_stations(
        station_locations: Dict[str, Tuple[float, float]],
        hostmodel: str,
        river_geojson: Optional[dict] = None,
        basin_geojson: Optional[dict] = None,
        river_mapping_key: Optional[str] = None,
        basin_mapping_key: Optional[str] = None,
        log: Optional[callable] = None,
        max_distance_km: Optional[float] = 5.0,
        target: Optional[str] = None,
) -> Tuple[Dict[str, str], Set[str]]:
    """One-stop entry point for "match my stations to the model elements".

    ``target`` (``'basin'`` or ``'river'``) forces the matcher regardless of
    ``hostmodel``; it is used for SUMMA runs with internally coupled
    mizuRoute, where land compartments live on basin polygons and the river
    compartments on reaches.

    Dispatches to the right matcher based on ``hostmodel``:

    * ``"summa"`` -> :func:`match_stations_to_basins` using the basin
      GeoJSON + (optionally) the river network for outlet detection.
    * anything else (``"mizuroute"``, ``"mizuroute_cslm"``, etc.) ->
      :func:`match_stations_to_features` using the river network.

    ``max_distance_km`` bounds the matching distance: stations farther
    than this from any basin (SUMMA) or river segment (mizuRoute) stay
    unmatched and render gray on the map.  ``None`` disables the bound
    (legacy behaviour: nearest-feature wins regardless of distance).

    Returns ``(station_to_feature, primary_stations)``.  For the line-
    geometry hosts every matched station is treated as primary (set
    equals ``station_to_feature.keys()``).
    """
    h = (hostmodel or '').lower()
    _log = log or (lambda *a, **kw: None)
    # ``target`` overrides the host dispatch: a SUMMA run with internally
    # coupled mizuRoute matches river compartments to reaches, land ones to basins.
    t = (target or '').lower()
    if t == 'river':
        h = 'mizuroute'
    elif t == 'basin':
        h = 'summa'
    if h == 'summa':
        if not basin_geojson:
            (log or print)(
                "  [match] hostmodel='summa' but no basin_geojson supplied; "
                "returning empty mapping."
            )
            return {}, set()
        return match_stations_to_basins(
            station_locations, basin_geojson,
            mapping_key=basin_mapping_key or 'HRU_ID',
            river_geojson=river_geojson, log=log,
            max_distance_km=max_distance_km)
    # mizuRoute family — bound the nearest-reach match by distance too.
    if not river_geojson:
        (log or print)(
            "  [match] hostmodel='%s' but no river_geojson supplied; "
            "returning empty mapping." % h
        )
        return {}, set()
    raw = match_stations_to_features(
        station_locations, river_geojson,
        mapping_key=river_mapping_key or 'SegId')
    if max_distance_km is None:
        return raw, set(raw.keys())
    # Re-compute the nearest distance for each matched station and drop
    # any beyond max_distance_km.  This walks the same coordinate set
    # the original matcher used so the threshold has the same units.
    feats = river_geojson.get('features') or []
    feat_coords: Dict[str, List[List[float]]] = {}
    for f in feats:
        fid = str(f['properties'].get(river_mapping_key or 'SegId', ''))
        if fid:
            feat_coords[fid] = list(extract_coords(f.get('geometry') or {}))
    bounded: Dict[str, str] = {}
    n_out = 0
    for sid, fid in raw.items():
        slat, slon = station_locations[sid]
        best_d = float('inf')
        for c in feat_coords.get(fid, []):
            d = haversine(slat, slon, c[1], c[0])
            if d < best_d:
                best_d = d
                if best_d <= max_distance_km:
                    break
        if best_d <= max_distance_km:
            bounded[sid] = fid
        else:
            n_out += 1
    if n_out:
        _log(f"  [match] {n_out} stations beyond {max_distance_km:.1f} km "
             f"from any reach — left unmatched")
    return bounded, set(bounded.keys())


# ---------------------------------------------------------------------------
# Station placement by upstream (drainage) area
#
# "Nearest reach" puts a station that sits on a small tributary onto the main
# river next to it whenever the model network is coarser than the real one (a
# gridded host, or a network that only draws its larger rivers), and several
# stations of different rivers then share one reach. These helpers place a
# station on the model reach that drains the SAME area as the river the station
# is really on, and leave out the stations for which that cannot be told.
# ---------------------------------------------------------------------------

PLACEMENT_COLUMNS = ['station_id', 'lat', 'lon', 'status', 'reason',
                     'station_area_km2', 'area_source', 'reference_distance_m',
                     'reach_id', 'reach_area_km2', 'reach_distance_km',
                     'area_ratio', 'nearest_reach_id', 'nearest_reach_area_km2']


def _line_parts(geom: dict) -> List[List[List[float]]]:
    """Polylines of a (Multi)LineString GeoJSON geometry."""
    gtype = (geom or {}).get('type', '')
    coords = (geom or {}).get('coordinates', []) or []
    if gtype == 'LineString':
        return [coords] if len(coords) >= 2 else []
    if gtype == 'MultiLineString':
        return [c for c in coords if len(c) >= 2]
    return []


def point_to_line_distance_km(lon: float, lat: float, geom: dict) -> float:
    """Shortest distance (km) from a point to a (Multi)LineString geometry;
    for other geometries, the distance to the nearest vertex."""
    parts = _line_parts(geom)
    if parts:
        return min(point_to_ring_distance_km(lon, lat, p) for p in parts)
    best = float('inf')
    for c in extract_coords(geom or {}):
        best = min(best, haversine(lat, lon, c[1], c[0]))
    return best


def station_areas_from_reference_rivers(
        station_locations: Dict[str, Tuple[float, float]],
        reference_rivers: str,
        area_field: str = 'UPLAND_SKM',
        max_distance_m: float = 500.0,
        ambiguity_factor: float = 3.0,
        area_tolerance: float = 0.30,
        ambiguity_min_area_km2: float = 0.0,
        log: Optional[callable] = None,
        area_factor_to_km2: float = 1.0,
) -> Dict[str, dict]:
    """Upstream area of the river each station is on, read from a reference
    river map (a line layer with an upstream-area attribute in km2, e.g.
    HydroRIVERS ``UPLAND_SKM``).

    For each station: the nearest reference reach within ``max_distance_m``
    gives the area. The station is ``ambiguous`` when a river of another size
    (area differing by more than ``area_tolerance``) lies within
    ``max(max_distance_m, ambiguity_factor x distance to the nearest reach)``:
    at a confluence or a tributary mouth the nearest drawn line is often not
    the sampled river. Every mapped river counts for this, whatever its size
    (a small tributary sampled at its mouth sits next to the main river);
    ``ambiguity_min_area_km2`` > 0 ignores the rivers smaller than that.

    Returns ``{station_id: {'status': 'ok' | 'no_river' | 'ambiguous',
    'area_km2', 'distance_m', 'reason'}}``. Needs geopandas.
    """
    _log = log or (lambda *a, **kw: None)
    out: Dict[str, dict] = {}
    if not station_locations:
        return out
    if not reference_rivers or not os.path.isfile(str(reference_rivers)):
        raise FileNotFoundError(
            f"reference river map not found: {reference_rivers!r}")
    import geopandas as gpd
    lats = [v[0] for v in station_locations.values()]
    lons = [v[1] for v in station_locations.values()]
    pad = 0.2
    bbox = (min(lons) - pad, min(lats) - pad, max(lons) + pad, max(lats) + pad)
    # the box is in degrees: as a GeoSeries with its CRS, geopandas transforms it
    # to the map's own CRS (a projected reference map works too)
    from shapely.geometry import box as _box
    ref = gpd.read_file(str(reference_rivers), bbox=gpd.GeoSeries([_box(*bbox)], crs=4326))
    if area_field not in ref.columns:
        raise KeyError(f"reference river map has no column {area_field!r} "
                       f"(columns: {list(ref.columns)})")
    if ref.crs is not None and str(ref.crs).upper() not in ('EPSG:4326', 'OGC:CRS84'):
        ref = ref.to_crs(4326)
    ref = ref[[area_field, 'geometry']].reset_index(drop=True)
    _log(f"  [placement] reference river map: {len(ref)} reaches in the station area")
    sidx = ref.sindex
    geoms = ref.geometry.values
    areas = [float(a) * float(area_factor_to_km2) for a in ref[area_field].values]   # km2
    tol = math.log(1.0 + float(area_tolerance))
    for sid, (slat, slon) in station_locations.items():
        d0_km = float(max_distance_m) / 1000.0
        # widest window that can matter: ambiguity_factor x max distance
        win_km = max(d0_km, float(ambiguity_factor) * d0_km)
        dlat = win_km / 111.32
        dlon = win_km / (111.32 * max(0.05, math.cos(math.radians(slat))))
        hits = list(sidx.intersection((slon - dlon, slat - dlat, slon + dlon, slat + dlat)))
        near = []
        for i in hits:
            g = geoms[i]
            if g is None or g.is_empty:
                continue
            d = point_to_line_distance_km(slon, slat, g.__geo_interface__) * 1000.0
            near.append((d, areas[i]))
        near.sort()
        if not near or near[0][0] > float(max_distance_m):
            out[sid] = {'status': 'no_river', 'area_km2': None,
                        'distance_m': (near[0][0] if near else None),
                        'reason': f"no reference river within {float(max_distance_m):g} m"}
            continue
        d_near, a_near = near[0]
        window = max(float(max_distance_m), float(ambiguity_factor) * d_near)
        other = None
        for d, a in near[1:]:
            if d > window:
                break
            if a < float(ambiguity_min_area_km2):
                continue
            if abs(math.log(max(a, 1e-6) / max(a_near, 1e-6))) > tol:
                other = (d, a)
                break
        if other is not None:
            out[sid] = {'status': 'ambiguous', 'area_km2': a_near, 'distance_m': d_near,
                        'reason': (f"rivers of {a_near:,.0f} km2 ({d_near:.0f} m) and "
                                   f"{other[1]:,.0f} km2 ({other[0]:.0f} m) are both close")}
        else:
            out[sid] = {'status': 'ok', 'area_km2': a_near, 'distance_m': d_near, 'reason': ''}
    return out


def match_stations_by_upstream_area(
        station_locations: Dict[str, Tuple[float, float]],
        river_geojson: dict,
        mapping_key: str,
        reach_area_key: str,
        station_areas: Dict[str, dict],
        area_tolerance: float = 0.30,
        search_radius_km: float = 5.0,
        min_upstream_area_km2: float = 0.0,
        log: Optional[callable] = None,
        reach_area_factor_to_km2: float = 1.0,
) -> Tuple[Dict[str, str], List[dict]]:
    """Place each station on the model reach that drains the same area as the
    river the station is on.

    ``station_areas`` is ``{station_id: {'status', 'area_km2', 'distance_m',
    'reason', 'source'}}`` (see :func:`station_areas_from_reference_rivers`; a
    drainage area reported by the data source can be passed the same way with
    ``status='ok'``). Among the model reaches within ``search_radius_km`` of
    the station, the one whose upstream area (property ``reach_area_key``, km2)
    is closest to the station's is taken, when the two agree within
    ``area_tolerance`` (0.30 = the ratio is between 1/1.3 and 1.3).

    A station is left out when its river is unknown or ambiguous, smaller than
    ``min_upstream_area_km2``, or when no model reach nearby has that size.

    Returns ``(station_to_reach, rows)``; ``rows`` holds one record per station
    (columns :data:`PLACEMENT_COLUMNS`) with the decision and its reason.
    """
    _log = log or (lambda *a, **kw: None)
    feats = []
    for f in (river_geojson or {}).get('features', []) or []:
        props = f.get('properties') or {}
        fid = str(props.get(mapping_key, ''))
        try:
            a = float(props.get(reach_area_key)) * float(reach_area_factor_to_km2)   # km2
        except (TypeError, ValueError):
            a = float('nan')
        geom = f.get('geometry') or {}
        cs = extract_coords(geom)
        if not fid or not cs:
            continue
        xs = [c[0] for c in cs]
        ys = [c[1] for c in cs]
        feats.append((fid, a, geom, min(xs), min(ys), max(xs), max(ys)))
    if feats and all(a != a for _, a, *_ in feats):
        raise KeyError(f"the river network has no usable upstream-area column "
                       f"{reach_area_key!r}")
    tol = math.log(1.0 + float(area_tolerance))
    matches: Dict[str, str] = {}
    rows: List[dict] = []
    for sid, (slat, slon) in station_locations.items():
        info = station_areas.get(sid) or {'status': 'no_river', 'area_km2': None,
                                          'distance_m': None, 'reason': 'no upstream area'}
        row = {k: '' for k in PLACEMENT_COLUMNS}
        row.update({'station_id': sid, 'lat': slat, 'lon': slon,
                    'station_area_km2': info.get('area_km2'),
                    'area_source': info.get('source', ''),
                    'reference_distance_m': info.get('distance_m')})
        dlat = float(search_radius_km) / 111.32
        dlon = float(search_radius_km) / (111.32 * max(0.05, math.cos(math.radians(slat))))
        cand = []
        for fid, a, geom, x0, y0, x1, y1 in feats:
            if x1 < slon - dlon or x0 > slon + dlon or y1 < slat - dlat or y0 > slat + dlat:
                continue
            d = point_to_line_distance_km(slon, slat, geom)
            if d <= float(search_radius_km):
                cand.append((d, fid, a))
        cand.sort()
        if cand:
            row['nearest_reach_id'] = cand[0][1]
            row['nearest_reach_area_km2'] = cand[0][2]
        A = info.get('area_km2')
        if info.get('status') != 'ok' or A is None:
            row['status'] = 'left out'
            row['reason'] = info.get('reason') or 'upstream area of the station unknown'
        elif float(A) < float(min_upstream_area_km2):
            row['status'] = 'left out'
            row['reason'] = (f"river of {float(A):,.0f} km2 is below the minimum "
                             f"of {float(min_upstream_area_km2):g} km2")
        else:
            best = None
            for d, fid, a in cand:
                if not (a == a) or a <= 0:
                    continue
                e = abs(math.log(a / max(float(A), 1e-6)))
                if best is None or (e, d) < (best[0], best[1]):
                    best = (e, d, fid, a)
            if best is None or best[0] > tol:
                row['status'] = 'left out'
                row['reason'] = (
                    f"no model reach within {float(search_radius_km):g} km drains "
                    f"{float(A):,.0f} km2 within {100 * float(area_tolerance):.0f} %"
                    + (f" (closest in size: {best[3]:,.0f} km2)" if best else ""))
            else:
                row['status'] = 'placed'
                row['reach_id'] = best[2]
                row['reach_area_km2'] = best[3]
                row['reach_distance_km'] = round(best[1], 3)
                row['area_ratio'] = round(best[3] / float(A), 3)
                matches[sid] = best[2]
        rows.append(row)
    n_out = len(rows) - len(matches)
    _log(f"  [placement] {len(matches)} of {len(rows)} stations placed by upstream "
         f"area; {n_out} left out")
    return matches, rows


# ---------------------------------------------------------------------------
# SUMMA with internally coupled mizuRoute: one output folder holds land
# compartments (ids ``<hruId>[_d<domain>]_z<layer>``) and river outputs
# (ids ``<segId>``).  These helpers tell the two apart.
# ---------------------------------------------------------------------------

# OpenWQ outputs (compartments and flux exports) that live on river reaches
RIVER_OUTPUT_NAMES = {'RIVER_NETWORK_REACHES', 'QLOCAL_OUT', 'REACH_OUTFLOW'}

_CELL_ID_RE = re.compile(r'^(?P<base>.+?)(?:_d(?P<dom>\d+))?(?:_z(?P<lay>\d+))?$')


def is_river_output(name: str) -> bool:
    """True for compartments / flux exports defined on river reaches."""
    return str(name or '').strip().upper() in RIVER_OUTPUT_NAMES


def split_river_outputs(names: Iterable[str]) -> Tuple[List[str], List[str]]:
    """Split output names into ``(land_names, river_names)`` keeping order."""
    land, river = [], []
    for n in names or []:
        (river if is_river_output(n) else land).append(n)
    return land, river


def parse_cell_id(cell_id: str) -> Tuple[str, Optional[int], Optional[int]]:
    """Split an OpenWQ cell id into ``(feature_id, domain, layer)``.

    ``'710285850_z3'`` -> ``('710285850', None, 3)``;
    ``'710285850_d2_z1'`` -> ``('710285850', 2, 1)``;
    ``'710285850'`` -> ``('710285850', None, None)``.
    The feature id is what joins the shapefile (hruId for land, segId for reaches).
    """
    m = _CELL_ID_RE.match(str(cell_id or '').strip())
    if not m:
        return str(cell_id), None, None
    dom = m.group('dom'); lay = m.group('lay')
    return m.group('base'), (int(dom) if dom is not None else None), (int(lay) if lay is not None else None)


def read_mizuroute_toml(toml_path: str) -> dict:
    """Read the mizuRoute TOML used by SUMMA's internal coupling (``-c``).

    Returns a flat dict with the keys used by the supporting scripts:
    ``hfabric_path``, ``hfabric_file``, ``varname_segId``, ``varname_HRUid``,
    ``varname_hruSegId``, ``varname_downSegId``, ``seg_outlet``, ``dt``,
    ``methods``, ``use_mizuroute``.  Missing keys are absent.
    """
    try:
        import tomllib as _toml  # Python 3.11+
        data = _toml.loads(open(toml_path, 'rb').read().decode('utf-8'))
    except ImportError:
        try:
            import tomli as _toml  # type: ignore
            data = _toml.loads(open(toml_path, 'rb').read().decode('utf-8'))
        except ImportError:
            data = _read_toml_minimal(toml_path)
    out: dict = {}
    for section in ('simulation', 'mizuRoute', 'hydrofabric', 'remapping'):
        for k, v in (data.get(section) or {}).items():
            out[k] = v
    return out


def _read_toml_minimal(toml_path: str) -> dict:
    """Tiny ``key = value`` TOML reader (strings, numbers, booleans) for old Pythons."""
    data: dict = {}; section = None
    for raw in open(toml_path, encoding='utf-8'):
        line = raw.split('#', 1)[0].strip()
        if not line:
            continue
        if line.startswith('[') and line.endswith(']'):
            section = line[1:-1].strip(); data.setdefault(section, {}); continue
        if '=' not in line or section is None:
            continue
        k, v = (x.strip() for x in line.split('=', 1))
        if v.startswith('"') and v.endswith('"'):
            val = v[1:-1]
        elif v.lower() in ('true', 'false'):
            val = (v.lower() == 'true')
        else:
            try:
                val = int(v)
            except ValueError:
                try:
                    val = float(v)
                except ValueError:
                    val = v
        data[section][k] = val
    return data


def read_mizuroute_topology(toml_path: str, run_dir: Optional[str] = None) -> dict:
    """Read the river network topology named by the mizuRoute TOML.

    Returns ``{'segId': [...], 'downSegId': [...], 'hruId': [...],
    'hruToSegId': [...], 'segId_var': <variable name>, 'topology_path': <file>}``
    (lists are empty when a variable is missing).  Paths are resolved against
    the TOML as given, then relative to the TOML folder, then to ``run_dir``.
    The topology carries no geometry: reach lines still come from a shapefile.
    """
    cfg = read_mizuroute_toml(toml_path)
    out = {'segId': [], 'downSegId': [], 'hruId': [], 'hruToSegId': [],
           'segId_var': cfg.get('varname_segId', 'segId'), 'topology_path': None,
           'seg_outlet': cfg.get('seg_outlet')}
    fab_dir = str(cfg.get('hfabric_path') or ''); fab_file = str(cfg.get('hfabric_file') or '')
    if not fab_file:
        return out
    candidates = [os.path.join(fab_dir, fab_file),
                  os.path.join(os.path.dirname(os.path.abspath(toml_path)), fab_dir, fab_file)]
    if run_dir:
        candidates.append(os.path.join(run_dir, fab_dir, fab_file))
    path = next((c for c in candidates if os.path.isfile(c)), None)
    out['topology_path'] = path
    if path is None:
        return out
    try:
        import netCDF4 as _nc
        ds = _nc.Dataset(path)
    except Exception:
        return out
    try:
        for key, var in (('segId', cfg.get('varname_segId', 'segId')),
                         ('downSegId', cfg.get('varname_downSegId', 'downSegId')),
                         ('hruId', cfg.get('varname_HRUid', 'hruId')),
                         ('hruToSegId', cfg.get('varname_hruSegId', 'hruToSegId'))):
            if var in ds.variables:
                out[key] = [int(x) for x in ds.variables[var][:].astype('int64').ravel()]
    finally:
        ds.close()
    return out


__all__ = [
    'haversine', 'extract_coords', 'polygon_rings',
    'point_in_polygon', 'polygon_centroid',
    'river_endpoint_degrees', 'find_basin_outlet',
    'match_stations_to_features', 'match_stations_to_basins',
    'match_stations',
    'PLACEMENT_COLUMNS', 'point_to_line_distance_km',
    'station_areas_from_reference_rivers', 'match_stations_by_upstream_area',
    'RIVER_OUTPUT_NAMES', 'is_river_output', 'split_river_outputs', 'parse_cell_id',
    'read_mizuroute_toml', 'read_mizuroute_topology',
]
