"""Drainage-area checks for gage snapping and upstream networks.

The flash model converts observed discharge to depth with the summed area of
the modeled upstream catchments, so a gage snapped to the wrong catchment, or
an upstream network with missing links, biases every event of that gage by
the area ratio. Two fixes live here:

- area_snap: snap each gage to the nearby flowpath whose
  tot_drainage_areasqkm best matches a reference (GAGES-II) drainage area,
  instead of the nearest flowpath.
- nldi_upstream: fill an upstream network the hydrofabric graph leaves
  incomplete (some divides drain to the gage in reality but are not linked
  in the divide/nexus graph) with the divides that lie inside the gage's
  NLDI basin polygon.

@drworm
"""

import json
import logging
from pathlib import Path
from typing import Optional

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import shape

from runoff.utils import expand_upstream

log = logging.getLogger('runoff-basins')

# Default relative tolerance on modeled / reference drainage area.
AREA_TOL = 0.2


def area_ok(ratio: float, tol: float = AREA_TOL) -> bool:
    """True if a modeled / reference area ratio is within 1 +- tol."""
    return bool(np.isfinite(ratio) and (1.0 - tol) <= ratio <= (1.0 + tol))


def load_ref_areas(gages_csv, staid_col: str = 'STAID') -> dict[str, float]:
    """Reference drainage areas (km2) by zero-padded STAID from a GAGES-II CSV.

    Expects columns STAID and DRAIN_SQKM (e.g. data/gages2_1000km2.csv).
    """
    df = pd.read_csv(gages_csv, dtype={staid_col: str})
    df[staid_col] = df[staid_col].str.strip().str.zfill(8)
    return dict(zip(df[staid_col], df['DRAIN_SQKM'].astype(float)))


def area_snap(
    gages: gpd.GeoDataFrame,
    flowpaths: gpd.GeoDataFrame,
    ref_areas: dict[str, float],
    staid_col: str = 'STAID',
    radius_m: float = 2000.0,
    tol: float = AREA_TOL,
) -> pd.DataFrame:
    """Snap gages to the nearby flowpath that best matches the reference area.

    Candidates are flowpaths within 'radius_m' of the gage. Among candidates
    whose tot_drainage_areasqkm is within 'tol' of the reference area, the
    nearest one wins; if none is, the candidate with the smallest
    |log(area ratio)| is returned and flagged. Gages without a reference
    area fall back to the nearest flowpath.

    Parameters
    ----------
    gages
        Gage points with a 'staid_col' column, any CRS.
    flowpaths
        Hydrofabric flowpaths with id, divide_id, tot_drainage_areasqkm.
    ref_areas
        Reference drainage area (km2) by zero-padded STAID.
    staid_col
        Gage ID column.
    radius_m
        Search radius in meters (flowpaths must be in a metric CRS).
    tol
        Relative area tolerance.

    Returns
    -------
    pd.DataFrame
        One row per gage: STAID, flowpath_id, divide_id, snap_dist_m,
        nearest_divide_id, ref_area_km2, hf_area_km2, area_ratio,
        snap_status ('nearest', 'area_snap', 'area_mismatch', 'no_ref',
        'no_candidate').
    """
    pts = gages.to_crs(flowpaths.crs)
    sidx = flowpaths.sindex
    rows = []
    for staid, geom in zip(pts[staid_col], pts.geometry):
        staid = str(staid).zfill(8)
        cand = flowpaths.iloc[sidx.query(geom.buffer(radius_m), predicate='intersects')]
        if cand.empty:
            rows.append({'STAID': staid, 'snap_status': 'no_candidate'})
            continue
        dist = cand.distance(geom).to_numpy()
        nearest = int(np.argmin(dist))
        ref = ref_areas.get(staid, np.nan)
        tot = cand['tot_drainage_areasqkm'].to_numpy(dtype=float)

        if not np.isfinite(ref) or ref <= 0:
            pick, status = nearest, 'no_ref'
        else:
            ratio = tot / ref
            within = np.flatnonzero(np.abs(ratio - 1.0) <= tol)
            if within.size:
                pick = int(within[np.argmin(dist[within])])
                status = 'nearest' if pick == nearest else 'area_snap'
            else:
                pick = int(np.nanargmin(np.abs(np.log(np.clip(ratio, 1e-9, None)))))
                status = 'area_mismatch'

        rows.append(
            {
                'STAID': staid,
                'flowpath_id': cand['id'].iloc[pick],
                'divide_id': cand['divide_id'].iloc[pick],
                'snap_dist_m': float(dist[pick]),
                'nearest_divide_id': cand['divide_id'].iloc[nearest],
                'ref_area_km2': ref,
                'hf_area_km2': float(tot[pick]),
                'area_ratio': float(tot[pick] / ref) if ref > 0 else np.nan,
                'snap_status': status,
            },
        )
    out = pd.DataFrame(rows)
    log.info('Area snap: %s', out['snap_status'].value_counts().to_dict())
    return out


def load_nldi_basin(basin_dir: Optional[Path], staid: str):
    """NLDI basin polygon for a gage from '<basin_dir>/<STAID>.json', or None.

    The files are GeoJSON Features in EPSG:4326, as written by
    engine/gages/fetch_basins.py.
    """
    if basin_dir is None:
        return None
    path = Path(basin_dir) / f'{staid}.json'
    if not path.exists():
        return None
    with open(path) as f:
        feat = json.load(f)
    geom = feat.get('geometry')
    return shape(geom) if geom else None


def invert_graph(graph: dict[str, list[str]]) -> dict[str, str]:
    """Upstream divide -> its downstream divide, from an upstream graph."""
    return {up: dn for dn, ups in graph.items() for up in ups}


def nldi_upstream(
    outlet: str,
    graph: dict[str, list[str]],
    downstream: dict[str, str],
    divides: gpd.GeoDataFrame,
    basin,
    min_overlap: float = 0.5,
) -> tuple[set[str], list[tuple[str, str]]]:
    """Upstream divides of an outlet: graph walk plus divides inside the NLDI basin.

    Parameters
    ----------
    outlet
        Gage's outlet divide ID (cat-XXXXX).
    graph
        Downstream divide -> immediate upstream divides (build_upstream_graph).
    downstream
        Upstream divide -> downstream divide (invert_graph of 'graph').
    divides
        Divide polygons (divide_id, geometry) covering the basin, any CRS.
    basin
        NLDI basin polygon in EPSG:4326.
    min_overlap
        Minimum fraction of a divide's area inside the basin to include it.

    Returns
    -------
    set[str]
        Upstream divide IDs including the outlet.
    list[tuple[str, str]]
        Synthetic (upstream, outlet) edges linking each added piece whose
        hydrofabric downstream divide is outside the set, so a graph
        reachability walk from the outlet finds it.
    """
    walked = expand_upstream([outlet], graph)
    basin_gs = gpd.GeoSeries([basin], crs='EPSG:4326').to_crs(divides.crs)
    basin_geom = basin_gs.iloc[0]
    cand = divides[divides.intersects(basin_geom)]
    if cand.empty:
        return walked, []
    frac = cand.intersection(basin_geom).area / cand.area
    inside = set(cand.loc[frac >= min_overlap, 'divide_id'])
    added = inside - walked
    if not added:
        return walked, []

    # Pull in anything the hydrofabric links upstream of the added divides.
    members = expand_upstream(sorted(walked | added), graph)
    synthetic = [
        (d, outlet)
        for d in sorted(members - walked)
        if downstream.get(d) not in members
    ]
    return members, synthetic
