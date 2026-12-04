r"""Assign hydrofabric catchment (divide) IDs to USGS gages by lat/lon.

- Snaps each gage point to a hydrofabric flowpath: the nearest one, or, when
    REF_AREA_CSV is set, the nearby flowpath whose tot_drainage_areasqkm best
    matches the gage's reference (GAGES-II) drainage area
    (see runoff.basins.area_snap)
- maps flowpath to its containing divide, adding a `gage_cat-id` column
    (cat-XXXXX) to the input CSV, plus area diagnostics
    (gage_snap_status, gage_ref_area_km2, gage_hf_area_km2, gage_area_ratio).

Nearest-flowpath snapping put 1 in 5 study gages on a side catchment or the
wrong branch at a confluence (e.g. 01476480: 3.0 vs 78.4 km2).

Edit the CONFIG block at the top of this file to set all options, or
override per-invocation via CLI flags (see below).
"""

import argparse
import logging
from pathlib import Path

import geopandas as gpd
import pandas as pd

from runoff import (
    EVENTS_CSV as _DEFAULT_EVENTS_CSV,
    GAGES_CSV as _DEFAULT_GAGES_CSV,
    HYDROFABRIC_GPKG,
)
from runoff.basins import AREA_TOL, area_snap, load_ref_areas

log = logging.getLogger('gage-to-cat')


# CONFIG -------------------------- #
# Events/gages CSV with gage STAID + lat/lon
#   None = default path set in runoff config.
EVENTS_CSV = None
STAID_COL = 'STAID'
LAT_COL = 'gage_lat'
LON_COL = 'gage_lon'

# Reference drainage areas (CSV with STAID, DRAIN_SQKM; GAGES-II).
#   None = default gages_csv set in runoff config. Use --no-area-snap to snap
#   to the nearest flowpath instead.
REF_AREA_CSV = None

# Area snapping: search radius (m) and relative area tolerance.
SNAP_RADIUS_M = 2000.0
AREA_TOLERANCE = AREA_TOL

# Output CSV path (CSV_PATH plus a gage_cat-id column).
#   None -- defaults to EVENTS_CSV's own directory.
OUTPUT_CSV = None
# -------------------------- #

EVENTS_CSV = EVENTS_CSV or _DEFAULT_EVENTS_CSV
REF_AREA_CSV = REF_AREA_CSV or _DEFAULT_GAGES_CSV
OUTPUT_CSV = OUTPUT_CSV or (EVENTS_CSV.parent / 'events_with_cat_id.csv')


def read_hydrofabric(hydrofabric_gpkg: str) -> tuple[pd.DataFrame, gpd.GeoDataFrame]:
    """Read only the hydrofabric layers/columns needed for gage snapping."""
    gpkg = Path(hydrofabric_gpkg)
    if not gpkg.exists():
        raise FileNotFoundError(f'Hydrofabric GeoPackage not found: {gpkg}')

    log.info('Reading hydrofabric: %s', gpkg)
    network = gpd.read_file(
        gpkg,
        layer='network',
        columns=['id', 'toid', 'divide_id', 'vpuid'],
        read_geometry=False,
    )
    flowpaths = gpd.read_file(
        gpkg,
        layer='flowpaths',
        columns=['id', 'divide_id', 'tot_drainage_areasqkm', 'geometry'],
    )
    network['id'] = network['id'].astype(str)
    network['divide_id'] = network['divide_id'].astype(str)
    flowpaths['id'] = flowpaths['id'].astype(str)
    flowpaths['divide_id'] = flowpaths['divide_id'].astype(str)
    return network, flowpaths


def assign_gage_catchments(
    gages: pd.DataFrame,
    network: pd.DataFrame,
    flowpaths: gpd.GeoDataFrame,
    staid_col: str,
    lat_col: str,
    lon_col: str,
    ref_areas: dict[str, float] | None = None,
    radius_m: float = SNAP_RADIUS_M,
    tol: float = AREA_TOLERANCE,
) -> pd.DataFrame:
    """Snap gages to a flowpath and map to `gage_cat-id`.

    With 'ref_areas', each unique gage is snapped by drainage area (see
    runoff.basins.area_snap); otherwise to the nearest flowpath.
    """
    gages = gages.copy()
    gages[staid_col] = gages[staid_col].astype(str).str.strip().str.zfill(8)

    if ref_areas is not None:
        uniq = gages.drop_duplicates(staid_col)
        uniq_gdf = gpd.GeoDataFrame(
            uniq[[staid_col]],
            geometry=gpd.points_from_xy(uniq[lon_col], uniq[lat_col]),
            crs='EPSG:4326',
        )
        snap = area_snap(
            uniq_gdf,
            flowpaths,
            ref_areas,
            staid_col=staid_col,
            radius_m=radius_m,
            tol=tol,
        ).rename(
            columns={
                'STAID': staid_col,
                'flowpath_id': 'gage_flowpath-id',
                'divide_id': 'gage_cat-id',
                'snap_dist_m': 'gage_snap_dist_m',
                'snap_status': 'gage_snap_status',
                'ref_area_km2': 'gage_ref_area_km2',
                'hf_area_km2': 'gage_hf_area_km2',
                'area_ratio': 'gage_area_ratio',
            },
        )
        drop = [c for c in snap.columns if c != staid_col and c in gages.columns]
        out = gages.drop(columns=drop).merge(
            snap.drop(columns=['nearest_divide_id']),
            on=staid_col,
            how='left',
        )
        bad = snap.loc[snap['gage_snap_status'] == 'area_mismatch', staid_col]
        if len(bad):
            log.warning(
                '%d gage(s) have no flowpath within %.0f m whose area is within '
                '%.0f%% of the reference: %s',
                len(bad),
                radius_m,
                100 * tol,
                sorted(bad),
            )
        return out

    gages_gdf = gpd.GeoDataFrame(
        gages,
        geometry=gpd.points_from_xy(gages[lon_col], gages[lat_col]),
        crs='EPSG:4326',
    ).to_crs(flowpaths.crs)

    snapped = gpd.sjoin_nearest(
        gages_gdf,
        flowpaths[['id', 'geometry']],
        how='left',
        distance_col='gage_snap_dist_m',
    ).rename(columns={'id': 'gage_flowpath-id'})

    snapped['gage_flowpath-id'] = snapped['gage_flowpath-id'].astype(str)

    flowpath_to_divide = (
        network[['id', 'divide_id']]
        .dropna()
        .drop_duplicates(subset='id')
        .set_index('id')['divide_id']
    )
    snapped['gage_cat-id'] = snapped['gage_flowpath-id'].map(flowpath_to_divide)

    matched = snapped['gage_cat-id'].notna().sum()
    log.info('Gages matched to catchments: %d / %d', matched, len(snapped))

    return pd.DataFrame(snapped.drop(columns=['geometry'], errors='ignore'))


def parse_args():
    """Parse command-line overrides for the CONFIG block above."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        '--csv',
        type=Path,
        default=EVENTS_CSV,
        help='CSV with gage STAID + lat/lon (default: %(default)s)',
    )
    parser.add_argument(
        '--gpkg',
        type=Path,
        default=HYDROFABRIC_GPKG,
        help='Path to conus_nextgen.gpkg (default: config.yaml hydrofabric_gpkg)',
    )
    parser.add_argument(
        '--staid-col',
        default=STAID_COL,
        help='STAID column name (default: %(default)s)',
    )
    parser.add_argument(
        '--lat-col',
        default=LAT_COL,
        help='Latitude column name (default: %(default)s)',
    )
    parser.add_argument(
        '--lon-col',
        default=LON_COL,
        help='Longitude column name (default: %(default)s)',
    )
    parser.add_argument(
        '--ref-area-csv',
        type=Path,
        default=REF_AREA_CSV,
        help='Reference drainage areas, STAID + DRAIN_SQKM (default: %(default)s)',
    )
    parser.add_argument(
        '--no-area-snap',
        action='store_true',
        help='Snap to the nearest flowpath, ignoring drainage area',
    )
    parser.add_argument(
        '--snap-radius-m',
        type=float,
        default=SNAP_RADIUS_M,
        help='Area-snap search radius in meters (default: %(default)s)',
    )
    parser.add_argument(
        '--area-tol',
        type=float,
        default=AREA_TOLERANCE,
        help='Relative drainage-area tolerance (default: %(default)s)',
    )
    parser.add_argument(
        '--output',
        type=Path,
        default=OUTPUT_CSV,
        help='Output CSV path (default: %(default)s)',
    )
    return parser.parse_args()


def gage_to_cat():
    """Run gage-to-catchment assignment."""
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    args = parse_args()

    gages = pd.read_csv(args.csv, dtype={args.staid_col: str}, low_memory=False)
    network, flowpaths = read_hydrofabric(str(args.gpkg))

    out = assign_gage_catchments(
        gages,
        network,
        flowpaths,
        args.staid_col,
        args.lat_col,
        args.lon_col,
        ref_areas=None if args.no_area_snap else load_ref_areas(args.ref_area_csv),
        radius_m=args.snap_radius_m,
        tol=args.area_tol,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    log.info('Wrote %s', args.output)


if __name__ == '__main__':
    gage_to_cat()
