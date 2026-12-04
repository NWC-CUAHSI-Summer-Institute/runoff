r"""Extract/subset CONUS NextGen Hydrofabric for flash-flood event sims.

- Reads divide IDs from a CSV column
- subsets Hydrofabric to catchments plus full upstream network
- derives river topology DAG
- checks each seed gage's modeled upstream area against its reference
    (GAGES-II) drainage area; where the hydrofabric graph misses upstream
    links, fills the network from the gage's NLDI basin polygon
    (runoff.basins.nldi_upstream) and links the added pieces to the outlet
- locates USGS gages within the region
- writes everything needed for dMG (differentiable model) runtime (see
https://github.com/mhpi/generic_deltamodel).

Edit the CONFIG block at the top of this file to set all options, or
override per-invocation via CLI flags (see below).

@drworm
"""

import argparse
import json
import logging
import sqlite3
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

from runoff import (
    CACHE_DIR,
    EVENTS_CSV as _DEFAULT_EVENTS_CSV,
    GAGES_CSV as _DEFAULT_GAGES_CSV,
    HYDROFABRIC_GPKG,
)
from runoff.basins import (
    AREA_TOL,
    area_ok,
    invert_graph,
    load_nldi_basin,
    load_ref_areas,
    nldi_upstream,
)
from runoff.utils import build_upstream_graph, expand_upstream

log = logging.getLogger('hf-extract')


# CONFIG -------------------------- #
# Events/gages CSV with column for divide IDs.
#   None = default path set in runoff config.
EVENTS_CSV = None
GAGE_CAT_COL = 'gage_cat-id'
GAGE_STAID_COL = 'STAID'

# Explicit list of seed divide IDs.
#   None -- use EVENTS_CSV/GAGE_CAT_COL instead.
DIVIDE_IDS = None

# Output directory for divides.gpkg / topology.json / gauges.csv.
OUTPUT_DIR = CACHE_DIR.parent

# True -- expand seed divides to their full upstream network.
# False -- only keep the seed divide IDs, no upstream expansion.
UPSTREAM = True

# Reference drainage areas (CSV with STAID, DRAIN_SQKM; GAGES-II) for the
# per-gage area check. None = default gages_csv set in runoff config.
REF_AREA_CSV = None

# Relative tolerance on modeled upstream area / reference area. Seed gages
# outside it are listed in excluded_gauges.json (key 'excluded_gauges_area',
# read by dMG's path_excl_gauges with excl_gauges_strictness: area).
AREA_TOLERANCE = AREA_TOL

# NLDI basin polygons (<STAID>.json GeoJSON, see engine/gages/fetch_basins.py)
# used to fill upstream networks the hydrofabric graph leaves short.
#   None = no NLDI fill.
NLDI_BASIN_DIR = Path(__file__).resolve().parents[2] / 'assets' / 'data' / 'basin'

# Minimum fraction of a divide's area inside the NLDI basin to add it.
MIN_BASIN_OVERLAP = 0.5
# -------------------------- #

EVENTS_CSV = EVENTS_CSV or _DEFAULT_EVENTS_CSV
REF_AREA_CSV = REF_AREA_CSV or _DEFAULT_GAGES_CSV


def _cat_to_int(cat_id: str) -> int:
    """Convert 'cat-XXXXX' to integer XXXXX."""
    return int(cat_id.split('-', 1)[1])


def _int_to_cat(n: int) -> str:
    """Convert integer XXXXX to 'cat-XXXXX'."""
    return f'cat-{n}'


def collect_divide_ids_from_csv(csv_path: Path, column: str) -> list[str]:
    """Return sorted unique divide_ids found in a CSV column.

    Parameters
    ----------
    csv_path
        Path to a CSV file containing a column of divide IDs.
    column
        Name of the column holding divide IDs (cat-XXXXX strings).

    Returns
    -------
    list[str]
        Sorted list of unique divide IDs found in the column.
    """
    df = pd.read_csv(csv_path, usecols=[column])
    ids = set(df[column].dropna().tolist())
    log.info('Found %d unique divide IDs in %s[%s]', len(ids), csv_path, column)
    return sorted(ids)


def load_seed_gages_from_csv(
    csv_path: Path,
    staid_col: str,
    cat_col: str,
) -> pd.DataFrame:
    """Return unique (STAID, divide_id) pairs already snapped by engine/geo/_gage_to_cat.py.

    _gage_to_cat.py assigns `cat_col` via a nearest-flowpath spatial join on
    each gage's own lat/lon -- this is the authoritative gage-to-divide
    mapping and works uniformly for every gage regardless of whether it also
    has a `hydrolocations` entry in the hydrofabric.

    Parameters
    ----------
    csv_path
        Path to a CSV file containing gage STAID + snapped divide ID columns.
    staid_col
        Name of the column holding gage USGS site numbers.
    cat_col
        Name of the column holding snapped divide IDs (cat-XXXXX strings).

    Returns
    -------
    pd.DataFrame
        Columns [staid_col, cat_col], one row per unique gage.
    """
    df = pd.read_csv(csv_path, usecols=[staid_col, cat_col], dtype={staid_col: str})
    df[staid_col] = df[staid_col].str.strip().str.zfill(8)
    df = df.dropna(subset=[cat_col]).drop_duplicates(staid_col).reset_index(drop=True)
    log.info(
        'Found %d unique gages / %d unique divide IDs in %s',
        len(df),
        df[cat_col].nunique(),
        csv_path,
    )
    return df


def build_full_upstream_network(
    hf_path: str,
    divide_ids: list[str],
) -> tuple[set[int], list[tuple[int, int]]]:
    """Walk upstream from divides and return all reachable nodes and edges.

    Parameters
    ----------
    hf_path
        Path to the hydrofabric GeoPackage.
    divide_ids
        List of divide IDs (cat-XXXXX strings) to start from.

    Returns
    -------
    set[int]
        Set of all integer divide IDs in the subgraph (seeds + all upstream).
    list[tuple[int, int]]
        List of (upstream_int, downstream_int) tuples representing flow direction.
    """
    # graph: downstream divide_id -> [upstream divide_ids]
    graph = build_upstream_graph(hf_path)
    visited = expand_upstream(divide_ids, graph)

    subgraph_edges = [
        (_cat_to_int(up), _cat_to_int(dn))
        for dn, ups in graph.items()
        if dn in visited
        for up in ups
        if up in visited
    ]
    nodes = {_cat_to_int(d) for d in visited}
    log.info(
        'Subgraph: %d nodes, %d edges (seeds: %d)',
        len(nodes),
        len(subgraph_edges),
        len(divide_ids),
    )
    return nodes, subgraph_edges


def build_gauge_networks(
    hf_path: str,
    seed_gages: pd.DataFrame,
    staid_col: str,
    cat_col: str,
    ref_areas: dict[str, float],
    tol: float,
    basin_dir: Path | None,
    min_overlap: float,
) -> tuple[set[int], list[tuple[int, int]], list[tuple[int, int]], pd.DataFrame]:
    """Per-gage upstream networks with an area check and NLDI fill.

    Each seed gage's network is its hydrofabric graph walk. If the summed
    divide area falls short of the reference area by more than 'tol' and an
    NLDI basin is available, divides inside the basin are added (see
    runoff.basins.nldi_upstream), with synthetic edges to the outlet.

    Returns
    -------
    set[int]
        All divide IDs (integers) in the union of the gage networks.
    list[tuple[int, int]]
        Hydrofabric edges within the union, plus synthetic edges.
    list[tuple[int, int]]
        The synthetic (added piece -> outlet) edges alone.
    pd.DataFrame
        Per-gage report: STAID, divide_id, REF_SQKM, MODEL_SQKM, AREA_RATIO,
        AREA_OK, UPSTREAM_SOURCE ('graph' or 'graph+nldi'), N_SYNTHETIC.
    """
    graph = build_upstream_graph(hf_path)
    downstream = invert_graph(graph)
    conn = sqlite3.connect(hf_path)
    area = dict(conn.execute('SELECT divide_id, areasqkm FROM divides').fetchall())
    conn.close()

    members_all: set[str] = set()
    synthetic: list[tuple[str, str]] = []
    rows = []
    for staid, outlet in zip(seed_gages[staid_col], seed_gages[cat_col]):
        members = expand_upstream([outlet], graph)
        ref = ref_areas.get(staid, np.nan)
        model = sum(area.get(d, 0.0) for d in members)
        source, n_syn = 'graph', 0
        if model < (1.0 - tol) * ref:
            basin = load_nldi_basin(basin_dir, staid)
            if basin is not None:
                divs = gpd.read_file(
                    hf_path,
                    layer='divides',
                    columns=['divide_id', 'geometry'],
                    bbox=gpd.GeoSeries([basin], crs='EPSG:4326'),
                )
                filled, syn = nldi_upstream(
                    outlet,
                    graph,
                    downstream,
                    divs,
                    basin,
                    min_overlap=min_overlap,
                )
                filled_area = sum(area.get(d, 0.0) for d in filled)
                if abs(filled_area / ref - 1.0) < abs(model / ref - 1.0):
                    members, model = filled, filled_area
                    source, n_syn = 'graph+nldi', len(syn)
                    synthetic.extend(syn)
        members_all |= members
        ratio = model / ref if ref > 0 else np.nan
        rows.append(
            {
                'STAID': staid,
                'divide_id': outlet,
                'REF_SQKM': ref,
                'MODEL_SQKM': model,
                'AREA_RATIO': ratio,
                'AREA_OK': area_ok(ratio, tol),
                'UPSTREAM_SOURCE': source,
                'N_SYNTHETIC': n_syn,
            },
        )

    report = pd.DataFrame(rows)
    edges = [
        (_cat_to_int(up), _cat_to_int(dn))
        for dn, ups in graph.items()
        if dn in members_all
        for up in ups
        if up in members_all
    ]
    syn_edges = [(_cat_to_int(u), _cat_to_int(d)) for u, d in synthetic]
    edges += syn_edges
    nodes = {_cat_to_int(d) for d in members_all}
    log.info(
        'Gage networks: %d nodes, %d edges (%d synthetic); area OK for %d/%d '
        'gages, NLDI fill used for %d',
        len(nodes),
        len(edges),
        len(synthetic),
        int(report['AREA_OK'].sum()),
        len(report),
        int((report['UPSTREAM_SOURCE'] == 'graph+nldi').sum()),
    )
    return nodes, edges, syn_edges, report


def resolve_hydrolocation_gages(conn: sqlite3.Connection) -> pd.DataFrame:
    """All USGS-gage hydrolocations in the hydrofabric, joined to their divide.

    Joins directly on the exact waterbody a hydrolocation references
    (`flowpaths.id = hydrolocations.id`). Previously this instead joined on
    `divides.divide_id = hydrolocations.nex_id` (comparing a 'cat-X' string
    to a 'nex-X' string -- never matches) unioned with a numeric heuristic
    assuming a gage's waterbody id equals its containing catchment's id
    (`'wb' || cat_number == hydrolocation.id`); that heuristic breaks
    whenever the hydrolocation's waterbody belongs to a numerically
    different catchment (e.g. a confluence), which happened for 16/152 gages
    in one study region. This direct join fixes 14 of those 16 and
    reproduces the same divide for every gage the old heuristic did get
    right. A waterbody can carry >1 flowpath row in rare cases; any gage
    with an ambiguous (>1 distinct divide) match is dropped rather than
    guessed, so it's up to the caller to supply a fallback for those (and
    for the remaining 2/16 with no `hydrolocations` row at all).

    Returns
    -------
    DataFrame
        columns: STAID, cat_id (divide, 'cat-XXXXX' string). One row per
        unambiguously-resolved gage.
    """
    rows = conn.execute(
        """
        SELECT h.hl_link AS STAID, f.divide_id AS cat_id
        FROM hydrolocations h
        JOIN flowpaths f ON f.id = h.id
        WHERE h.hl_reference IN ('gages', 'usgs-gage')
        """,
    ).fetchall()
    df = pd.DataFrame(rows, columns=['STAID', 'cat_id'])
    ambiguous = df.groupby('STAID')['cat_id'].nunique()
    df = df[~df['STAID'].isin(ambiguous[ambiguous > 1].index)]
    return df.drop_duplicates('STAID').reset_index(drop=True)


def resolve_seed_divides(
    hl_gages: pd.DataFrame,
    seed_gages: pd.DataFrame,
    staid_col: str,
    cat_col: str,
    tot_area: dict[str, float] | None = None,
    ref_areas: dict[str, float] | None = None,
) -> pd.DataFrame:
    """Correct each seed gage's divide: hydrolocations when available, else its spatial snap.

    Must run *before* `build_full_upstream_network`: seeding the upstream
    walk from an imprecise spatial-snap divide can leave the hydrolocation's
    actual (correct) catchment just outside the reachable subgraph, so
    fixing only the final gage->divide lookup isn't enough on its own.

    Parameters
    ----------
    hl_gages
        Output of `resolve_hydrolocation_gages`.
    seed_gages
        Fallback gage->divide mapping (nearest-flowpath spatial snap from
        engine/geo/_gage_to_cat.py), one row per unique gage, columns
        [staid_col, cat_col] (see `load_seed_gages_from_csv`).
    staid_col
        Name of the gage STAID column in `seed_gages`.
    cat_col
        Name of the snapped divide-ID column in `seed_gages`; overwritten
        in the returned frame with the resolved divide.
    tot_area
        Optional divide_id -> tot_drainage_areasqkm. With 'ref_areas', a
        gage keeps whichever of its hydrolocation and CSV divides has the
        drainage area closer to its reference area (hydrolocations can be
        wrong too, e.g. on the side channel at a confluence).
    ref_areas
        Optional reference drainage area (km2) by zero-padded STAID.

    Returns
    -------
    DataFrame
        Same columns as `seed_gages`, one row per gage, divide corrected.
    """
    fallback = seed_gages.rename(columns={staid_col: 'STAID', cat_col: 'cat_id'})[
        ['STAID', 'cat_id']
    ]
    combined = pd.concat(
        [hl_gages[hl_gages['STAID'].isin(fallback['STAID'])], fallback],
        ignore_index=True,
    )
    if tot_area is not None and ref_areas is not None:
        ref = combined['STAID'].map(ref_areas)
        err = np.abs(np.log(combined['cat_id'].map(tot_area) / ref))
        # Rows without a usable area keep the old preference order.
        combined['_err'] = err.fillna(np.inf)
        combined['_order'] = np.arange(len(combined))
        combined = combined.sort_values(['STAID', '_err', '_order'])
        combined = combined.drop(columns=['_err', '_order'])
    combined = combined.drop_duplicates('STAID', keep='first')
    return combined.rename(columns={'STAID': staid_col, 'cat_id': cat_col})


def find_gages_in_region(
    conn: sqlite3.Connection,
    node_ids: set[int],
    hl_gages: pd.DataFrame,
    seed_gages: pd.DataFrame,
    staid_col: str,
    cat_col: str,
) -> pd.DataFrame:
    """Return every USGS gage (hydrofabric-wide) whose divide is in node_ids.

    `seed_gages` (already resolved by `resolve_seed_divides`) take precedence
    over `hydrolocations` rows, so our own event/study gages are always
    present and keep the divide their upstream network was built from, even
    when they have no `hydrolocations` row (see
    `resolve_hydrolocation_gages`) or that row points at a different divide.

    Parameters
    ----------
    conn
        Open SQLite connection to the hydrofabric GeoPackage.
    node_ids
        Integer divide IDs in the study subgraph.
    hl_gages
        Output of `resolve_hydrolocation_gages`.
    seed_gages
        Output of `resolve_seed_divides` (empty if seeding was by explicit
        --divide-ids rather than a gage CSV).
    staid_col
        Name of the gage STAID column in `seed_gages`.
    cat_col
        Name of the divide-ID column in `seed_gages`.

    Returns
    -------
    DataFrame
        columns: STAID, divide_id (int), DRAIN_SQKM.
    """
    fallback = seed_gages.rename(columns={staid_col: 'STAID', cat_col: 'cat_id'})[
        ['STAID', 'cat_id']
    ]
    combined = pd.concat([fallback, hl_gages], ignore_index=True).drop_duplicates(
        'STAID',
        keep='first',
    )

    combined['divide_id'] = combined['cat_id'].map(_cat_to_int)
    combined = combined[combined['divide_id'].isin(node_ids)].reset_index(drop=True)

    area_map = dict(
        conn.execute('SELECT divide_id, tot_drainage_areasqkm FROM divides').fetchall(),
    )
    combined['DRAIN_SQKM'] = combined['cat_id'].map(area_map)

    combined = combined[['STAID', 'divide_id', 'DRAIN_SQKM']]
    log.info('Found %d USGS gages in study region', len(combined))
    return combined


def build_topology_json(
    nodes: set[int],
    edges: list[tuple[int, int]],
    gages_df: pd.DataFrame,
) -> dict:
    """Assemble the topology dict expected by dMG (generic_deltamodel).

    Parameters
    ----------
    nodes
        Set of integer divide IDs in the subgraph.
    edges
        List of (upstream_int, downstream_int) tuples representing flow
        direction.
    gages_df
        DataFrame of USGS gages in the region, with columns STAID and divide_id

    Returns
    -------
    dict
        dict with keys 'nodes', 'edges', and 'gage_hf' for JSON serialization.
    """
    gage_hf = {
        str(row['STAID']).zfill(8): int(row['divide_id'])
        for _, row in gages_df.iterrows()
    }
    return {
        'nodes': sorted(nodes),
        'edges': [[int(u), int(d)] for u, d in edges],
        'gage_hf': gage_hf,
    }


def parse_args():
    """Parse command-line overrides for the CONFIG block above."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    src = parser.add_mutually_exclusive_group()
    src.add_argument(
        '--csv',
        type=Path,
        default=EVENTS_CSV,
        help='CSV file containing a column of divide IDs (default: %(default)s)',
    )
    src.add_argument(
        '--divide-ids',
        nargs='+',
        default=DIVIDE_IDS,
        metavar='cat-XXXXX',
        help='Explicit list of seed divide IDs (default: CSV_PATH/CSV_COLUMN)',
    )
    parser.add_argument(
        '--csv-column',
        default=GAGE_CAT_COL,
        help="Column in --csv holding divide IDs (default: %(default)s)",
    )
    parser.add_argument(
        '--gpkg',
        type=Path,
        default=HYDROFABRIC_GPKG,
        help='Path to conus_nextgen.gpkg (default: config.yaml hydrofabric_gpkg)',
    )
    parser.add_argument(
        '--output-dir',
        type=Path,
        default=OUTPUT_DIR,
        help='Output directory (default: %(default)s)',
    )
    parser.add_argument(
        '--upstream',
        action='store_true',
        default=UPSTREAM,
        help='Expand to full upstream network (default: on)',
    )
    parser.add_argument(
        '--ref-area-csv',
        type=Path,
        default=REF_AREA_CSV,
        help='Reference drainage areas, STAID + DRAIN_SQKM (default: %(default)s)',
    )
    parser.add_argument(
        '--area-tol',
        type=float,
        default=AREA_TOLERANCE,
        help='Relative drainage-area tolerance (default: %(default)s)',
    )
    parser.add_argument(
        '--nldi-basin-dir',
        type=Path,
        default=NLDI_BASIN_DIR,
        help='Directory of <STAID>.json NLDI basins (default: %(default)s)',
    )
    parser.add_argument(
        '--min-basin-overlap',
        type=float,
        default=MIN_BASIN_OVERLAP,
        help='Min divide area fraction inside an NLDI basin (default: %(default)s)',
    )
    parser.add_argument(
        '--no-upstream',
        dest='upstream',
        action='store_false',
        help='Only keep seed divide IDs, no upstream expansion',
    )
    return parser.parse_args()


def extract_hf():
    """Run the Hydrofabric extraction."""
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    args = parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(args.gpkg)
    hl_gages = resolve_hydrolocation_gages(conn)

    # collect seed divide ids (+ gage->divide mapping, when sourced from a CSV)
    if args.divide_ids:
        seed_ids = args.divide_ids
        seed_gages = pd.DataFrame(columns=[GAGE_STAID_COL, args.csv_column])
    else:
        seed_gages = load_seed_gages_from_csv(
            args.csv,
            GAGE_STAID_COL,
            args.csv_column,
        )
        # Correct divides *before* seeding the upstream walk -- seeding from
        # an imprecise spatial snap can leave a gage's true (hydrolocation)
        # catchment just outside the reachable subgraph.
        ref_areas = load_ref_areas(args.ref_area_csv)
        tot_area = dict(
            conn.execute(
                'SELECT divide_id, tot_drainage_areasqkm FROM divides',
            ).fetchall(),
        )
        seed_gages = resolve_seed_divides(
            hl_gages,
            seed_gages,
            GAGE_STAID_COL,
            args.csv_column,
            tot_area=tot_area,
            ref_areas=ref_areas,
        )
        seed_ids = sorted(seed_gages[args.csv_column].unique())

    log.info('Seed divide IDs: %d', len(seed_ids))

    # build network subgraph
    area_report, syn_edges = None, []
    if args.upstream and not args.divide_ids:
        nodes, edges, syn_edges, area_report = build_gauge_networks(
            str(args.gpkg),
            seed_gages,
            GAGE_STAID_COL,
            args.csv_column,
            ref_areas,
            args.area_tol,
            args.nldi_basin_dir,
            args.min_basin_overlap,
        )
    elif args.upstream:
        nodes, edges = build_full_upstream_network(str(args.gpkg), seed_ids)
    else:
        nodes = {_cat_to_int(d) for d in seed_ids}
        edges = []

    # find gages
    gages_df = find_gages_in_region(
        conn,
        nodes,
        hl_gages,
        seed_gages,
        GAGE_STAID_COL,
        args.csv_column,
    )

    # extract divide geometries
    log.info('Extracting divide geometries ...')
    gpkg_path = str(args.gpkg)
    cat_ids = [_int_to_cat(n) for n in sorted(nodes)]
    try:
        gdf = gpd.read_file(
            gpkg_path,
            layer='divides',
            where=f"divide_id IN ({','.join(repr(c) for c in cat_ids)})",
        )
    except RuntimeError:
        log.warning('WHERE clause failed, falling back to full read + filter')
        gdf = gpd.read_file(gpkg_path, layer='divides')
        gdf = gdf[gdf['divide_id'].isin(set(cat_ids))].reset_index(drop=True)

    conn.close()

    # write outputs
    divides_path = args.output_dir / 'divides.gpkg'
    gdf.to_file(divides_path, driver='GPKG')
    log.info('Wrote %s (%d features)', divides_path, len(gdf))

    topo_path = args.output_dir / 'topology.json'
    topo = build_topology_json(nodes, edges, gages_df)
    if syn_edges:
        # Also listed in 'edges'; kept separately so they can be told apart.
        topo['synthetic_edges'] = [[int(u), int(d)] for u, d in syn_edges]
    with open(topo_path, 'w') as f:
        json.dump(topo, f)
    log.info(
        'Wrote %s (%d nodes, %d edges, %d gages)',
        topo_path,
        len(topo['nodes']),
        len(topo['edges']),
        len(topo['gage_hf']),
    )

    if area_report is not None:
        gages_df = gages_df.merge(
            area_report.drop(columns=['divide_id']),
            on='STAID',
            how='left',
        )
        bad = sorted(area_report.loc[~area_report['AREA_OK'], 'STAID'])
        excl_path = args.output_dir / 'excluded_gauges.json'
        with open(excl_path, 'w') as f:
            json.dump(
                {
                    'description': (
                        f"Seed gages whose modeled upstream area is not within "
                        f"{100 * args.area_tol:.0f}% of the reference area"
                    ),
                    'excluded_gauges_area': bad,
                },
                f,
                indent=2,
            )
        log.info('Wrote %s (%d gages outside area tolerance)', excl_path, len(bad))

    gauges_path = args.output_dir / 'gauges.csv'
    gages_df.to_csv(gauges_path, index=False)
    log.info('Wrote %s', gauges_path)

    log.info('Done.')


if __name__ == '__main__':
    extract_hf()
