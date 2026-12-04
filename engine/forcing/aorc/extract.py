"""Extract hourly AORC (Analysis Of Record for Calibration) forcing for a set
of flash flood events.

Outputs:
    - Sub-hourly forcing NetCDF for all events (window centered on each
      event's centroid or peak flow time); 15-min by default, set with
      --timestep-min (10, 15, 30, 60)
    - 1-hr resolution forcing NetCDF for all events (antecedent days
      preceding the sub-hourly window)

Edit the CONFIG block at the top of this file to set all options, or
override per-invocation via CLI flags (see below).

@drworm
"""

import argparse
import logging
import shutil
from pathlib import Path

import pandas as pd

from runoff.mrms import (
    build_manifest,
    load_gauge_divide_map,
    load_hydrofabric,
    load_topology_links,
)
from runoff.aorc import (
    build_weighted_crosswalk,
    build_shards,
    extract_all,
    merge_hr_parts,
    merge_15min_parts,
)
from runoff import CACHE_DIR as _DEFAULT_CACHE_DIR, EVENTS_CSV as _DEFAULT_EVENTS_CSV

log = logging.getLogger('aorc-extract')


# CONFIG -------------------------- #
# Flash flood event registry.
#   None = default path set in runoff config.
EVENTS_CSV = None
#   None = all events in EVENTS_CSV; else e.g. [1266, 4703]
EVENT_IDS = None

# VPUs to process in this runtime.
#   None = every VPU in EVENTS_CSV; else e.g. ['01', '03N']
#   Merge with forcing/mrms/merge.py
VPU_SUBSET = None

# Where to cache per-VPU AORC windows, weights, and NetCDF shards.
#   None = default path set in runoff config.
CACHE_DIR = None

# dMG topology.json (see engine/geo/extract_hf.py), used for each gauge's
# corrected seed catchment instead of events.csv's own gage_cat-id (a
# nearest-flowpath spatial snap that can pick the wrong catchment at a
# confluence -- see runoff.mrms.load_gauge_divide_map's docstring).
#   None = CACHE_DIR.parent / 'topology.json' (extract_hf.py's OUTPUT_DIR default).
TOPOLOGY_JSON = None

# More workers == faster. Make sure you have enough CPUs (=workers) and RAM.
MAX_WORKERS = 32

# Total width of each event's forcing window (days), centered on event.
#    Must match WINDOW_DAYS used for MRMS run.
WINDOW_DAYS = 6.0

# Event window centroid method.
#   'midpoint' -- center between begin and end times.
#   'peak' (Recommended) -- window centered on the event's reported peak time.
CENTROID = 'peak'

# Hourly warmup window (days) preceding each event's WINDOW_DAYS window.
ANTECEDENT_DAYS = 30.0

# Sub-hourly output timestep in minutes (10, 15, 30 or 60). AORC is hourly at
#   source and is disaggregated to this step. Must match the MRMS run and
#   merge_15min.py. 15 = original behavior.
TIMESTEP_MIN = 15

# Caching
#   True -- ignore cached per-VPU windows/weights/shards and rebuild.
#   Needed after any change to WINDOW_DAYS/CENTROID/ANTECEDENT_DAYS.
FRESH_START = False
# -------------------------- #


EVENTS_CSV = EVENTS_CSV or _DEFAULT_EVENTS_CSV
CACHE_DIR = CACHE_DIR or _DEFAULT_CACHE_DIR
TOPOLOGY_JSON = TOPOLOGY_JSON or (CACHE_DIR.parent / 'topology.json')

# Output NetCDF paths for 1) merged hourly and 2) 15-min AORC forcing.
OUT_HR_NC = CACHE_DIR.parent / 'aorc_hr.nc'
OUT_15MIN_NC = CACHE_DIR.parent / 'aorc_15min.nc'


def parse_args():
    """Parse command-line overrides for the CONFIG block above."""
    p = argparse.ArgumentParser(description='AORC forcing extraction pipeline')
    p.add_argument('--events-csv', type=Path, default=EVENTS_CSV)
    p.add_argument(
        '--vpu-subset',
        default=None,
        help="Comma-separated VPU codes, e.g. '03N,02'. Unset -> every VPU "
        'present in --events-csv (the VPU_SUBSET default).',
    )
    p.add_argument('--cache-dir', type=Path, default=CACHE_DIR)
    p.add_argument('--topology-json', type=Path, default=TOPOLOGY_JSON)
    p.add_argument('--out-hr-nc', type=Path, default=OUT_HR_NC)
    p.add_argument('--out-15min-nc', type=Path, default=OUT_15MIN_NC)
    p.add_argument('--max-workers', type=int, default=MAX_WORKERS)
    p.add_argument('--window-days', type=float, default=WINDOW_DAYS)
    p.add_argument('--centroid', choices=['midpoint', 'peak'], default=CENTROID)
    p.add_argument('--antecedent-days', type=float, default=ANTECEDENT_DAYS)
    p.add_argument('--fresh-start', action='store_true', default=FRESH_START)
    p.add_argument(
        '--timestep-min',
        type=int,
        default=TIMESTEP_MIN,
        choices=[10, 15, 30, 60],
        help="sub-hourly output step in minutes; sets the default sub-hourly "
        "output name (default: %(default)s)",
    )
    return p.parse_args()


def aorc_extract():
    """Run the AORC forcing extraction pipeline."""
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    args = parse_args()
    event_path = args.events_csv
    vpu_subset = args.vpu_subset.split(',') if args.vpu_subset else None
    cache_dir = args.cache_dir
    topology_json = args.topology_json
    out_hr_nc = args.out_hr_nc
    out_15min_nc = args.out_15min_nc
    max_workers = args.max_workers
    window_days = args.window_days
    centroid = args.centroid
    antecedent_days = args.antecedent_days
    fresh_start = args.fresh_start
    timestep_min = args.timestep_min
    if timestep_min != 15 and out_15min_nc == OUT_15MIN_NC:
        out_15min_nc = OUT_15MIN_NC.with_name(f'aorc_{timestep_min}min.nc')

    catchments_master, *_ = load_hydrofabric(cache_dir)
    log.info('hydrofabric: %d catchments', len(catchments_master))

    gauge_divide_map = load_gauge_divide_map(topology_json)
    extra_links = load_topology_links(topology_json)
    log.info(
        '%d gauge->divide corrections loaded from %s',
        len(gauge_divide_map),
        topology_json,
    )

    events = pd.read_csv(event_path, dtype={'STAID': str})
    if EVENT_IDS is not None:
        events = events[events['event_id'].isin(EVENT_IDS)]

    seed_cat = (
        events['STAID']
        .astype(str)
        .str.zfill(8)
        .map(gauge_divide_map)
        .fillna(events['gage_cat-id'])
    )
    cat_vpu = catchments_master.set_index('divide_id')['vpuid']
    events = events.assign(vpuid=seed_cat.map(cat_vpu))
    vpus = sorted(events['vpuid'].dropna().unique())
    if vpu_subset is not None:
        vpus = [v for v in vpus if v in vpu_subset]
    log.info('events: %d across %d VPU(s): %s', len(events), len(vpus), vpus)
    log.info(
        "window: %s day(s) centered on '%s', %sd antecedent",
        window_days,
        centroid,
        antecedent_days,
    )

    # Sub-hourly steps in a window_days-wide window, + a small buffer for the
    # outward hour-grid rounding in build_manifest.
    max_15min_steps = int(round(window_days * 24 * 60 / timestep_min)) + 1
    log.info('sub-hourly step: %d min -> %s', timestep_min, out_15min_nc.name)

    hr_parts, min15_parts = [], []
    for vpu in vpus:
        log.info('=== VPU %s ===', vpu)
        vpu_events = events[events['vpuid'] == vpu]
        vpu_dir = cache_dir / 'aorc_runs' / vpu

        if fresh_start:
            f_weights = cache_dir / f'aorc_weights_{vpu}.pkl'
            f_manifest = cache_dir / f'manifest_out_{vpu}.parquet'
            f_windows = cache_dir / f'event_catchment_windows_{vpu}.parquet'
            for f in (f_weights, f_manifest, f_windows):
                f.unlink(missing_ok=True)
            if vpu_dir.exists():
                shutil.rmtree(vpu_dir)
            log.info('FRESH_START: cleared manifest/weight cache and %s', vpu_dir)

        hr_part = vpu_dir / 'aorc_hr_part.nc'
        min15_part = vpu_dir / f'aorc_{timestep_min}min_part.nc'
        if not fresh_start and hr_part.exists() and min15_part.exists():
            log.info(
                '%s and %s already exist -- skipping manifest/weights/shards/extract '
                'for VPU %s (use --fresh-start to force a rebuild).',
                hr_part,
                min15_part,
                vpu,
            )
            hr_parts.append(hr_part)
            min15_parts.append(min15_part)
            continue

        manifest, event_catchment_windows = build_manifest(
            vpu_events,
            cache_dir,
            tag=vpu,
            window_days=window_days,
            centroid=centroid,
            gauge_divide_map=gauge_divide_map,
            extra_links=extra_links,
        )
        log.info('manifest: %d events resolved to upstream catchments', len(manifest))

        # build_manifest's own 'seed_divide_id' column already reflects the
        # gauge_divide_map correction (falls back to gage_cat-id per-event
        # for gauges not in the map); use it directly instead of a separate
        # zip against vpu_events['gage_cat-id'].
        divide_id_of = dict(
            zip(manifest['storm_index'], manifest['seed_divide_id']),
        )

        divide_ids = event_catchment_windows['divide_id'].unique()
        weight_idx = build_weighted_crosswalk(
            divide_ids,
            catchments_master,
            cache_dir,
            tag=vpu,
            max_workers=max_workers,
        )
        log.info('weighted crosswalk: %d catchments', len(weight_idx['station_ids']))

        build_shards(manifest, weight_idx, vpu_dir, antecedent_days=antecedent_days)

        extract_all(
            manifest,
            event_catchment_windows,
            weight_idx,
            vpu_dir / 'shards',
            hr_part,
            min15_part,
            divide_id_of,
            antecedent_days=antecedent_days,
            max_15min_steps=max_15min_steps,
            timestep_min=timestep_min,
        )
        hr_parts.append(hr_part)
        min15_parts.append(min15_part)

    if vpu_subset is None:
        merge_hr_parts(hr_parts, out_hr_nc)
        merge_15min_parts(min15_parts, out_15min_nc, timestep_min=timestep_min)
    else:
        log.info('VPU subset %s done -> %s', vpu_subset, hr_parts + min15_parts)
        log.info(
            'Run other VPU subsets separately, then merge remaining parts together.',
        )


if __name__ == '__main__':
    aorc_extract()
