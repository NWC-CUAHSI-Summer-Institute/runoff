r"""Build a clean flash flood training set from an existing extraction.

Selects one window per independent flood peak and drops gauges and windows
that a differentiable model cannot fit, without re-extracting any forcing:

1. Gauges: drop those whose modeled upstream area (topology reachability) is
   not within AREA_TOLERANCE of the reference (GAGES-II) area, and ephemeral
   gauges whose record is more than MAX_ZERO_FRAC zero flow.
2. Observed flow: rebuilt from DISCHARGE_CSV with negative values, the
   -999999 sentinel, and (if the CSV has a 'qualifiers' column) values with a
   bad qualifier masked (see runoff.usgs.mask_discharge).
3. Events: independent peaks only (declustered over the full event table),
   enough observations in the scored window, the labelled peak is the max of
   the scored window, rain before the peak, a scored-window basin-mean air
   temperature of at least MIN_MEAN_TEMP_C (no snow or frozen-ground
   windows), then the PEAKS_PER_YEAR largest per gauge and water year.
4. Outputs, all keyed and ordered by the same event_id list:
   forcing_15min.nc, aorc_hr.nc (warmup aligned by event_id), streamflow.nc,
   events.csv, gauges_check.csv, and cleanse_report.json.

Windows are centered on each event's peak (CENTROID = 'peak' in the forcing
extractors), so the peak already sits at a fixed point after the warmup.

Edit the CONFIG block at the top of this file to set all options, or
override per-invocation via CLI flags (see below).

@drworm
"""

import argparse
import json
import logging
from pathlib import Path

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd

from runoff import EVENTS_CSV as _DEFAULT_EVENTS_CSV, GAGES_CSV as _DEFAULT_GAGES_CSV
from runoff.basins import AREA_TOL, load_ref_areas
from runoff.cleanse import (
    STEP,
    event_traces,
    gauge_area_check,
    load_discharge_grid,
    own_gauge_traces,
    rain_before_peak,
    select_events,
    window_mean_temp,
)
from runoff.ragged import load_str_var, subset_events
from runoff.usgs import BAD_QUALIFIERS

log = logging.getLogger('events-cleanse')


# CONFIG -------------------------- #
# Static inputs of the source dataset (events.csv, topology.json,
#   divides.gpkg, usgs_discharge.csv). None = events_csv's directory.
STATIC_DIR = None

# Event-indexed NetCDFs of the source dataset (forcing_15min.nc, aorc_hr.nc).
#   None = STATIC_DIR.
NC_DIR = None

# Long-format USGS discharge CSV the observed windows are rebuilt from. One
#   with a 'qualifiers' column (engine/streamflow/usgs/extract.py) also gets
#   qualifier masking. None = STATIC_DIR / 'usgs_discharge.csv'.
DISCHARGE_CSV = None

# Reference drainage areas (STAID, DRAIN_SQKM). None = gages_csv in config.yaml.
REF_AREA_CSV = None

# Output directory for the cleaned dataset.
#   None = STATIC_DIR.parent / (STATIC_DIR.name + '-clean').
OUTPUT_DIR = None

# Gauge checks.
AREA_TOLERANCE = AREA_TOL
MAX_ZERO_FRAC = 0.5
# Extra gauges to drop, e.g. ['02097314'].
EXCLUDE_GAUGES: list[str] = []

# NWIS qualifier codes to mask.
QUALIFIERS_TO_MASK = list(BAD_QUALIFIERS)

# Event checks.
#   Steps the model trims before scoring (dMG train_warmup).
WARMUP_STEPS = 96
MIN_PEAK_SEPARATION_H = 72.0
PEAKS_PER_YEAR = 10
#   Share of scored steps with an observation.
MIN_OBS_FRAC = 0.9
#   How far (steps) the scored-window max may sit from the labelled peak.
PEAK_TOL_STEPS = 4
#   Basin-mean rain (mm) in the RAIN_LOOKBACK_H hours up to the peak.
MIN_RAIN_BEFORE_PEAK_MM = 5.0
RAIN_LOOKBACK_H = 48.0
#   Basin-mean air temperature (deg C) over the scored window. Windows below
#   it are dropped as snow/frozen-ground events. None = keep all (the value
#   is still written to events.csv as mean_temp_c).
MIN_MEAN_TEMP_C = 0.0

# zlib level for the output NetCDFs; 0 = uncompressed (fastest to load).
COMPLEVEL = 0
# -------------------------- #

STATIC_DIR = STATIC_DIR or _DEFAULT_EVENTS_CSV.parent


def parse_args():
    """Parse command-line overrides for the CONFIG block above."""
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument('--static-dir', type=Path, default=STATIC_DIR)
    p.add_argument('--nc-dir', type=Path, default=NC_DIR)
    p.add_argument('--discharge-csv', type=Path, default=DISCHARGE_CSV)
    p.add_argument('--ref-area-csv', type=Path, default=REF_AREA_CSV)
    p.add_argument('--output-dir', type=Path, default=OUTPUT_DIR)
    p.add_argument('--area-tol', type=float, default=AREA_TOLERANCE)
    p.add_argument('--max-zero-frac', type=float, default=MAX_ZERO_FRAC)
    p.add_argument('--exclude-gauges', nargs='*', default=EXCLUDE_GAUGES)
    p.add_argument('--mask-qualifiers', nargs='*', default=QUALIFIERS_TO_MASK)
    p.add_argument('--warmup-steps', type=int, default=WARMUP_STEPS)
    p.add_argument(
        '--min-peak-separation-h',
        type=float,
        default=MIN_PEAK_SEPARATION_H,
    )
    p.add_argument('--peaks-per-year', type=int, default=PEAKS_PER_YEAR)
    p.add_argument('--min-obs-frac', type=float, default=MIN_OBS_FRAC)
    p.add_argument('--peak-tol-steps', type=int, default=PEAK_TOL_STEPS)
    p.add_argument(
        '--min-rain-before-peak-mm',
        type=float,
        default=MIN_RAIN_BEFORE_PEAK_MM,
    )
    p.add_argument('--rain-lookback-h', type=float, default=RAIN_LOOKBACK_H)
    p.add_argument(
        '--min-mean-temp-c',
        type=float,
        default=MIN_MEAN_TEMP_C,
        help="drop windows whose scored-window basin-mean T is below this "
        "(deg C); pass --keep-frozen to disable",
    )
    p.add_argument(
        '--keep-frozen',
        action='store_true',
        help="keep windows regardless of temperature",
    )
    p.add_argument('--complevel', type=int, default=COMPLEVEL)
    args = p.parse_args()
    args.nc_dir = args.nc_dir or args.static_dir
    args.ref_area_csv = args.ref_area_csv or _DEFAULT_GAGES_CSV
    if args.keep_frozen:
        args.min_mean_temp_c = None
    args.discharge_csv = args.discharge_csv or (args.static_dir / 'usgs_discharge.csv')
    args.output_dir = args.output_dir or args.static_dir.parent / (
        args.static_dir.name + '-clean'
    )
    return args


def _read_forcing_meta(forcing_nc: Path) -> tuple[pd.DataFrame, int]:
    """Event table of a forcing NetCDF: position, event_id, STAID, window, n_steps."""
    with netCDF4.Dataset(forcing_nc) as ds:
        ts = ds['ts_start']
        start = netCDF4.num2date(
            ts[:],
            ts.units,
            only_use_cftime_datetimes=False,
            only_use_python_datetimes=True,
        )
        meta = pd.DataFrame(
            {
                'position': np.arange(ds.dimensions['event'].size),
                'event_id': load_str_var(ds, 'event_id'),
                'STAID': load_str_var(ds, 'event_gage_id'),
                'ts_start': pd.to_datetime(list(start), utc=True),
                'n_steps': np.asarray(ds['n_steps'][:]),
            },
        )
        max_steps = ds.dimensions['time_step'].size
    meta['STAID'] = meta['STAID'].str.zfill(8)
    return meta, max_steps


def _write_streamflow(
    path: Path,
    kept: pd.DataFrame,
    flow: np.ndarray,
    gauge_cols: list[str],
    complevel: int,
) -> None:
    """Write the dense (event, time_step, gauge) streamflow NetCDF (to_events.py layout)."""
    n_ev, n_t, n_g = flow.shape
    epoch = pd.Timestamp('1970-01-01', tz='UTC')
    ts_start = ((kept['ts_start'] - epoch) / pd.Timedelta(minutes=1)).to_numpy()
    with netCDF4.Dataset(path, 'w', format='NETCDF4') as nc:
        nc.createDimension('event', n_ev)
        nc.createDimension('time_step', n_t)
        nc.createDimension('gauge', n_g)
        v = nc.createVariable('event_id', str, ('event',))
        v.long_name = "event ID (matches forcing_15min.nc)"
        v[:] = kept['event_id'].to_numpy(dtype=object)
        for name, vals, desc in (
            ('ts_start', ts_start, 'start'),
            ('ts_end', ts_start + (n_t - 1) * 15.0, 'end'),
        ):
            v = nc.createVariable(name, 'f8', ('event',))
            v.units = "minutes since 1970-01-01T00:00:00+00:00"
            v.long_name = f"{desc} of the 15-min event window"
            v[:] = vals
        v = nc.createVariable('gauge_id', str, ('gauge',))
        v.long_name = "zero-padded 8-digit USGS STAID"
        v[:] = np.array(gauge_cols, dtype=object)
        kwargs = {}
        if complevel > 0:
            kwargs = {
                'zlib': True,
                'complevel': complevel,
                'chunksizes': (min(n_ev, 16), n_t, min(n_g, 64)),
            }
        v = nc.createVariable(
            'streamflow',
            'f4',
            ('event', 'time_step', 'gauge'),
            fill_value=np.nan,
            **kwargs,
        )
        v.units = 'cfs'
        v.long_name = "USGS discharge (negative, sentinel, bad-qualifier values masked)"
        v[:] = flow


def cleanse() -> None:
    """Run the event cleansing pipeline."""
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    args = parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    forcing_nc = args.nc_dir / 'forcing_15min.nc'
    hr_nc = args.nc_dir / 'aorc_hr.nc'

    # Candidate windows ----------------------------------
    meta, max_steps = _read_forcing_meta(forcing_nc)
    with netCDF4.Dataset(hr_nc) as ds:
        hr_ids = set(load_str_var(ds, 'event_id'))
    report = {'windows': len(meta)}

    events = pd.read_csv(
        args.static_dir / 'events.csv',
        usecols=['event_id', 'STAID', 'peak_time', 'peak_flow_cfs'],
        dtype={'event_id': str, 'STAID': str},
    )
    events['STAID'] = events['STAID'].str.zfill(8)
    meta = meta.merge(
        events.drop(columns='STAID'),
        on='event_id',
        how='inner',
        validate='one_to_one',
    )
    meta['peak_step'] = (
        ((pd.to_datetime(meta['peak_time'], utc=True) - meta['ts_start']) / STEP)
        .round()
        .astype(int)
    )
    full = (meta['n_steps'] == max_steps) & meta['event_id'].isin(hr_ids)
    meta = meta[full].reset_index(drop=True)
    report['full_length_with_hourly'] = len(meta)

    # Gauge checks ---------------------------------------
    gauges = sorted(meta['STAID'].unique())
    ref_areas = load_ref_areas(args.ref_area_csv)
    gcheck = gauge_area_check(
        args.static_dir / 'topology.json',
        args.static_dir / 'divides.gpkg',
        ref_areas,
        gauges,
        args.area_tol,
    )
    t0, grid, qstats = load_discharge_grid(
        args.discharge_csv,
        gauges,
        args.mask_qualifiers,
    )
    gcheck = gcheck.merge(qstats, on='STAID', how='left')
    gcheck['dry'] = gcheck['zero_frac'] > args.max_zero_frac
    gcheck['manual'] = gcheck['STAID'].isin(set(args.exclude_gauges))
    gcheck['keep'] = gcheck['area_ok'] & ~gcheck['dry'] & ~gcheck['manual']
    gcheck.to_csv(out / 'gauges_check.csv', index=False)
    keep_g = set(gcheck.loc[gcheck['keep'], 'STAID'])
    log.info(
        'Gauges: %d kept of %d (area %d, dry %d, manual %d dropped)',
        len(keep_g),
        len(gauges),
        int((~gcheck['area_ok']).sum()),
        int(gcheck['dry'].sum()),
        int(gcheck['manual'].sum()),
    )
    report['gauges'] = len(gauges)
    report['gauges_kept'] = len(keep_g)
    report['gauges_dropped_area'] = sorted(gcheck.loc[~gcheck['area_ok'], 'STAID'])
    report['gauges_dropped_dry'] = sorted(gcheck.loc[gcheck['dry'], 'STAID'])
    meta = meta[meta['STAID'].isin(keep_g)].reset_index(drop=True)
    report['windows_on_kept_gauges'] = len(meta)

    # Event checks ---------------------------------------
    traces = own_gauge_traces(meta, max_steps, t0, grid)
    div = gpd.read_file(
        args.static_dir / 'divides.gpkg',
        columns=['divide_id', 'areasqkm'],
    )
    divide_area = dict(zip(div['divide_id'], div['areasqkm']))
    rain = rain_before_peak(
        forcing_nc,
        meta['position'].to_numpy(),
        meta['peak_step'].to_numpy(),
        int(round(args.rain_lookback_h * 4)),
        divide_area,
    )
    temp = window_mean_temp(
        forcing_nc,
        meta['position'].to_numpy(),
        args.warmup_steps,
        max_steps,
        divide_area,
    )
    kept, counts = select_events(
        events,
        meta,
        traces,
        rain,
        temp,
        warmup_steps=args.warmup_steps,
        min_separation_h=args.min_peak_separation_h,
        peaks_per_year=args.peaks_per_year,
        min_obs_frac=args.min_obs_frac,
        peak_tol_steps=args.peak_tol_steps,
        min_rain_mm=args.min_rain_before_peak_mm,
        min_mean_temp_c=args.min_mean_temp_c,
    )
    report['event_checks'] = counts
    kept = kept.sort_values('position').reset_index(drop=True)
    log.info('Event checks: %s', counts)

    # Outputs --------------------------------------------
    ids = kept['event_id'].tolist()
    subset_events(forcing_nc, out / 'forcing_15min.nc', ids, args.complevel)
    subset_events(hr_nc, out / 'aorc_hr.nc', ids, args.complevel)
    gauge_cols = sorted(kept['STAID'].unique())
    flow = event_traces(
        pd.DatetimeIndex(kept['ts_start']),
        max_steps,
        t0,
        grid,
        gauge_cols,
    )
    _write_streamflow(out / 'streamflow.nc', kept, flow, gauge_cols, args.complevel)
    kept.drop(columns=['position']).to_csv(out / 'events.csv', index=False)

    report.update(
        {
            'events_kept': len(kept),
            'gauges_with_events': len(gauge_cols),
            'events_per_gauge_median': float(kept.groupby('STAID').size().median()),
            'config': {
                k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()
            },
        },
    )
    with open(out / 'cleanse_report.json', 'w') as f:
        json.dump(report, f, indent=2)
    log.info('Done -> %s (%d events, %d gauges)', out, len(kept), len(gauge_cols))


if __name__ == '__main__':
    cleanse()
