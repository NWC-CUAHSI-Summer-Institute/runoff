"""Convert a USGS discharge CSV to an event-indexed NetCDF.

Writes one trace per event, at the event's own outlet gauge (event_gage_id
in the forcing file): streamflow (event, time_step) plus event_id,
event_gage_id, ts_start, ts_end (runoff.streamflow_nc). The older dense
(event, time_step, gauge) layout stored every gauge in every window (25 GB
for the HUC8 set); convert old files with compact_streamflow.py.

Values below 0 (negative flows and the NWIS -999999 sentinel) are masked to
NaN, and so are values carrying a BAD_QUALIFIERS code when the CSV has a
'qualifiers' column (see runoff.usgs.mask_discharge).

@drworm
"""

import argparse
import logging
from pathlib import Path

import netCDF4
import numpy as np
import pandas as pd

from runoff import EVENTS_CSV, _EPOCH
from runoff.streamflow_nc import write_event_streamflow
from runoff.usgs import BAD_QUALIFIERS, mask_discharge

log = logging.getLogger('usgs-to-events')


# CONFIG -------------------------- #
# Merged 15-min forcing NetCDF (from merge_15min.py); provides event windows.
FORCING_NC = EVENTS_CSV.parent / 'forcing_15min.nc'

# Long-format USGS discharge CSV (from extract.py's OUTPUT_CSV).
DISCHARGE_PATH = EVENTS_CSV.parent / 'usgs_discharge.csv'

# Output event-indexed NetCDF path.
OUTPUT_NC = EVENTS_CSV.parent / 'streamflow.nc'

# zlib compression level 1-9.
COMPLEVEL = 4

# NWIS qualifier codes to mask (used only if the CSV has a 'qualifiers'
#   column, written by extract.py since qualifier support was added).
QUALIFIERS_TO_MASK = list(BAD_QUALIFIERS)
# -------------------------- #


def _minutes_to_timestamp(minutes: float) -> pd.Timestamp:
    """Convert minutes-since-epoch float to a tz-aware UTC Timestamp."""
    return (_EPOCH + pd.Timedelta(minutes=minutes)).tz_localize('UTC')


def _load_str_var(ds: netCDF4.Dataset, name: str) -> np.ndarray:
    """Read a netCDF4 string variable as a plain numpy object array."""
    raw = ds.variables[name][:]
    if isinstance(raw, np.ma.MaskedArray):
        raw = raw.filled()
    out = np.empty(len(raw), dtype=object)
    for i, v in enumerate(raw):
        out[i] = str(v) if not isinstance(v, str) else v
    return out


def parse_args():
    """Parse command-line overrides for the CONFIG block above."""
    parser = argparse.ArgumentParser(
        description="Convert USGS discharge CSV to event-indexed NetCDF.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument(
        '--forcing',
        type=Path,
        default=FORCING_NC,
        help="Path to forcing_15min.nc, provides event windows (default: %(default)s)",
    )
    parser.add_argument(
        '--csv',
        type=Path,
        default=DISCHARGE_PATH,
        help="Path to long-format USGS discharge CSV (default: %(default)s)",
    )
    parser.add_argument(
        '--output',
        type=Path,
        default=OUTPUT_NC,
        help="Output NetCDF path (default: %(default)s)",
    )
    parser.add_argument(
        '--mask-qualifiers',
        nargs='*',
        default=QUALIFIERS_TO_MASK,
        help="NWIS qualifier codes to mask; pass none to disable "
        "(default: %(default)s)",
    )
    parser.add_argument(
        '--complevel',
        type=int,
        default=COMPLEVEL,
        help="zlib compression level 1-9 (default: %(default)s)",
    )
    return parser.parse_args()


def to_events() -> None:
    """Run the USGS discharge -> event-indexed NetCDF conversion."""
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    args = parse_args()

    nc_f = netCDF4.Dataset(args.forcing, 'r')

    event_ids = _load_str_var(nc_f, 'event_id')
    event_gauges = np.array(
        [str(g).zfill(8) for g in _load_str_var(nc_f, 'event_gage_id')],
        dtype=object,
    )
    ts_starts = np.array(nc_f.variables['ts_start'][:], dtype=np.float64)
    ts_ends = np.array(nc_f.variables['ts_end'][:], dtype=np.float64)
    n_steps_arr = np.array(nc_f.variables['n_steps'][:], dtype=np.int32)
    max_steps = nc_f.dimensions['time_step'].size
    nc_f.close()

    n_events = len(event_ids)
    log.info('Forcing NC: %d events, max_steps=%d', n_events, max_steps)

    log.info('Reading CSV: %s', args.csv)
    header = pd.read_csv(args.csv, nrows=0).columns
    usecols = ['STAID', 'datetime', 'discharge_cfs']
    if 'qualifiers' in header:
        usecols.append('qualifiers')
    df_raw = pd.read_csv(
        args.csv,
        usecols=usecols,
        parse_dates=['datetime'],
        date_format="%Y-%m-%d %H:%M:%S",
        dtype={'qualifiers': str} if 'qualifiers' in header else None,
    )
    df_raw = mask_discharge(df_raw, bad_qualifiers=args.mask_qualifiers)
    df_raw['STAID'] = df_raw['STAID'].astype(str).str.zfill(8)
    df_raw['datetime'] = df_raw['datetime'].dt.tz_localize('UTC')

    # One sorted series per gauge (mean over duplicate timestamps).
    series = {}
    for g, sub in df_raw.groupby('STAID'):
        q = sub.groupby('datetime')['discharge_cfs'].mean().sort_index()
        series[g] = (q.index, q.to_numpy(dtype=np.float32))
    log.info('CSV: %d gauges', len(series))

    streamflow = np.full((n_events, max_steps), np.nan, dtype=np.float32)
    no_gauge = 0
    for e_idx in range(n_events):
        ns = int(n_steps_arr[e_idx])
        gauge_series = series.get(event_gauges[e_idx])
        if ns <= 0:
            continue
        if gauge_series is None:
            no_gauge += 1
            continue

        t_start = _minutes_to_timestamp(ts_starts[e_idx])
        t_end = _minutes_to_timestamp(ts_ends[e_idx])
        times_15min = pd.date_range(start=t_start, end=t_end, freq='15min')
        n_window = min(ns, len(times_15min), max_steps)

        # searchsorted for bulk alignment: O(n_window * log N)
        obs_times, obs_vals = gauge_series
        match_idx = obs_times.searchsorted(times_15min[:n_window])
        valid = match_idx < len(obs_times)
        exact = valid & (
            obs_times[np.where(valid, match_idx, 0)] == times_15min[:n_window]
        )
        if exact.any():
            streamflow[e_idx, np.flatnonzero(exact)] = obs_vals[match_idx[exact]]

        if (e_idx + 1) % 1000 == 0 or e_idx == n_events - 1:
            log.info('event %d/%d', e_idx + 1, n_events)

    if no_gauge:
        log.warning('%d events have no discharge for their gauge.', no_gauge)
    write_event_streamflow(
        args.output,
        event_ids,
        event_gauges,
        ts_starts,
        ts_ends,
        streamflow,
        complevel=args.complevel,
    )
    log.info('Done -> %s', args.output)
    log.info('Shape: (%d events, %d time_steps)', n_events, max_steps)


if __name__ == '__main__':
    to_events()
