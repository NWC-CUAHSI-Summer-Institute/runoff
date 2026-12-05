"""Event-indexed observed streamflow NetCDF (one trace per event).

Each flash flood event is scored at a single outlet gauge, so the target file
stores one trace per event:

    streamflow (event, time_step)  cfs, NaN where unobserved
    event_id, event_gage_id, ts_start, ts_end (event)

with the global attribute layout = 'event'. The older 'dense' layout,
streamflow (event, time_step, gauge) with a gauge_id coordinate, held every
gauge's discharge in every event window (25 GB for 72k HUC8 events vs about
170 MB here). compact_streamflow converts a dense file.

@drworm
"""

import logging
from pathlib import Path

import netCDF4
import numpy as np

from runoff.ragged import load_str_var

log = logging.getLogger('runoff-streamflow-nc')

LAYOUT = 'event'
TIME_UNITS = 'minutes since 1970-01-01 00:00:00 UTC'


def write_event_streamflow(
    path: Path,
    event_ids,
    event_gage_ids,
    ts_start_min: np.ndarray,
    ts_end_min: np.ndarray,
    flow: np.ndarray,
    complevel: int = 4,
) -> None:
    """Write the per-event streamflow NetCDF.

    Parameters
    ----------
    path
        Output file.
    event_ids
        Event IDs, in the forcing file's order.
    event_gage_ids
        Zero-padded STAID of each event's outlet gauge.
    ts_start_min, ts_end_min
        Window start and end, minutes since 1970-01-01 UTC.
    flow
        Discharge [event, time_step] in cfs.
    complevel
        zlib level; 0 writes uncompressed.
    """
    flow = np.asarray(flow, dtype=np.float32)
    n_ev, n_t = flow.shape
    if not (len(event_ids) == len(event_gage_ids) == len(ts_start_min) == n_ev):
        raise ValueError("Event metadata and flow rows differ in length.")
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with netCDF4.Dataset(path, 'w', format='NETCDF4') as nc:
        nc.layout = LAYOUT
        nc.createDimension('event', n_ev)
        nc.createDimension('time_step', n_t)
        v = nc.createVariable('event_id', str, ('event',))
        v.long_name = "event ID (matches forcing_15min.nc)"
        v[:] = np.asarray(event_ids, dtype=object)
        v = nc.createVariable('event_gage_id', str, ('event',))
        v.long_name = "zero-padded 8-digit USGS STAID of the event's outlet gauge"
        v[:] = np.asarray([str(g).zfill(8) for g in event_gage_ids], dtype=object)
        for name, vals, desc in (
            ('ts_start', ts_start_min, 'start'),
            ('ts_end', ts_end_min, 'end'),
        ):
            v = nc.createVariable(name, 'f8', ('event',))
            v.units = TIME_UNITS
            v.long_name = f"{desc} of the 15-min event window"
            v[:] = np.asarray(vals, dtype=np.float64)
        kwargs = {}
        if complevel > 0:
            kwargs = {
                'zlib': True,
                'complevel': complevel,
                'chunksizes': (min(n_ev, 256), n_t),
            }
        v = nc.createVariable(
            'streamflow',
            'f4',
            ('event', 'time_step'),
            fill_value=np.nan,
            **kwargs,
        )
        v.units = 'cfs'
        v.long_name = "USGS discharge at the event's outlet gauge"
        v.coordinates = 'event_id event_gage_id ts_start ts_end'
        v[:] = flow


def compact_streamflow(
    src: Path,
    dst: Path,
    forcing_nc: Path,
    complevel: int = 4,
    chunk_events: int = 1000,
) -> None:
    """Convert a dense (event, time_step, gauge) streamflow file to one trace per event.

    Each event's gauge comes from forcing_nc's event_gage_id, matched by
    event_id. Events without a matching forcing entry or gauge column get an
    all-NaN trace.
    """
    with netCDF4.Dataset(forcing_nc) as f:
        f_ids = load_str_var(f, 'event_id')
        f_gauges = load_str_var(f, 'event_gage_id')
    gauge_of = {e: str(g).zfill(8) for e, g in zip(f_ids, f_gauges)}

    with netCDF4.Dataset(src) as ds:
        if ds['streamflow'].ndim != 3:
            raise ValueError(f"{src} is not a dense (event, time_step, gauge) file.")
        ids = load_str_var(ds, 'event_id')
        cols = {str(g).zfill(8): j for j, g in enumerate(load_str_var(ds, 'gauge_id'))}
        n_ev, n_t, _ = ds['streamflow'].shape
        gauges = [gauge_of.get(e, '') for e in ids]
        col = np.array([cols.get(g, -1) for g in gauges])
        flow = np.full((n_ev, n_t), np.nan, dtype=np.float32)
        var = ds['streamflow']
        for a in range(0, n_ev, chunk_events):
            b = min(a + chunk_events, n_ev)
            block = var[a:b]
            if isinstance(block, np.ma.MaskedArray):
                block = block.filled(np.nan)
            c = col[a:b]
            ok = c >= 0
            rows = np.flatnonzero(ok)
            flow[a + rows] = block[rows, :, c[ok]]
        ts_start = np.asarray(ds['ts_start'][:], dtype=np.float64)
        ts_end = np.asarray(ds['ts_end'][:], dtype=np.float64)

    n_missing = int((col < 0).sum())
    if n_missing:
        log.warning("%d events have no gauge column; written as NaN.", n_missing)
    write_event_streamflow(dst, ids, gauges, ts_start, ts_end, flow, complevel)
    log.info("Wrote %s (%d events, %d steps)", dst, n_ev, n_t)
