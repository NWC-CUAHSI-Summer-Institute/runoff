"""Subset event-indexed NetCDFs (ragged CSR or dense) by event ID.

The forcing and streamflow files share one layout: an 'event' dimension with
an 'event_id' string variable, and either per-event dense arrays
(event, time_step, ...) or ragged per-event catchment entries, where
'cat_ptr' (dim 'ptr' = event + 1) gives each event's [start, end) range on
the 'entry' dimension. subset_events writes a copy holding only the requested
events, in the requested order, with 'cat_ptr' rebuilt.

@drworm
"""

import logging
from pathlib import Path
from typing import Optional

import netCDF4
import numpy as np

log = logging.getLogger('runoff-ragged')


def load_str_var(ds: netCDF4.Dataset, name: str) -> np.ndarray:
    """Read a netCDF4 string variable as a plain numpy object array."""
    raw = ds.variables[name][:]
    if isinstance(raw, np.ma.MaskedArray):
        raw = raw.filled()
    return np.array([v if isinstance(v, str) else str(v) for v in raw], dtype=object)


def _read_rows(var: netCDF4.Variable, rows: np.ndarray) -> np.ndarray:
    """Read 'rows' along the first axis, as one block read when rows are compact."""
    if rows.size == 0:
        return np.empty((0,) + var.shape[1:], dtype=var.dtype)
    lo, hi = int(rows.min()), int(rows.max()) + 1
    if hi - lo <= 4 * rows.size:
        block = var[lo:hi]
        if isinstance(block, np.ma.MaskedArray):
            block = block.filled()
        return np.asarray(block)[rows - lo]
    out = var[rows]
    return np.asarray(out.filled() if isinstance(out, np.ma.MaskedArray) else out)


def subset_events(
    src: Path,
    dst: Path,
    event_ids,
    complevel: int = 4,
    chunk_events: int = 2000,
    gauge_ids: Optional[list[str]] = None,
) -> None:
    """Write a copy of an event-indexed NetCDF holding only 'event_ids'.

    Parameters
    ----------
    src
        Source NetCDF with an 'event_id' variable on the 'event' dimension.
    dst
        Output path.
    event_ids
        Event IDs to keep, in output order. Every ID must exist in 'src'.
    complevel
        zlib level for multi-dimensional numeric variables; 0 writes them
        uncompressed and contiguous (fastest to load).
    chunk_events
        Events copied per read/write block, to bound memory.
    gauge_ids
        Optional subset of the 'gauge' dimension (dense streamflow files):
        keep only these 'gauge_id' entries, in this order.

    Raises
    ------
    ValueError
        If any requested event ID is missing from 'src'.
    """
    event_ids = [str(e) for e in event_ids]
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)

    with netCDF4.Dataset(src, 'r') as ds_in:
        src_ids = load_str_var(ds_in, 'event_id')
        pos = {e: i for i, e in enumerate(src_ids)}
        missing = [e for e in event_ids if e not in pos]
        if missing:
            raise ValueError(
                f"{len(missing)} requested events are not in {src} "
                f"(e.g. {missing[:5]}).",
            )
        idx = np.array([pos[e] for e in event_ids], dtype=np.int64)
        n_ev = len(idx)

        ragged = 'cat_ptr' in ds_in.variables
        if ragged:
            ptr = np.asarray(ds_in.variables['cat_ptr'][:], dtype=np.int64)
            counts = ptr[idx + 1] - ptr[idx]
            new_ptr = np.zeros(n_ev + 1, dtype=np.int64)
            new_ptr[1:] = np.cumsum(counts)
            entry_rows = (
                np.concatenate([np.arange(ptr[i], ptr[i + 1]) for i in idx])
                if n_ev
                else np.empty(0, dtype=np.int64)
            )

        g_idx = None
        if gauge_ids is not None:
            src_g = list(load_str_var(ds_in, 'gauge_id'))
            g_pos = {g: k for k, g in enumerate(src_g)}
            missing_g = [g for g in gauge_ids if g not in g_pos]
            if missing_g:
                raise ValueError(f"Gauges not in {src}: {missing_g[:5]}")
            g_idx = np.array([g_pos[g] for g in gauge_ids], dtype=np.int64)

        sizes = {name: d.size for name, d in ds_in.dimensions.items()}
        sizes['event'] = n_ev
        if ragged:
            sizes['ptr'] = n_ev + 1
            sizes['entry'] = int(new_ptr[-1])
        if g_idx is not None:
            sizes['gauge'] = len(g_idx)

        with netCDF4.Dataset(dst, 'w', format='NETCDF4') as ds_out:
            ds_out.setncatts({k: ds_in.getncattr(k) for k in ds_in.ncattrs()})
            for name, size in sizes.items():
                ds_out.createDimension(name, size)

            for name, var in ds_in.variables.items():
                dims = var.dimensions
                attrs = {k: var.getncattr(k) for k in var.ncattrs()}
                fill = attrs.pop('_FillValue', None)
                is_str = var.dtype is str
                kwargs = {}
                if not is_str and len(dims) > 1 and complevel > 0:
                    chunks = [min(max(sizes[d], 1), 4096) for d in dims]
                    if dims[0] == 'event':
                        chunks[0] = min(max(n_ev, 1), 16)
                    kwargs = {
                        'zlib': True,
                        'complevel': complevel,
                        'chunksizes': tuple(chunks),
                    }
                v_out = ds_out.createVariable(
                    name,
                    str if is_str else var.dtype,
                    dims,
                    fill_value=fill,
                    **kwargs,
                )
                v_out.setncatts(attrs)

                lead = dims[0] if dims else None
                if name == 'cat_ptr' and ragged:
                    v_out[:] = new_ptr
                elif lead == 'event' and len(dims) == 1:
                    vals = load_str_var(ds_in, name) if is_str else var[:]
                    v_out[:] = np.asarray(vals)[idx]
                elif lead == 'event':
                    for a in range(0, n_ev, chunk_events):
                        block = _read_rows(var, idx[a : a + chunk_events])
                        if g_idx is not None and 'gauge' in dims:
                            block = np.take(block, g_idx, axis=dims.index('gauge'))
                        v_out[a : a + len(block)] = block
                elif lead == 'entry' and ragged:
                    if is_str or len(dims) == 1:
                        vals = load_str_var(ds_in, name) if is_str else var[:]
                        v_out[:] = np.asarray(vals)[entry_rows]
                    else:
                        for a in range(0, n_ev, chunk_events):
                            b = min(a + chunk_events, n_ev)
                            lo, hi = int(new_ptr[a]), int(new_ptr[b])
                            v_out[lo:hi] = _read_rows(var, entry_rows[lo:hi])
                elif lead == 'gauge' and g_idx is not None:
                    vals = load_str_var(ds_in, name) if is_str else var[:]
                    v_out[:] = np.asarray(vals)[g_idx]
                else:
                    v_out[:] = load_str_var(ds_in, name) if is_str else var[:]

    log.info('Wrote %s (%d events)', dst, n_ev)
