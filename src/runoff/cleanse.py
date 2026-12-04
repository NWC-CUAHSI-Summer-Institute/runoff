"""Select clean, independent flash flood events from an existing extraction.

Works on the outputs of the forcing and streamflow pipelines (forcing_15min.nc,
aorc_hr.nc, events.csv, a USGS discharge CSV, topology.json, divides.gpkg) and
needs no forcing re-extraction. Shared by engine/events/cleanse.py.

@drworm
"""

import json
import logging
import warnings
from pathlib import Path

import geopandas as gpd
import netCDF4
import networkx as nx
import numpy as np
import pandas as pd

from runoff.basins import area_ok
from runoff.events import select_independent_peaks, water_year
from runoff.ragged import load_str_var
from runoff.usgs import mask_discharge

log = logging.getLogger('runoff-cleanse')

STEP = pd.Timedelta(minutes=15)


def gauge_area_check(
    topology_json: Path,
    divides_gpkg: Path,
    ref_areas: dict[str, float],
    gauges: list[str],
    tol: float,
) -> pd.DataFrame:
    """Modeled upstream area (topology reachability) vs reference area per gauge.

    Mirrors what dMG models: the summed area of every divide the topology
    connects to the gauge's outlet divide.
    """
    with open(topology_json) as f:
        topo = json.load(f)
    G = nx.DiGraph()
    G.add_nodes_from(topo['nodes'])
    G.add_edges_from(tuple(e) for e in topo['edges'])
    div = gpd.read_file(divides_gpkg, columns=['divide_id', 'areasqkm'])
    area = {
        int(d.split('-', 1)[1]): a for d, a in zip(div['divide_id'], div['areasqkm'])
    }

    rows = []
    for g in gauges:
        outlet = topo['gage_hf'].get(g)
        model = np.nan
        if outlet is not None and outlet in G:
            ups = nx.ancestors(G, outlet) | {outlet}
            model = sum(area.get(n, 0.0) for n in ups)
        ref = ref_areas.get(g, np.nan)
        ratio = model / ref if ref and ref > 0 else np.nan
        rows.append(
            {
                'STAID': g,
                'model_area_km2': model,
                'ref_area_km2': ref,
                'area_ratio': ratio,
                'area_ok': area_ok(ratio, tol),
            },
        )
    return pd.DataFrame(rows)


def load_discharge_grid(
    csv_path: Path,
    gauges: list[str],
    bad_qualifiers,
) -> tuple[pd.Timestamp, dict[str, np.ndarray], pd.DataFrame]:
    """Read a long USGS discharge CSV into one regular 15-min array per gauge.

    Unusable values are masked first (see runoff.usgs.mask_discharge).

    Returns
    -------
    pd.Timestamp
        UTC time of index 0 of every array.
    dict[str, np.ndarray]
        float32 discharge (cfs) per gauge on the shared 15-min grid.
    pd.DataFrame
        Per-gauge record stats: n_obs, zero_frac (share of observed values
        that are exactly 0).
    """
    header = pd.read_csv(csv_path, nrows=0).columns
    usecols = ['STAID', 'datetime', 'discharge_cfs']
    if 'qualifiers' in header:
        usecols.append('qualifiers')
    log.info('Reading %s ...', csv_path)
    df = pd.read_csv(
        csv_path,
        usecols=usecols,
        dtype={'STAID': str, 'qualifiers': str},
    )
    df['STAID'] = df['STAID'].str.zfill(8)
    df = df[df['STAID'].isin(set(gauges))]
    df = mask_discharge(df, bad_qualifiers=bad_qualifiers)
    df['datetime'] = pd.to_datetime(df['datetime'], utc=True)

    t0 = df['datetime'].min().floor('15min')
    n = int((df['datetime'].max() - t0) / STEP) + 1
    grid, stats = {}, []
    for g, sub in df.groupby('STAID'):
        arr = np.full(n, np.nan, dtype=np.float32)
        k = ((sub['datetime'] - t0) / STEP).round().astype(np.int64).to_numpy()
        arr[k] = sub['discharge_cfs'].to_numpy(dtype=np.float32)
        grid[g] = arr
        obs = arr[np.isfinite(arr)]
        stats.append(
            {
                'STAID': g,
                'n_obs': obs.size,
                'zero_frac': float((obs == 0).mean()) if obs.size else np.nan,
            },
        )
    return t0, grid, pd.DataFrame(stats)


def event_traces(
    ts_start: pd.DatetimeIndex,
    n_steps: int,
    t0: pd.Timestamp,
    grid: dict[str, np.ndarray],
    gauge_cols: list[str],
) -> np.ndarray:
    """Dense [event, time_step, gauge] discharge windows cut from the 15-min grid."""
    out = np.full((len(ts_start), n_steps, len(gauge_cols)), np.nan, dtype=np.float32)
    k0 = np.round(np.asarray((ts_start - t0) / STEP, dtype=float)).astype(np.int64)
    steps = np.arange(n_steps)
    for j, g in enumerate(gauge_cols):
        arr = grid.get(g)
        if arr is None:
            continue
        idx = k0[:, None] + steps[None, :]
        valid = (idx >= 0) & (idx < arr.size)
        out[:, :, j] = np.where(valid, arr[np.clip(idx, 0, arr.size - 1)], np.nan)
    return out


def own_gauge_traces(
    meta: pd.DataFrame,
    n_steps: int,
    t0: pd.Timestamp,
    grid: dict[str, np.ndarray],
) -> np.ndarray:
    """[event, time_step] discharge of each event's own gauge (meta: STAID, ts_start)."""
    out = np.full((len(meta), n_steps), np.nan, dtype=np.float32)
    for g, idx in meta.groupby('STAID').indices.items():
        ts = pd.DatetimeIndex(meta['ts_start'].to_numpy()[idx])
        out[idx] = event_traces(ts, n_steps, t0, grid, [g])[:, :, 0]
    return out


def basin_window_stat(
    forcing_nc: Path,
    positions: np.ndarray,
    var: str,
    s0: np.ndarray,
    s1: np.ndarray,
    stat: str,
    divide_area: dict[str, float],
) -> np.ndarray:
    """Basin mean of a per-catchment window statistic, one value per event.

    For event k (row positions[k] of the ragged forcing NetCDF), each
    catchment's 'var' is reduced over time steps s0[k]:s1[k] ('sum' or
    'mean', NaN-skipping), then averaged over the event's catchments weighted
    by area (plain mean for catchments without an area).
    """
    if stat not in ('sum', 'mean'):
        raise ValueError(f"Unknown stat '{stat}'; options are 'sum', 'mean'.")
    reduce = np.nansum if stat == 'sum' else np.nanmean
    out = np.full(len(positions), np.nan)
    with netCDF4.Dataset(forcing_nc) as ds:
        ptr = np.asarray(ds['cat_ptr'][:], dtype=np.int64)
        divs = load_str_var(ds, 'divide_id')
        w_all = np.array([divide_area.get(d, np.nan) for d in divs])
        V = ds[var]
        order = np.argsort(positions)
        for a in range(0, len(order), 2000):
            chunk = order[a : a + 2000]
            lo = int(ptr[positions[chunk].min()])
            hi = int(ptr[positions[chunk].max() + 1])
            block = np.asarray(V[lo:hi], dtype=np.float64)
            for k in chunk:
                i = positions[k]
                rows = slice(int(ptr[i]) - lo, int(ptr[i + 1]) - lo)
                lo_s, hi_s = max(0, int(s0[k])), int(s1[k])
                if hi_s <= lo_s:
                    continue
                with np.errstate(invalid='ignore'), warnings.catch_warnings():
                    warnings.simplefilter('ignore', RuntimeWarning)
                    vals = reduce(block[rows, lo_s:hi_s], axis=1)
                w = w_all[int(ptr[i]) : int(ptr[i + 1])]
                ok = np.isfinite(vals)
                if not ok.any():
                    continue
                if np.isfinite(w[ok]).all() and w[ok].sum() > 0:
                    out[k] = float(np.sum(vals[ok] * w[ok]) / w[ok].sum())
                else:
                    out[k] = float(vals[ok].mean())
    return out


def rain_before_peak(
    forcing_nc: Path,
    positions: np.ndarray,
    peak_steps: np.ndarray,
    lookback_steps: int,
    divide_area: dict[str, float],
) -> np.ndarray:
    """Basin-mean precipitation (mm) over the 'lookback_steps' up to each peak."""
    s1 = np.asarray(peak_steps, dtype=np.int64) + 1
    return basin_window_stat(
        forcing_nc,
        positions,
        'P',
        s1 - lookback_steps,
        s1,
        'sum',
        divide_area,
    )


def window_mean_temp(
    forcing_nc: Path,
    positions: np.ndarray,
    start_step: int,
    n_steps: int,
    divide_area: dict[str, float],
) -> np.ndarray:
    """Basin-mean air temperature (deg C) over steps start_step:n_steps of each window."""
    n = len(positions)
    return basin_window_stat(
        forcing_nc,
        positions,
        'T',
        np.full(n, start_step),
        np.full(n, n_steps),
        'mean',
        divide_area,
    )


def select_events(
    events: pd.DataFrame,
    forcing_meta: pd.DataFrame,
    traces: np.ndarray,
    rain_mm: np.ndarray,
    mean_temp_c: np.ndarray,
    warmup_steps: int,
    min_separation_h: float,
    peaks_per_year,
    min_obs_frac: float,
    peak_tol_steps: int,
    min_rain_mm: float,
    min_mean_temp_c=None,
) -> tuple[pd.DataFrame, dict]:
    """Apply the event checks; return the kept rows of 'forcing_meta' and counts.

    'forcing_meta' (one row per candidate window, aligned with 'traces',
    'rain_mm' and 'mean_temp_c') needs columns event_id, STAID, peak_time,
    peak_flow_cfs, peak_step. min_mean_temp_c = None skips the temperature
    check (the column is still written).
    """
    counts = {'candidates': len(forcing_meta)}

    # 1. Independent peaks, declustered over every detected event (including
    #    events without forcing), so a peak next to a larger one stays dropped
    #    even if the larger one's window was lost upstream.
    indep = select_independent_peaks(events, min_separation_h=min_separation_h)
    keep = forcing_meta['event_id'].isin(set(indep['event_id'].astype(str))).to_numpy()
    counts['independent_peak'] = int(keep.sum())

    # 2. Enough observations in the scored part of the window, peak observed.
    scored = traces[:, warmup_steps:]
    obs_frac = np.isfinite(scored).mean(axis=1)
    pk = forcing_meta['peak_step'].to_numpy()
    rows = np.arange(len(pk))
    peak_obs = np.isfinite(traces[rows, np.clip(pk, 0, traces.shape[1] - 1)])
    keep &= (obs_frac >= min_obs_frac) & peak_obs
    counts['observed'] = int(keep.sum())

    # 3. The labelled peak is the max of the scored window.
    with np.errstate(invalid='ignore'):
        filled = np.where(np.isfinite(scored), scored, -np.inf)
        arg = filled.argmax(axis=1) + warmup_steps
    keep &= np.abs(arg - pk) <= peak_tol_steps
    counts['peak_is_window_max'] = int(keep.sum())

    # 4. Rain fell before the peak.
    keep &= np.nan_to_num(rain_mm, nan=-1.0) >= min_rain_mm
    counts['rain_before_peak'] = int(keep.sum())

    # 5. Not a winter window: snowmelt, rain on snow, frozen soil, and
    #    ice-affected gauges are outside what the rainfall-runoff model and
    #    the qualifier mask can handle.
    if min_mean_temp_c is not None:
        keep &= np.nan_to_num(mean_temp_c, nan=-np.inf) >= min_mean_temp_c
    counts['above_freezing'] = int(keep.sum())

    kept = forcing_meta[keep].copy()
    kept['obs_frac'] = obs_frac[keep]
    # Observed peak of the scored window; can exceed the hydrotools label by a
    # step or two where detection resampled with first() and the CSV with max().
    kept['obs_peak_flow_cfs'] = filled.max(axis=1)[keep]
    kept['obs_peak_time'] = (
        pd.to_datetime(kept['ts_start'], utc=True) + arg[keep] * STEP
    ).to_numpy()
    kept['rain_before_peak_mm'] = rain_mm[keep]
    kept['mean_temp_c'] = mean_temp_c[keep]

    # 6. N largest per gauge and water year, among events passing 1-5.
    kept['water_year'] = pd.to_datetime(kept['peak_time'], utc=True).map(water_year)
    kept['peak_rank_wy'] = (
        kept.groupby(['STAID', 'water_year'])['peak_flow_cfs']
        .rank(method='first', ascending=False)
        .astype(int)
    )
    if peaks_per_year is not None:
        kept = kept[kept['peak_rank_wy'] <= peaks_per_year]
    counts['top_n_per_year'] = len(kept)
    return kept, counts
