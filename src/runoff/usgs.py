"""USGS NWIS discharge download and resampling.

Fetches raw instantaneous discharge (parameter 00060 by default) from the
USGS NWIS Instantaneous Values service and resamples to a fixed UTC grid.
Shared by engine/streamflow/usgs/extract.py and engine/events/extract.py.

Each value keeps its NWIS qualifier codes (e.g. 'P', 'A', 'Ice', 'e') so
that unusable values can be masked: see mask_discharge.

@drworm
"""

import logging
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
import requests
from tqdm.auto import tqdm

log = logging.getLogger('runoff-usgs')

NWIS_IV_URL = 'https://waterservices.usgs.gov/nwis/iv/'

# NWIS IV qualifier codes whose values are not a usable observed flow:
#   Ice -- ice affected, Eqp -- equipment malfunction, e -- estimated,
#   Bkw -- backwater (e.g. negative flows below reservoirs).
BAD_QUALIFIERS = ('Ice', 'Eqp', 'e', 'Bkw')

# Default largest gap (in 15-min steps) that load_discharge_series fills.
# Longer gaps stay NaN so they cannot become flat segments or fake events.
MAX_FILL_STEPS = 4


def mask_discharge(
    df: pd.DataFrame,
    value_col: str = 'discharge_cfs',
    qual_col: str = 'qualifiers',
    bad_qualifiers=BAD_QUALIFIERS,
    min_value: float = 0.0,
) -> pd.DataFrame:
    """Set unusable discharge values to NaN.

    Masks values below 'min_value' (negative flows and the NWIS -999999
    sentinel) and, when the frame has a qualifier column, any value carrying
    one of 'bad_qualifiers'. Qualifiers are stored as comma-joined codes,
    e.g. 'P,Ice'.

    Parameters
    ----------
    df
        Long-format discharge frame.
    value_col
        Name of the discharge column.
    qual_col
        Name of the comma-joined qualifier column; ignored if absent.
    bad_qualifiers
        Qualifier codes to mask. Empty disables qualifier masking.
    min_value
        Values below this are masked. None disables the value check.

    Returns
    -------
    pd.DataFrame
        Copy of 'df' with masked values set to NaN.
    """
    df = df.copy()
    vals = pd.to_numeric(df[value_col], errors='coerce')
    bad = pd.Series(False, index=df.index)
    if min_value is not None:
        bad |= vals < min_value
    n_value = int(bad.sum())

    n_qual = 0
    if bad_qualifiers and qual_col in df.columns:
        codes = '|'.join(re.escape(q) for q in bad_qualifiers)
        pattern = rf'(?:^|,)(?:{codes})(?:,|$)'
        bad_q = df[qual_col].fillna('').astype(str).str.contains(pattern, regex=True)
        n_qual = int((bad_q & ~bad).sum())
        bad |= bad_q

    df[value_col] = vals.where(~bad)
    log.info(
        'Masked %d discharge values (%d below %s, %d with qualifiers %s)',
        n_value + n_qual,
        n_value,
        min_value,
        n_qual,
        list(bad_qualifiers or []),
    )
    return df


def fill_short_gaps(q: pd.Series, max_steps: int = MAX_FILL_STEPS) -> pd.Series:
    """Linearly interpolate NaN runs of at most 'max_steps'; leave longer runs NaN.

    Replaces an unlimited forward fill, which turned multi-day sensor outages
    into flat segments that the event detector then split into fake events.

    Parameters
    ----------
    q
        Discharge series on a regular time index.
    max_steps
        Longest NaN run (in index steps) to fill. 0 disables filling.

    Returns
    -------
    pd.Series
        Series with short interior gaps filled.
    """
    if max_steps <= 0:
        return q
    isna = q.isna().to_numpy()
    if not isna.any():
        return q
    run_id = np.cumsum(np.r_[True, isna[1:] != isna[:-1]])
    run_len = pd.Series(run_id).map(pd.Series(run_id).value_counts()).to_numpy()
    filled = q.interpolate(method='time', limit_area='inside')
    long_gap = isna & (run_len > max_steps)
    return filled.where(~long_gap)


def normalize_staid(value) -> str:
    """Zero-pad a USGS site number to at least 8 digits."""
    s = str(value).strip()
    if s.endswith('.0'):
        s = s[:-2]
    return s.zfill(8)


def load_gage_ids(events_csv, staid_col: str) -> list[str]:
    """Read unique, zero-padded gage STAIDs from an events/gages CSV."""
    df = pd.read_csv(events_csv, dtype={staid_col: str})
    return (
        df[staid_col]
        .dropna()
        .astype(str)
        .str.strip()
        .str.replace('.0', '', regex=False)
        .str.zfill(8)
        .drop_duplicates()
        .tolist()
    )


def fetch_discharge(
    site: str,
    start_date: str,
    end_date: str,
    parameter_code: str = '00060',
) -> pd.DataFrame:
    """Fetch raw instantaneous discharge for one gage from the NWIS IV service."""
    params = {
        'format': 'json',
        'sites': site,
        'parameterCd': parameter_code,
        'startDT': start_date,
        'endDT': end_date,
        'siteStatus': 'all',
    }
    retries = 4
    for attempt in range(retries):
        try:
            r = requests.get(NWIS_IV_URL, params=params, timeout=180)
            r.raise_for_status()
            break
        except requests.RequestException as e:
            if attempt == retries - 1:
                raise
            wait = 10 * 2**attempt
            log.info('%s: %s; retrying in %d s', site, e, wait)
            time.sleep(wait)

    series = r.json()['value'].get('timeSeries', [])
    if not series:
        return pd.DataFrame()

    rows = []
    for ts in series:
        info = ts['sourceInfo']
        site_no = info['siteCode'][0]['value']
        site_name = info['siteName']
        lat = info['geoLocation']['geogLocation']['latitude']
        lon = info['geoLocation']['geogLocation']['longitude']

        for obs in ts['values'][0].get('value', []):
            val = obs.get('value')
            rows.append(
                {
                    'STAID': site_no,
                    'site_name': site_name,
                    'datetime': obs['dateTime'],
                    'discharge_cfs': float(val) if val not in (None, '') else None,
                    'qualifiers': ','.join(obs.get('qualifiers') or []),
                    'latitude': lat,
                    'longitude': lon,
                },
            )

    return pd.DataFrame(rows)


def _fetch_by_year(
    site: str,
    start_date: str,
    end_date: str,
    parameter_code: str,
) -> pd.DataFrame:
    """Fetch one gage in calendar-year requests (multi-year requests time out)."""
    t0, t1 = pd.Timestamp(start_date), pd.Timestamp(end_date)
    frames = []
    for year in range(t0.year, t1.year + 1):
        a = max(t0, pd.Timestamp(f'{year}-01-01'))
        b = min(t1, pd.Timestamp(f'{year}-12-31'))
        df = fetch_discharge(site, f'{a:%Y-%m-%d}', f'{b:%Y-%m-%d}', parameter_code)
        if not df.empty:
            frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def download_all(
    gage_ids: list[str],
    start_date: str,
    end_date: str,
    parameter_code: str = '00060',
    max_workers: int = 4,
) -> pd.DataFrame:
    """Download and concatenate raw discharge for all gages.

    Each gage is fetched one calendar year per request, with retries, and up
    to 'max_workers' gages run concurrently.
    """
    all_data = []
    empty, failed = [], []

    with ThreadPoolExecutor(max_workers=max_workers) as exe:
        futures = {
            exe.submit(_fetch_by_year, g, start_date, end_date, parameter_code): g
            for g in gage_ids
        }
        for fut in tqdm(
            as_completed(futures),
            total=len(futures),
            desc='Downloading gages',
        ):
            gage = futures[fut]
            try:
                df = fut.result()
            except Exception as e:  # noqa: BLE001 - report and continue past per-gage failures
                failed.append((gage, str(e)))
                log.warning('%s: %s', gage, e)
                continue

            if df.empty:
                empty.append(gage)
            else:
                all_data.append(df)

    log.info(
        'Successful gages: %d | Empty: %d | Failed: %d',
        len(all_data),
        len(empty),
        len(failed),
    )
    if empty:
        log.info('Empty gages: %s', empty)
    if failed:
        log.info('Failed gages: %s', failed)

    if not all_data:
        raise RuntimeError('No discharge data retrieved for any gage.')

    discharge = pd.concat(all_data, ignore_index=True)
    sort_key = pd.to_datetime(discharge['datetime'], utc=True)
    discharge = (
        discharge.assign(_sort_key=sort_key)
        .sort_values(['STAID', '_sort_key'])
        .drop(columns='_sort_key')
    )
    return discharge.reset_index(drop=True)


def to_utc_15min(
    discharge: pd.DataFrame,
    start_date: str,
    end_date: str,
    bad_qualifiers=BAD_QUALIFIERS,
) -> pd.DataFrame:
    """Convert mixed-offset local timestamps to UTC and resample to a 15-min grid.

    Unusable values (negative, sentinel, or carrying a bad qualifier) are
    masked before resampling, so the per-bin max never picks them up. The
    'qualifiers' column, when present, is carried through (first code string
    in each bin).
    """
    discharge = mask_discharge(discharge, bad_qualifiers=bad_qualifiers)
    discharge['datetime'] = pd.to_datetime(
        discharge['datetime'],
        errors='coerce',
        utc=True,
    )
    discharge = discharge.dropna(subset=['datetime'])
    discharge['datetime'] = discharge['datetime'].dt.tz_localize(None)

    study_start = pd.Timestamp(start_date)
    study_end = pd.Timestamp(end_date) + pd.Timedelta(hours=23, minutes=45)
    discharge = discharge[
        (discharge['datetime'] >= study_start) & (discharge['datetime'] <= study_end)
    ].copy()

    agg = {'discharge_cfs': 'max', 'latitude': 'max', 'longitude': 'max'}
    if 'qualifiers' in discharge.columns:
        agg['qualifiers'] = 'first'
    resampled = (
        discharge.set_index('datetime')
        .groupby('STAID')
        .resample('15min')
        .agg(agg)
        .reset_index()
    )

    site_names = discharge[['STAID', 'site_name']].drop_duplicates()
    resampled = resampled.merge(site_names, on='STAID', how='left')

    cols = ['STAID', 'site_name', 'datetime', 'discharge_cfs', 'latitude', 'longitude']
    if 'qualifiers' in resampled.columns:
        cols.append('qualifiers')
    return resampled[cols].sort_values(['STAID', 'datetime'])


def load_discharge_series(
    site: str,
    wy_start: int,
    wy_end: int,
    parameter_code: str = '00060',
    freq: str = '15min',
    max_fill_steps: int = MAX_FILL_STEPS,
    bad_qualifiers=BAD_QUALIFIERS,
) -> pd.Series:
    """Discharge (cfs) for one site over WY wy_start..wy_end, UTC, on a 'freq' grid.

    Pulled one water year at a time so large multi-year requests stay
    reliable. Unusable values are masked (see mask_discharge) and only gaps
    of at most 'max_fill_steps' are filled (see fill_short_gaps); longer
    gaps stay NaN. Returns a Series named 'value' on a tz-aware UTC index.
    """
    frames = []
    for wy in range(wy_start, wy_end + 1):
        start = f'{wy - 1}-10-01'
        end = f'{wy}-09-30'
        df = fetch_discharge(site, start, end, parameter_code)
        if not df.empty:
            frames.append(df)
    if not frames:
        raise ValueError(
            f'No {parameter_code} data for site {site} in WY{wy_start}-{wy_end}',
        )

    raw = mask_discharge(
        pd.concat(frames, ignore_index=True),
        bad_qualifiers=bad_qualifiers,
    )
    raw['datetime'] = pd.to_datetime(raw['datetime'], utc=True)
    q = raw.set_index('datetime')['discharge_cfs'].sort_index()
    q = q[~q.index.duplicated(keep='first')]
    q = q.resample(freq).first()
    return fill_short_gaps(q, max_fill_steps).rename('value')
