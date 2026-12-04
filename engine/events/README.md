# engine/events

A pipeline for extracting and characterizing flood events from USGS streamflow records. Given one or more HUC8 watershed IDs, it finds all gages inside those watersheds, downloads 15-minute discharge data via the USGS NWIS API, separates hydrographs into individual flood events, and writes per-site and combined CSV outputs.

---

## Package Structure

Library logic lives in `src/runoff/events.py` (event detection, metrics) and `src/runoff/usgs.py` (NWIS discharge download, shared with `engine/streamflow/usgs/extract.py`). This directory holds only the thin CLI entry point:

```
engine/events/
└── extract.py   # Main script -- edit the CONFIG block and run this
```

Inputs (see `config.yaml`):
- `gages_csv` -- USGS gage inventory (STAID, LAT_GAGE, LNG_GAGE), flash-flood-scale catchments only.
- `huc8_shp` -- CONUS HUC8 boundary shapefile. Not tracked in git; download from https://www.hydroshare.org/resource/b832a6c2f96541808444ec9562c5247e/

---

## Quick Start

1. Edit the **CONFIG** block at the top of `extract.py` (or override any of it via CLI flags -- run `python extract.py --help`):

```python
HUC8_LIST = ['03020201']       # one or more 8-digit HUC8 IDs
WY_START = 2021
WY_END = 2025
Q_EXCEEDANCE_PCT = 25          # keep only events with peak >= Q at this exceedance probability
```

2. Run the script:

```bash
python engine/events/extract.py
```

3. Outputs are written to `event_output_dir` (see `config.yaml`):
   - `stations_huc8_<ID>.csv` -- list of gages found inside the HUC8
   - `huc8_<ID>_combined_events.csv` -- all events across all sites in that HUC8

---

## What the Pipeline Does

For each HUC8 in `HUC8_LIST`, the pipeline runs these steps:

**Step 0 — Gage selection:** Performs a spatial join between the HUC8 polygon and the gage inventory to find all USGS gages inside the watershed.

**Step 1 — Data retrieval:** Downloads 15-minute instantaneous discharge (parameter `00060`, cfs) from USGS NWIS for each gage, covering the requested water years. Data is pulled one water year at a time for reliability and resampled to a uniform 15-minute UTC index.

**Step 2 — Event detection:** Applies NOAA-OWP `hydrotools` hydrograph decomposition with parameters tuned for flash floods (less smoothing, shorter minimum duration). Events are then filtered against a flow-duration curve threshold: only events with a peak at or above the flow exceeded `Q_EXCEEDANCE_PCT`% of the time are kept. At the default of 25 (Q25), only events peaking above the 25th-percentile flow are retained.

**Step 3 — Event metrics:** For each event, the pipeline computes:

| Column | Description |
|---|---|
| `STAID` | USGS site number |
| `BEGIN_DATE_TIME` / `END_DATE_TIME` | Event start and end (UTC) |
| `peak_time` | Time of peak discharge (UTC) |
| `peak_flow_cfs` | Peak discharge (cfs) |
| `volume_acreft` | Total runoff volume (acre-feet) |
| `flashiness_index` | Richards-Baker Flashiness Index |
| `duration_hours` | Event duration |
| `time_to_peak_h` | Time from event start to peak |
| `YEAR`, `month`, `day`, `water_year` | Date metadata |
| `gage_lat`, `gage_lon` | Gage coordinates |

**Step 4 — Output:** Per-site results are combined into a single combined CSV with a sequential `event_id` column.

---

## Tuning Event Detection

The `DETECT_KWARGS` in the CONFIG block control how the hydrograph is split into events. The defaults are tuned for flashy, small-basin responses:

```python
DETECT_KWARGS = {
    'halflife': '1h',
    'window': '2D',
    'minimum_event_duration': '1h',
    'start_radius': '2h',
}
```

For slower, larger watersheds you may want to increase `halflife` (e.g. `'6h'`) and `window` (e.g. `'7D'`).

---

## Independent peaks and record gaps

Hydrograph decomposition emits several overlapping events per storm (one per sub-peak or per day the gage stays elevated). With 6-day forcing windows centered on each peak, most windows then contained a larger peak than their own. Three CONFIG options in extract.py control this:

- MIN_PEAK_SEPARATION_H (default 72): in descending peak order, an event is kept only if no kept peak of the same gage lies within this many hours. 72 h is the half-width of the 6-day window, so no kept window holds a larger kept peak. None disables it.
- PEAKS_PER_YEAR (default 10): keep only the N largest independent peaks per gage and water year (column peak_rank_wy). None keeps all.
- MAX_FILL_STEPS (default 4): USGS gaps of at most this many 15-min steps are linearly interpolated. Longer gaps stay NaN and split the record into segments that are decomposed separately. Earlier versions forward-filled every gap, which turned sensor outages into flat runs and fake events.

Downloaded values are also masked before detection: negative flows, the NWIS -999999 sentinel, and values qualified Ice, Eqp, e, or Bkw (see runoff.usgs.mask_discharge).

---

## cleanse.py: clean training set from an existing extraction

cleanse.py builds a training-ready copy of a dataset (forcing_15min.nc, aorc_hr.nc, streamflow.nc, events.csv) without re-extracting any forcing:

1. Gages: drops gages whose modeled upstream area (topology reachability, the area dMG models) is not within 20% of the GAGES-II area, and ephemeral gages (more than 50% zero flow).
2. Observed flow: rebuilt from a USGS discharge CSV with negative, sentinel, and (if the CSV has a qualifiers column) bad-qualifier values masked.
3. Events: independent peaks only (declustered over the full events.csv, so a peak next to a larger one stays dropped even if the larger window was lost upstream), at least 90% observed in the scored window, the labelled peak is the max of the scored window (after the 96-step warmup), at least 5 mm basin-mean rain in the 48 h before the peak, a scored-window basin-mean air temperature of at least 0 deg C (drops snowmelt, rain-on-snow, and frozen-ground windows; --keep-frozen to disable), then the 10 largest per gage and water year.
4. Outputs: all three NetCDFs subset to the same event_id list in the same order, events.csv (with obs_peak_flow_cfs, obs_peak_time, rain_before_peak_mm, mean_temp_c, peak_rank_wy), gauges_check.csv, and cleanse_report.json with counts after each check.

    python engine/events/cleanse.py \
        --static-dir data/3-huc8 --nc-dir data/3-huc8-uncompressed \
        --discharge-csv data/3-huc8/usgs_discharge_qual.csv --output-dir data/3-huc8-clean

Forcing windows are centered on each event's peak (CENTROID = 'peak'), so the peak already sits at a fixed point after the warmup (72 h into the window).
