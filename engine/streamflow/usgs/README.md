# USGS Processing Scripts

- extract.py downloads 15-min instantaneous discharge (NWIS IV) for the gages in an events CSV, one calendar year per request with retries, four gages at a time. The output keeps each value's NWIS qualifier codes in a qualifiers column (comma-joined, e.g. 'P,Ice').
- to_events.py cuts the event windows into an event-indexed NetCDF. It masks values below 0 (negative flows and the -999999 sentinel) and, when the CSV has qualifiers, values qualified Ice, Eqp, e, or Bkw (--mask-qualifiers to change the list). Each event gets one trace at its own outlet gauge (event_gage_id in the forcing file): streamflow (event, time_step) with event_id, event_gage_id, ts_start, ts_end (runoff.streamflow_nc).
- compact_streamflow.py converts an older dense streamflow.nc, streamflow (event, time_step, gauge) with every gauge in every window, to the per-event layout (HUC8: 25 GB uncompressed to about 170 MB). dMG's flash loaders read either layout and match events by event_id.

    python engine/streamflow/usgs/compact_streamflow.py --input data/3-huc8/streamflow.nc --forcing data/3-huc8/forcing_15min.nc
