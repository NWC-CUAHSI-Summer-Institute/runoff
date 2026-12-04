# USGS Processing Scripts

- extract.py downloads 15-min instantaneous discharge (NWIS IV) for the gages in an events CSV, one calendar year per request with retries, four gages at a time. The output keeps each value's NWIS qualifier codes in a qualifiers column (comma-joined, e.g. 'P,Ice').
- to_events.py cuts the event windows into an event-indexed NetCDF. It masks values below 0 (negative flows and the -999999 sentinel) and, when the CSV has qualifiers, values qualified Ice, Eqp, e, or Bkw (--mask-qualifiers to change the list).
