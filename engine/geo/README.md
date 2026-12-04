# Geo Processing Scripts

Gage snapping and hydrofabric subsetting for the dMG flash model. The model converts observed discharge to depth with the summed area of the modeled upstream catchments, so every area error becomes a constant bias in all of a gage's events.

1. _gage_to_cat.py snaps each gage to a flowpath. With a reference area CSV (STAID, DRAIN_SQKM; GAGES-II by default) it picks, among flowpaths within SNAP_RADIUS_M (2 km), the nearest whose tot_drainage_areasqkm is within AREA_TOLERANCE (20%) of the reference area (runoff.basins.area_snap). Use --no-area-snap for plain nearest-flowpath snapping.
2. extract_hf.py builds each seed gage's upstream network and checks it:
    - The seed divide is whichever of the hydrolocation divide and the snapped divide has the drainage area closer to the reference (hydrolocations can sit on a side channel at a confluence).
    - The hydrofabric divide graph misses some upstream links: tot_drainage_areasqkm is right, but walking the graph reaches only part of it (e.g. 01390450: 10.4 of 28.8 km2). Where the walked area falls short, divides with at least half their area inside the gage's NLDI basin polygon (assets/data/basin/STAID.json, from engine/gages/fetch_basins.py) are added and linked to the outlet with synthetic edges (also listed under synthetic_edges in topology.json).
    - gauges.csv gets REF_SQKM, MODEL_SQKM, AREA_RATIO, AREA_OK, UPSTREAM_SOURCE, N_SYNTHETIC. Seed gages still outside tolerance are written to excluded_gauges.json (key excluded_gauges_area, readable by dMG path_excl_gauges with excl_gauges_strictness: area).

On the HUC8 study gages this takes the number within 20% of GAGES-II from 117 to 150 of 152. The two left (01647850, 01649150) are smaller than the single divide they sit in.

## Impervious cover

add_imperviousness.py adds imperv_pct (NLCD 2021 percent impervious, catchment mean) to a dataset's attributes.nc, aligned by divide_id. Tiles are fetched from the MRLC WCS around the catchments in divides.gpkg and cached under cache/nlcd. Values above 100 are fill; the declared nodata of 0 is ignored so 0% pixels are kept.

    python engine/geo/add_imperviousness.py --static-dir data/3-huc8

dMG uses it once imperv_pct is listed in the observations all_attributes and the model attribute lists.
