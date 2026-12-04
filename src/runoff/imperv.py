"""Catchment impervious surface from NLCD (MRLC WCS).

Percent impervious cover is a first-order control on flash response
(Hortonian runoff, storm sewers) and is missing from the CONUS attribute set.
Shared by engine/geo/add_imperviousness.py.

@drworm
"""

import logging
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
import requests
from rasterio import features

log = logging.getLogger('runoff-imperv')

WCS_URL = 'https://www.mrlc.gov/geoserver/mrlc_download/wcs'
COVERAGE_ID = 'mrlc_download__NLCD_{year}_Impervious_L48'

# NLCD impervious is 0-100 percent; anything above is fill (127 outside L48).
# Note the WCS GeoTIFF declares nodata = 0, which would wrongly drop every
# 0 % (forest, crop) pixel, so the declared nodata is ignored.
MAX_VALID = 100

# Square tile edge (m, EPSG:5070) used to group catchments into downloads.
TILE_M = 100_000
PAD_M = 1_000


def fetch_tile(
    bounds: tuple[float, float, float, float],
    out_tif: Path,
    year: int = 2021,
    retries: int = 4,
    timeout: int = 300,
) -> Path:
    """Download the NLCD impervious GeoTIFF covering 'bounds' (EPSG:5070) once."""
    if out_tif.exists() and out_tif.stat().st_size > 0:
        return out_tif
    minx, miny, maxx, maxy = bounds
    params = [
        ('service', 'WCS'),
        ('version', '2.0.1'),
        ('request', 'GetCoverage'),
        ('coverageId', COVERAGE_ID.format(year=year)),
        ('format', 'image/geotiff'),
        ('subset', f'X({minx:.0f},{maxx:.0f})'),
        ('subset', f'Y({miny:.0f},{maxy:.0f})'),
    ]
    out_tif.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_tif.with_suffix('.part')
    for attempt in range(retries):
        try:
            r = requests.get(WCS_URL, params=params, timeout=timeout)
            r.raise_for_status()
            if not r.content.startswith((b'II*', b'MM\x00*')):
                raise ValueError(f"WCS returned no GeoTIFF: {r.content[:200]!r}")
            tmp.write_bytes(r.content)
            tmp.rename(out_tif)
            return out_tif
        except (requests.RequestException, ValueError) as e:
            if attempt == retries - 1:
                raise RuntimeError(f"NLCD WCS download failed for {bounds}.") from e
            wait = 10 * 2**attempt
            log.warning("WCS request failed (%s); retrying in %d s", e, wait)
            time.sleep(wait)
    return out_tif


def zonal_mean(divides: gpd.GeoDataFrame, tif: Path) -> np.ndarray:
    """Mean percent impervious per polygon of 'divides' from one raster tile.

    Pixels are assigned to the polygon containing their center. Polygons
    smaller than a pixel fall back to the pixel under their representative
    point. Returns NaN where the tile has no valid pixel.
    """
    with rasterio.open(tif) as src:
        data = src.read(1)
        transform = src.transform
        shape = src.shape
        if src.crs is not None and src.crs.to_epsg() != divides.crs.to_epsg():
            raise ValueError(
                f"Raster CRS {src.crs} does not match divides CRS {divides.crs}.",
            )
    valid = data <= MAX_VALID
    labels = features.rasterize(
        ((geom, i + 1) for i, geom in enumerate(divides.geometry)),
        out_shape=shape,
        transform=transform,
        fill=0,
        dtype='int32',
    )
    n = len(divides)
    sel = valid & (labels > 0)
    total = np.bincount(labels[sel], weights=data[sel], minlength=n + 1)[1:]
    count = np.bincount(labels[sel], minlength=n + 1)[1:]
    with np.errstate(invalid='ignore', divide='ignore'):
        out = total / count

    # Sub-pixel polygons: sample the pixel under the representative point.
    for i in np.flatnonzero(count == 0):
        pt = divides.geometry.iloc[i].representative_point()
        row, col = rasterio.transform.rowcol(transform, pt.x, pt.y)
        if 0 <= row < shape[0] and 0 <= col < shape[1] and valid[row, col]:
            out[i] = float(data[row, col])
    return out


def catchment_impervious(
    divides: gpd.GeoDataFrame,
    cache_dir: Path,
    year: int = 2021,
    tile_m: float = TILE_M,
) -> np.ndarray:
    """Mean NLCD percent impervious [0, 100] for every row of 'divides'.

    Catchments are grouped by the TILE_M grid cell of their centroid, and one
    raster covering each group's padded extent is downloaded (and cached in
    cache_dir), so domains spread across CONUS never request a CONUS-wide
    raster.
    """
    divides = divides.to_crs(5070)
    cent = divides.geometry.centroid
    key = list(
        zip(
            np.floor(cent.x / tile_m).astype(int),
            np.floor(cent.y / tile_m).astype(int),
        ),
    )
    out = np.full(len(divides), np.nan)
    groups = {}
    for i, k in enumerate(key):
        groups.setdefault(k, []).append(i)
    log.info("%d catchments in %d NLCD tiles", len(divides), len(groups))
    for (tx, ty), idx in sorted(groups.items()):
        sub = divides.iloc[idx]
        minx, miny, maxx, maxy = sub.total_bounds
        bounds = (minx - PAD_M, miny - PAD_M, maxx + PAD_M, maxy + PAD_M)
        tif = cache_dir / f'nlcd_{year}_imperv_{tx}_{ty}.tif'
        fetch_tile(bounds, tif, year=year)
        out[idx] = zonal_mean(sub, tif)
    return out
