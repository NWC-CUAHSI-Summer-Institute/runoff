r"""Add NLCD percent impervious cover per catchment to attributes.nc.

Impervious cover is a first-order control on flash response (Hortonian
runoff, storm sewers), and many study gauges are urban (Cameron Run VA,
Anacostia MD, Saddle River NJ), but the CONUS attribute set has no urban
attribute. This step:

- downloads NLCD percent impervious (MRLC WCS, 30 m, EPSG:5070) in tiles
  around the catchments in divides.gpkg (cached in CACHE_DIR),
- takes the mean per catchment (runoff.imperv.catchment_impervious), treating
  values above 100 as fill (the WCS declares nodata = 0, which would drop
  every 0 % pixel), and
- writes it to attributes.nc as VAR_NAME, aligned by divide_id. Existing
  variables are untouched; an existing VAR_NAME is overwritten.

attributes.nc can list catchments that divides.gpkg lacks (Upper Neuse: 350
vs 277); their polygons are read from the CONUS hydrofabric (config
hydrofabric_gpkg). With --tercile-onehot, urban_low / urban_med / urban_high
are also (re)written as one-hot terciles of VAR_NAME within the dataset, the
encoding the earlier Upper Neuse script used.

The model only uses the new attribute once VAR_NAME is listed in the
observations config's all_attributes and the model's attribute lists.

Edit the CONFIG block at the top of this file to set all options, or
override per-invocation via CLI flags (see below).

@drworm
"""

import argparse
import logging
from pathlib import Path

import geopandas as gpd
import netCDF4
import numpy as np
import pandas as pd

from runoff import EVENTS_CSV as _DEFAULT_EVENTS_CSV, HYDROFABRIC_GPKG
from runoff.imperv import catchment_impervious

log = logging.getLogger('add-imperviousness')


# CONFIG -------------------------- #
# Dataset directory holding divides.gpkg and attributes.nc.
#   None = events_csv's directory.
STATIC_DIR = None

# Where NLCD tiles are cached. None = STATIC_DIR / 'cache' / 'nlcd'.
CACHE_DIR = None

# NLCD release year (2021 is the latest L48 impervious product on the WCS).
NLCD_YEAR = 2021

# Name of the new attribute in attributes.nc.
VAR_NAME = 'imperv_pct'
# -------------------------- #

STATIC_DIR = STATIC_DIR or _DEFAULT_EVENTS_CSV.parent


def parse_args():
    """Parse command-line overrides for the CONFIG block above."""
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument('--static-dir', type=Path, default=STATIC_DIR)
    p.add_argument('--cache-dir', type=Path, default=CACHE_DIR)
    p.add_argument('--year', type=int, default=NLCD_YEAR)
    p.add_argument('--var-name', default=VAR_NAME)
    p.add_argument('--hydrofabric-gpkg', type=Path, default=HYDROFABRIC_GPKG)
    p.add_argument(
        '--tercile-onehot',
        action='store_true',
        help="also write urban_low/urban_med/urban_high tercile one-hots",
    )
    args = p.parse_args()
    args.cache_dir = args.cache_dir or (args.static_dir / 'cache' / 'nlcd')
    return args


def add_imperviousness() -> None:
    """Compute catchment impervious cover and write it to attributes.nc."""
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    args = parse_args()
    attrs_nc = args.static_dir / 'attributes.nc'

    with netCDF4.Dataset(attrs_nc) as ds:
        nc_ids = [str(d) for d in ds['divide_id'][:]]
    div = gpd.read_file(args.static_dir / 'divides.gpkg', columns=['divide_id'])
    div = div.drop_duplicates('divide_id').set_index('divide_id').to_crs(5070)
    missing = sorted(set(nc_ids) - set(div.index))
    if missing:
        log.info(
            "%d attributes.nc catchments not in divides.gpkg; reading them from %s",
            len(missing),
            args.hydrofabric_gpkg,
        )
        id_list = ', '.join(f"'{d}'" for d in missing)
        extra = gpd.read_file(
            args.hydrofabric_gpkg,
            layer='divides',
            columns=['divide_id'],
            where=f'divide_id IN ({id_list})',
        )
        extra = extra.drop_duplicates('divide_id').set_index('divide_id').to_crs(5070)
        div = pd.concat([div, extra])
        still = sorted(set(nc_ids) - set(div.index))
        if still:
            raise ValueError(
                f"{len(still)} attributes.nc catchments are in neither divides.gpkg "
                f"nor the hydrofabric, e.g. {still[:5]}.",
            )
    div = gpd.GeoDataFrame(div.loc[nc_ids].reset_index(), crs=div.crs)

    imperv = catchment_impervious(div, args.cache_dir, year=args.year)
    n_nan = int(np.isnan(imperv).sum())
    if n_nan:
        raise ValueError(f"{n_nan} catchments got no valid NLCD pixel.")
    if imperv.min() < 0 or imperv.max() > 100:
        raise ValueError(
            f"Impervious cover out of [0, 100]: {imperv.min()} to {imperv.max()}.",
        )

    with netCDF4.Dataset(attrs_nc, 'a') as ds:
        if args.var_name in ds.variables:
            v = ds[args.var_name]
        else:
            v = ds.createVariable(args.var_name, 'f4', ds['divide_id'].dimensions)
        v.units = 'percent'
        v.long_name = f"Catchment mean impervious surface (NLCD {args.year}, MRLC WCS)"
        v[:] = imperv.astype(np.float32)
        if args.tercile_onehot:
            t1, t2 = np.percentile(imperv, [100 / 3, 200 / 3])
            classes = {
                'urban_low': imperv < t1,
                'urban_med': (imperv >= t1) & (imperv < t2),
                'urban_high': imperv >= t2,
            }
            for name, flag in classes.items():
                if name in ds.variables:
                    v = ds[name]
                else:
                    v = ds.createVariable(name, 'f4', ds['divide_id'].dimensions)
                v.long_name = (
                    f"One-hot {name.split('_')[1]} tercile of {args.var_name} "
                    f"(cutoffs {t1:.2f}, {t2:.2f} %)"
                )
                v[:] = flag.astype(np.float32)
            log.info("Wrote urban_* terciles (cutoffs %.2f, %.2f %%)", t1, t2)

    q = np.percentile(imperv, [0, 25, 50, 75, 90, 100])
    log.info(
        "%s: min %.1f, p25 %.1f, median %.1f, p75 %.1f, p90 %.1f, max %.1f",
        args.var_name,
        *q,
    )
    log.info("Wrote %s to %s (%d catchments)", args.var_name, attrs_nc, len(imperv))


if __name__ == '__main__':
    add_imperviousness()
