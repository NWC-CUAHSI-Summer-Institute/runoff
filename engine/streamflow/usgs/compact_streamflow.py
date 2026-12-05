r"""Convert a dense streamflow.nc to one trace per event.

The old to_events.py layout, streamflow (event, time_step, gauge), stored
every gauge's discharge in every event window although each event is scored
at one gauge (25 GB for the 72k HUC8 events, about 48 GB of RAM with the
forcing in dMG). This writes streamflow (event, time_step) at each event's
own gauge (event_gage_id from the forcing file, matched by event_id); see
runoff.streamflow_nc. dMG's flash loaders read either layout.

Edit the CONFIG block at the top of this file to set all options, or
override per-invocation via CLI flags (see below).

@drworm
"""

import argparse
import logging
from pathlib import Path

from runoff import EVENTS_CSV
from runoff.streamflow_nc import compact_streamflow

log = logging.getLogger('compact-streamflow')


# CONFIG -------------------------- #
# Dense streamflow NetCDF to convert.
INPUT_NC = EVENTS_CSV.parent / 'streamflow.nc'

# Forcing NetCDF that gives each event's gauge (event_gage_id).
FORCING_NC = EVENTS_CSV.parent / 'forcing_15min.nc'

# Output path. None = INPUT_NC with '_event' appended to the stem.
OUTPUT_NC = None

# zlib compression level; 0 = uncompressed.
COMPLEVEL = 4
# -------------------------- #


def parse_args():
    """Parse command-line overrides for the CONFIG block above."""
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument('--input', type=Path, default=INPUT_NC)
    p.add_argument('--forcing', type=Path, default=FORCING_NC)
    p.add_argument('--output', type=Path, default=OUTPUT_NC)
    p.add_argument('--complevel', type=int, default=COMPLEVEL)
    args = p.parse_args()
    args.output = args.output or args.input.with_name(
        f'{args.input.stem}_event{args.input.suffix}',
    )
    return args


def main() -> None:
    """Run the dense -> per-event streamflow conversion."""
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    args = parse_args()
    if args.output.resolve() == args.input.resolve():
        raise ValueError("--output must differ from --input.")
    compact_streamflow(args.input, args.output, args.forcing, args.complevel)


if __name__ == '__main__':
    main()
