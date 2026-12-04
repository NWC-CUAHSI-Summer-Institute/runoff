"""Per-user local paths, loaded from config.yaml at the repo root."""

from pathlib import Path

import yaml

_REPO_ROOT = Path(__file__).resolve().parents[2]
_CONFIG_PATH = _REPO_ROOT / 'config.yaml'
if not _CONFIG_PATH.exists():
    _CONFIG_PATH = _REPO_ROOT / 'config.yaml.example'

with open(_CONFIG_PATH) as f:
    _config = yaml.safe_load(f)

# '${root}' is the user's data root; '${repo}' is this repository, for files
# that ship with it (e.g. data/gages2_1000km2.csv).
_root = str(_config['root']).rstrip('/')
_repo = str(_REPO_ROOT)
for _key, _value in _config.items():
    if isinstance(_value, str):
        _config[_key] = _value.replace('${root}', _root).replace('${repo}', _repo)

HYDROFABRIC_GPKG = Path(_config['hydrofabric_gpkg'])
EVENTS_CSV = Path(_config['events_csv'])
CACHE_DIR = Path(_config['cache_dir'])
STUDY_START = str(_config['study_start'])
STUDY_END = str(_config['study_end'])
HUC8_SHP = Path(_config['huc8_shp'])
GAGES_CSV = Path(_config['gages_csv'])
EVENT_OUTPUT_DIR = Path(_config['event_output_dir'])
