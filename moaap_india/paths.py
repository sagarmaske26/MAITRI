"""Locations of external input data (not part of this repository).
Set them in config/paths_local.json (not tracked by git; copy config/paths_example.json) or with environment
variables of the same name. {year} in a value is replaced by the season year."""
import json, os
_HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_CFG = {}
_f = os.path.join(_HERE, 'config', 'paths_local.json')
if os.path.exists(_f):
    _CFG = json.load(open(_f))


def get(key, year=None):
    v = os.environ.get(key, _CFG.get(key))
    if v is None:
        raise KeyError(f'{key} not set: add it to config/paths_local.json (see config/paths_example.json)')
    return v.format(year=year) if year is not None else v
