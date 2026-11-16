"""Declared-data loading.

All sectors, pairs, stations and binding constants live in
JSON files under config/ at the repository root, transcribed
from the design documents. Logic in this package reads them;
no design constant is hard-coded in a module.
"""

import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
CONFIG_DIR = REPO_ROOT / "config"


def _load(name, config_dir=None):
    path = (Path(config_dir) if config_dir else CONFIG_DIR) / name
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def load_stations(config_dir=None):
    return _load("stations.json", config_dir)


def load_pairs(config_dir=None):
    return _load("pairs.json", config_dir)


def load_sectors(config_dir=None):
    return _load("sectors.json", config_dir)


def load_binding(config_dir=None):
    return _load("binding.json", config_dir)


def load_radar_config(config_dir=None):
    return _load("radar.json", config_dir)


def station_index(stations_doc):
    """Map station id -> station record, across all layers."""
    idx = {}
    for layer in stations_doc.get("layers", {}).values():
        for st in layer:
            idx[st["id"]] = st
    return idx
