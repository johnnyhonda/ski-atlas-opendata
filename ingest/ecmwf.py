"""ECMWF IFS 0.25° (`ecmwf_ifs025`) point forecasts from Open-Meteo's open-data bucket, as the API gives them in
Ski Atlas's units: one domain, 3-hourly, interpolated to hourly (ingest/det.py; its shortwave radiation, which
feeds apparent temperature, by ingest/solar.py). The API has no freezing level for it, and neither does this.
"""
from . import det

MODEL = 'ecmwf_ifs025'
DOMAINS = ['ifs025']


def combine(hourly, cells, elev):
    return det.derive(hourly['ifs025'], cells['ifs025'][2], elev)


def current(source=None):
    return det.current(DOMAINS, source)


def build(points, now_s, source=None, only=None):
    return det.build(MODEL, DOMAINS, combine, points, now_s, source, only=only)
