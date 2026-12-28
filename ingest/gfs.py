"""NOAA GFS (`gfs_global`) point forecasts from Open-Meteo's open-data bucket, as the API gives them in Ski Atlas's
units: GFS 0.13° for the surface, GFS 0.25° for what it lacks (700 hPa, gusts, freezing level), both hourly,
joined before wind and apparent temperature are derived on the 0.13° cell's elevation (ingest/det.py;
Open-Meteo's SupplementalReaderGroup).
"""
from . import det

MODEL = 'gfs_global'
DOMAINS = ['gfs013', 'gfs025']


def combine(hourly, cells, elev):
    raw = dict(hourly['gfs025'] or {})
    raw.update(hourly['gfs013'])
    return det.derive(raw, cells['gfs013'][2], elev)


def current(source=None):
    return det.current(DOMAINS, source)


def build(points, now_s, source=None, only=None):
    return det.build(MODEL, DOMAINS, combine, points, now_s, source, only=only)
