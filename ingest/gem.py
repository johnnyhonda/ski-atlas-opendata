"""Environment Canada's GEM (`gem_seamless`) point forecasts from Open-Meteo's open-data bucket, as the API gives
them in Ski Atlas's units: HRDPS continental, RDPS 10 km, GDPS 15 km and GDPS 15 km's upper levels (3-hourly),
each derived on its own cell, then combined highest first: where a lower one takes over, the last 3 hours of the
higher one are blended toward it (ingest/det.py smooth_fill; Open-Meteo's MultiDomains.hourlyToMultiSameType).
HRDPS doesn't reach every point (Steamboat and Alta are just south of it); GDPS covers them all and sets the run.
The API has no freezing level for it, and neither does this.
"""
from . import det

MODEL = 'gem_seamless'
DOMAINS = ['gdps15', 'hrdps', 'rdps10', 'gdps15up']   # the main one first (det.build); combined in RANK order
RANK = ['hrdps', 'rdps10', 'gdps15', 'gdps15up']


def combine(hourly, cells, elev):
    out = {}
    for dom in RANK:
        if hourly[dom] is None:
            continue
        derived = det.derive(hourly[dom], cells[dom][2], elev)
        for v, lo in derived.items():
            out[v] = lo.copy() if v not in out else det.smooth_fill(out[v], lo)
    return out


def current(source=None):
    return det.current(DOMAINS, source)


def build(points, now_s, source=None, only=None):
    return det.build(MODEL, DOMAINS, combine, points, now_s, source, only=only)
