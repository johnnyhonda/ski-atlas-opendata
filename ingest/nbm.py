"""NOAA NBM CONUS (`ncep_nbm_conus`) point forecasts from Open-Meteo's open-data bucket, as the API gives them in
Ski Atlas's units (°F, mph, inch). The steps are in docs/mathematics.md: the grid (4.2), the cell (5), the
elevation correction (6), apparent temperature (12.3), units and digits (13). Verified against the API in the
Phase 0 trial (trial/nbm_parity.py) and by tests/parity_nbm.py for every point.

Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code.
"""
import json
from concurrent.futures import ThreadPoolExecutor

import fsspec
import numpy as np
import omfiles

from .numerics import f32, json_number, f32_text

MODEL = 'ncep_nbm_conus'
BUCKET = 'openmeteo/data/ncep_nbm_conus'
CHUNK = 313                       # hours per .om time chunk (meta.json chunk_time_length)
NX, NY = 2345, 1597
LAPSE = f32(0.0065)               # K/m
PAST_H = 48                       # hours kept before the run, so the API's past day is always covered

STORED = ['precipitation', 'temperature_2m', 'relative_humidity_2m', 'wind_speed_10m', 'wind_direction_10m',
          'wind_gusts_10m', 'cloud_cover', 'shortwave_radiation']
# What the file holds, with the API's decimals and units in Ski Atlas's units (temperature_unit=fahrenheit,
# wind_speed_unit=mph, precipitation_unit=inch). The 700 hPa fields and the freezing level aren't in NBM: the
# API returns null for them, with unit "undefined".
OUTPUT = {
    'precipitation': (3, 'inch'),
    'temperature_2m': (1, '°F'),
    'apparent_temperature': (1, '°F'),
    'relative_humidity_2m': (0, '%'),
    'wind_speed_10m': (1, 'mp/h'),
    'wind_direction_10m': (0, '°'),
    'wind_gusts_10m': (1, 'mp/h'),
    'cloud_cover': (0, '%'),
}
UNITS = {'fahrenheit', 'mph', 'inch'}


class Lcc:
    """Lambert conformal conic on a sphere, in Float32 like the API (docs/mathematics.md, 4.2)."""

    def __init__(self, lon0, lat0, lat1, lat2, radius):
        r = np.deg2rad
        self.lon0 = r(f32((lon0 + 180) % 360 - 180))
        p0, p1, p2 = r(f32(lat0)), r(f32(lat1)), r(f32(lat2))
        q = f32(np.pi / 4)
        if p1 == p2:
            self.n = np.sin(p1)
        else:
            self.n = np.log(np.cos(p1) / np.cos(p2)) / np.log(np.tan(q + p2 / 2) / np.tan(q + p1 / 2))
        self.F = (np.cos(p1) * np.power(np.tan(q + p1 / 2), self.n)) / self.n
        self.rho0 = self.F / np.power(np.tan(q + p0 / 2), self.n)
        self.R = f32(radius)

    def forward(self, lat, lon):
        phi, lam = np.deg2rad(f32(lat)), np.deg2rad(f32(lon))
        theta = self.n * (lam - self.lon0)
        p = self.F / np.power(np.tan(f32(np.pi / 4) + phi / 2), self.n)
        return self.R * p * np.sin(theta), self.R * (self.rho0 - p * np.cos(theta))

    def inverse(self, x, y):
        xs, ys = f32(x) / self.R, f32(y) / self.R
        theta = np.arctan2(xs, self.rho0 - ys) if self.n >= 0 else np.arctan2(-xs, ys - self.rho0)
        rho = (1 if self.n > 0 else -1) * np.sqrt(xs ** 2 + (self.rho0 - ys) ** 2)
        lat = np.rad2deg(2 * np.arctan(np.power(self.F / rho, 1 / self.n)) - f32(np.pi / 2))
        lon = np.rad2deg(self.lon0 + theta / self.n)
        return lat, (lon - 360 if lon > 180 else lon)


class Grid:
    """NBM CONUS: 2345 x 1597 cells of 2539.7 m, first cell 19.229 N 233.723 E."""
    dx = dy = f32(2539.7)

    def __init__(self):
        self.proj = Lcc(265 - 360, 0, 25, 25, 6371200)
        self.origin = self.proj.forward(19.229, 233.723 - 360)

    def xy(self, lat, lon):
        px, py = self.proj.forward(lat, lon)
        x, y = int(np.round((px - self.origin[0]) / self.dx)), int(np.round((py - self.origin[1]) / self.dy))
        return (x, y) if 0 <= x < NX and 0 <= y < NY else None

    def coords(self, x, y):
        lat, lon = self.proj.inverse(f32(x) * self.dx + self.origin[0], f32(y) * self.dy + self.origin[1])
        return lat, f32((lon + 180) % 360 - 180)

    def cell(self, lat, lon, elev, hsurf_window):
        """The API's cell (docs/mathematics.md, 5): (x, y, cell elevation), or None off the grid.
        hsurf_window(y0, y1, x0, x1) reads that part of HSURF."""
        c = self.xy(lat, lon)
        if c is None:
            return None
        x, y = c
        xs, ys = range(max(0, x - 1), min(NX, x + 2)), range(max(0, y - 1), min(NY, y + 2))
        block = hsurf_window(ys.start, ys.stop, xs.start, xs.stop)
        centre = block[y - ys.start, x - xs.start]
        if abs(centre - elev) <= 100:
            return x, y, float(centre)
        best, pos, best_elev = abs(centre - f32(elev)), (x, y), np.nan
        for j, yy in enumerate(ys):
            for i, xx in enumerate(xs):
                e = block[j, i]
                if np.isnan(e) or e <= -999:
                    continue
                clat, clon = self.coords(xx, yy)
                km = np.sqrt(f32((float(clat) - lat) ** 2 + (float(clon) - lon) ** 2)) * 111
                d = (0 if e >= 9999 else abs(e - f32(elev))) + km * 30
                if d < best and km < 50:
                    best, pos, best_elev = d, (xx, yy), e
        if np.isnan(best_elev) or best > 1500:
            return x, y, float(centre)
        return pos[0], pos[1], float(best_elev)


def apparent_temperature(t, rh, wind, sw):
    """Steadman's apparent temperature as the API computes it (docs/mathematics.md, 12.3): °C, %, m/s, W/m²."""
    w = wind * f32(0.75)
    e = rh / f32(100) * f32(6.105) * np.exp(f32(17.27) * t / (f32(237.7) + t))
    q = np.maximum(f32(0), f32(0.1) * (np.where(np.isnan(sw), f32(550), sw) - f32(550)))
    return t + f32(0.348) * e - f32(0.70) * w + f32(0.70) * (q / (w + f32(10))) - f32(4.25)


def to_site(var, v):
    """Ski Atlas's units, in Float32 as the API converts (docs/mathematics.md, 13)."""
    if var in ('temperature_2m', 'apparent_temperature'):
        return (v * f32(9)) / f32(5) + f32(32)
    if var == 'precipitation':
        return v / f32(25.4)
    if var in ('wind_speed_10m', 'wind_gusts_10m'):
        return v * f32(2.237)
    return v


class Source:
    """The bucket, read anonymously. The parts of HSURF read (each point's 3x3 cells: the whole grid takes
    40 s) are kept between runs of a warm Lambda."""
    _hsurf = {}

    def __init__(self, fs=None):
        self.fs = fs or fsspec.filesystem('s3', anon=True)

    def meta(self):
        return json.loads(self.fs.cat_file(f'{BUCKET}/static/meta.json'))

    def hsurf_window(self, y0, y1, x0, x1):
        k = (y0, y1, x0, x1)
        if k not in Source._hsurf:
            r = omfiles.OmFileReader.from_fsspec(self.fs, f'{BUCKET}/static/HSURF.om')
            Source._hsurf[k] = r.read_array((slice(y0, y1), slice(x0, x1)))
        return Source._hsurf[k]

    def series(self, var, cells, hours):
        """{cell: float32 values at each hour since the epoch} for one variable, NaN where the bucket has none.
        Each chunk file is opened once for every cell."""
        out = {c: np.full(len(hours), np.nan, dtype=np.float32) for c in cells}
        h0 = hours[0]
        for chunk in sorted({h // CHUNK for h in hours}):
            path = f'{BUCKET}/{var}/chunk_{chunk}.om'
            try:
                r = omfiles.OmFileReader.from_fsspec(self.fs, path)
            except Exception:
                if self.fs.exists(path):
                    raise
                continue
            lo, hi = max(h0, chunk * CHUNK), min(hours[-1] + 1, (chunk + 1) * CHUNK)
            for (x, y) in cells:
                s = r.read_array((slice(y, y + 1), slice(x, x + 1), slice(lo - chunk * CHUNK, hi - chunk * CHUNK)))
                out[(x, y)][lo - h0:hi - h0] = s.reshape(-1)
        return out


def current(source=None):
    """The run the model would be built from now: {run, modified}."""
    meta = (source or Source()).meta()
    return {'run': int(meta['last_run_initialisation_time']), 'modified': int(meta['last_run_modification_time'])}


def build(points, now_s, source=None, workers=8, only=None):
    """Every point's hourly forecast from the current run: hours from PAST_H before now to the end of the data.
    points: [{id, lat, lon, elevM}]; only: the stored fields to read (all by default; the record reads just
    temperature_2m), and what can be made from them is written. Returns {run, modified, start, hours, points:
    {id: {...}}, missing}.
    Raises RuntimeError if the bucket changed run while it was read (the caller tries again)."""
    src = source or Source()
    meta = src.meta()
    grid = Grid()
    start_h = int(now_s) // 3600 - PAST_H
    end_h = int(meta['data_end_time']) // 3600
    hours = list(range(start_h, end_h + 1))
    cells, missing = {}, []
    for p in points:
        c = grid.cell(p['lat'], p['lon'], p['elevM'], src.hsurf_window)
        if c is None:
            missing.append(p['id'])
        else:
            cells[p['id']] = c
    unique = sorted({(x, y) for x, y, _ in cells.values()})
    stored = [v for v in STORED if only is None or v in only]
    with ThreadPoolExecutor(workers) as ex:
        read = dict(zip(stored, ex.map(lambda v: src.series(v, unique, hours), stored)))
    after = src.meta()
    if after.get('last_run_modification_time') != meta.get('last_run_modification_time'):
        raise RuntimeError('the bucket changed run while it was read')
    return {'model': MODEL, 'run': int(meta['last_run_initialisation_time']),
            'modified': int(meta['last_run_modification_time']), 'start': start_h * 3600, 'hours': len(hours),
            'units': {var: unit for var, (_, unit) in OUTPUT.items() if only is None or var in only},
            'points': finish(points, cells, read, stored, grid), 'missing': missing}


def finish(points, cells, read, stored, grid):
    """Every point's file entry from the stored series at its cell: the elevation correction, apparent
    temperature, Ski Atlas's units and the API's digits. cells: {id: (x, y, cell elevation)}; read: {var: {(x, y):
    float32 values}} for the stored variables."""
    out = {}
    for p in points:
        if p['id'] not in cells:
            continue
        x, y, cell_elev = cells[p['id']]
        s = {v: read[v][(x, y)] for v in stored}
        if 'temperature_2m' in s:
            s['temperature_2m'] = s['temperature_2m'] + (f32(cell_elev) - f32(p['elevM'])) * LAPSE
        if all(v in s for v in ('temperature_2m', 'relative_humidity_2m', 'wind_speed_10m', 'shortwave_radiation')):
            s['apparent_temperature'] = apparent_temperature(s['temperature_2m'], s['relative_humidity_2m'],
                                                             s['wind_speed_10m'], s['shortwave_radiation'])
        lat, lon = grid.coords(x, y)
        out[p['id']] = {
            'cell': [x, y], 'cellElevM': cell_elev, 'latitude': f32_text(lat), 'longitude': f32_text(lon),
            'hourly': {var: [json_number(v, dec) for v in to_site(var, s[var])]
                       for var, (dec, _) in OUTPUT.items() if var in s},
        }
    return out
