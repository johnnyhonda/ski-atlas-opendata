"""Phase 0 trial: rebuild Open-Meteo's NBM point forecast from the open-data bucket and compare it with
the API, value for value.

Reads s3://openmeteo/data/ncep_nbm_conus (anonymous, AWS Open Data), picks the grid cell the way the API
does (a 3x3 search for the best elevation match), applies the API's 2 m temperature correction for the
requested elevation, converts to the units Ski Atlas asks for and compares every hour with the API.

Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code.
  grid:       Sources/App/Nbm/NbmDomain.swift, Domains/ProjectionGrid.swift, Domains/LambertConformalConic.swift
  cell:       Sources/App/Domains/Gridable.swift (findPointTerrainOptimised)
  elevation:  Sources/App/Helper/Reader/GenericReader.swift (0.0065 K/m)

Usage: .venv/bin/python -I trial/nbm_parity.py [--metric]
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

import fsspec
import numpy as np
import omfiles

UA = 'ski-atlas (https://github.com/johnnyhonda/ski-atlas)'
BUCKET = 'openmeteo/data/ncep_nbm_conus'
OUT = Path(__file__).resolve().parent.parent / 'out'

# The trial's points, as Ski Atlas asks for them (resorts.json point; elevM = round(ft * 0.3048))
POINTS = [
    {'id': 'steamboat', 'lat': 40.4562, 'lon': -106.7657, 'ft': 8737, 'tz': 'America/Denver'},
    {'id': 'alta', 'lat': 40.5884, 'lon': -111.6386, 'ft': 9895, 'tz': 'America/Denver'},
    {'id': 'jackson-hole', 'lat': 43.5979, 'lon': -110.8497, 'ft': 8368, 'tz': 'America/Denver'},
]
# The NBM variables Ski Atlas uses that the bucket has (the 700 hPa fields and freezing level it lacks)
VARS = ['precipitation', 'temperature_2m', 'relative_humidity_2m', 'wind_speed_10m', 'wind_direction_10m',
        'wind_gusts_10m', 'cloud_cover']
# Derived as the API does (Meteorology.swift apparentTemperature), from the corrected temperature
DERIVED = ['apparent_temperature']

f32 = np.float32


class Lcc:
    """Lambert conformal conic on a sphere, in Float32 like the API."""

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
    """NBM CONUS: 2345 x 1597 cells, 2539.7 m, first cell 19.229 N 233.723 E."""
    nx, ny, dx, dy = 2345, 1597, f32(2539.7), f32(2539.7)

    def __init__(self):
        self.proj = Lcc(265 - 360, 0, 25, 25, 6371200)
        self.origin = self.proj.forward(19.229, 233.723 - 360)

    def xy(self, lat, lon):
        px, py = self.proj.forward(lat, lon)
        return int(np.round((px - self.origin[0]) / self.dx)), int(np.round((py - self.origin[1]) / self.dy))

    def coords(self, x, y):
        lat, lon = self.proj.inverse(f32(x) * self.dx + self.origin[0], f32(y) * self.dy + self.origin[1])
        return float(lat), float((lon + 180) % 360 - 180)

    def cell(self, lat, lon, elev, hsurf):
        """The API's default (land) choice: the centre if within 100 m of the elevation asked for, else the
        best elevation match in the 3x3 around it, each km away costing 30 m."""
        x, y = self.xy(lat, lon)
        xs, ys = range(max(0, x - 1), min(self.nx, x + 2)), range(max(0, y - 1), min(self.ny, y + 2))
        block = hsurf[ys.start:ys.stop, xs.start:xs.stop]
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
                km = np.sqrt(f32((clat - lat) ** 2 + (clon - lon) ** 2)) * 111
                d = (0 if e >= 9999 else abs(e - f32(elev))) + km * 30
                if d < best and km < 50:
                    best, pos, best_elev = d, (xx, yy), e
        if np.isnan(best_elev) or best > 1500:
            return x, y, float(centre)
        return pos[0], pos[1], float(best_elev)


def api(pt, metric):
    q = {'latitude': pt['lat'], 'longitude': pt['lon'], 'elevation': round(pt['ft'] * 0.3048),
         'forecast_days': 16, 'past_days': 1, 'timezone': pt['tz'], 'models': 'ncep_nbm_conus',
         'hourly': ','.join(VARS + DERIVED)}
    if not metric:
        q.update(temperature_unit='fahrenheit', wind_speed_unit='mph', precipitation_unit='inch')
    url = 'https://api.open-meteo.com/v1/forecast?' + urllib.parse.urlencode(q)
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=30) as r:
        return json.load(r)


def read_series(fs, var, x, y, hours):
    """Values at grid cell (x, y) for each hour since the epoch; NaN where the bucket has none."""
    out = np.full(len(hours), np.nan, dtype=np.float32)
    for chunk in sorted({h // 313 for h in hours}):
        path = f'{BUCKET}/{var}/chunk_{chunk}.om'
        if not fs.exists(path):
            continue
        r = omfiles.OmFileReader.from_fsspec(fs, path)
        series = r.read_array((slice(y, y + 1), slice(x, x + 1), slice(0, 313))).reshape(-1)
        for i, h in enumerate(hours):
            if h // 313 == chunk:
                out[i] = series[h % 313]
    return out


# Units as Ski Atlas asks for them (stored: °C, mm, m/s)
def convert(var, v, metric):
    if var in ('temperature_2m', 'apparent_temperature'):
        return v if metric else v * 9 / 5 + 32
    if var == 'precipitation':
        return v if metric else v / 25.4
    if var.startswith('wind_speed') or var.startswith('wind_gusts'):
        return v * 3.6 if metric else v * 2.23694
    return v


def apparent_temperature(t, rh, wind, sw):
    """Steadman's apparent temperature as the API computes it, in Float32: °C, %, m/s, W/m² (550 when absent)."""
    w = wind * f32(0.75)
    e = rh / f32(100) * f32(6.105) * np.exp(f32(17.27) * t / (f32(237.7) + t))
    q = np.maximum(f32(0), f32(0.1) * (np.where(np.isnan(sw), f32(550), sw) - f32(550)))
    return t + f32(0.348) * e - f32(0.70) * w + f32(0.70) * (q / (w + f32(10))) - f32(4.25)


def decimals(values):
    return max((len(f'{v}'.split('.')[1]) if '.' in f'{v}' else 0) for v in values if v is not None)


def main():
    metric = '--metric' in sys.argv
    OUT.mkdir(exist_ok=True)
    fs = fsspec.filesystem('s3', anon=True)
    grid = Grid()
    t0 = time.time()
    hsurf = omfiles.OmFileReader.from_fsspec(fs, f'{BUCKET}/static/HSURF.om').read_array((slice(0, 1597), slice(0, 2345)))
    report = {'when': datetime.now(timezone.utc).isoformat(timespec='seconds'), 'units': 'metric' if metric else 'site',
              'points': []}
    for pt in POINTS:
        elev = round(pt['ft'] * 0.3048)
        x, y, cell_elev = grid.cell(pt['lat'], pt['lon'], elev, hsurf)
        a = api(pt, metric)
        tz = ZoneInfo(pt['tz'])
        hours = [int(datetime.fromisoformat(t).replace(tzinfo=tz).timestamp()) // 3600 for t in a['hourly']['time']]
        clat, clon = grid.coords(x, y)
        p = {'id': pt['id'], 'cell': [x, y], 'cell_elev_m': cell_elev, 'ours_latlon': [round(clat, 6), round(clon, 6)],
             'api_latlon': [a['latitude'], a['longitude']], 'vars': {}}
        series = {v: read_series(fs, v, x, y, hours) for v in VARS + ['shortwave_radiation']}
        series['temperature_2m'] = series['temperature_2m'] + (f32(cell_elev) - f32(elev)) * f32(0.0065)
        series['apparent_temperature'] = apparent_temperature(series['temperature_2m'], series['relative_humidity_2m'],
                                                              series['wind_speed_10m'], series['shortwave_radiation'])
        for var in VARS + DERIVED:
            raw = series[var]
            ours = convert(var, raw.astype(np.float64), metric)
            theirs = a['hourly'][var]
            dec = decimals(theirs)
            n = same = 0
            worst = (0.0, None)
            null_mismatch = 0
            for t, o, v in zip(a['hourly']['time'], ours, theirs):
                if v is None or np.isnan(o):
                    null_mismatch += (v is None) != bool(np.isnan(o))
                    continue
                n += 1
                if round(float(o), dec) == v:
                    same += 1
                d = abs(round(float(o), dec) - v)
                if d > worst[0]:
                    worst = (round(d, dec + 2), t)
            p['vars'][var] = {'api_decimals': dec, 'hours': n, 'identical': same, 'worst_diff': worst[0],
                              'worst_at': worst[1], 'null_mismatch': null_mismatch}
        report['points'].append(p)
    report['seconds'] = round(time.time() - t0, 1)
    path = OUT / f'nbm-parity-{report["units"]}.json'
    path.write_text(json.dumps(report, indent=1))
    for p in report['points']:
        print(f"{p['id']}: cell {p['cell']} elev {p['cell_elev_m']:.0f} m  ours {p['ours_latlon']}  api {p['api_latlon']}")
        for var, s in p['vars'].items():
            print(f"  {var:22} {s['identical']:>4}/{s['hours']:<4} identical  worst {s['worst_diff']} at {s['worst_at']}  nulls≠{s['null_mismatch']}")
    print(f'{report["seconds"]} s; report {path}')


if __name__ == '__main__':
    main()
