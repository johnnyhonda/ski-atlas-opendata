"""Phase 0 trial: rebuild Open-Meteo's ECMWF IFS 0.25°, GFS (gfs_global) and GEM (gem_seamless) hourly point
forecasts from the open-data bucket, for all twelve hourly variables Ski Atlas asks for, and compare them with
the API value for value (as the API's JSON writes them).

Reads s3://openmeteo/data/<domain> (anonymous, AWS Open Data). Each step names the Open-Meteo code (AGPL-3.0)
read as the reference for what it does; the code here is our own.

  models       Controllers/ForecastapiController.swift: ecmwf_ifs025 = one domain (ifs025);
               gfs_global = gfs013 with gfs025 supplementing the variables gfs013 lacks, mixed before
               deriving (SupplementalReaderGroup); gem_seamless = each of hrdps_continental, rdps_10km, (old
               regional), gdps_15km, (old global), gdps_15km_upper_level derived on its own, then combined
               highest first (DomainReaderMapping, MultiDomains.hourlyToMultiSameType)
  combining    Helper/Reader/GenericReaderMixerRaw.swift combined(withLowerPriority:) / integrateIfNaNSmooth:
               fill a gap from the lower source and blend the 3 steps before the hand-over
  grids        Ecmwf/EcmwfDomain.swift, Gfs/GfsDomain.swift, Gem/GemDomain.swift; Domains/RegularGrid.swift,
               ProjectionGrid.swift, RotatedLatLon.swift
  cell         Domains/Gridable.swift findPointTerrainOptimised (each domain on its own, same target elevation)
  reading      Helper/Reader/GenericReader.swift readAndInterpolate / forInterpolationTo / scale; the
               temperature correction (0.0065 K/m) after temporal interpolation
  interpolate  Helper/Interpolation.swift (hermite with its edge rules, backwards_sum, linearDegrees), the
               types per variable in Ecmwf/EcmwfVariable.swift and Gem/GemVariable.swift; padding in
               Helper/Reader/GenericDomain.swift
  derive       Controllers/VariableHourly.swift getDeriverMap: stored fields as they are (radiation >= 0),
               wind speed/direction from u/v, apparent temperature; Helper/Meteorology.swift;
               the atan2 approximation in Sources/CHelper/src/shim.c windirectionFast (mazzo.li's polynomial)
  units        Helper/SiUnit.swift convertAndRound; JSON digits: Helper/Writer/JsonWriter.swift with
               OmTime/NumberExtensions.swift Float.formatted(decimals:)

  solar        ECMWF's 3-hourly shortwave radiation to hourly: Helper/Interpolation.swift
               interpolateSolarBackwards, in trial/solar.py (it feeds apparent temperature above 550 W/m²)

Usage:
  .venv/bin/python -I trial/det_parity.py            # take a snapshot (API replies + bucket reads), compare
  .venv/bin/python -I trial/det_parity.py --snap DIR # compare an existing snapshot again (no downloads)
  # ECMWF over past dates, with shortwave_radiation too (the solar interpolation on sunny hours):
  .venv/bin/python -I trial/det_parity.py --history 2026-06-15..2026-06-21 --endpoint historical
  .venv/bin/python -I trial/det_parity.py --history 2026-09-25..2026-10-01 --endpoint forecast
"""
import concurrent.futures as cf
import json
import math
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

import fsspec
import numpy as np
import omfiles

sys.path.insert(0, str(Path(__file__).resolve().parent))
import solar  # noqa: E402

UA = 'ski-atlas (https://github.com/johnnyhonda/ski-atlas)'
OUT = Path(__file__).resolve().parent.parent / 'out' / 'det'
f32 = np.float32
PI = f32(math.pi)

POINTS = [
    {'id': 'steamboat', 'lat': 40.4562, 'lon': -106.7657, 'ft': 8737, 'tz': 'America/Denver'},
    {'id': 'alta', 'lat': 40.5884, 'lon': -111.6386, 'ft': 9895, 'tz': 'America/Denver'},
    {'id': 'jackson-hole', 'lat': 43.5979, 'lon': -110.8497, 'ft': 8368, 'tz': 'America/Denver'},
]
# Ski Atlas's HOURLY_VARS (core/forecast/forecast-data.js) and its global-models request (forecastQuery('global'))
HOURLY_VARS = ['precipitation', 'temperature_2m', 'temperature_700hPa', 'apparent_temperature', 'relative_humidity_2m',
               'wind_speed_10m', 'wind_direction_10m', 'wind_gusts_10m', 'cloud_cover', 'freezing_level_height',
               'wind_direction_700hPa', 'wind_speed_700hPa']
MODELS = ['ecmwf_ifs025', 'gfs_global', 'gem_seamless']


def d2r(x):
    return f32(x) * PI / f32(180)


def r2d(x):
    return f32(x) * f32(180) / PI


def roundf(x):
    """C roundf / Swift rounded(): half away from zero, exactly (float64 arithmetic on float32 values)."""
    x = np.asarray(x, dtype=np.float64)
    return (np.sign(x) * np.floor(np.abs(x) + 0.5)).astype(np.float32)


# --- grids ----------------------------------------------------------------------------------------------------

class RegularGrid:
    def __init__(self, nx, ny, lat_min, lon_min, dx, dy):
        self.nx, self.ny = nx, ny
        self.lat_min, self.lon_min, self.dx, self.dy = f32(lat_min), f32(lon_min), f32(dx), f32(dy)

    def xy(self, lat, lon):
        x = int(roundf((f32(lon) - self.lon_min) / self.dx))
        y = int(roundf((f32(lat) - self.lat_min) / self.dy))
        if f32(self.nx) * self.dx >= 359:
            x = 0 if x == -1 else self.nx - 1 if x in (self.nx, self.nx + 1) else x
        if f32(self.ny) * self.dy >= 179:
            y = 0 if y == -1 else self.ny - 1 if y == self.ny else y
        if x < 0 or y < 0 or x >= self.nx or y >= self.ny:
            return None
        return x, y

    def coords(self, x, y):
        return self.lat_min + f32(y) * self.dy, self.lon_min + f32(x) * self.dx


class RotatedLatLon:
    def __init__(self, latitude, longitude):
        self.theta = d2r(f32(90) + f32(latitude))
        self.phi = d2r(longitude)

    def forward(self, lat, lon):
        lo, la = d2r(lon), d2r(lat)
        x, y, z = np.cos(lo) * np.cos(la), np.sin(lo) * np.cos(la), np.sin(la)
        t, p = self.theta, self.phi
        x2 = np.cos(t) * np.cos(p) * x + np.cos(t) * np.sin(p) * y + np.sin(t) * z
        y2 = -np.sin(p) * x + np.cos(p) * y
        z2 = -np.sin(t) * np.cos(p) * x - np.sin(t) * np.sin(p) * y + np.cos(t) * z
        return f32(-1) * r2d(np.arctan2(y2, x2)), f32(-1) * r2d(np.arcsin(z2))

    def inverse(self, x, y):
        lo, la, t = d2r(x), d2r(y), self.theta
        lat2 = f32(-1) * np.arcsin(np.cos(t) * np.sin(la) - np.cos(lo) * np.sin(t) * np.cos(la))
        lon2 = f32(-1) * (np.arctan2(np.sin(lo), np.tan(la) * np.sin(t) + np.cos(lo) * np.cos(t)) - self.phi)
        return r2d(lat2), np.fmod(r2d(lon2) + f32(180), f32(360)) - f32(180)


class ProjectionGrid:
    def __init__(self, nx, ny, proj, origin, dx, dy):
        self.nx, self.ny, self.proj = nx, ny, proj
        self.origin, self.dx, self.dy = origin, f32(dx), f32(dy)

    @classmethod
    def corners(cls, nx, ny, lat, lon, proj):
        sw, ne = proj.forward(lat[0], lon[0]), proj.forward(lat[1], lon[1])
        return cls(nx, ny, proj, sw, (ne[0] - sw[0]) / f32(nx - 1), (ne[1] - sw[1]) / f32(ny - 1))

    def xy(self, lat, lon):
        px, py = self.proj.forward(lat, lon)
        x, y = roundf((px - self.origin[0]) / self.dx), roundf((py - self.origin[1]) / self.dy)
        if not (np.isfinite(x) and np.isfinite(y)) or x < 0 or y < 0 or x >= self.nx or y >= self.ny:
            return None
        return int(x), int(y)

    def coords(self, x, y):
        lat, lon = self.proj.inverse(f32(x) * self.dx + self.origin[0], f32(y) * self.dy + self.origin[1])
        return lat, np.fmod(lon + f32(180), f32(360)) - f32(180)


GLOBAL_025 = RegularGrid(1440, 721, -90, -180, f32(360) / f32(1440), f32(180) / f32(720))
GDPS_015 = RegularGrid(2400, 1201, -90, -180, 0.15, 0.15)
# Each domain: bucket folder, grid, the time step of its stored series
DOMAINS = {
    'ifs025': {'path': 'ecmwf_ifs025', 'grid': GLOBAL_025},
    'gfs013': {'path': 'ncep_gfs013', 'grid': RegularGrid(3072, 1536, f32(-0.11714935) * f32(1536 - 1) / f32(2), -180,
                                                          f32(360) / f32(3072), 0.11714935)},
    'gfs025': {'path': 'ncep_gfs025', 'grid': GLOBAL_025},
    'hrdps': {'path': 'cmc_gem_hrdps', 'grid': ProjectionGrid.corners(
        2540, 1290, (39.626034, 47.876457), (-133.62952, -40.708557), RotatedLatLon(-36.0885, 245.305))},
    'rdps10': {'path': 'cmc_gem_rdps_10km', 'grid': ProjectionGrid(
        1140, 1045, RotatedLatLon(f32(-31.7583) * f32(-1), f32(267.597) + f32(180) - f32(360)),
        (f32(306.141) - f32(360), f32(-48.806)), 0.090298, 0.090298)},
    'gdps15': {'path': 'cmc_gem_gdps_15km', 'grid': GDPS_015},
    # its static files are gdps_15km's (GemDomain.domainRegistryStatic)
    'gdps15up': {'path': 'cmc_gem_gdps_15km_upper_level', 'grid': GDPS_015, 'static': 'cmc_gem_gdps_15km'},
}

# Stored fields read per domain, with how the API interpolates each to hourly when the domain is coarser
# (EcmwfVariable.interpolation, GemVariable.interpolation; hourly domains are read as stored)
H = ('hermite', None)
H100 = ('hermite', (0, 100))
HPOS = ('hermite', (0, 10e9))
READS = {
    'ifs025': {'precipitation': ('backwards_sum', None), 'temperature_2m': H, 'temperature_700hPa': H,
               'relative_humidity_2m': H100, 'wind_u_component_10m': H, 'wind_v_component_10m': H,
               'wind_gusts_10m': HPOS, 'cloud_cover': H100, 'wind_u_component_700hPa': H,
               'wind_v_component_700hPa': H, 'shortwave_radiation': ('solar', None)},
    'gfs013': {v: None for v in ['precipitation', 'temperature_2m', 'relative_humidity_2m', 'wind_u_component_10m',
                                 'wind_v_component_10m', 'cloud_cover', 'shortwave_radiation']},
    'gfs025': {v: None for v in ['temperature_700hPa', 'wind_gusts_10m', 'freezing_level_height',
                                 'wind_u_component_700hPa', 'wind_v_component_700hPa']},
    **{d: {v: None for v in ['precipitation', 'temperature_2m', 'temperature_700hPa', 'relative_humidity_2m',
                             'wind_speed_10m', 'wind_direction_10m', 'wind_gusts_10m', 'cloud_cover',
                             'wind_speed_700hPa', 'wind_direction_700hPa', 'shortwave_radiation']}
       for d in ['hrdps', 'rdps10', 'gdps15']},
    'gdps15up': {'temperature_700hPa': H, 'wind_speed_700hPa': HPOS, 'wind_direction_700hPa': ('linear_degrees', None)},
}


def cell(grid, lat, lon, elev, hsurf_window):
    """Gridable.findPointTerrainOptimised: the nearest cell if within 100 m of the elevation asked for, else
    the best match in the 3x3 around it, each km away costing 30 m. hsurf_window(y0, y1, x0, x1) reads HSURF."""
    c = grid.xy(lat, lon)
    if c is None:
        return None
    x, y = c
    x0, x1, y0, y1 = max(0, x - 1), min(grid.nx, x + 2), max(0, y - 1), min(grid.ny, y + 2)
    block = hsurf_window(y0, y1, x0, x1)
    centre = block[y - y0, x - x0]
    if abs(centre - f32(elev)) <= 100:
        return x, y, float(centre)
    best, pos, best_elev = abs(centre - f32(elev)), (x, y), np.nan
    for j in range(y1 - y0):
        for i in range(x1 - x0):
            e = block[j, i]
            if np.isnan(e) or e <= -999:
                continue
            clat, clon = grid.coords(x0 + i, y0 + j)
            km = np.sqrt(f32((clat - f32(lat)) ** 2 + (clon - f32(lon)) ** 2)) * f32(111)
            d = (f32(0) if e >= 9999 else abs(e - f32(elev))) + km * f32(30)
            if d < best and km < 50:
                best, pos, best_elev = d, (x0 + i, y0 + j), e
    if np.isnan(best_elev) or best > 1500:
        return x, y, float(centre)
    return pos[0], pos[1], float(best_elev)


# --- interpolation (Helper/Interpolation.swift) ----------------------------------------------------------------

def herm(A, B, C, D, f):
    """Interpolations.hermite (Helper/BiasCorrection.swift): B at fraction 0, C at 1, else the cubic."""
    if f == 0:
        return B
    if f == 1:
        return C
    two, three, five = f32(2), f32(3), f32(5)
    a = -A / two + (three * B) / two - (three * C) / two + D / two
    b = A - (five * B) / two + two * C - D / two
    c = -A / two + C / two
    return a * f * f * f + b * f * f + c * f + B


def interpolate(kind, low, low_start, dt, hours, scale, latlon=None):
    """low: the stored series at dt seconds from low_start; hours: target epoch seconds (hourly); latlon: the
    model cell's coordinates (solar only)."""
    typ, bounds = kind
    if typ == 'solar':
        return solar.interpolate_solar(low, low_start, dt, hours, scale, latlon[0], latlon[1])
    out = np.full(len(hours), np.nan, dtype=np.float32)
    n = len(low)
    for k, t in enumerate(hours):
        if typ == 'backwards_sum':
            i = min((t - 3600) // dt + 1 - low_start // dt, n - 1)
            out[k] = low[i] * (f32(3600) / f32(dt))
            continue
        i = (t - low_start) // dt
        frac = f32(t % dt) / f32(dt)
        if typ == 'hermite':
            B = low[i]
            C = low[i + 1] if i + 1 < n else f32(np.nan)
            if frac != 0 and np.isnan(C):
                continue
            A = B if i - 1 < 0 or np.isnan(low[i - 1]) else low[i - 1]
            D = C if i + 2 >= n else (B if np.isnan(low[i + 2]) else low[i + 2])
            h = roundf(herm(A, B, C, D, frac) * scale) / scale
            if bounds is not None:
                h = min(max(h, f32(bounds[0])), f32(bounds[1]))
            out[k] = h
        elif typ == 'linear_degrees':
            A = low[i]
            B = A if frac == 0 or i + 1 >= n else low[i + 1]
            A2 = A + f32(360) if (abs(B - A) > 180 and A < B) else A
            B2 = B + f32(360) if (abs(B - A) > 180 and A > B) else B
            h = np.fmod(A2 * (f32(1) - frac) + B2 * frac, f32(360))
            out[k] = roundf(h * scale) / scale
    return out


def padded_range(kind, start, end, dt):
    """forInterpolationTo: the stored steps to read for target hours [start, end)."""
    typ = kind[0]
    pad = {'hermite': 2, 'linear_degrees': 1, 'backwards_sum': 1, 'solar': 2}[typ]
    shift = dt // 2 - 3600 // 2 if typ == 'solar' else 0
    s = ((start + shift) // dt) * dt - dt * (pad - 1)
    e = -(-(end + shift) // dt) * dt + dt * pad
    return s, e


# --- derivations (Meteorology.swift, shim.c) ---------------------------------------------------------------------

def fmaf(a, b, c):
    return f32(np.float64(a) * np.float64(b) + np.float64(c))


A1, A3, A5, A7, A9, A11 = (f32(v) for v in (0.99997726, -0.33262347, 0.19354346, -0.11643287, 0.05265332, -0.01172120))
PI_2 = f32(math.pi / 2)


def wind_direction(u, v, contract=False):
    """The fast atan2 approximation the API uses (ys = u, xs = v), in Float32."""
    out = np.full(len(u), np.nan, dtype=np.float32)
    for i, (y, x) in enumerate(zip(u, v)):
        if np.isnan(y) or np.isnan(x):
            continue
        if x == 0:
            out[i] = 90 if y < 0 else 270
            continue
        if y == 0:
            out[i] = 360 if x < 0 else 180
            continue
        swap = abs(x) < abs(y)
        a = (x / y) if swap else (y / x)
        sq = a * a
        res = a * fmaf(sq, fmaf(sq, fmaf(sq, fmaf(sq, fmaf(sq, A11, A9), A7), A5), A3), A1)
        if swap:
            res = f32(math.copysign(PI_2, a)) - res
        if x < 0:
            res = f32(math.copysign(PI, y)) + res
        k = f32(180) / PI
        out[i] = fmaf(res, k, f32(180)) if contract else res * k + f32(180)
    return out


def apparent_temperature(t, rh, wind, sw):
    w = wind * f32(0.75)
    e = rh / f32(100) * f32(6.105) * np.exp(f32(17.27) * t / (f32(237.7) + t))
    q = np.maximum(f32(0), f32(0.1) * (np.where(np.isnan(sw), f32(550), sw) - f32(550)))
    return t + f32(0.348) * e - f32(0.70) * w + f32(0.70) * (q / (w + f32(10))) - f32(4.25)


def smooth_fill(hi, lo):
    """integrateIfNaNSmooth: fill hi's gaps from lo and blend the 3 steps before each hand-over."""
    out = hi.copy()
    width, steps = 3, 3
    for x in range(len(lo) - 1, -1, -1):
        steps += 1
        if np.isnan(lo[x]):
            continue
        if np.isnan(out[x]):
            steps = 0
            out[x] = lo[x]
            continue
        if steps > width:
            continue
        out[x] = (lo[x] * f32(width + 1 - steps) + out[x] * f32(steps)) / f32(width + 1)
    return out


# --- units and JSON digits (SiUnit.swift, NumberExtensions.swift) ------------------------------------------------

UNIT = {'precipitation': 'mm', 'temperature_2m': 'C', 'temperature_700hPa': 'C', 'apparent_temperature': 'C',
        'relative_humidity_2m': '%', 'wind_speed_10m': 'ms', 'wind_direction_10m': 'deg', 'wind_gusts_10m': 'ms',
        'cloud_cover': '%', 'freezing_level_height': 'm', 'wind_direction_700hPa': 'deg', 'wind_speed_700hPa': 'ms',
        'shortwave_radiation': 'W/m2'}


def convert(var, v, site):
    u = UNIT[var]
    if u == 'C' and site:
        return (v * f32(9)) / f32(5) + f32(32)
    if u == 'ms':
        return v * (f32(2.237) if site else f32(3.6))
    if u == 'mm' and site:
        return v / f32(25.4)
    if u == 'm' and site:
        return v * f32(3.280839895)
    return v


def formatted(v, decimals):
    if not np.isfinite(v):
        return 'null'
    if decimals == 0:
        return str(int(roundf(v)))
    factor = 10 ** decimals
    scaled = int(roundf(f32(abs(v)) * f32(factor)))
    s = f'{scaled // factor}.{scaled % factor:0{decimals}d}'
    return '-' + s if v < 0 else s


# --- reading the bucket ----------------------------------------------------------------------------------------

class CountingFs:
    """The two calls omfiles makes (cat_file, size), counting the bytes fetched."""

    def __init__(self, fs):
        self.fs, self.bytes, self.requests = fs, 0, 0

    def cat_file(self, path, start=None, end=None, **kw):
        data = self.fs.cat_file(path, start=start, end=end, **kw)
        self.bytes += len(data)
        self.requests += 1
        return data

    def size(self, path):
        return self.fs.size(path)

    def __getattr__(self, name):
        return getattr(self.fs, name)


class Bucket:
    def __init__(self):
        self.fs = CountingFs(fsspec.filesystem('s3', anon=True))
        self.meta = {}
        self.reads = 0

    def info(self, dom):
        path = DOMAINS[dom]['path']
        if dom not in self.meta:
            with self.fs.open(f'openmeteo/data/{path}/static/meta.json') as f:
                self.meta[dom] = json.load(f)
        return self.meta[dom]

    def hsurf(self, dom):
        static = DOMAINS[dom].get('static', DOMAINS[dom]['path'])
        r = omfiles.OmFileReader.from_fsspec(self.fs, f'openmeteo/data/{static}/static/HSURF.om')
        return lambda y0, y1, x0, x1: r.read_array((slice(y0, y1), slice(x0, x1)))

    def chunk(self, dom, var, n, x, y):
        """One chunk's series at a cell, with the file's scale factor; NaN if the file doesn't exist."""
        m = self.info(dom)
        path = f'openmeteo/data/{DOMAINS[dom]["path"]}/{var}/chunk_{n}.om'
        try:
            r = omfiles.OmFileReader.from_fsspec(self.fs, path)
        except Exception:
            return np.full(m['chunk_time_length'], np.nan, dtype=np.float32), None
        a = r.read_array((slice(y, y + 1), slice(x, x + 1), slice(0, r.shape[2]))).reshape(-1).astype(np.float32)
        self.reads += 1
        return a, float(r.scale_factor)


def read_point(bucket, pt, start, end, domains=None):
    """Every stored series the models need at this point, on each domain's own cell."""
    elev = round(pt['ft'] * 0.3048)
    reads = {d: v for d, v in READS.items() if domains is None or d in domains}
    out = {}
    jobs = {}
    with cf.ThreadPoolExecutor(16) as ex:
        cells = {d: ex.submit(cell, DOMAINS[d]['grid'], pt['lat'], pt['lon'], elev, bucket.hsurf(d)) for d in reads}
        cells = {d: c.result() for d, c in cells.items()}
        for d, variables in reads.items():
            if cells[d] is None:
                continue
            x, y, _ = cells[d]
            m = bucket.info(d)
            dt, length = m['temporal_resolution_seconds'], m['chunk_time_length']
            for var, kind in variables.items():
                s, e = padded_range(kind, start, end, dt) if kind else (start, end)
                steps = range(s // dt, -(-e // dt))
                for n in sorted({st // length for st in steps}):
                    jobs[(d, var, n)] = ex.submit(bucket.chunk, d, var, n, x, y)
        chunks = {k: j.result() for k, j in jobs.items()}
    for d, variables in reads.items():
        if cells[d] is None:
            out[d] = None
            continue
        m = bucket.info(d)
        dt, length = m['temporal_resolution_seconds'], m['chunk_time_length']
        series = {}
        for var, kind in variables.items():
            s, e = padded_range(kind, start, end, dt) if kind else (start, end)
            steps = list(range(s // dt, -(-e // dt)))
            vals = np.array([chunks[(d, var, st // length)][0][st % length] for st in steps], dtype=np.float32)
            scales = {chunks[(d, var, st // length)][1] for st in steps} - {None}
            series[var] = {'start': s, 'dt': dt, 'values': vals.tolist(), 'scale': scales.pop() if scales else None}
        out[d] = {'cell': list(cells[d]), 'series': series}
    return out


# --- the models ------------------------------------------------------------------------------------------------

def domain_hourly(dom_data, dom, hours):
    """GenericReader.readAndInterpolate for each stored field of one domain, on the target hours (SI units)."""
    res = {}
    x, y = dom_data['cell'][0], dom_data['cell'][1]
    latlon = DOMAINS[dom]['grid'].coords(x, y)
    for var, kind in READS[dom].items():
        s = dom_data['series'][var]
        low = np.array(s['values'], dtype=np.float32)
        if kind is None:
            idx = [(t - s['start']) // s['dt'] for t in hours]
            res[var] = low[idx]
        else:
            scale = f32(s['scale']) if s['scale'] else f32(1)
            res[var] = interpolate(kind, low, s['start'], s['dt'], hours, scale, latlon)
    return res


def correct(t, cell_elev, elev):
    return t + (f32(cell_elev) - f32(elev)) * f32(0.0065)


def derive(raw, cell_elev, elev, contract):
    """VariableHourly.getDeriverMap for the variables Ski Atlas asks for, from one source's hourly fields."""
    out = {}
    t2 = correct(raw['temperature_2m'], cell_elev, elev) if 'temperature_2m' in raw else None
    if t2 is not None:
        out['temperature_2m'] = t2
    for v in ['precipitation', 'relative_humidity_2m', 'wind_gusts_10m', 'cloud_cover', 'temperature_700hPa',
              'freezing_level_height', 'wind_speed_10m', 'wind_direction_10m', 'wind_speed_700hPa',
              'wind_direction_700hPa']:
        if v in raw:
            out[v] = raw[v]
    for lvl in ['10m', '700hPa']:
        u, w = raw.get(f'wind_u_component_{lvl}'), raw.get(f'wind_v_component_{lvl}')
        if u is not None and w is not None:
            out[f'wind_speed_{lvl}'] = np.sqrt(u * u + w * w)
            out[f'wind_direction_{lvl}'] = wind_direction(u, w, contract)
    sw = raw.get('shortwave_radiation')
    if sw is not None:
        sw = np.where(np.isnan(sw), sw, np.maximum(sw, f32(0)))
        out['shortwave_radiation'] = sw
    if t2 is not None and 'relative_humidity_2m' in out and 'wind_speed_10m' in out and sw is not None:
        out['apparent_temperature'] = apparent_temperature(t2, out['relative_humidity_2m'], out['wind_speed_10m'], sw)
    return out


def build(snap_point, hours, elev, contract):
    """Our hourly series for each model and variable (SI), NaN where the API has none."""
    n = len(hours)
    nan = np.full(n, np.nan, dtype=np.float32)
    res = {}
    # ECMWF IFS 0.25°: one domain
    d = snap_point['ifs025']
    res['ecmwf_ifs025'] = derive(domain_hourly(d, 'ifs025', hours), d['cell'][2], elev, contract)
    if 'gfs013' not in snap_point:  # a history snapshot: ECMWF only
        return res
    # GFS: gfs013 first, gfs025 for what gfs013 lacks, mixed raw, then derived on gfs013's cell elevation
    a, b = snap_point['gfs013'], snap_point['gfs025']
    raw = domain_hourly(b, 'gfs025', hours)
    raw.update(domain_hourly(a, 'gfs013', hours))
    res['gfs_global'] = derive(raw, a['cell'][2], elev, contract)
    # GEM seamless: derive each domain, then combine highest first with smooth hand-overs
    gem = {}
    for dom in ['hrdps', 'rdps10', 'gdps15', 'gdps15up']:
        d = snap_point.get(dom)
        if d is None:
            continue
        derived = derive(domain_hourly(d, dom, hours), d['cell'][2], elev, contract)
        for v in HOURLY_VARS:
            lo = derived.get(v, nan)
            gem[v] = lo.copy() if v not in gem else smooth_fill(gem[v], lo)
    res['gem_seamless'] = gem
    return res


# --- API -------------------------------------------------------------------------------------------------------

HISTORY_MODELS = ['ecmwf_ifs025']
HISTORY_VARS = HOURLY_VARS + ['shortwave_radiation']
HOSTS = {'forecast': 'api.open-meteo.com', 'historical': 'historical-forecast-api.open-meteo.com'}


def api_url(pt, site, history=None, endpoint='forecast'):
    """Ski Atlas's global-models request; with history (start, end dates), ECMWF over those dates with
    shortwave_radiation added, from the endpoint named."""
    q = {'latitude': pt['lat'], 'longitude': pt['lon'], 'elevation': round(pt['ft'] * 0.3048)}
    if history:
        q.update(start_date=history[0], end_date=history[1], timezone=pt['tz'], hourly=','.join(HISTORY_VARS),
                 models=','.join(HISTORY_MODELS))
    else:
        q.update(forecast_days=16, timezone=pt['tz'], past_days=1, hourly=','.join(HOURLY_VARS), models=','.join(MODELS))
    if site:
        q.update(temperature_unit='fahrenheit', wind_speed_unit='mph', precipitation_unit='inch')
    return f'https://{HOSTS[endpoint]}/v1/forecast?' + urllib.parse.urlencode(q)


def api_hours(d):
    """The API's hourly times as epoch seconds. Its local times use one fixed offset for the whole reply
    (utc_offset_seconds), not the zone's daylight-saving rules: e.g. GMT-7 for America/Denver in June too."""
    off = int(d['utc_offset_seconds'])
    return [int(datetime.fromisoformat(t).replace(tzinfo=timezone.utc).timestamp()) - off for t in d['hourly']['time']]


def fetch(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
        return r.read().decode()


def tokens(text):
    """The API's values exactly as written (strings), per hourly key."""
    d = json.loads(text, parse_float=str, parse_int=str)
    return d, {k: ['null' if v is None else v for v in vals] for k, vals in d['hourly'].items()}


def modification_times(bucket):
    out = {}
    for dom in DOMAINS:
        bucket.meta.pop(dom, None)
        out[dom] = bucket.info(dom)['last_run_modification_time']
    return out


def snapshot(history=None, endpoint='forecast'):
    bucket = Bucket()
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    snap = OUT / (f'hist-{history[0]}-{history[1]}-{endpoint}-{stamp}' if history else f'snap-{stamp}')
    snap.mkdir(parents=True, exist_ok=True)
    before = modification_times(bucket)
    t0 = time.time()
    replies = {}
    for pt in POINTS:
        for site in (True, False):
            replies[f'{pt["id"]}-{"site" if site else "metric"}'] = fetch(api_url(pt, site, history, endpoint))
    api_seconds = time.time() - t0
    points = {}
    per_point = {}
    for pt in POINTS:
        d, _ = tokens(replies[f'{pt["id"]}-site'])
        hours = api_hours(d)
        r0, b0, q0, t1 = bucket.reads, bucket.fs.bytes, bucket.fs.requests, time.time()
        points[pt['id']] = read_point(bucket, pt, hours[0], hours[-1] + 3600, ['ifs025'] if history else None)
        per_point[pt['id']] = {'chunk_reads': bucket.reads - r0, 'range_requests': bucket.fs.requests - q0,
                               'bytes': bucket.fs.bytes - b0, 'seconds': round(time.time() - t1, 1)}
    after = modification_times(bucket)
    for k, text in replies.items():
        (snap / f'api-{k}.json').write_text(text)
    (snap / 'bucket.json').write_text(json.dumps({'points': points, 'meta_before': before, 'meta_after': after,
                                                  'per_point': per_point, 'api_seconds': round(api_seconds, 1),
                                                  'history': history, 'endpoint': endpoint,
                                                  'models': HISTORY_MODELS if history else MODELS,
                                                  'vars': HISTORY_VARS if history else HOURLY_VARS}))
    changed = [d for d in DOMAINS if before[d] != after[d]]
    if changed:
        print(f'warning: the bucket changed during the snapshot ({", ".join(changed)}); take another')
    return snap


def compare(snap, contract=False):
    b = json.loads((snap / 'bucket.json').read_text())
    report = {'snapshot': snap.name, 'contracted_direction': contract, 'per_point': b['per_point'],
              'bucket_changed_during_snapshot': [d for d in DOMAINS if b['meta_before'][d] != b['meta_after'][d]],
              'points': {}}
    for pt in POINTS:
        elev = round(pt['ft'] * 0.3048)
        sp = b['points'][pt['id']]
        pr = {'cells': {d: (v['cell'] if v else None) for d, v in sp.items()}, 'results': {}}
        for units in ('site', 'metric'):
            d, tok = tokens((snap / f'api-{pt["id"]}-{units}.json').read_text())
            hours = api_hours(d)
            ours = build(sp, hours, elev, contract)
            for model in b.get('models', MODELS):
                for var in b.get('vars', HOURLY_VARS):
                    theirs = tok.get(f'{var}_{model}', tok.get(var))
                    decs = [len(v.split('.')[1]) if '.' in v else 0 for v in theirs if v != 'null']
                    dec = max(decs) if decs else 0
                    mine_si = ours[model].get(var)
                    if mine_si is None:
                        mine = ['null'] * len(theirs)
                    else:
                        conv = convert(var, mine_si.astype(np.float32), units == 'site')
                        mine = [formatted(f32(v), dec) for v in conv]
                    n_api = sum(v != 'null' for v in theirs)
                    same = sum(m == t for m, t in zip(mine, theirs) if t != 'null')
                    nulls = sum((m == 'null') != (t == 'null') for m, t in zip(mine, theirs))
                    diffs = [(abs(float(m) - float(t)), d['hourly']['time'][i], m, t)
                             for i, (m, t) in enumerate(zip(mine, theirs)) if m != t and 'null' not in (m, t)]
                    worst = max(diffs) if diffs else None
                    pr['results'][f'{model}:{var}:{units}'] = {
                        'api_values': n_api, 'identical': same, 'null_mismatch': nulls,
                        'worst': None if worst is None else {'diff': round(worst[0], 4), 'at': worst[1], 'ours': worst[2], 'api': worst[3]},
                        'mismatches': len(diffs)}
        if 'shortwave_radiation' in b.get('vars', []):
            _, tok = tokens((snap / f'api-{pt["id"]}-metric.json').read_text())
            sw = [float(v) for v in tok['shortwave_radiation_ecmwf_ifs025' if 'shortwave_radiation_ecmwf_ifs025' in tok
                                        else 'shortwave_radiation'] if v != 'null']
            pr['hours_above_550_wm2'] = sum(v > 550 for v in sw)
        report['points'][pt['id']] = pr
    return report


def main():
    contract = '--contract' in sys.argv
    if '--snap' in sys.argv:
        snap = Path(sys.argv[sys.argv.index('--snap') + 1])
    elif '--history' in sys.argv:
        history = sys.argv[sys.argv.index('--history') + 1].split('..')
        endpoint = sys.argv[sys.argv.index('--endpoint') + 1] if '--endpoint' in sys.argv else 'forecast'
        snap = snapshot(history, endpoint)
    else:
        snap = snapshot()
    report = compare(snap, contract)
    path = OUT / f'det-parity-{snap.name}.json'
    path.write_text(json.dumps(report, indent=1))
    for pid, pr in report['points'].items():
        print(pid, {d: c for d, c in pr['cells'].items()})
        for key, r in pr['results'].items():
            if r['api_values'] == 0 and r['null_mismatch'] == 0:
                continue
            flag = '' if r['identical'] == r['api_values'] and r['null_mismatch'] == 0 else '  <--'
            print(f"  {key:52} {r['identical']:>4}/{r['api_values']:<4} nulls≠{r['null_mismatch']} worst {r['worst']}{flag}")
    print(report['per_point'], 'changed:', report['bucket_changed_during_snapshot'])
    print('report', path)


if __name__ == '__main__':
    main()
