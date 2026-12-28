"""The steps the deterministic global models share (ECMWF IFS 0.25°, GFS, GEM: ingest/ecmwf.py, gfs.py, gem.py):
their grids, the cell, reading the bucket, the interpolation of 3-hourly fields to hourly, the derived fields,
units and digits. Each model module says only which domains it reads and how it combines them. The steps are in
docs/mathematics.md; they were verified against the API in the Phase 0 trial (trial/det_parity.py) and are
checked for every point by tests/parity_det.py.

Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code.
  grids        Ecmwf/EcmwfDomain.swift, Gfs/GfsDomain.swift, Gem/GemDomain.swift; Domains/RegularGrid.swift,
               ProjectionGrid.swift, RotatedLatLon.swift
  cell         Domains/Gridable.swift findPointTerrainOptimised (each domain on its own, same target elevation)
  reading      Helper/Reader/GenericReader.swift readAndInterpolate / forInterpolationTo / scale; the
               temperature correction (0.0065 K/m) after temporal interpolation
  interpolate  Helper/Interpolation.swift (hermite with its edge rules, backwards_sum, linearDegrees), the
               types per variable in Ecmwf/EcmwfVariable.swift and Gem/GemVariable.swift; padding in
               Helper/Reader/GenericDomain.swift; ECMWF's radiation in ingest/solar.py
  derive       Controllers/VariableHourly.swift getDeriverMap: stored fields as they are (radiation >= 0),
               wind speed/direction from u/v, apparent temperature; Helper/Meteorology.swift; the atan2
               approximation in Sources/CHelper/src/shim.c windirectionFast (mazzo.li's polynomial)
  combining    Helper/Reader/GenericReaderMixerRaw.swift integrateIfNaNSmooth (GEM's domains)
  units        Helper/SiUnit.swift convertAndRound; JSON digits: Helper/Writer/JsonWriter.swift with
               OmTime/NumberExtensions.swift Float.formatted(decimals:)
"""
import json
import math
from concurrent.futures import ThreadPoolExecutor

import fsspec
import numpy as np
import omfiles

from . import solar
from .nbm import apparent_temperature
from .numerics import f32, f32_text, json_number, roundf

BUCKET = 'openmeteo/data'
PAST_H = 48                       # hours kept before now, so the API's past day is always covered
AHEAD_H = 17 * 24                 # hours read after now: the API's reply ends at most 16 days after tomorrow's
                                  # local midnight. Not the domain's data_end_time, which is its newest run's end:
                                  # a short run (ECMWF's 06z and 18z) leaves the previous run's later hours in the
                                  # bucket, and the API serves them
LAPSE = f32(0.0065)               # K/m
PI = f32(math.pi)

# What a file holds, with the API's decimals and units in Ski Atlas's units (temperature_unit=fahrenheit,
# wind_speed_unit=mph, precipitation_unit=inch): Ski Atlas's HOURLY_VARS. A model without a field (ECMWF's and
# GEM's freezing level) leaves it out: the API gives null for it, with unit "undefined", and so does the reader.
OUTPUT = {
    'precipitation': (3, 'inch'),
    'temperature_2m': (1, '°F'),
    'temperature_700hPa': (1, '°F'),
    'apparent_temperature': (1, '°F'),
    'relative_humidity_2m': (0, '%'),
    'wind_speed_10m': (1, 'mp/h'),
    'wind_direction_10m': (0, '°'),
    'wind_gusts_10m': (1, 'mp/h'),
    'cloud_cover': (0, '%'),
    'freezing_level_height': (3, 'ft'),
    'wind_direction_700hPa': (0, '°'),
    'wind_speed_700hPa': (1, 'mp/h'),
}


def d2r(x):
    return f32(x) * PI / f32(180)


def r2d(x):
    return f32(x) * f32(180) / PI


# --- grids ------------------------------------------------------------------------------------------------------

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

# Stored fields read per domain, with how the API interpolates each to hourly when the domain is coarser
# (EcmwfVariable.interpolation, GemVariable.interpolation); None: an hourly domain, read as stored
H = ('hermite', None)
H100 = ('hermite', (0, 100))
HPOS = ('hermite', (0, 10e9))
_GEM_SURFACE = {v: None for v in ['precipitation', 'temperature_2m', 'temperature_700hPa', 'relative_humidity_2m',
                                  'wind_speed_10m', 'wind_direction_10m', 'wind_gusts_10m', 'cloud_cover',
                                  'wind_speed_700hPa', 'wind_direction_700hPa', 'shortwave_radiation']}
# Each domain: bucket folder, grid, fields; 'static' where its HSURF is another domain's (GemDomain.domainRegistryStatic)
DOMAINS = {
    'ifs025': {'path': 'ecmwf_ifs025', 'grid': GLOBAL_025, 'reads': {
        'precipitation': ('backwards_sum', None), 'temperature_2m': H, 'temperature_700hPa': H,
        'relative_humidity_2m': H100, 'wind_u_component_10m': H, 'wind_v_component_10m': H, 'wind_gusts_10m': HPOS,
        'cloud_cover': H100, 'wind_u_component_700hPa': H, 'wind_v_component_700hPa': H,
        'shortwave_radiation': ('solar', None)}},
    'gfs013': {'path': 'ncep_gfs013', 'grid': RegularGrid(3072, 1536, f32(-0.11714935) * f32(1536 - 1) / f32(2), -180,
                                                          f32(360) / f32(3072), 0.11714935),
               'reads': {v: None for v in ['precipitation', 'temperature_2m', 'relative_humidity_2m',
                                           'wind_u_component_10m', 'wind_v_component_10m', 'cloud_cover',
                                           'shortwave_radiation']}},
    'gfs025': {'path': 'ncep_gfs025', 'grid': GLOBAL_025,
               'reads': {v: None for v in ['temperature_700hPa', 'wind_gusts_10m', 'freezing_level_height',
                                           'wind_u_component_700hPa', 'wind_v_component_700hPa']}},
    'hrdps': {'path': 'cmc_gem_hrdps', 'grid': ProjectionGrid.corners(
        2540, 1290, (39.626034, 47.876457), (-133.62952, -40.708557), RotatedLatLon(-36.0885, 245.305)),
        'reads': _GEM_SURFACE},
    'rdps10': {'path': 'cmc_gem_rdps_10km', 'grid': ProjectionGrid(
        1140, 1045, RotatedLatLon(f32(-31.7583) * f32(-1), f32(267.597) + f32(180) - f32(360)),
        (f32(306.141) - f32(360), f32(-48.806)), 0.090298, 0.090298), 'reads': _GEM_SURFACE},
    'gdps15': {'path': 'cmc_gem_gdps_15km', 'grid': GDPS_015, 'reads': _GEM_SURFACE},
    'gdps15up': {'path': 'cmc_gem_gdps_15km_upper_level', 'grid': GDPS_015, 'static': 'cmc_gem_gdps_15km',
                 'reads': {'temperature_700hPa': H, 'wind_speed_700hPa': HPOS,
                           'wind_direction_700hPa': ('linear_degrees', None)}},
}


def cell(grid, lat, lon, elev, hsurf_window):
    """Gridable.findPointTerrainOptimised: the nearest cell if within 100 m of the elevation asked for, else the
    best match in the 3x3 around it, each km away costing 30 m: (x, y, cell elevation), or None off the grid.
    hsurf_window(y0, y1, x0, x1) reads HSURF."""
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


# --- interpolation (Helper/Interpolation.swift) -------------------------------------------------------------------

def padded_range(kind, start, end, dt):
    """forInterpolationTo: the stored steps to read (epoch seconds, [s, e)) for target hours [start, end)."""
    typ = kind[0]
    pad = {'hermite': 2, 'linear_degrees': 1, 'backwards_sum': 1, 'solar': 2}[typ]
    shift = dt // 2 - 3600 // 2 if typ == 'solar' else 0
    s = ((start + shift) // dt) * dt - dt * (pad - 1)
    e = -(-(end + shift) // dt) * dt + dt * pad
    return s, e


def interpolate(kind, low, low_start, dt, hours, scale, latlon):
    """The stored series `low` (every dt seconds from low_start) at the target hours (epoch seconds, an int64
    array), as GenericReader.readAndInterpolate gives it; latlon: the model cell's coordinates (solar only).
    Element by element the same Float32 operations as Interpolations.hermite and its edge rules."""
    typ, bounds = kind
    if typ == 'solar':
        return solar.interpolate_solar(low, low_start, dt, [int(t) for t in hours], scale, latlon[0], latlon[1])
    n = len(low)
    pad = np.append(low, np.float32(np.nan))           # index n reads NaN
    if typ == 'backwards_sum':
        i = np.minimum((hours - 3600) // dt + 1 - low_start // dt, n - 1)
        return (low[i] * (f32(3600) / f32(dt))).astype(np.float32)
    i = (hours - low_start) // dt
    frac = ((hours % dt).astype(np.float32) / f32(dt)).astype(np.float32)
    if typ == 'hermite':
        B = low[i]
        C = pad[np.minimum(i + 1, n)]
        prev = pad[np.where(i - 1 < 0, n, i - 1)]
        A = np.where((i - 1 < 0) | np.isnan(prev), B, prev)
        nxt = pad[np.minimum(i + 2, n)]
        D = np.where(i + 2 >= n, C, np.where(np.isnan(nxt), B, nxt))
        two, three, five = f32(2), f32(3), f32(5)
        a = -A / two + (three * B) / two - (three * C) / two + D / two
        b = A - (five * B) / two + two * C - D / two
        c = -A / two + C / two
        cubic = a * frac * frac * frac + b * frac * frac + c * frac + B
        h = np.where(frac == 0, B, cubic).astype(np.float32)
        h = (roundf(h * scale) / scale).astype(np.float32)
        if bounds is not None:
            h = np.minimum(np.maximum(h, f32(bounds[0])), f32(bounds[1])).astype(np.float32)
        return np.where((frac != 0) & np.isnan(C), np.float32(np.nan), h).astype(np.float32)
    if typ == 'linear_degrees':
        A = low[i]
        B = np.where((frac == 0) | (i + 1 >= n), A, pad[np.minimum(i + 1, n)])
        wrap = np.abs(B - A) > 180
        A2 = np.where(wrap & (A < B), A + f32(360), A)
        B2 = np.where(wrap & (A > B), B + f32(360), B)
        h = np.fmod(A2 * (f32(1) - frac) + B2 * frac, f32(360)).astype(np.float32)
        return (roundf(h * scale) / scale).astype(np.float32)
    raise ValueError(typ)


# --- derivations (Meteorology.swift, shim.c) ----------------------------------------------------------------------

def _fmaf(a, b, c):
    """C fmaf: a * b + c rounded once, to Float32."""
    return (np.asarray(a, np.float64) * np.float64(b) + np.float64(c)).astype(np.float32)


_A1, _A3, _A5, _A7, _A9, _A11 = (f32(v) for v in (0.99997726, -0.33262347, 0.19354346, -0.11643287, 0.05265332,
                                                  -0.01172120))
_PI_2 = f32(math.pi / 2)


def wind_direction(u, v):
    """The fast atan2 approximation the API uses (ys = u, xs = v), in Float32, degrees."""
    y, x = np.asarray(u, np.float32), np.asarray(v, np.float32)
    with np.errstate(divide='ignore', invalid='ignore'):
        swap = np.abs(x) < np.abs(y)
        a = np.where(swap, x / y, y / x).astype(np.float32)
        sq = a * a
        res = a * _fmaf(sq, _fmaf(sq, _fmaf(sq, _fmaf(sq, _fmaf(sq, _A11, _A9), _A7), _A5), _A3), _A1)
        res = np.where(swap, np.copysign(_PI_2, a) - res, res).astype(np.float32)
        res = np.where(x < 0, np.copysign(PI, y) + res, res).astype(np.float32)
        out = (res * (f32(180) / PI) + f32(180)).astype(np.float32)
    out = np.where(y == 0, np.where(x < 0, f32(360), f32(180)), out)
    out = np.where(x == 0, np.where(y < 0, f32(90), f32(270)), out)
    return np.where(np.isnan(x) | np.isnan(y), np.float32(np.nan), out).astype(np.float32)


def derive(raw, cell_elev, elev):
    """VariableHourly.getDeriverMap for the variables Ski Atlas asks for, from one source's hourly fields (SI)."""
    out = {}
    t2 = None
    if 'temperature_2m' in raw:
        t2 = (raw['temperature_2m'] + (f32(cell_elev) - f32(elev)) * LAPSE).astype(np.float32)
        out['temperature_2m'] = t2
    for v in ['precipitation', 'relative_humidity_2m', 'wind_gusts_10m', 'cloud_cover', 'temperature_700hPa',
              'freezing_level_height', 'wind_speed_10m', 'wind_direction_10m', 'wind_speed_700hPa',
              'wind_direction_700hPa']:
        if v in raw:
            out[v] = raw[v]
    for lvl in ['10m', '700hPa']:
        u, w = raw.get(f'wind_u_component_{lvl}'), raw.get(f'wind_v_component_{lvl}')
        if u is not None and w is not None:
            out[f'wind_speed_{lvl}'] = np.sqrt(u * u + w * w).astype(np.float32)
            out[f'wind_direction_{lvl}'] = wind_direction(u, w)
    sw = raw.get('shortwave_radiation')
    if sw is not None:
        sw = np.where(np.isnan(sw), sw, np.maximum(sw, f32(0))).astype(np.float32)
    if t2 is not None and 'relative_humidity_2m' in out and 'wind_speed_10m' in out and sw is not None:
        out['apparent_temperature'] = apparent_temperature(t2, out['relative_humidity_2m'], out['wind_speed_10m'], sw)
    return out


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


def to_site(var, v):
    """Ski Atlas's units, in Float32 as the API converts (SiUnit.swift)."""
    v = np.asarray(v, dtype=np.float32)
    if var.startswith('temperature') or var == 'apparent_temperature':
        return (v * f32(9)) / f32(5) + f32(32)
    if var == 'precipitation':
        return v / f32(25.4)
    if var.startswith('wind_speed') or var == 'wind_gusts_10m':
        return v * f32(2.237)
    if var == 'freezing_level_height':
        return v * f32(3.280839895)
    return v


# --- reading the bucket -------------------------------------------------------------------------------------------

class Source:
    """The bucket, read anonymously. HSURF windows and cells are kept between runs of a warm Lambda: they
    don't change with the run."""
    _hsurf = {}
    _cells = {}

    def __init__(self, fs=None):
        self.fs = fs or fsspec.filesystem('s3', anon=True)

    def meta(self, dom):
        return json.loads(self.fs.cat_file(f'{BUCKET}/{DOMAINS[dom]["path"]}/static/meta.json'))

    def cell(self, dom, lat, lon, elev):
        key = (dom, lat, lon, elev)
        if key not in Source._cells:
            static = DOMAINS[dom].get('static', DOMAINS[dom]['path'])

            def window(y0, y1, x0, x1):
                k = (static, y0, y1, x0, x1)
                if k not in Source._hsurf:
                    r = omfiles.OmFileReader.from_fsspec(self.fs, f'{BUCKET}/{static}/static/HSURF.om')
                    Source._hsurf[k] = r.read_array((slice(y0, y1), slice(x0, x1)))
                return Source._hsurf[k]
            Source._cells[key] = cell(DOMAINS[dom]['grid'], lat, lon, elev, window)
        return Source._cells[key]

    def chunk(self, dom, var, n, cells, length):
        """One chunk file's series at each cell ({cell: float32 array of `length`}) and the file's scale factor;
        ({}, None) when the file doesn't exist (NaN throughout)."""
        path = f'{BUCKET}/{DOMAINS[dom]["path"]}/{var}/chunk_{n}.om'
        try:
            r = omfiles.OmFileReader.from_fsspec(self.fs, path)
        except Exception:
            if self.fs.exists(path):
                raise
            return {}, None
        out = {}
        for (x, y) in cells:
            a = np.full(length, np.nan, dtype=np.float32)
            s = r.read_array((slice(y, y + 1), slice(x, x + 1), slice(0, min(length, r.shape[2]))))
            a[:s.size] = s.reshape(-1)
            out[(x, y)] = a
        return out, float(r.scale_factor)


def reads_of(dom, only):
    """The stored fields read from a domain: all, or those in `only`"""
    return {v: k for v, k in DOMAINS[dom]['reads'].items() if only is None or v in only}


def read(src, domains, metas, cells, start, end, workers, only=None):
    """Every stored series the domains need, for each domain's cells: {dom: {var: {'start', 'dt', 'scale',
    cell: values}}}, each padded as its interpolation needs for target hours [start, end)."""
    plan = {}
    for d in domains:
        m = metas[d]
        dt, length = int(m['temporal_resolution_seconds']), int(m['chunk_time_length'])
        mine = sorted({c[:2] for c in cells[d].values() if c is not None})
        if not mine:
            continue
        for var, kind in reads_of(d, only).items():
            if kind is None and dt != 3600:
                raise RuntimeError(f'{d} is no longer hourly ({dt} s): its {var} needs an interpolation')
            s, e = padded_range(kind, start, end, dt) if kind else (start, end)
            steps = np.arange(s // dt, -(-e // dt))
            plan[(d, var)] = (dt, length, s, steps, mine)
    jobs = {(d, var, int(n)): (cells_, length)
            for (d, var), (dt, length, s, steps, cells_) in plan.items() for n in sorted(set(steps // length))}
    with ThreadPoolExecutor(workers) as ex:
        done = dict(zip(jobs, ex.map(lambda k: src.chunk(k[0], k[1], k[2], *jobs[k]), jobs)))
    out = {}
    for (d, var), (dt, length, s, steps, cells_) in plan.items():
        scales = {done[(d, var, int(n))][1] for n in set(steps // length)} - {None}
        if len(scales) > 1:
            raise RuntimeError(f'{d} {var}: chunks with different scale factors {scales}')
        entry = {'start': int(s), 'dt': dt, 'scale': scales.pop() if scales else None}
        for c in cells_:
            entry[c] = np.array([done[(d, var, int(st // length))][0].get(c, [np.nan] * length)[st % length]
                                 for st in steps], dtype=np.float32)
        out.setdefault(d, {})[var] = entry
    return out


def domain_hourly(dom, xy, series, hours, only=None):
    """GenericReader.readAndInterpolate for each stored field of one domain at one cell, on the target hours (SI)."""
    res = {}
    latlon = DOMAINS[dom]['grid'].coords(*xy)
    for var, kind in reads_of(dom, only).items():
        s = series[var]
        low = s[xy]
        if kind is None:
            res[var] = low[(hours - s['start']) // s['dt']]
        else:
            scale = f32(s['scale']) if s['scale'] else f32(1)
            res[var] = interpolate(kind, low, s['start'], s['dt'], hours, scale, latlon)
    return res


# --- a model's run ------------------------------------------------------------------------------------------------

def current(domains, source=None):
    """The run a model would be built from now: {run: its main (first) domain's run, modified: the newest
    change to any of its domains, domains: {bucket folder: run}}."""
    src = source or Source()
    metas = {d: src.meta(d) for d in domains}
    return _version(domains, metas)


def _version(domains, metas):
    return {'run': int(metas[domains[0]]['last_run_initialisation_time']),
            'modified': max(int(metas[d]['last_run_modification_time']) for d in domains),
            'domains': {DOMAINS[d]['path']: int(metas[d]['last_run_initialisation_time']) for d in domains}}


def build(model, domains, combine, points, now_s, source=None, workers=32, only=None):
    """Every point's hourly forecast for one model, from PAST_H before now to the last hour with data.
    domains: the bucket domains it reads, its main one first (the one that covers every point and sets its run);
    combine(hourly: {dom: {var: SI values} or None}, cells: {dom: cell or None}, elev) -> {var: SI values}.
    Returns {model, run, modified, domains, start, hours, units, points: {id: {...}}, missing}. Raises
    RuntimeError if the bucket changed run while it was read (the caller tries again). only: the stored fields to
    read (all by default; the record reads just temperature_2m), and what can be made from them is written."""
    src = source or Source()
    metas = {d: src.meta(d) for d in domains}
    start_h = int(now_s) // 3600 - PAST_H
    end_h = int(now_s) // 3600 + AHEAD_H
    hours = np.arange(start_h, end_h + 1, dtype=np.int64) * 3600
    with ThreadPoolExecutor(8) as ex:
        cells = {d: dict(zip([p['id'] for p in points],
                             ex.map(lambda p: src.cell(d, p['lat'], p['lon'], p['elevM']), points)))
                 for d in domains}
    missing = [p['id'] for p in points if cells[domains[0]][p['id']] is None]
    series = read(src, domains, metas, cells, int(hours[0]), int(hours[-1]) + 3600, workers, only)
    after = {d: src.meta(d) for d in domains}
    changed = [d for d in domains if after[d].get('last_run_modification_time') != metas[d].get('last_run_modification_time')]
    if changed:
        raise RuntimeError(f'the bucket changed run while it was read ({", ".join(changed)})')
    built = {}
    for p in points:
        if p['id'] in missing:
            continue
        pc = {d: cells[d][p['id']] for d in domains}
        hourly = {d: (domain_hourly(d, pc[d][:2], series[d], hours, only)
                      if pc[d] is not None and d in series else None) for d in domains}
        built[p['id']] = (pc, combine(hourly, pc, p['elevM']))
    # the hours after the last one with any value are dropped (the reader gives null past a file's end)
    last = max([int(np.nonzero(~np.isnan(v))[0].max()) for _, si in built.values() for v in si.values()
                if not np.all(np.isnan(v))], default=-1)
    hours = hours[:last + 1]
    out = {}
    for pid, (pc, si) in built.items():
        si = {v: a[:len(hours)] for v, a in si.items()}
        x, y, cell_elev = pc[domains[0]]
        lat, lon = DOMAINS[domains[0]]['grid'].coords(x, y)
        out[pid] = {
            'cells': {DOMAINS[d]['path']: list(c[:2]) for d, c in pc.items() if c is not None},
            'cellElevM': cell_elev, 'latitude': f32_text(lat), 'longitude': f32_text(lon),
            'hourly': {var: [json_number(v, dec) for v in to_site(var, si[var])]
                       for var, (dec, _) in OUTPUT.items() if var in si},
        }
    present = {v for p in out.values() for v in p['hourly']}
    return {'model': model, **_version(domains, metas), 'start': int(hours[0]), 'hours': len(hours),
            'units': {var: unit for var, (_, unit) in OUTPUT.items() if var in present}, 'points': out,
            'missing': missing}
