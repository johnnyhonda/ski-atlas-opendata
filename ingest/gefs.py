"""NOAA GEFS 0.25° (Open-Meteo's `gfs025` on the ensemble API, which is ncep_gefs025, GfsDomain.gfs025_ens
alone): the control gec00 and members gep01-gep30, every 3 h to 240 h for every run, from the pgrb2sp25 files
(Gfs/GfsDomain.swift). Verified value for value in trial/gefs_ens_parity.py. Not to be confused with
ingest/gfs.py, the deterministic GFS. The shared steps are in ingest/ens.py.
"""
import numpy as np

import eccodes

from . import ens
from .numerics import f32, quantize

MODEL = 'ncep_gefs025'
HSURF = 'ncep_gefs025'
MEMBERS = 31
LAST = 240
BUCKET = 'noaa-gefs-pds'
PARAM = {'precipitation': ('APCP', 'surface'), 'temperature_2m': ('TMP', '2 m above ground')}
NX, NY = 1440, 721


def member_name(m):
    return 'gec00' if m == 0 else f'gep{m:02d}'


def last_step(init):
    return LAST


def run_key(init):
    return f'{MODEL}/runs/{ens.run_name(init)}.npz'


def _grib(init, step, m):
    d = ens.run_name(init)
    ymd, hh = d[:8], d[9:11]
    return f'{BUCKET}/gefs.{ymd}/{hh}/atmos/pgrb2sp25/{member_name(m)}.t{hh}z.pgrb2s.0p25.f{step:03d}'


def complete(fs, init):
    """Every member's last step index is there."""
    return all(fs.exists(_grib(init, LAST, m) + '.idx') for m in range(MEMBERS))


def bucket_start(step):
    """APCP buckets reset every 6 h: 0-3, 0-6, 6-9, 6-12, ..."""
    return step - 6 if step % 6 == 0 else step - 3


def context(init, var, leads):
    """The steps that compute these leads: the leads, and for precipitation at the end of a 6-hour bucket the
    step before it (subtracted). Hour 0 of precipitation is never read."""
    chosen = set(leads)
    if var == 'precipitation':
        chosen |= {s - 3 for s in leads if s % 6 == 0}
        chosen.discard(0)
    return sorted(chosen)


def fetch(fs, init, step, vars, cells):
    """{var: float32 [31][cells]} for one step: only those variables' messages, by byte range from each .idx."""
    want = {PARAM[v]: v for v in vars}
    ranges = []
    for m in range(MEMBERS):
        grib = _grib(init, step, m)
        lines = fs.cat_file(grib + '.idx').decode().splitlines()
        for i, line in enumerate(lines):
            f = line.split(':')
            if (f[3], f[4]) not in want:
                continue
            start = int(f[1])
            end = int(lines[i + 1].split(':')[1]) if i + 1 < len(lines) else fs.size(grib)
            ranges.append((want[(f[3], f[4])], m, grib, start, end))
    if len(ranges) != MEMBERS * len(vars):
        raise RuntimeError(f'{MODEL} {ens.run_name(init)} +{step} h: {len(ranges)} messages, not {MEMBERS * len(vars)}')
    blobs = fs.cat_ranges([r[2] for r in ranges], [r[3] for r in ranges], [r[4] for r in ranges])
    out = {v: np.full((MEMBERS, len(cells)), np.nan, dtype=np.float32) for v in vars}
    xs = (np.array([c[0] for c in cells]) + NX // 2) % NX
    ys = np.array([c[1] for c in cells])
    seen = set()
    for (var, m, _, start, end), blob in zip(ranges, blobs):
        assert len(blob) == end - start
        h = eccodes.codes_new_from_message(blob)
        try:
            ni, nj = eccodes.codes_get(h, 'Ni'), eccodes.codes_get(h, 'Nj')
            lat0 = eccodes.codes_get(h, 'latitudeOfFirstGridPointInDegrees')
            lon0 = eccodes.codes_get(h, 'longitudeOfFirstGridPointInDegrees')
            # rows 90 N to 90 S, columns from 0 E eastward: Open-Meteo shifts by 180° and flips
            assert (ni, nj) == (NX, NY) and lat0 == 90 and lon0 == 0, (ni, nj, lat0, lon0)
            assert eccodes.codes_get(h, 'iScansNegatively') == 0 and eccodes.codes_get(h, 'jScansPositively') == 0
            st, sr = eccodes.codes_get(h, 'stepType'), eccodes.codes_get(h, 'stepRange')
            if var == 'precipitation':
                assert st == 'accum' and sr == f'{bucket_start(step)}-{step}', (st, sr, step)
            else:
                assert st == 'instant', st
            grid = eccodes.codes_get_values(h).reshape(NY, NX)
        finally:
            eccodes.codes_release(h)
        out[var][m] = grid[NY - 1 - ys, xs].astype(np.float32)
        seen.add((var, m))
    assert len(seen) == len(ranges)
    return out


def series(init, raw, var):
    """raw: {step: float32 [31][cells]}. Returns {lead: [31][cells]} as stored: temperature - 273.15;
    precipitation de-accumulated within its 6-hour bucket (Float32), not scaled; quantized. Every step is
    3-hourly, so nothing is filled."""
    out = {}
    scale = ens.SCALE[var]
    for s in sorted(raw):
        if var == 'temperature_2m':
            out[s] = quantize(raw[s] - f32(273.15), scale)
            continue
        if s == 0:
            continue
        if s % 6 == 0:
            if s - 3 not in raw:
                continue                               # only fetched as a base
            v = (raw[s] - raw[s - 3]).astype(np.float32)
        else:
            v = raw[s]
        out[s] = quantize(v, scale)
    return out
