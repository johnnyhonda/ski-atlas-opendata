"""ECMWF IFS 0.25° ensemble (Open-Meteo's `ecmwf_ifs025` on the ensemble API, domain ecmwf_ifs025_ensemble):
51 members, the control from the HRES files (oper-fc) and members 1-50 from enfo-ef, as Open-Meteo downloads
them (Ecmwf/DownloadEcmwfCommand.swift). Steps every 3 h to 144 h, then every 6 h to 360 h for 00/12z;
06/18z runs to 144 h (Ecmwf/EcmwfDomain.swift). Verified value for value in trial/ecmwf_ens_parity.py.
The shared steps are in ingest/ens.py.
"""
import json

import eccodes
import numpy as np

from . import ens
from .numerics import f32, quantize

MODEL = 'ecmwf_ifs025_ensemble'
HSURF = 'ecmwf_ifs025_ensemble'
MEMBERS = 51
BUCKET = 'ecmwf-forecasts'
PARAM = {'precipitation': 'tp', 'temperature_2m': '2t'}
NX, NY = 1440, 721


def steps_of(init):
    if (init // 3600) % 24 in (0, 12):
        return list(range(0, 145, 3)) + list(range(150, 361, 6))
    return list(range(0, 145, 3))


def last_step(init):
    return steps_of(init)[-1]


def run_key(init):
    return f'{MODEL}/runs/{ens.run_name(init)}.npz'


def _name(init, step, product):
    d = ens.run_name(init)          # YYYYMMDDTHHMMZ
    ymd, hh = d[:8], d[9:11]
    kind = 'fc' if product == 'oper' else 'ef'
    return f'{BUCKET}/{ymd}/{hh}z/ifs/0p25/{product}/{ymd}{hh}0000-{step}h-{product}-{kind}'


def complete(fs, init):
    """Every file is there once the last step's index is, in both products."""
    return all(fs.exists(_name(init, last_step(init), p) + '.index') for p in ('oper', 'enfo'))


def context(init, var, leads):
    """The GRIB steps that compute these leads as Open-Meteo stores them: the leads that are steps; for leads
    in the 6-hourly part (filled on write), the span they are filled from; for precipitation, the step before
    each (de-accumulation). Hour 0 of precipitation is never read: step 3 is already an amount."""
    st = steps_of(init)
    chosen = {l for l in leads if l in st}
    gap = [l for l in leads if l not in st]
    if gap:
        lo = min(gap) - 12
        chosen |= {s for s in st if s >= lo}
    if var == 'precipitation':
        chosen |= {st[st.index(s) - 1] for s in list(chosen) if st.index(s) > 0}
        chosen.discard(0)
    return sorted(chosen)


def fetch(fs, init, step, vars, cells):
    """{var: float32 [51][cells]} for one step: only those variables' messages, by byte range from the index."""
    params = {PARAM[v]: v for v in vars}
    ranges = []
    for product in ('oper', 'enfo'):
        name = _name(init, step, product)
        for line in fs.cat_file(name + '.index').decode().splitlines():
            if not line:
                continue
            l = json.loads(line)
            if l['param'] in params and l.get('levtype') == 'sfc':
                member = int(l.get('number', 0)) if product == 'enfo' else 0
                ranges.append((l['param'], member, name + '.grib2', l['_offset'], l['_length']))
    if len(ranges) != MEMBERS * len(params):
        raise RuntimeError(f'{MODEL} {ens.run_name(init)} +{step} h: {len(ranges)} messages, not {MEMBERS * len(params)}')
    blobs = fs.cat_ranges([r[2] for r in ranges], [r[3] for r in ranges], [r[3] + r[4] for r in ranges])
    out = {v: np.full((MEMBERS, len(cells)), np.nan, dtype=np.float32) for v in vars}
    xs = np.array([c[0] for c in cells])
    ys = np.array([c[1] for c in cells])
    seen = set()
    for (param, member, _, _, length), blob in zip(ranges, blobs):
        assert len(blob) == length
        h = eccodes.codes_new_from_message(blob)
        try:
            ni, nj = eccodes.codes_get(h, 'Ni'), eccodes.codes_get(h, 'Nj')
            lat0 = eccodes.codes_get(h, 'latitudeOfFirstGridPointInDegrees')
            lon0 = eccodes.codes_get(h, 'longitudeOfFirstGridPointInDegrees')
            # first column at 180 E = 180 W, eastward: column x is longitude -180 + 0.25 x, as Open-Meteo reads it
            assert (ni, nj) == (NX, NY) and lat0 == 90 and lon0 in (180, -180), (ni, nj, lat0, lon0)
            assert eccodes.codes_get(h, 'iScansNegatively') == 0 and eccodes.codes_get(h, 'jScansPositively') == 0
            pn = eccodes.codes_get(h, 'perturbationNumber') if eccodes.codes_is_defined(h, 'perturbationNumber') else 0
            assert int(pn) == member, (pn, member)
            st, sr = eccodes.codes_get(h, 'stepType'), eccodes.codes_get(h, 'stepRange')
            if param == 'tp':
                assert step == 0 or (st == 'accum' and sr == f'0-{step}'), (st, sr, step)
            else:
                assert st == 'instant', st
            grid = eccodes.codes_get_values(h).reshape(NY, NX)     # float64, rows north to south
        finally:
            eccodes.codes_release(h)
        out[params[param]][member] = grid[NY - 1 - ys, xs].astype(np.float32)   # Float32 cast, flipped
        seen.add((param, member))
    assert len(seen) == len(ranges)
    return out


def series(init, raw, var):
    """raw: {step: float32 [51][cells]} for the steps fetched. Returns {lead: [51][cells]}: the run's 3-hourly
    series over the fetched span, de-accumulated (metres to mm), quantized, gap-filled, quantized again."""
    steps = sorted(raw)
    first, last = steps[0], steps[-1]
    idx = list(range(first // 3, last // 3 + 1))
    shape = raw[first].shape
    arr = np.full((len(idx),) + shape, np.nan, dtype=np.float32)
    st = steps_of(init)
    for s in steps:
        if var == 'temperature_2m':
            arr[s // 3 - first // 3] = raw[s] - f32(273.15)
            continue
        if s == 0:
            continue                                   # hour 0 is dropped
        p = st[st.index(s) - 1]
        if p == 0:
            v = raw[s]                                 # the first step after hour 0 is already an amount
        elif p in raw:
            v = raw[s] - raw[p]
        else:
            continue                                   # only a base for the next step
        arr[s // 3 - first // 3] = v * f32(1000)
    scale = ens.SCALE[var]
    arr = quantize(arr, scale)                         # the run as stored: native steps only
    arr = quantize(ens.fill_gaps(arr, var), scale)     # filled when merged, stored again
    return {i * 3: arr[k] for k, i in enumerate(idx)}
