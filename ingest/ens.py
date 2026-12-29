"""The ensembles (ECMWF IFS 0.25° ensemble and NOAA GEFS 0.25°: ingest/ecmwf_ens.py, gefs.py): hourly
precipitation and 2 m temperature for every member, as Open-Meteo's ensemble API gives them in Ski Atlas's units.
The steps are in docs/mathematics.md; they were verified against the API in the Phase 0 trial
(trial/ecmwf_ens_parity.py, gefs_ens_parity.py) and are checked for every point by tests/parity_ens.py.

Open-Meteo's bucket has no ensemble members, so this does what Open-Meteo does with the agencies' own files:
  1. each run's GRIB fields, only the two variables' messages, by byte range from each file's index, decoded
     at our cells (doubles to Float32, the grid flipped / shifted as Open-Meteo reads it);
  2. the run's 3-hourly series as Open-Meteo stores it: de-accumulated, quantized, gaps filled (ECMWF's
     6-hourly part), quantized again; kept in our store of runs (Run below), one file per run;
  3. the runs merged: at each 3-hour step, the newest run that has a value (Helper/OmFileSplitter.swift), so
     the past hours come from the runs that were newest then;
  4. read as the API reads its own files: to hourly with the same interpolation as the other models
     (ingest/det.py interpolate: backwards_sum and Hermite), the elevation correction, units and digits.
Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code. Each
trial script names the files it follows.
"""
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor

import fsspec
import numpy as np
import omfiles

from . import det
from .numerics import f32, f32_text, json_numbers, quantize

H = 3600
DT = 3 * H                         # every stored series is 3-hourly
CYCLE = 6 * H                      # a run every 6 hours
VARS = ['precipitation', 'temperature_2m']
SCALE = {'precipitation': f32(10), 'temperature_2m': f32(20)}            # EcmwfVariable / GfsVariable
KIND = {'precipitation': ('backwards_sum', None), 'temperature_2m': ('hermite', None)}
FIRST_LEAD = {'precipitation': 3, 'temperature_2m': 0}                   # precipitation's hour 0 is dropped
# The API's decimals and units in Ski Atlas's units; every member's key: <var>, <var>_member01, ...
OUTPUT = {'precipitation': (3, 'inch'), 'temperature_2m': (1, '°F')}
PAST_H = det.PAST_H
AHEAD_H = det.AHEAD_H


def run_name(epoch):
    """The run's name in our files, as handler.run_name (kept here so the spec modules need not import it)."""
    return time.strftime('%Y%m%dT%H%MZ', time.gmtime(epoch))


def keys(var, members):
    return [var] + [f'{var}_member{m:02d}' for m in range(1, members)]


class Incomplete(Exception):
    """Out of time with runs still to fetch: what was fetched is kept, the next start goes on from there."""


# --- one run's stored series ----------------------------------------------------------------------------

def fill_backwards_sum(a):
    """InterpolationInplace backwards fill: each gap takes the next value divided by the gap's length."""
    a = a.copy()
    n = len(a)
    valid = [t for t in range(n) if not np.isnan(a[t])]
    if not valid:
        return a
    first = valid[0]
    if len(valid) > 1:
        first = max(first - (valid[1] - first - 1), 0)
    prev = first - 1
    t = first
    while t < n:
        if not np.isnan(a[t]):
            prev = t
            t += 1
            continue
        nxt = next((t2 for t2 in range(t, n) if not np.isnan(a[t2])), None)
        if nxt is None:
            break
        v = a[nxt]
        for k in range(t, nxt + 1):
            a[k] = f32(v / f32(nxt - prev))
        prev = nxt
        t = nxt + 1
    return a


def _herm(A, B, C, D, f):
    two, three, five = f32(2), f32(3), f32(5)
    a = -A / two + (three * B) / two - (three * C) / two + D / two
    b = A - (five * B) / two + two * C - D / two
    c = -A / two + C / two
    return a * f * f * f + b * f * f + c * f + B


def fill_hermite(a):
    """InterpolationInplace Hermite fill of missing steps, left to right."""
    a = a.copy()
    n = len(a)
    width = 0
    for t in range(n):
        if not np.isnan(a[t]):
            continue
        C = D = f32(np.nan)
        pc = pd = 0
        for t2 in range(t, n):
            if np.isnan(a[t2]):
                continue
            if np.isnan(C):
                C, pc = a[t2], t2
                continue
            D, pd = a[t2], t2
            break
        if np.isnan(C):
            break
        if np.isnan(D):
            D, pd = C, pc
        else:
            width = pd - pc
        pb = max(pc - width, 0)
        pa = pb - width if pb - width >= 0 else pb
        A, B = a[pa], a[pb]
        for k in range(t, pc):
            a[k] = _herm(A, B, C, D, f32(k - pb) / f32(pc - pb))
    return a


def fill_gaps(arr, var):
    """Fill each member's and cell's series (arr: [steps][members][cells], 3-hourly) where steps are missing."""
    if not np.isnan(arr).any():
        return arr
    fill = fill_backwards_sum if var == 'precipitation' else fill_hermite
    out = arr.copy()
    for m in range(arr.shape[1]):
        for c in range(arr.shape[2]):
            if np.isnan(arr[:, m, c]).any():
                out[:, m, c] = fill(arr[:, m, c])
    return out


# --- the store of runs ---------------------------------------------------------------------------------

class Run:
    """One run's stored 3-hourly series at a set of cells: values[var] float32 [leads][members][cells], NaN
    where not stored; leads every 3 h from 0. Kept as <model>/runs/<run>.npz in the data bucket."""

    def __init__(self, init, cells, members, n_leads):
        self.init, self.cells, self.members = init, [tuple(c) for c in cells], members
        self.values = {v: np.full((n_leads, members, len(cells)), np.nan, dtype=np.float32) for v in VARS}
        self.stored = {v: np.zeros(n_leads, dtype=bool) for v in VARS}

    def dumps(self):
        b = io.BytesIO()
        np.savez_compressed(b, init=np.int64(self.init), cells=np.array(self.cells, dtype=np.int32).reshape(-1, 2),
                            **{f'v_{v}': self.values[v] for v in VARS}, **{f's_{v}': self.stored[v] for v in VARS})
        return b.getvalue()

    @classmethod
    def loads(cls, data):
        z = np.load(io.BytesIO(data))
        cells = [tuple(int(x) for x in c) for c in z['cells']]
        r = cls(int(z['init']), cells, z[f'v_{VARS[0]}'].shape[1], z[f'v_{VARS[0]}'].shape[0])
        r.values = {v: z[f'v_{v}'] for v in VARS}
        r.stored = {v: z[f's_{v}'] for v in VARS}
        return r


# --- planning: which run owns each step, and what to fetch ----------------------------------------------

def window(now_s):
    """Target hours (epoch seconds) and the padded 3-hourly steps the reads need (det.padded_range, Hermite
    being the widest)."""
    start_h = int(now_s) // H - PAST_H
    hours = np.arange(start_h, int(now_s) // H + AHEAD_H + 1, dtype=np.int64) * H
    s, e = det.padded_range(('hermite', None), int(hours[0]), int(hours[-1]) + H, DT)
    return hours, list(range(s, e, DT))


def owner(spec, t, runs, var):
    """The run the merged series holds at step t: the newest with a value there (every 3 h from its first lead
    to its last step: the 6-hourly part is filled on write)."""
    for init in runs:   # newest first
        lead = (t - init) // H
        if FIRST_LEAD[var] <= lead <= spec.last_step(init) and lead % 3 == 0:
            return init
    return None


def plan(spec, latest, steps):
    """{(var, step): owning run} for every padded step, and the runs considered (newest first)."""
    runs = list(range(latest, steps[0] - CYCLE - 1, -CYCLE))   # back to one cycle before the first step
    owners = {(v, t): owner(spec, t, runs, v) for v in VARS for t in steps}
    return owners, runs


def fetch_steps(spec, init, var, leads):
    """The GRIB steps to fetch to compute these leads of a run: the leads themselves, plus what
    de-accumulation and gap filling need (spec.context)."""
    return spec.context(init, var, set(leads))


# --- the build ------------------------------------------------------------------------------------------

class Source:
    """The agency's bucket and Open-Meteo's static files (HSURF), anonymously; HSURF windows and cells kept
    between runs of a warm Lambda."""
    _hsurf, _cells = {}, {}

    def __init__(self, fs=None):
        self.fs = fs or fsspec.filesystem('s3', anon=True)

    def cell(self, spec, lat, lon, elev):
        key = (spec.MODEL, lat, lon, elev)
        if key not in Source._cells:
            def win(y0, y1, x0, x1):
                k = (spec.HSURF, y0, y1, x0, x1)
                if k not in Source._hsurf:
                    r = omfiles.OmFileReader.from_fsspec(self.fs, f'openmeteo/data/{spec.HSURF}/static/HSURF.om')
                    Source._hsurf[k] = r.read_array((slice(y0, y1), slice(x0, x1)))
                return Source._hsurf[k]
            Source._cells[key] = det.cell(det.GLOBAL_025, lat, lon, elev, win)
        return Source._cells[key]


def ensure_runs(spec, store, src, owners, runs, cells, deadline, workers=8, log=print):
    """Every run the merged series needs, holding every lead it owns at every cell: read from the store, the
    missing leads fetched and stored. Returns {init: Run}. Raises Incomplete if the deadline passes first."""
    need = {}
    for (var, t), o in owners.items():
        if o is not None:
            need.setdefault(o, {}).setdefault(var, set()).add((t - o) // H)
    held = {}
    for init in sorted(need, reverse=True):          # newest first: it's the one served
        raw = store.get_bytes(spec.run_key(init))
        run = Run.loads(raw) if raw else None
        if run is not None and not set(cells) <= set(run.cells):
            run = None                                   # a new point: this run is fetched again for every cell
        if run is None:
            run = Run(init, cells, spec.MEMBERS, spec.last_step(init) // 3 + 1)
        missing = {v: sorted(l for l in leads if not run.stored[v][l // 3]) for v, leads in need[init].items()}
        if any(missing.values()):
            if time.time() > deadline:
                raise Incomplete(f'{spec.MODEL}: out of time before run {init}')
            t0 = time.time()
            fill_run(spec, src, run, missing, workers)
            store.put_bytes(spec.run_key(init), run.dumps())
            log(f'{spec.MODEL} {init}: {sum(len(v) for v in missing.values())} leads in {time.time() - t0:.0f} s')
        held[init] = run
    return held


def fill_run(spec, src, run, missing, workers):
    """Fetch and decode what `missing` ({var: leads}) needs, compute the run's stored series and keep it."""
    steps = {}
    for var, leads in missing.items():
        if leads:
            for s in fetch_steps(spec, run.init, var, leads):
                steps.setdefault(s, set()).add(var)
    cells = run.cells
    with ThreadPoolExecutor(workers) as ex:
        got = dict(zip(sorted(steps), ex.map(lambda s: spec.fetch(src.fs, run.init, s, sorted(steps[s]), cells),
                                             sorted(steps))))
    for var, leads in missing.items():
        if not leads:
            continue
        raw = {s: got[s][var] for s in got if var in got[s]}
        series = spec.series(run.init, raw, var)       # {lead: [members][cells]}, as stored
        for l in leads:
            if l in series:
                run.values[var][l // 3] = series[l]
                run.stored[var][l // 3] = True


def build(spec, points, now_s, store, latest, source=None, deadline=None, workers=8, log=print):
    """Every point's hourly members for one ensemble, from its runs up to `latest` (epoch seconds, the run to
    serve as newest). Returns {model, run, modified, start, hours, units, points: {id: {...}}, missing}."""
    src = source or Source()
    hours, steps = window(now_s)
    owners, runs = plan(spec, latest, steps)
    with ThreadPoolExecutor(8) as ex:
        pc = dict(zip([p['id'] for p in points], ex.map(lambda p: src.cell(spec, p['lat'], p['lon'], p['elevM']), points)))
    missing = [pid for pid, c in pc.items() if c is None]
    cells = sorted({c[:2] for c in pc.values() if c is not None})
    held = ensure_runs(spec, store, src, owners, runs, cells, deadline or float('inf'), workers, log)
    # the merged 3-hourly series, [steps][members][cells]
    coarse = {}
    pick = {init: [run.cells.index(c) for c in cells] for init, run in held.items()}
    for var in VARS:
        a = np.full((len(steps), spec.MEMBERS, len(cells)), np.nan, dtype=np.float32)
        for i, t in enumerate(steps):
            o = owners[(var, t)]
            if o is None:
                continue
            a[i] = held[o].values[var][(t - o) // DT][:, pick[o]]
        coarse[var] = a
    col = {c: i for i, c in enumerate(cells)}
    built = {}
    for p in points:
        if p['id'] in missing:
            continue
        x, y, cell_elev = pc[p['id']]
        ci = col[(x, y)]
        si = {}
        for var in VARS:
            mem = np.stack([det.interpolate(KIND[var], coarse[var][:, m, ci], steps[0], DT, hours, SCALE[var], None)
                            for m in range(spec.MEMBERS)])
            if var == 'temperature_2m' and f32(cell_elev) != f32(p['elevM']):
                mem = (mem + (f32(cell_elev) - f32(p['elevM'])) * det.LAPSE).astype(np.float32)
            si[var] = mem
        built[p['id']] = ((x, y, cell_elev), si)
    last = max([int(np.nonzero(~np.isnan(a).all(axis=0))[0].max()) for _, si in built.values() for a in si.values()
                if not np.isnan(a).all()], default=-1)
    hours = hours[:last + 1]
    out = {}
    for pid, ((x, y, cell_elev), si) in built.items():
        lat, lon = det.GLOBAL_025.coords(x, y)
        hourly = {}
        for var, (dec, _) in OUTPUT.items():
            site = det.to_site(var, si[var][:, :len(hours)])
            for k, row in zip(keys(var, spec.MEMBERS), site):
                hourly[k] = json_numbers(row, dec)
        out[pid] = {'cells': {spec.HSURF: [x, y]}, 'cellElevM': cell_elev, 'latitude': f32_text(lat),
                    'longitude': f32_text(lon), 'hourly': hourly}
    units = {k: OUTPUT[var][1] for var in VARS for k in keys(var, spec.MEMBERS)}
    return {'model': spec.MODEL, 'run': int(latest), 'modified': int(time.time()), 'domains': {spec.HSURF: int(latest)},
            'start': int(hours[0]), 'hours': len(hours), 'units': units, 'points': out, 'missing': missing}


def newest_complete(spec, fs, now_s, back=4):
    """The newest run whose files are all in the agency's bucket (its last step's index), or None."""
    init = int(now_s) // CYCLE * CYCLE
    for _ in range(back):
        if spec.complete(fs, init):
            return init
        init -= CYCLE
    return None
