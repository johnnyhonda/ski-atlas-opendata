"""Trial (Ski Atlas next-steps, section 2): NBM CONUS straight from NOAA's own GRIB2 files, not Open-Meteo's
bucket. Builds one run's stored series as Open-Meteo stores them, at the cells the ingest uses, so they can be
checked value by value against the bucket (tests/trial_nbm_raw.py on the owner's machine, and on Lambda with the
event {"model": "trial_nbm_raw"}), and measures what decoding whole fields costs.

  s3://noaa-nbm-grib2-pds/blend.<YYYYMMDD>/<HH>/core/blend.t<HH>z.core.f<HHH>.co.grib2 (+ .idx)

What is read, from Open-Meteo's NBM downloader (AGPL-3.0, read as the reference; this is our own code):
  - every run reaches 264 h. Hours 1-48 are hourly; after that a step is "regular" when its valid hour
    (h + run % 6) is a multiple of 3, up to valid hour 192, then of 6;
  - on regular steps: TMP and RH at 2 m, WIND, WDIR and GUST at 10 m, TCDC (the deterministic messages: an
    .idx line ending at "fcst:", not the probabilities or the ensemble spread);
  - precipitation: the 1-hour APCP to 48 h; after that the 1-hour APCP every hour on the 01/07/13/19z runs,
    and on the others the 6-hour APCP when the valid hour is a multiple of 6;
  - DSWRF (instantaneous) hourly to 36 h, then where (h + run) % 3 == 0 up to 192 - run % 6. Open-Meteo turns
    it into backward averages with a solar converter not reproduced here yet: the trial reports it apart.
Stored = quantize(fill(quantize(native))) per variable, with Open-Meteo's scale factors and fill rules
(docs/mathematics.md, 7.4); temperature is K - 273.15 in Float32.
"""
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import eccodes
import fsspec
import numpy as np

from . import ens, nbm, nbm_elevation, nbm_solar, solar
from .numerics import f32, quantize

MODEL = 'ncep_nbm_conus'
BUCKET = 'noaa-nbm-grib2-pds'
NX, NY = 2345, 1597
LAST = 264

# var: (GRIB name, level, scale factor, fill). A Hermite fill is clamped to the variable's bounds, on the filled
# hours only (Open-Meteo's .hermite(bounds:)).
FIELDS = {
    'temperature_2m': ('TMP', '2 m above ground', 20, 'hermite'),
    'relative_humidity_2m': ('RH', '2 m above ground', 1, 'hermite'),
    'wind_speed_10m': ('WIND', '10 m above ground', 10, 'hermite'),
    'wind_direction_10m': ('WDIR', '10 m above ground', 1, 'linear_degrees'),
    'wind_gusts_10m': ('GUST', '10 m above ground', 10, 'hermite'),
    'cloud_cover': ('TCDC', 'surface', 1, 'hermite'),
    'precipitation': ('APCP', 'surface', 10, 'backwards_sum'),
    'shortwave_radiation': ('DSWRF', 'surface', 1, 'solar'),
}
BOUNDS = {'relative_humidity_2m': (0, 100), 'cloud_cover': (0, 100), 'wind_speed_10m': (0, 1e9),
          'wind_gusts_10m': (0, 1e9)}
REGULAR = ['temperature_2m', 'relative_humidity_2m', 'wind_speed_10m', 'wind_direction_10m', 'wind_gusts_10m',
           'cloud_cover']


def key(run_s, h):
    t = time.gmtime(run_s)
    return (f'{BUCKET}/blend.{t.tm_year:04d}{t.tm_mon:02d}{t.tm_mday:02d}/{t.tm_hour:02d}/core/'
            f'blend.t{t.tm_hour:02d}z.core.f{h:03d}.co.grib2')


def plan(run_hour):
    """[(forecast hour, {var: the .idx time field})] for one run, as Open-Meteo downloads it."""
    extended = run_hour % 6 == 1
    out = []
    for h in range(1, LAST + 1):
        valid = h + run_hour % 6
        regular = h <= 48 or valid % (3 if valid <= 192 else 6) == 0
        want = {v: f'{h} hour fcst' for v in REGULAR} if regular else {}
        if h <= 48 or extended:
            want['precipitation'] = f'{h - 1}-{h} hour acc fcst'
        elif valid % 6 == 0:
            want['precipitation'] = f'{h - 6}-{h} hour acc fcst'
        if h <= 36 or ((h + run_hour) % 3 == 0 and h <= 192 - run_hour % 6):
            want['shortwave_radiation'] = f'{h} hour fcst'
        if want:
            out.append((h, want))
    return out


def ranges(idx_text, want, size):
    """{var: (start, end)} from one .idx: each wanted message, matched exactly."""
    lines = idx_text.splitlines()
    names = {(FIELDS[v][0], FIELDS[v][1], t): v for v, t in want.items()}
    out = {}
    for i, line in enumerate(lines):
        f = line.split(':')
        if len(f) != 7 or f[6] != '':
            continue
        v = names.get((f[3], f[4], f[5]))
        if v is None or v in out:
            continue
        out[v] = (int(f[1]), int(lines[i + 1].split(':')[1]) if i + 1 < len(lines) else size)
    return out


def decode(blob, cells_y, cells_x):
    """One message's values at the cells, Float32; the grid checked against Open-Meteo's (south-west first).
    NBM scans alternate rows in opposite directions and eccodes returns the values as coded, so on odd rows
    column x is at NX - 1 - x (Open-Meteo flips every second scan line the same way)."""
    h = eccodes.codes_new_from_message(blob)
    try:
        assert (eccodes.codes_get(h, 'Nx'), eccodes.codes_get(h, 'Ny')) == (NX, NY)
        assert eccodes.codes_get(h, 'iScansNegatively') == 0 and eccodes.codes_get(h, 'jScansPositively') == 1
        assert eccodes.codes_get(h, 'alternativeRowScanning') == 1
        values = eccodes.codes_get_values(h)
    finally:
        eccodes.codes_release(h)
    xs = np.where(cells_y % 2 == 1, NX - 1 - cells_x, cells_x)
    return values.reshape(NY, NX)[cells_y, xs].astype(np.float32)


def fill_linear_degrees(a):
    """In-place linear fill of missing steps for directions, the short way around."""
    a = a.copy()
    valid = np.flatnonzero(~np.isnan(a))
    for p, q in zip(valid, valid[1:]):
        if q - p < 2:
            continue
        A, B = a[p], a[q]
        if abs(B - A) > 180:
            if A < B:
                A = A + f32(360)
            else:
                B = B + f32(360)
        for k in range(p + 1, q):
            f = f32(k - p) / f32(q - p)
            a[k] = np.fmod(A * (f32(1) - f) + B * f, f32(360))
    return a


def solar_interval(h):
    """The hours a DSWRF value at forecast hour h is averaged back over (Open-Meteo's solarIntervalHours)."""
    return 1 if h <= 36 else min(3, h - 36)


def shortwave(run_s, inst, cells):
    """Stored shortwave radiation [hours][cells] from NBM's instantaneous DSWRF: each forecast hour converted in
    order to a backward average (ingest/nbm_solar.py), stored, the gaps filled, stored again."""
    grid = nbm.Grid()
    locs = [solar.Location(*grid.coords(x, y)) for x, y in cells]
    out = np.full(inst.shape, np.nan, dtype=np.float32)
    prev = None
    for i in range(inst.shape[0]):
        if np.isnan(inst[i]).all():
            continue
        h = i + 1
        out[i], prev = nbm_solar.to_average(inst[i], run_s + h * 3600, solar_interval(h) * 3600, locs, prev)
    scale = FIELDS['shortwave_radiation'][2]
    q = quantize(out, scale)
    return quantize(nbm_solar.fill(q, run_s + 3600, 3600, locs), scale)


FILL = {'hermite': ens.fill_hermite, 'backwards_sum': ens.fill_backwards_sum, 'linear_degrees': fill_linear_degrees}


def build(run_s, cells, fs, workers=16, decoders=2, last=None, gate=None, log=print):
    """One run's stored series at the cells: ({var: float32 [264 hours][cells]}, {var: native mask}, stats).
    Hour index i is valid at run_s + (i + 1) * 3600. cells: [(x, y)] in Open-Meteo's grid. `workers` threads
    fetch (waiting on the network); at most `decoders` decode at once (CPU and memory: a decoded field is 3.7M
    values), so a small Lambda isn't swamped. last: {var: last forecast hour} to build only the first hours of
    some variables (the rest stay NaN); the values are those of a whole build up to 36 h (nbm_runs.py)."""
    gate = gate or threading.Semaphore(decoders)   # shared when several runs build at once (nbm_runs)
    run_hour = time.gmtime(run_s).tm_hour
    steps = plan(run_hour)
    if last is not None:
        steps = [(h, w) for h, w in ((h, {v: t for v, t in w.items() if h <= last.get(v, 0)}) for h, w in steps) if w]
    ys = np.array([c[1] for c in cells])
    xs = np.array([c[0] for c in cells])
    native = {v: np.full((LAST, len(cells)), np.nan, dtype=np.float32) for v in FIELDS}
    stats = {'steps': len(steps), 'messages': 0, 'bytes': 0, 'fetch_s': 0.0, 'decode_s': 0.0}
    t0 = time.time()

    def step(item):
        h, want = item
        k = key(run_s, h)
        idx = fs.cat_file(k + '.idx').decode()
        found = ranges(idx, want, None)
        missing = sorted(set(want) - set(found))
        if missing:
            raise RuntimeError(f'{k}: no message for {missing}')
        order = sorted(found)
        a = time.time()
        blobs = fs.cat_ranges([k] * len(order), [found[v][0] for v in order], [found[v][1] for v in order])
        b = time.time()
        with gate:
            b = time.time()
            vals = {v: decode(blob, ys, xs) for v, blob in zip(order, blobs)}
            c = time.time()
        return h, vals, sum(len(x) for x in blobs), b - a, c - b

    with ThreadPoolExecutor(workers) as ex:
        for h, vals, nbytes, fetch_s, decode_s in ex.map(step, steps):
            for v, x in vals.items():
                native[v][h - 1] = x
            stats['messages'] += len(vals)
            stats['bytes'] += nbytes
            stats['fetch_s'] += fetch_s
            stats['decode_s'] += decode_s
    stats['wall_read_s'] = round(time.time() - t0, 1)
    native['temperature_2m'] = (native['temperature_2m'] - f32(273.15)).astype(np.float32)
    t1 = time.time()
    stored = {}
    for v, (_, _, scale, fill) in FIELDS.items():
        q = quantize(native[v], scale)
        if np.isnan(q).all():                       # not asked for (last)
            stored[v] = q
            continue
        if fill == 'solar':
            stored[v] = shortwave(run_s, native[v], cells)
            continue
        out = q.copy()
        for c in range(len(cells)):
            if np.isnan(q[:, c]).any():
                out[:, c] = FILL[fill](q[:, c])
        if v in BOUNDS:
            lo, hi = BOUNDS[v]
            gap = np.isnan(q) & ~np.isnan(out)
            out = np.where(gap, np.minimum(np.maximum(out, f32(lo)), f32(hi)), out).astype(np.float32)
        stored[v] = quantize(out, scale)
    stats['fill_s'] = round(time.time() - t1, 2)
    stats['wall_s'] = round(time.time() - t0, 1)
    for k in ('fetch_s', 'decode_s'):
        stats[k] = round(stats[k], 1)
    log(f'nbm raw {ens.run_name(run_s)}: {stats}')
    return stored, {v: ~np.isnan(native[v]) for v in FIELDS}, stats


def compare(points, workers=16, decoders=2, check=True, store=None, log=print):
    """The bucket's series from 48 h before now to the end of its current run, built from NOAA's files at the
    points' cells (the newest run whole, older runs for their first hours: ingest/nbm_runs.py), compared with the
    bucket's stored values variable by variable. The cells are chosen with our own elevations (ingest/nbm_elevation.py, kept in
    the store when one is given); with check, also with Open-Meteo's HSURF, and any point whose cell differs is
    reported. Returns the report."""
    src = nbm.Source()
    meta = src.meta()
    run = int(meta['last_run_initialisation_time'])
    grid = nbm.Grid()
    elevation = nbm_elevation.Elevation(store, log=log)
    cells, cell_check = {}, {'same': 0, 'differ': []}
    for p in points:
        c = grid.cell(p['lat'], p['lon'], p['elevM'], elevation.window)
        if c:
            cells[p['id']] = (c[0], c[1])
        if check:
            theirs = grid.cell(p['lat'], p['lon'], p['elevM'], src.hsurf_window)
            if theirs == c:
                cell_check['same'] += 1
            else:
                cell_check['differ'].append({'id': p['id'], 'ours': c, 'theirs': theirs})
    unique = sorted(set(cells.values()))
    fs = fsspec.filesystem('s3', anon=True)
    from . import nbm_runs                          # it imports this module
    start_h = int(time.time()) // 3600 - nbm.PAST_H  # the window the ingest writes (nbm.build)
    merged, owners, hours, stats = nbm_runs.series(store, fs, run, unique, start_h, workers, decoders, log)
    report = {'run': run, 'points': len(cells), 'cells': len(unique), 'start': start_h * 3600, 'hours': len(hours),
              'stats': stats, 'vars': {}, 'elevation': elevation.meta()['source'],
              'cellCheck': cell_check if check else None}
    if not check:                                   # timing only, as an ingest would run
        report['bucketChanged'] = None
        return report
    past = (np.array(hours) <= run // 3600)[:, None]          # hours before the newest run: older runs' values
    for v in FIELDS:
        theirs = src.series(v, unique, hours)
        b = np.stack([theirs[c] for c in unique], axis=1)          # [hours][cells]
        a = merged[v]
        both = ~np.isnan(a) & ~np.isnan(b)
        same = both & (a == b)
        r = {'values': int(both.sum()), 'identical': int(same.sum()),
             'oursOnly': int((~np.isnan(a) & np.isnan(b)).sum()), 'theirsOnly': int((np.isnan(a) & ~np.isnan(b)).sum()),
             'pastValues': int((both & past).sum()), 'pastIdentical': int((same & past).sum())}
        bad = both & (a != b)
        by_run = {}
        for i, j in np.argwhere(bad):
            k = ens.run_name(int(owners[v][i, j]))
            by_run[k] = by_run.get(k, 0) + 1
        r['differentByOurRun'] = by_run
        r['worst'] = [{'t': ens.run_name(hours[i] * 3600), 'cell': list(unique[j]), 'ours': float(a[i, j]),
                       'theirs': float(b[i, j]), 'ourRun': ens.run_name(int(owners[v][i, j]))}
                      for i, j in np.argwhere(bad)[:5]]
        report['vars'][v] = r
    after = src.meta()
    report['bucketChanged'] = after.get('last_run_modification_time') != meta.get('last_run_modification_time')
    return report


def trial(store, workers=16, decoders=2, check=True, log=print):
    """On Lambda (handler event {"model": "trial_nbm_raw"}): compare for every point in points.json and keep the
    report at trial/nbm_raw/<run>.json beside the model files. Writes nothing Ski Atlas reads."""
    points = json.loads(store.get('points.json'))['points']
    report = compare(points, workers, decoders, check, store, log)
    store.put(f'trial/nbm_raw/{ens.run_name(report["run"])}.json', json.dumps(report, separators=(',', ':')))
    summary = {'run': report['run'], 'cells': report['cells'], 'stats': report['stats'],
               'bucketChanged': report['bucketChanged'], 'elevation': report['elevation'],
               'cellsSame': report['cellCheck'] and f"{report['cellCheck']['same']}/{len(points)}",
               'workers': workers, 'decoders': decoders,
               'identical': {v: f'{r["identical"]}/{r["values"]}' for v, r in report['vars'].items()},
               'pastIdentical': {v: f'{r["pastIdentical"]}/{r["pastValues"]}' for v, r in report['vars'].items()},
               'differentByOurRun': {v: r['differentByOurRun'] for v, r in report['vars'].items() if r['differentByOurRun']}}
    print(json.dumps(summary))
    return summary
