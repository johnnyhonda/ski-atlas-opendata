"""NOAA NBM CONUS (`ncep_nbm_conus`) point forecasts from NOAA's own GRIB2 files, the model's ingest since
2026-12-31 (Ski Atlas next-steps, section 2): the same files as the bucket path (ingest/nbm.py, kept for
comparison), from the agency instead of Open-Meteo's bucket.

  - the run: NOAA's newest whose every file is in s3://noaa-nbm-grib2-pds (current);
  - the cells: our own elevations (ingest/nbm_elevation.py, URMA's terrain);
  - the series, from 48 h before now to the run's end: our own runs merged (ingest/nbm_runs.py), the newest whole
    and older ones for the hours they own, as Open-Meteo stores them (ingest/nbm_raw.py);
  - the file: nbm.finish, the bucket path's own elevation correction, apparent temperature, units and digits.

Where Open-Meteo wrote only some variables of a run, its series holds the previous run for an hour; ours always
has the newest run NOAA published (docs/mathematics.md, 7.7).
"""
import time

import fsspec
import numpy as np

from . import nbm, nbm_elevation, nbm_raw, nbm_runs

MODEL = nbm.MODEL
OUTPUT = nbm.OUTPUT


def run_files(fs, run_s):
    """{name: last modified (epoch s)} of a run's core files, or {} if it has none yet."""
    t = time.gmtime(run_s)
    folder = (f'{nbm_raw.BUCKET}/blend.{t.tm_year:04d}{t.tm_mon:02d}{t.tm_mday:02d}/{t.tm_hour:02d}/core/')
    try:
        listing = fs.ls(folder, detail=True, refresh=True)
    except FileNotFoundError:
        return {}
    return {o['name'].rsplit('/', 1)[1]: int(o['LastModified'].timestamp()) for o in listing}


def complete(fs, run_s):
    """The run's modified time (its newest file) if every file the build reads is there (a .grib2 and its .idx
    for each step), else None."""
    files = run_files(fs, run_s)
    hh = time.gmtime(run_s).tm_hour
    need = []
    for h, _ in nbm_raw.plan(hh):
        name = f'blend.t{hh:02d}z.core.f{h:03d}.co.grib2'
        need += [name, name + '.idx']
    if not files or any(n not in files for n in need):
        return None
    return max(files[n] for n in need)


def current(fs=None, now=None, back=6):
    """The run the model would be built from now: {run, modified}, NOAA's newest complete run in the last few
    hours."""
    fs = fs or fsspec.filesystem('s3', anon=True)
    top = int(now or time.time()) // 3600 * 3600
    for k in range(back + 1):
        run_s = top - k * 3600
        modified = complete(fs, run_s)
        if modified is not None:
            return {'run': run_s, 'modified': modified}
    raise RuntimeError(f'no complete NBM run at NOAA in the last {back} hours')


def build(points, now_s, store=None, fs=None, workers=16, decoders=2, run=None, log=print):
    """Every point's hourly forecast from NOAA's newest complete run (or `run`, to compare with the bucket's),
    as nbm.build gives it from the bucket: {model, run, modified, start, hours, units, points: {id: {...}},
    missing, source}."""
    fs = fs or fsspec.filesystem('s3', anon=True)
    cur = current(fs, now_s) if run is None else {'run': run, 'modified': complete(fs, run)}
    grid = nbm.Grid()
    elevation = nbm_elevation.Elevation(store, fs, log=log)
    cells, missing = {}, []
    for p in points:
        c = grid.cell(p['lat'], p['lon'], p['elevM'], elevation.window)
        if c is None:
            missing.append(p['id'])
        else:
            cells[p['id']] = c
    unique = sorted({(x, y) for x, y, _ in cells.values()})
    start_h = int(now_s) // 3600 - nbm.PAST_H
    merged, _, hours, report = nbm_runs.series(store, fs, cur['run'], unique, start_h, workers, decoders, log)
    # the file ends at the last hour with any value, as the bucket's data_end_time does
    filled = np.zeros(len(hours), dtype=bool)
    for v in nbm.STORED:
        filled |= ~np.isnan(merged[v]).all(axis=1)
    n = int(np.flatnonzero(filled)[-1]) + 1 if filled.any() else 0
    hours = hours[:n]
    read = {v: {c: merged[v][:n, i] for i, c in enumerate(unique)} for v in nbm.STORED}
    return {'model': MODEL, 'run': cur['run'], 'modified': cur['modified'], 'start': start_h * 3600,
            'hours': len(hours), 'units': {var: unit for var, (_, unit) in OUTPUT.items()},
            'points': nbm.finish(points, cells, read, nbm.STORED, grid), 'missing': missing,
            'source': {'runs': report['runs'], 'built': len(report['built']), 'messages': report['messages'],
                       'absent': report['absent'], 'elevation': elevation.meta()['source']}}
