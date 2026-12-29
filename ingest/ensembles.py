"""The ensembles' job (docs/plan-replace-open-meteo.md in Ski Atlas, Phase 3): ECMWF IFS 0.25° ensemble
(ingest/ecmwf_ens.py) and NOAA GEFS 0.25° (gefs.py), every member's hourly precipitation and 2 m temperature,
built from the agencies' own files (ingest/ens.py).

Its own Lambda (infra/program.py: skieratlas-ingest-ens), started by a schedule (ENS_EVERY), one at a time.
Ski Atlas never starts it: a new run appears every 6 hours, on the agencies' clock, not on a visitor's. Each start,
for each model:
  - the newest run whose files are all in the agency's bucket; nothing to do if latest.json has it already, for
    the same points;
  - the runs its merged series needs, from the store of runs (<model>/runs/<run>.npz: only the steps each run
    supplies, at every point's cell), the missing steps fetched from the agency and stored. A full set is
    several GB; if time runs short (ENS_BUDGET_S) the job stops with what it fetched kept, and the next start
    goes on from there;
  - every point's hourly members, written as the other models are (handler.write): one file per region in
    <model>/<run>-<modified>/, then <model>/latest.json, which also lists the last few builds (`previous`) so
    Ski Atlas's parity check can take the build of the run Open-Meteo serves, hours behind the agencies.
Event: {} or {"models": ["ncep_gefs025"], "force": false}.
"""
import hashlib
import json
import os
import time

import fsspec

from . import ecmwf_ens, ens, gefs
from .handler import FORMAT, PREFIX, Store, write

SPECS = {m.MODEL: m for m in (ecmwf_ens, gefs)}
KEEP = 6            # builds listed in latest.json `previous`: a day and a half of runs
BUDGET_S = int(os.environ.get('ENS_BUDGET_S', 660))   # of the function's 900 s, leaving time to build and write


def ingest(models, store, force=False, now=None, budget_s=BUDGET_S, log=print):
    t_start = time.time()
    deadline = t_start + budget_s
    raw = store.get('points.json')
    if raw is None:
        raise RuntimeError(f'no {PREFIX}points.json: Ski Atlas writes it')
    points = json.loads(raw)['points']
    points_hash = hashlib.sha256(raw).hexdigest()[:16]
    fs = fsspec.filesystem('s3', anon=True)
    src = ens.Source(fs)
    out, failed = {}, []
    for model in models:
        spec = SPECS[model]
        try:
            now_s = now or time.time()
            newest = ens.newest_complete(spec, fs, now_s)
            if newest is None:
                out[model] = 'no complete run in the last day'
                continue
            latest = json.loads(store.get(f'{model}/latest.json') or 'null')
            if (not force and latest and latest.get('format') == FORMAT and latest.get('run') == newest
                    and latest.get('pointsHash') == points_hash):
                out[model] = {'skipped': 'already has this run', 'run': newest}
                continue
            t0 = time.time()
            built = ens.build(spec, points, now_s, store, newest, source=src, deadline=deadline, log=log)
            summary = write(model, store, built, points, points_hash, t0, keep=KEEP)
            out[model] = {k: summary[k] for k in ('run', 'points', 'missing', 'seconds')}
        except ens.Incomplete as e:
            out[model] = {'continuing': str(e)}       # the next start goes on from the stored runs
        except Exception as e:  # one model's failure doesn't stop the other's
            failed.append(model)
            out[model] = {'error': f'{type(e).__name__}: {e}'}
    log(json.dumps(out))
    if failed:
        raise RuntimeError(f'failed: {", ".join(failed)} ({json.dumps(out)})')
    return out


def handler(event, context):
    models = event.get('models') or list(SPECS)
    unknown = [m for m in models if m not in SPECS]
    if unknown:
        raise ValueError(f'unknown models {unknown}: of {", ".join(SPECS)}')
    return ingest(models, Store(os.environ['DATA_BUCKET']), force=bool(event.get('force')))
