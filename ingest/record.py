"""Our own forecast record of NBM (docs/plan-replace-open-meteo.md in Ski Atlas, Phase 4): every hourly run, kept,
for the past forecasts Ski Atlas's temperature correction learns from (ingest/previous.py). The other models'
past runs are in Open-Meteo's own archive (openmeteo/data_run), which keeps every one of their runs but only
every third NBM run; the Previous Runs API uses every NBM run, and the bucket's chunks hold only the newest.

Its own Lambda (infra/program.py: skieratlas-ingest-record), started every 5 minutes by a schedule: NBM's runs
can land minutes apart (at 20 minutes, one run in six was missed). Each start: if the bucket has an NBM run (or a
change to one) not yet recorded, the 2 m temperature at every point of kind "station" in points.json, built with
the ingest's own code (the same values the forecast files have, which for NBM, stored hourly, are the Previous
Runs API's), written to
  cache/_domain/models/ncep_nbm_conus/record/<run>.json
    {format, model, run, modified, start, hours, units, points: {id: [°F each hour from start]}}
one file per run, rewritten if the run changes. Ski Atlas's data bucket expires cache/_domain/ after 31 days,
which keeps the 17 days and 7 leads the correction needs.
"""
import hashlib
import json
import os
import time

from .handler import MODELS, PREFIX, Store, run_name

RECORDED = ['ncep_nbm_conus']

FORMAT = 1
VARS = ['temperature_2m']
KIND = 'station'


def record(store, now=None):
    raw = store.get('points.json')
    if raw is None:
        raise RuntimeError(f'no {PREFIX}points.json: Ski Atlas writes it')
    points = [p for p in json.loads(raw)['points'] if p.get('kind') == KIND]
    points_hash = hashlib.sha256(json.dumps(points, sort_keys=True).encode()).hexdigest()[:16]
    out = {}
    for model in RECORDED:
        mod = MODELS[model]
        try:
            cur = mod.current()
            key = f'{model}/record/{run_name(cur["run"])}.json'
            held = json.loads(store.get(key) or 'null')
            if held and held.get('modified') == cur['modified'] and held.get('pointsHash') == points_hash:
                out[model] = 'recorded already'
                continue
            t0 = time.time()
            for attempt in range(3):
                try:
                    built = mod.build(points, now or time.time(), only=VARS)
                    break
                except RuntimeError:
                    if attempt == 2:
                        raise
                    time.sleep(10)
            body = {'format': FORMAT, 'model': model, 'run': built['run'], 'modified': built['modified'],
                    **({'domains': built['domains']} if 'domains' in built else {}),
                    'start': built['start'], 'hours': built['hours'], 'units': {v: built['units'][v] for v in VARS},
                    'pointsHash': points_hash, 'missing': built['missing'],
                    'points': {pid: p['hourly']['temperature_2m'] for pid, p in built['points'].items()}}
            # the run's own name: a build can land on a newer run than current() saw
            store.put(f'{model}/record/{run_name(built["run"])}.json', json.dumps(body, separators=(',', ':')))
            out[model] = {'run': built['run'], 'points': len(body['points']), 'seconds': round(time.time() - t0, 1)}
        except Exception as e:  # one model's failure doesn't stop the others' record
            out[model] = f'failed: {e}'
    if any(isinstance(v, str) and v.startswith('failed') for v in out.values()):
        raise RuntimeError(json.dumps(out))   # after the others are written: counted as the function's error
    return out


def handler(event, context):
    out = record(Store(os.environ['DATA_BUCKET']))
    print(json.dumps(out))
    return out
