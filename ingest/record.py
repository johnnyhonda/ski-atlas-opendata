"""Our own forecast record (docs/plan-replace-open-meteo.md in Ski Atlas, Phase 1 and 4): every run of every
deterministic model, kept, so Ski Atlas's temperature correction can one day learn from past forecasts without
Open-Meteo's Previous Runs API. Today it asks that API for each model's 2 m temperature at a region's primary
SNOTEL station, 1 to 7 days before each hour of the last 16 days; rebuilding that needs each run as it was
when it was the newest, which the bucket doesn't keep (each chunk holds the newest run only).

Its own Lambda (infra/program.py: skieratlas-ingest-record), started every 20 minutes by a schedule, so no run
is missed and Ski Atlas's starts of the ingest are never refused for it. Each start, for each model: if the
bucket has a run (or a change to one) not yet recorded, the 2 m temperature at every point of kind "station"
in points.json, built with the ingest's own code (the same values the forecast files have), written to
  cache/_domain/models/<model>/record/<run>.json
    {format, model, run, modified, domains?, start, hours, units, points: {id: [°F each hour from start]}}
one file per run, rewritten if the run changes. Ski Atlas's data bucket expires cache/_domain/ after 31 days,
which keeps the 16 days and 7 leads the correction needs.
"""
import hashlib
import json
import os
import time

from .handler import MODELS, PREFIX, Store, run_name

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
    for model, mod in MODELS.items():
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
    return record(Store(os.environ['DATA_BUCKET']))
