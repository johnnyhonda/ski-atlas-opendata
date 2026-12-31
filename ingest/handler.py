"""The ingest Lambda (docs/plan-replace-open-meteo.md in Ski Atlas, Design 1, 1a and 3a).

Started by Ski Atlas's Lambda, asynchronously, when a model's files are older than its newest run, and
synchronously by its nightly job before the parity check. Event: {"model": "ncep_nbm_conus", "force": false};
the models: ncep_nbm_conus (ingest/nbm_noaa.py, from NOAA's files; also built every run by the record's
schedule, ingest/record.py), ecmwf_ifs025 (ecmwf.py), gfs_global (gfs.py), gem_seamless (gem.py); and
previous_temperature, the past forecasts the temperature correction learns from (ingest/previous.py).

Reads, in Ski Atlas's data bucket (DATA_BUCKET), under cache/_domain/models/:
  points.json                         every point, written by Ski Atlas's Lambda: {v, points: [{id, region,
                                      kind, lat, lon, elevM, tz}]}
Writes:
  <model>/<run>-<modified>/<region>.json
                                      one file per region per version of a run (the bucket's modification
                                      time: a run can be added to, and a model read from several domains
                                      changes with each): each point's hourly values as the API
                                      gives them in Ski Atlas's units, from `start` (UTC epoch seconds)
  <model>/latest.json                 the newest run written: its files, the points not covered, and when;
                                      for a model read from several domains, each domain's run (domains)
Nothing here names a point or a region: they all come from points.json.
"""
import hashlib
import json
import os
import time
from datetime import datetime, timezone

import boto3

from . import ecmwf, gem, gfs, nbm, nbm_noaa, nbm_raw, previous

PREFIX = 'cache/_domain/models/'
FORMAT = 1
MODELS = {m.MODEL: m for m in (nbm_noaa, ecmwf, gfs, gem)}   # NBM from NOAA's files (ingest/nbm.py: the bucket path)
NBM_KEEP = 6        # NBM builds listed in latest.json `previous`, for the parity check's run (NOAA is ahead of the API)
NBM_FRESH_S = 2 * 3600   # on request, a newer NBM run is left to the schedule (ingest/record.py) unless ours is older
RECORD_KIND = 'station'


class Store:
    def __init__(self, bucket, s3=None):
        self.bucket, self.s3 = bucket, s3 or boto3.client('s3')

    def get(self, key):
        try:
            return self.s3.get_object(Bucket=self.bucket, Key=PREFIX + key)['Body'].read()
        except self.s3.exceptions.NoSuchKey:
            return None

    def put(self, key, body):
        self.s3.put_object(Bucket=self.bucket, Key=PREFIX + key, Body=body, ContentType='application/json')

    get_bytes = get

    def list(self, prefix):
        """Every key under prefix, relative to PREFIX as get takes them"""
        out = []
        for page in self.s3.get_paginator('list_objects_v2').paginate(Bucket=self.bucket, Prefix=PREFIX + prefix):
            out += [o['Key'][len(PREFIX):] for o in page.get('Contents', [])]
        return out

    def put_bytes(self, key, body):
        self.s3.put_object(Bucket=self.bucket, Key=PREFIX + key, Body=body, ContentType='application/octet-stream')


def run_name(epoch):
    return datetime.fromtimestamp(epoch, timezone.utc).strftime('%Y%m%dT%H%MZ')


def ingest(model, store, force=False, now=None, scheduled=False):
    """Build and write the model's newest run. NBM (from NOAA, every hourly run) is built by the record's schedule
    (scheduled), which also writes the run's record; started on request it builds only when its files are older
    than NBM_FRESH_S or the points changed."""
    mod = MODELS[model]
    raw = store.get('points.json')
    if raw is None:
        raise RuntimeError(f'no {PREFIX}points.json: Ski Atlas writes it before starting the ingest')
    points = json.loads(raw)['points']
    points_hash = hashlib.sha256(raw).hexdigest()[:16]
    latest = json.loads(store.get(f'{model}/latest.json') or 'null')
    same = bool(latest and latest.get('format') == FORMAT and latest.get('pointsHash') == points_hash)
    is_nbm = mod is nbm_noaa
    if is_nbm and not scheduled and not force and same and time.time() - latest['run'] < NBM_FRESH_S:
        return {'model': model, 'skipped': 'fresh: the schedule builds each run', 'run': latest['run']}
    now_run = mod.current()
    record_key = f'{model}/record/{run_name(now_run["run"])}.json'
    if not force and same and latest.get('modified') == now_run['modified'] and (
            not is_nbm or store.get(record_key) is not None):
        return {'model': model, 'skipped': 'already has this run', 'run': latest['run']}
    t0 = time.time()
    for attempt in range(3):
        try:
            built = mod.build(points, now or time.time(), store=store) if is_nbm else mod.build(points, now or time.time())
            break
        except RuntimeError:
            if attempt == 2:
                raise
            time.sleep(20)
    summary = write(model, store, built, points, points_hash, t0, keep=NBM_KEEP if is_nbm else 0)
    out = {k: summary[k] for k in ('model', 'run', 'points', 'missing', 'seconds')}
    if is_nbm:
        out['source'] = built['source']
        out['record'] = write_record(store, built, points)
    return out


def write_record(store, built, points):
    """The run's 2 m temperature at every station, for the temperature correction's past forecasts
    (ingest/record.py, previous.py): <model>/record/<run>.json, from the build just written."""
    stations = [p for p in points if p.get('kind') == RECORD_KIND]
    body = {'format': FORMAT, 'model': built['model'], 'run': built['run'], 'modified': built['modified'],
            'start': built['start'], 'hours': built['hours'], 'units': {'temperature_2m': built['units']['temperature_2m']},
            'pointsHash': hashlib.sha256(json.dumps(stations, sort_keys=True).encode()).hexdigest()[:16],
            'missing': [p['id'] for p in stations if p['id'] not in built['points']],
            'points': {p['id']: built['points'][p['id']]['hourly']['temperature_2m'] for p in stations
                       if p['id'] in built['points']}}
    store.put(f'{built["model"]}/record/{run_name(built["run"])}.json', json.dumps(body, separators=(',', ':')))
    return len(body['points'])


def write(model, store, built, points, points_hash, t0, keep=0):
    """Write a build: one file per region in a folder of its own, then latest.json. keep > 0 also lists the
    builds before it (newest first, up to keep) in latest.json as `previous`, so a reader can pick the build
    of an older run (the ensembles' parity check, when the API is behind the agencies' files)."""
    run = f"{run_name(built['run'])}-{built['modified']}"   # files of one name never change (Ski Atlas keeps them)
    files = {}
    for region in sorted({p['region'] for p in points}):
        ids = [p['id'] for p in points if p['region'] == region and p['id'] in built['points']]
        body = {'format': FORMAT, 'model': model, 'run': built['run'], 'start': built['start'], 'hours': built['hours'],
                'units': built['units'], 'points': {i: built['points'][i] for i in ids}}
        key = f'{model}/{run}/{region}.json'
        store.put(key, json.dumps(body, separators=(',', ':')))
        files[region] = PREFIX + key
    summary = {'format': FORMAT, 'model': model, 'run': built['run'], 'modified': built['modified'],
               **({'domains': built['domains']} if 'domains' in built else {}),
               'start': built['start'], 'hours': built['hours'], 'files': files, 'missing': built['missing'],
               'pointsHash': points_hash, 'points': len(points), 'ingested': int(time.time()),
               'seconds': round(time.time() - t0, 1)}
    if keep:
        old = json.loads(store.get(f'{model}/latest.json') or 'null')
        if old and old.get('format') == FORMAT:
            prev = [{k: old[k] for k in ('run', 'modified', 'start', 'hours', 'files')}] + old.get('previous', [])
            summary['previous'] = [b for b in prev if b['run'] != built['run']][:keep]
    store.put(f'{model}/latest.json', json.dumps(summary, separators=(',', ':')))
    return summary


def handler(event, context):
    if event.get('model') == 'trial_nbm_raw':  # the NBM raw GRIB trial (ingest/nbm_raw.py): writes only trial/
        return nbm_raw.trial(Store(os.environ['DATA_BUCKET']), workers=int(event.get('workers', 16)),
                             decoders=int(event.get('decoders', 2)), check=bool(event.get('compare', True)))
    if event.get('model') == previous.MODEL:   # past forecasts for the temperature correction (ingest/previous.py)
        return previous.job(Store(os.environ['DATA_BUCKET']))
    if event.get('model', nbm.MODEL) not in MODELS:
        raise ValueError(f'unknown model {event.get("model")!r}: one of {", ".join(MODELS)}')
    return ingest(event.get('model', nbm.MODEL), Store(os.environ['DATA_BUCKET']), force=bool(event.get('force')))
