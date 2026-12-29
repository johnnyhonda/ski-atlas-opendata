"""Parity test: the ensembles ingest/ecmwf_ens.py and gefs.py build (every member's hourly precipitation and
2 m temperature) against the API's reply to Ski Atlas's own ensemble request (forecast-data.js
forecastQuery('ensemble'): both models in one request), value for value, units included.

Usage: .venv/bin/python -I tests/parity_ens.py <points.json> [--all] [--limit N] [--models ecmwf_ifs025_ensemble,...]
         [--store DIR]
By default one point per region (the API reply is 165 series a point); --all takes every point. Each model is
built as of the run the API serves (its meta.json, read before and after), so the API's lag behind the raw data
doesn't matter; and as of the next run too, when the agency has it complete: Open-Meteo writes a new run one
variable at a time and moves meta.json only at the end (seen 2026-12-29: ECMWF's 12z temperature already served,
its precipitation still 06z, meta.json on 06z). Each variable of each point, all its members, must match one of
the two builds whole. Runs fetched from the agencies are kept in --store (default out/ens-store) between attempts, as
the ingest keeps them in the data bucket. Exits 1 on any mismatch.
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import fsspec  # noqa: E402

from ingest import ecmwf_ens, ens, gefs  # noqa: E402

UA = 'ski-atlas (https://github.com/johnnyhonda/ski-atlas)'
ALL = {m.MODEL: m for m in (ecmwf_ens, gefs)}
API_ID = {'ecmwf_ifs025_ensemble': 'ecmwf_ifs025', 'ncep_gefs025': 'gfs025'}   # Ski Atlas's ENSEMBLES ids


class DiskStore:
    def __init__(self, root):
        self.root = Path(root)

    def get_bytes(self, key):
        p = self.root / key
        return p.read_bytes() if p.exists() else None

    def put_bytes(self, key, body):
        p = self.root / key
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(body)


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=90) as r:
        return json.load(r)


def api_runs(models):
    return {m: get(f'https://ensemble-api.open-meteo.com/data/{m}/static/meta.json')['last_run_initialisation_time']
            for m in models}


def api_reply(p):
    """Ski Atlas's request, always for both ensembles."""
    q = {'latitude': p['lat'], 'longitude': p['lon'], 'elevation': p['elevM'], 'forecast_days': 16, 'timezone': p['tz'],
         'temperature_unit': 'fahrenheit', 'wind_speed_unit': 'mph', 'precipitation_unit': 'inch',
         'hourly': 'precipitation,temperature_2m', 'models': ','.join(API_ID.values()), 'past_days': 1}
    return get('https://ensemble-api.open-meteo.com/v1/ensemble?' + urllib.parse.urlencode(q))


def arg(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def main():
    points = json.loads(Path(sys.argv[1]).read_text())['points']
    if '--all' not in sys.argv:
        seen = set()
        points = [p for p in points if not (p['region'] in seen or seen.add(p['region']))]
    if '--limit' in sys.argv:
        points = points[:int(arg('--limit'))]
    models = arg('--models', ','.join(ALL)).split(',')
    store = DiskStore(arg('--store', ROOT / 'out' / 'ens-store'))
    run0 = api_runs(models)
    print('API runs:', {m: datetime.fromtimestamp(r, timezone.utc).strftime('%Y-%m-%dT%HZ') for m, r in run0.items()})
    fs = fsspec.filesystem('s3', anon=True)
    now = time.time()
    ours = {}   # {model: [build as of the API's run, build as of the next run if complete]}
    for m in models:
        ours[m] = []
        for run in (run0[m], run0[m] + ens.CYCLE):
            if run != run0[m] and not ALL[m].complete(fs, run):
                continue
            t0 = time.time()
            ours[m].append(ens.build(ALL[m], points, now, store, run))
            print(f'{m}: built {len(ours[m][-1]["points"])} points as of {ens.run_name(run)} in {time.time() - t0:.1f} s')
    with ThreadPoolExecutor(4) as ex:
        replies = list(ex.map(api_reply, points))
    run1 = api_runs(models)
    if run0 != run1:
        sys.exit(f'the API moved to a new run ({run0} -> {run1}): run again')
    failed = False
    for m in models:
        spec, builds = ALL[m], ours[m]
        total = same = 0
        took = {}   # {(var, run): points}
        bad = []
        for p, a in zip(points, replies):
            off = a['utc_offset_seconds']
            times = [int(datetime.fromisoformat(t).replace(tzinfo=timezone.utc).timestamp()) - off for t in a['hourly']['time']]
            for var in ens.VARS:
                best = None
                for b in builds:
                    o = b['points'].get(p['id'])
                    if o is None:
                        continue
                    n = ok = 0
                    diffs = []
                    for k in ens.keys(var, spec.MEMBERS):
                        theirs_all = a['hourly'].get(f'{k}_{m}')
                        if theirs_all is None or a['hourly_units'][f'{k}_{m}'] != b['units'][k]:
                            diffs.append((k, 'missing or unit'))
                            continue
                        for t, ts, theirs in zip(a['hourly']['time'], times, theirs_all):
                            i = (ts - b['start']) // 3600
                            mine = o['hourly'][k][i] if 0 <= i < b['hours'] else None
                            if theirs is None and mine is None:
                                continue
                            n += 1
                            if mine == theirs:
                                ok += 1
                            else:
                                diffs.append((t, k, mine, theirs))
                    if best is None or len(diffs) < len(best[3]):
                        best = (b['run'], n, ok, diffs)
                if best is None:
                    bad.append((p['id'], 'not on the grid'))
                    continue
                run, n, ok, diffs = best
                total += n
                same += ok
                took[(var, ens.run_name(run))] = took.get((var, ens.run_name(run)), 0) + 1
                bad += [(p['id'], *d) for d in diffs]
        print(f'{m}: {same}/{total} values identical, {len(bad)} problems; each variable from: '
              + ', '.join(f'{v} {r} ({n} points)' for (v, r), n in sorted(took.items())))
        for b in bad[:12]:
            print('  ', b)
        failed |= bool(bad)
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
