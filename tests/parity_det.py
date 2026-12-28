"""Parity test: the ECMWF, GFS and GEM forecasts ingest/ecmwf.py, gfs.py and gem.py build, for every point in a
Ski Atlas points list, against the API's reply to Ski Atlas's own global-models request (forecast-data.js
forecastQuery('global'): the three models in one request), value for value.

Usage: .venv/bin/python -I tests/parity_det.py <points.json> [--limit N] [--models ecmwf_ifs025,gfs_global,...]
Exits 1 on any mismatch. The runs must be the same on both sides: the API's meta.json for each domain is read
before and after.
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ingest import ecmwf, gem, gfs  # noqa: E402

UA = 'ski-atlas (https://github.com/johnnyhonda/ski-atlas)'
HOURLY_VARS = ['precipitation', 'temperature_2m', 'temperature_700hPa', 'apparent_temperature', 'relative_humidity_2m',
               'wind_speed_10m', 'wind_direction_10m', 'wind_gusts_10m', 'cloud_cover', 'freezing_level_height',
               'wind_direction_700hPa', 'wind_speed_700hPa']
ALL = {m.MODEL: m for m in (ecmwf, gfs, gem)}


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
        return json.load(r)


def api_runs(paths):
    return {p: get(f'https://api.open-meteo.com/data/{p}/static/meta.json')['last_run_initialisation_time'] for p in paths}


def api_reply(p):
    """Ski Atlas's request, always for all three models (the reply's keys are <variable>_<model>)."""
    q = {'latitude': p['lat'], 'longitude': p['lon'], 'elevation': p['elevM'], 'forecast_days': 16, 'timezone': p['tz'],
         'temperature_unit': 'fahrenheit', 'wind_speed_unit': 'mph', 'precipitation_unit': 'inch',
         'hourly': ','.join(HOURLY_VARS), 'models': ','.join(ALL), 'past_days': 1}
    return get('https://api.open-meteo.com/v1/forecast?' + urllib.parse.urlencode(q))


def main():
    points = json.loads(Path(sys.argv[1]).read_text())['points']
    if '--limit' in sys.argv:
        points = points[:int(sys.argv[sys.argv.index('--limit') + 1])]
    models = sys.argv[sys.argv.index('--models') + 1].split(',') if '--models' in sys.argv else list(ALL)
    ours = {}
    for m in models:
        t0 = time.time()
        ours[m] = ALL[m].build(points, time.time())
        print(f'{m}: built {len(ours[m]["points"])} points in {time.time() - t0:.1f} s, runs {ours[m]["domains"]}')
    paths = sorted({p for o in ours.values() for p in o['domains']})
    run0 = api_runs(paths)
    with ThreadPoolExecutor(4) as ex:
        replies = list(ex.map(api_reply, points))
    run1 = api_runs(paths)
    mine_runs = {p: r for o in ours.values() for p, r in o['domains'].items()}
    if not (run0 == run1 == mine_runs):
        sys.exit(f'runs differ (API {run0} -> {run1}, ours {mine_runs}): run again')
    failed = False
    for m in models:
        o_all = ours[m]
        total = same = nullmis = 0
        bad = []
        for p, a in zip(points, replies):
            o = o_all['points'].get(p['id'])
            if o is None:
                bad.append((p['id'], 'not on the grid'))
                continue
            off = a['utc_offset_seconds']
            for i, t in enumerate(a['hourly']['time']):
                k = (int(datetime.fromisoformat(t).replace(tzinfo=timezone.utc).timestamp()) - off - o_all['start']) // 3600
                for var in HOURLY_VARS:
                    theirs = a['hourly'][f'{var}_{m}'][i]
                    mine = o['hourly'][var][k] if var in o['hourly'] and 0 <= k < o_all['hours'] else None
                    if theirs is None or mine is None:
                        if (theirs is None) != (mine is None):
                            nullmis += 1
                            bad.append((p['id'], t, var, mine, theirs))
                        continue
                    total += 1
                    if mine == theirs:
                        same += 1
                    else:
                        bad.append((p['id'], t, var, mine, theirs))
            for var in HOURLY_VARS:
                unit = a['hourly_units'][f'{var}_{m}']
                if o_all['units'].get(var, 'undefined') != unit:
                    bad.append((p['id'], var, 'unit', o_all['units'].get(var), unit))
        print(f'{m}: {same}/{total} values identical, {nullmis} null mismatches, {len(bad)} problems')
        for b in bad[:12]:
            print('  ', b)
        failed |= bool(bad)
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
