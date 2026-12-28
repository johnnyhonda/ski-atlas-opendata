"""Parity test: the NBM forecast ingest.nbm builds, for every point in a Ski Atlas points list, against the API's
reply to Ski Atlas's own NBM request (forecast-data.js forecastQuery('fast')), value for value.

Usage: .venv/bin/python -I tests/parity_nbm.py <points.json> [--limit N]
Exits 1 on any mismatch. The run must be the same on both sides: the API's meta.json is read before and after.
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
from ingest import nbm  # noqa: E402

UA = 'ski-atlas (https://github.com/johnnyhonda/ski-atlas)'
HOURLY_VARS = ['precipitation', 'temperature_2m', 'temperature_700hPa', 'apparent_temperature', 'relative_humidity_2m',
               'wind_speed_10m', 'wind_direction_10m', 'wind_gusts_10m', 'cloud_cover', 'freezing_level_height',
               'wind_direction_700hPa', 'wind_speed_700hPa']


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
        return json.load(r)


def api_run():
    return get('https://api.open-meteo.com/data/ncep_nbm_conus/static/meta.json')['last_run_initialisation_time']


def api_reply(p):
    q = {'latitude': p['lat'], 'longitude': p['lon'], 'elevation': p['elevM'], 'forecast_days': 16, 'timezone': p['tz'],
         'temperature_unit': 'fahrenheit', 'wind_speed_unit': 'mph', 'precipitation_unit': 'inch',
         'hourly': ','.join(HOURLY_VARS), 'models': 'ncep_nbm_conus', 'past_days': 1}
    return get('https://api.open-meteo.com/v1/forecast?' + urllib.parse.urlencode(q))


def main():
    points = json.loads(Path(sys.argv[1]).read_text())['points']
    if '--limit' in sys.argv:
        points = points[:int(sys.argv[sys.argv.index('--limit') + 1])]
    run0 = api_run()
    t0 = time.time()
    ours = nbm.build(points, time.time())
    build_s = time.time() - t0
    with ThreadPoolExecutor(4) as ex:
        replies = list(ex.map(api_reply, points))
    run1 = api_run()
    if not (run0 == run1 == ours['run']):
        sys.exit(f'runs differ (API {run0} -> {run1}, ours {ours["run"]}): run again')
    total = same = nullmis = 0
    coord_off = 0.0
    bad = []
    for p, a in zip(points, replies):
        o = ours['points'].get(p['id'])
        if o is None:
            bad.append((p['id'], 'not on the grid'))
            continue
        off = a['utc_offset_seconds']
        for i, t in enumerate(a['hourly']['time']):
            utc = int(datetime.fromisoformat(t).replace(tzinfo=timezone.utc).timestamp()) - off
            k = (utc - ours['start']) // 3600
            for var in HOURLY_VARS:
                theirs = a['hourly'][var][i]
                mine = o['hourly'][var][k] if var in o['hourly'] and 0 <= k < ours['hours'] else None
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
        # the reply's cell coordinates: within 0.0001° of the API's, not to the digit; Ski Atlas doesn't read them
        coord_off = max(coord_off, abs(o['latitude'] - a['latitude']), abs(o['longitude'] - a['longitude']))
    print(f'run {datetime.fromtimestamp(ours["run"], timezone.utc):%Y-%m-%dT%HZ}; {len(points)} points; build {build_s:.1f} s')
    print(f'{same}/{total} values identical, {nullmis} null mismatches, {len(bad)} problems; cell coordinates within {coord_off:.5f}°')
    for b in bad[:20]:
        print('  ', b)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
