"""Parity test: past forecasts (ingest/previous.py) against Open-Meteo's Previous Runs API, asked exactly as Ski
Atlas's temperature correction asks it (core/server/index.js learnTemp): temperature_2m_previous_day1..7 at each
SNOTEL station in the points list, the last 16 days and today, °F, GMT, value for value.

Usage: .venv/bin/python -I tests/parity_previous.py <points.json> [--models ecmwf_ifs025,...] [--limit N] [--days 16]
Exits 1 on any mismatch. The models rebuilt from Open-Meteo's archive of runs (ECMWF, GFS, GEM); NBM comes from our
own record, and Ski Atlas's nightly check compares it once the record covers its window.
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ingest import previous  # noqa: E402

UA = 'ski-atlas (https://github.com/johnnyhonda/ski-atlas)'


def arg(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def api_reply(p, models, start, end):
    q = {'latitude': p['lat'], 'longitude': p['lon'], 'elevation': p['elevM'], 'start_date': start, 'end_date': end,
         'hourly': ','.join(f'temperature_2m_previous_day{n}' for n in previous.LEADS), 'models': ','.join(models),
         'temperature_unit': 'fahrenheit', 'timezone': 'GMT'}
    url = 'https://previous-runs-api.open-meteo.com/v1/forecast?' + urllib.parse.urlencode(q)
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=120) as r:
        return json.load(r)


def main():
    points = [p for p in json.loads(Path(sys.argv[1]).read_text())['points'] if p.get('kind') == 'station']
    if '--limit' in sys.argv:
        points = points[:int(arg('--limit'))]
    models = arg('--models', ','.join(previous.ARCHIVED)).split(',')
    today = datetime.now(timezone.utc).date()
    start = today - timedelta(days=int(arg('--days', 16)))
    s = int(datetime(start.year, start.month, start.day, tzinfo=timezone.utc).timestamp())
    e = int(datetime(today.year, today.month, today.day, 23, tzinfo=timezone.utc).timestamp())
    ours = {}
    for m in models:
        t0 = time.time()
        ours[m] = previous.build(previous.ARCHIVED[m], points, s, e)
        print(f'{m}: built {len(ours[m]["points"])} stations in {time.time() - t0:.1f} s')
    failed = False
    replies = [api_reply(p, models, start.isoformat(), today.isoformat()) for p in points]
    for m in models:
        o = ours[m]
        total = same = nullmis = 0
        bad = []
        by_lead = {n: [0, 0] for n in previous.LEADS}
        for p, a in zip(points, replies):
            mine = o['points'].get(p['id'])
            if mine is None:
                bad.append((p['id'], 'not on the grid'))
                continue
            for i, t in enumerate(a['hourly']['time']):
                k = (int(datetime.fromisoformat(t).replace(tzinfo=timezone.utc).timestamp()) - o['start']) // 3600
                for n in previous.LEADS:
                    key = f'temperature_2m_previous_day{n}'
                    theirs = a['hourly'].get(f'{key}_{m}', a['hourly'].get(key))[i]
                    v = mine[key][k] if 0 <= k < o['hours'] else None
                    if theirs is None or v is None:
                        if (theirs is None) != (v is None):
                            nullmis += 1
                            bad.append((p['id'], t, n, v, theirs))
                        continue
                    total += 1
                    by_lead[n][1] += 1
                    if v == theirs:
                        same += 1
                        by_lead[n][0] += 1
                    else:
                        bad.append((p['id'], t, n, v, theirs))
        print(f'{m}: {same}/{total} identical, {nullmis} null mismatches; by lead day: '
              + ' '.join(f'{n}:{a}/{b}' for n, (a, b) in by_lead.items()))
        for b in bad[:10]:
            print('  ', b)
        failed |= bool(bad)
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
