"""Before the switch (ingest/nbm_noaa.py): Ski Atlas's NBM file entries from NOAA's files against the bucket
path's (ingest/nbm.py), for the same run and window, value by value as the JSON has them.

  .venv/bin/python -m tests.compare_nbm_paths <points.json> [--points N]

Every difference should be an hour after a run Open-Meteo wrote only some variables of (docs/mathematics.md,
7.7): the report lists them by hour.
"""
import argparse
import json
import sys
import time
from collections import Counter

from ingest import nbm, nbm_noaa


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('points')
    ap.add_argument('--points', dest='n', type=int, default=0)
    a = ap.parse_args()
    pts = json.load(open(a.points))['points']
    pts = pts[:a.n] if a.n else pts
    now = time.time()
    theirs = nbm.build(pts, now)
    ours = nbm_noaa.build(pts, now, run=theirs['run'], log=lambda s: print(s, file=sys.stderr))
    assert (ours['start'], ours['units']) == (theirs['start'], theirs['units'])
    total, same, hours = Counter(), Counter(), Counter()
    cells = 0
    for pid, t in theirs['points'].items():
        o = ours['points'].get(pid)
        cells += o is not None and o['cell'] == t['cell'] and o['cellElevM'] == t['cellElevM']
        for var, tv in t['hourly'].items():
            ov = o['hourly'][var]
            n = min(len(tv), len(ov))
            for i in range(n):
                if tv[i] is None and ov[i] is None:
                    continue
                total[var] += 1
                if tv[i] == ov[i]:
                    same[var] += 1
                else:
                    hours[(var, time.strftime('%dT%HZ', time.gmtime(theirs['start'] + i * 3600)))] += 1
            total[var + ' length'] += abs(len(tv) - len(ov))
    print(json.dumps({'run': theirs['run'], 'points': len(theirs['points']), 'sameCell': cells,
                      'hours': [theirs['hours'], ours['hours']],
                      'identical': {v: f'{same[v]}/{total[v]}' for v in nbm.OUTPUT},
                      'lengthDifferences': {k: v for k, v in total.items() if k.endswith('length') and v},
                      'differentHours': {f'{v} {h}': n for (v, h), n in sorted(hours.items())},
                      'source': ours['source']}, indent=1))


if __name__ == '__main__':
    main()
