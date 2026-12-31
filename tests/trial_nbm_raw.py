"""Trial: NBM from NOAA's GRIB2 (ingest/nbm_raw.py) against Open-Meteo's bucket, stored value by stored value.

  .venv/bin/python -m tests.trial_nbm_raw <points.json> [--points N] [--workers W]

Takes the run the bucket holds now, builds it from NOAA's files at the same cells, and compares each variable
at every hour of the run (1-264 h after it). The bucket's chunks hold the newest run for those hours, so the
two should be the same numbers. Open-Meteo writes a run one variable at a time: a variable still on the
previous run is reported as such (its values then match nothing), and the script can be run again.
"""
import argparse
import json
import sys

from ingest.nbm_raw import compare


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('points')
    ap.add_argument('--points', dest='n', type=int, default=0)
    ap.add_argument('--workers', type=int, default=16)
    a = ap.parse_args()
    pts = json.load(open(a.points))['points']
    if a.n:
        pts = pts[:a.n]
    r = compare(pts, a.workers, log=lambda s: print(s, file=sys.stderr))
    print(json.dumps(r, indent=1))


if __name__ == '__main__':
    main()
