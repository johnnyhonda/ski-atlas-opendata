"""Offline check: the production code for ECMWF, GFS and GEM (ingest/det.py and the model modules) on the Phase 0
trial's saved bucket reads (out/det/<snapshot>/bucket.json, from trial/det_parity.py), against the API replies
saved with them, value for value in Ski Atlas's units. No network.

Usage: .venv/bin/python -I tests/det_snapshots.py out/det/<snapshot> [...]
"""
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ingest import det, ecmwf, gem, gfs  # noqa: E402

MODELS = {m.MODEL: m for m in (ecmwf, gfs, gem)}


def series_of(dom_data):
    x, y = dom_data['cell'][:2]
    return {var: {'start': s['start'], 'dt': s['dt'], 'scale': s['scale'], (x, y): np.array(s['values'], np.float32)}
            for var, s in dom_data['series'].items()}


def main():
    bad = total = same = 0
    for snap in map(Path, sys.argv[1:]):
        b = json.loads((snap / 'bucket.json').read_text())
        for pid, sp in b['points'].items():
            reply = json.loads((snap / f'api-{pid}-site.json').read_text())
            off = reply['utc_offset_seconds']
            hours = np.array([int(datetime.fromisoformat(t).replace(tzinfo=timezone.utc).timestamp()) - off
                              for t in reply['hourly']['time']], dtype=np.int64)
            elev = reply['elevation']
            for model in b.get('models') or list(MODELS):
                mod = MODELS[model]
                cells = {d: (tuple(sp[d]['cell']) if sp.get(d) else None) for d in mod.DOMAINS}
                hourly = {d: (det.domain_hourly(d, cells[d][:2], series_of(sp[d]), hours) if cells[d] else None)
                          for d in mod.DOMAINS}
                si = mod.combine(hourly, cells, elev)
                for var in b.get('vars') or list(det.OUTPUT):
                    if var not in det.OUTPUT:
                        continue
                    theirs = reply['hourly'].get(f'{var}_{model}', reply['hourly'].get(var))
                    dec = det.OUTPUT[var][0]
                    mine = ([None] * len(theirs) if var not in si else
                            [det.json_number(v, dec) for v in det.to_site(var, si[var])])
                    for i, (m, t) in enumerate(zip(mine, theirs)):
                        if t is None and m is None:
                            continue
                        total += 1
                        if m == t:
                            same += 1
                        else:
                            bad += 1
                            if bad <= 15:
                                print('  ', snap.name, pid, model, var, reply['hourly']['time'][i], 'ours', m, 'api', t)
    print(f'{same}/{total} identical, {bad} different')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
