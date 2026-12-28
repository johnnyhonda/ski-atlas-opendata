"""Phase 0 Lambda test: ingest one whole ensemble run (every step, tp/APCP and 2t/TMP, every member) and
pull the values at 74 grid cells, the size of Ski Atlas today. Measures what the plan needs: wall time,
download and decode time, bytes, fields. Reuses the trial's download and decode code unchanged.

Event: {"model": "ecmwf" | "gefs", "init": "2026-12-27T00", "workers": 6}
"""
import resource
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / 'trial'))
import ecmwf_ens_parity as E  # noqa: E402
import gefs_ens_parity as G  # noqa: E402

# 74 cells on the 0.25° grid (Open-Meteo's x from 180 W, y from 90 S) spread over the western US,
# 35-49 N and 122-104 W. The cost is per field, so which cells doesn't matter; extraction is per cell.
CELLS = [(int((lon + 180) / 0.25), int((lat + 90) / 0.25))
         for lat in (35, 37, 39, 41, 43, 45, 47, 49) for lon in range(-122, -103, 2)][:74]


def handler(event, context=None):
    model = event['model']
    init = datetime.strptime(event['init'], '%Y-%m-%dT%H').replace(tzinfo=timezone.utc)
    workers = int(event.get('workers', 6))
    tmp = Path(tempfile.mkdtemp())  # a fresh cache: every step is downloaded
    if model == 'ecmwf':
        E.CACHE = tmp
        f = E.Fetcher()
        jobs = [(s, ['2t'] if s == 0 else ['tp', '2t']) for s in E.steps_of(init)]
    else:
        G.CACHE = tmp
        f = G.Fetcher()
        jobs = [(s, ['TMP'] if s == 0 else ['APCP', 'TMP']) for s in range(0, 241, 3)]
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(lambda j: f.step(init, j[0], j[1], CELLS), jobs))
    wall = time.time() - t0
    return {'model': model, 'init': event['init'], 'workers': workers, 'cells': len(CELLS), 'steps': len(jobs),
            'fields': f.fields, 'gb': round(f.bytes / 1e9, 3), 'wall_s': round(wall, 1),
            'download_s_summed': round(f.download_s, 1), 'decode_s': round(f.decode_s, 1),
            'decode_ms_per_field': round(1000 * f.decode_s / max(1, f.fields), 2),
            'mb_per_s': round(f.bytes / 1e6 / wall, 1),
            'max_rss_mb': round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)}


if __name__ == '__main__':
    import json
    print(json.dumps(handler(json.loads(sys.argv[1]))))
