"""Phase 0 trial: rebuild Open-Meteo's NOAA GEFS 0.25° ensemble (`gfs025` on the ensemble API, which is
`ncep_gefs025`, the GfsDomain.gfs025_ens domain alone) hourly precipitation and 2 m temperature, all 31
members, from NOAA's own files, and compare it with the API value for value.

Inputs (anonymous, AWS Open Data):
  s3://noaa-gefs-pds/gefs.<date>/<HH>/atmos/pgrb2sp25/<gec00|gepNN>.t<HH>z.pgrb2s.0p25.f<FFF>
      member 0 is the control (gec00), members 1-30 gep01..gep30; every 3 h from 0 to 240 h, all four runs.
      Only the APCP:surface and TMP:2 m above ground messages, by byte range from each file's .idx.
  s3://openmeteo/data/ncep_gefs025/static/HSURF.om   model elevation (from GFS 0.25°), for the cell choice

Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code.
  model mapping:     Sources/App/Controllers/ForecastapiController.swift (ensemble gfs025 -> ncep_gefs025 ->
                     .single(GfsDomain.gfs025_ens); no 0.5° tail, unlike ncep_gefs_seamless)
  files, steps:      Sources/App/Gfs/GfsDomain.swift (getGribUrl: pgrb2sp25 only; forecastHours 0...240 by 3;
                     30 + 1 members; RegularGrid 1440 x 721 from -90/-180, 0.25°; dt 3 h)
  variables:         Sources/App/Gfs/GfsVariableDownloadable.swift (Gefs025DownloadSurfaceVariable: ":APCP:surface:",
                     ":TMP:2 m above ground:"; precipitation skips hour 0; temperature - 273.15; precipitation
                     not scaled), Sources/App/Gfs/GfsVariable.swift (scale 10 backwards_sum / 20 hermite)
  decode:            Sources/App/Gfs/GfsDownload.swift (to2D as Float32, then shift180LongitudeAndFlipLatitude
                     for global grids: column x is longitude -180 + 0.25 x, row y latitude -90 + 0.25 y)
  de-accumulation:   Sources/App/Helper/Writer/GribDeaverager.swift (APCP buckets reset every 6 h: 0-3, 0-6,
                     6-9, 6-12, ... A step is the previous step subtracted from it, in Float32, unless the
                     previous step is the bucket's start)
  storage rounding:  om-file-format c/src/om_common.c (roundf(value * scale))
  merging runs:      Sources/App/Helper/OmFileSplitter.swift (newest run with a value wins)
  3 h -> 1 h, elevation: as in ecmwf_ens_parity.py (Interpolation.swift, GenericReader.swift)
  cell choice:       Sources/App/Domains/Gridable.swift, RegularGrid.swift (same grid as the ECMWF ensemble)

Usage: .venv/bin/python -I trial/gefs_ens_parity.py --latest 2026-12-27T06 [--fetch-api] [--plan]
  --latest  the newest run Open-Meteo had merged when the API replies were saved
            (s3://openmeteo/data/ncep_gefs025/static/meta.json last_run_initialisation_time)
"""
import argparse
import json
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eccodes  # noqa: E402
import fsspec  # noqa: E402
import numpy as np  # noqa: E402
import omfiles  # noqa: E402

from ecmwf_ens_parity import (NX, NY, POINTS, SCALE, UA, convert, coords, cell, decimals, f32,  # noqa: E402
                              quantize, read_hourly)

OUT = Path(__file__).resolve().parent.parent / 'out' / 'gefs'
CACHE = OUT / 'cache'
MEMBERS = 31
LAST = 240
BUCKET = 'noaa-gefs-pds'


def member_name(m):
    return 'gec00' if m == 0 else f'gep{m:02d}'


def owner(t, runs, var):
    """The run whose value the merged series holds at t: the newest with one. Temperature from hour 0,
    precipitation from hour 3 (hour 0 is skipped), to 240 h, every 3 h, for every run."""
    for init in runs:  # newest first
        lead = (t - init) // timedelta(hours=1)
        if (0 if var == 'temperature_2m' else 3) <= lead <= LAST and lead % 3 == 0:
            return init
    return None


class Fetcher:
    def __init__(self):
        self.fs = fsspec.filesystem('s3', anon=True)
        self.bytes = self.fields = self.idx_files = 0
        self.decode_s = self.download_s = 0.0

    def step(self, init, step, params, cells):
        """{param: float32 [31][cells]} and {param: stepRange} for one run and step; params in ('APCP', 'TMP')."""
        path = CACHE / f'{init:%Y%m%d%H}' / f'{step:03d}-{"-".join(params)}.json'
        if path.exists():
            c = json.loads(path.read_text())
            if c['cells'] == [list(x) for x in cells]:
                for k in ('bytes', 'fields', 'idx_files', 'decode_s', 'download_s'):
                    setattr(self, k, getattr(self, k) + c[k])
                return {p: np.array(v, dtype=np.float32) for p, v in c['values'].items()}, c['ranges']
        base = f'{BUCKET}/gefs.{init:%Y%m%d}/{init:%H}/atmos/pgrb2sp25'
        t0 = time.time()
        ranges = []  # (param, member, grib, start, end, stepRange text)
        for m in range(MEMBERS):
            grib = f'{base}/{member_name(m)}.t{init:%H}z.pgrb2s.0p25.f{step:03d}'
            lines = self.fs.cat_file(grib + '.idx').decode().splitlines()
            size = None
            for i, line in enumerate(lines):
                f = line.split(':')
                want = ('APCP' in params and f[3] == 'APCP' and f[4] == 'surface') or \
                       ('TMP' in params and f[3] == 'TMP' and f[4] == '2 m above ground')
                if not want:
                    continue
                start = int(f[1])
                if i + 1 < len(lines):
                    end = int(lines[i + 1].split(':')[1])
                else:
                    size = size or self.fs.size(grib)
                    end = size
                ranges.append((f[3], m, grib, start, end, f[5]))
        assert len(ranges) == MEMBERS * len(params), (init, step, len(ranges))
        blobs = self.fs.cat_ranges([r[2] for r in ranges], [r[3] for r in ranges], [r[4] for r in ranges])
        dl = time.time() - t0
        values = {p: np.full((MEMBERS, len(cells)), np.nan, dtype=np.float32) for p in params}
        step_ranges = {}
        dec = 0.0
        for (param, m, _, start, end, text), blob in zip(ranges, blobs):
            assert len(blob) == end - start
            t1 = time.time()
            h = eccodes.codes_new_from_message(blob)
            try:
                ni, nj = eccodes.codes_get(h, 'Ni'), eccodes.codes_get(h, 'Nj')
                lat0, lon0 = eccodes.codes_get(h, 'latitudeOfFirstGridPointInDegrees'), eccodes.codes_get(h, 'longitudeOfFirstGridPointInDegrees')
                # rows 90 N to 90 S, columns 0 E eastward: Open-Meteo shifts by 180° and flips
                assert (ni, nj) == (NX, NY) and lat0 == 90 and lon0 == 0, (ni, nj, lat0, lon0)
                assert eccodes.codes_get(h, 'iScansNegatively') == 0 and eccodes.codes_get(h, 'jScansPositively') == 0
                sr = eccodes.codes_get(h, 'stepRange')
                st = eccodes.codes_get(h, 'stepType')
                assert (st == 'accum') == (param == 'APCP'), (param, st)
                vals = eccodes.codes_get_values(h)
            finally:
                eccodes.codes_release(h)
            grid = vals.reshape(NY, NX)
            values[param][m] = [f32(grid[NY - 1 - y, (x + NX // 2) % NX]) for x, y in cells]
            step_ranges.setdefault(param, set()).add(sr)
            dec += time.time() - t1
        step_ranges = {p: sorted(s) for p, s in step_ranges.items()}
        assert all(len(s) == 1 for s in step_ranges.values()), step_ranges
        step_ranges = {p: s[0] for p, s in step_ranges.items()}
        nbytes = sum(r[4] - r[3] for r in ranges)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({'cells': [list(x) for x in cells], 'bytes': nbytes, 'fields': len(ranges),
                                    'idx_files': MEMBERS, 'decode_s': dec, 'download_s': dl, 'ranges': step_ranges,
                                    'values': {p: v.tolist() for p, v in values.items()}}))
        self.bytes += nbytes
        self.fields += len(ranges)
        self.idx_files += MEMBERS
        self.decode_s += dec
        self.download_s += dl
        return values, step_ranges


def run_series(raw, ranges, var):
    """One run's stored 3-hourly values: {lead: float32 [31][cells]}. raw/ranges: {step: values / stepRange}."""
    out = {}
    prev = None  # (step, raw cumulative) per GribDeaverager, all members at once
    for s in sorted(raw):
        if var == 'temperature_2m':
            out[s] = quantize(raw[s] - f32(273.15), SCALE[var])
            continue
        start, end = (int(x) for x in ranges[s].split('-'))
        assert end == s
        v = raw[s]
        if prev is not None and prev[0] != start and s > prev[0]:
            assert prev[0] == s - 3, (s, prev[0])
            v = (raw[s] - prev[1]).astype(np.float32)
        else:
            assert start == s - 3, (s, ranges[s])  # a 3-hour bucket of its own
        prev = (s, raw[s])
        out[s] = quantize(v, SCALE[var])
    return out


def fetch_api(units):
    OUT.mkdir(parents=True, exist_ok=True)
    for pt in POINTS:
        q = {'latitude': pt['lat'], 'longitude': pt['lon'], 'elevation': round(pt['ft'] * 0.3048), 'forecast_days': 16,
             'past_days': 1, 'timezone': pt['tz'], 'models': 'gfs025', 'hourly': 'precipitation,temperature_2m'}
        if units == 'site':
            q.update(temperature_unit='fahrenheit', wind_speed_unit='mph', precipitation_unit='inch')
        url = 'https://ensemble-api.open-meteo.com/v1/ensemble?' + urllib.parse.urlencode(q)
        with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
            body = r.read().decode()
        json.loads(body)['hourly']  # refuse to save an error reply
        (OUT / f"api-{pt['id']}-{units}.json").write_text(body)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--latest', required=True, help='newest merged run, e.g. 2026-12-27T06')
    ap.add_argument('--api', default=str(OUT))
    ap.add_argument('--fetch-api', action='store_true')
    ap.add_argument('--plan', action='store_true')
    args = ap.parse_args()
    latest = datetime.fromisoformat(args.latest).replace(tzinfo=timezone.utc)
    if args.fetch_api:
        for u in ('metric', 'site'):
            fetch_api(u)
    t_start = time.time()
    fs = fsspec.filesystem('s3', anon=True)
    hsurf = omfiles.OmFileReader.from_fsspec(fs, 'openmeteo/data/ncep_gefs025/static/HSURF.om').read_array((slice(0, NY), slice(0, NX)))
    pts = []
    for pt in POINTS:
        elev = round(pt['ft'] * 0.3048)
        x, y, ce = cell(pt['lat'], pt['lon'], elev, hsurf)
        api = {u: json.loads((Path(args.api) / f"api-{pt['id']}-{u}.json").read_text()) for u in ('metric', 'site')}
        pts.append({**pt, 'elev': elev, 'x': x, 'y': y, 'cell_elev': ce, 'api': api})
    cells = [(p['x'], p['y']) for p in pts]
    tz = ZoneInfo(POINTS[0]['tz'])
    hours = [datetime.fromisoformat(t).replace(tzinfo=tz).astimezone(timezone.utc) for t in pts[0]['api']['metric']['hourly']['time']]
    pad_start = hours[0] - timedelta(hours=hours[0].hour % 3) - timedelta(hours=3)
    last_needed = min(hours[-1] + timedelta(hours=9), latest + timedelta(hours=LAST))
    runs = []
    r = latest
    while r >= pad_start - timedelta(hours=6):
        runs.append(r)
        r -= timedelta(hours=6)
    coarse_times = []
    t = pad_start
    while t <= last_needed:
        coarse_times.append(t)
        t += timedelta(hours=3)
    owners, need = {}, {}
    for var in ('precipitation', 'temperature_2m'):
        for t in coarse_times:
            o = owner(t, runs, var)
            owners[(var, t)] = o
            if o is not None:
                need.setdefault((o, var), set()).add((t - o) // timedelta(hours=1))
    fetch = {}  # init -> {step: set(params)}
    for (init, var), leads in need.items():
        param = 'APCP' if var == 'precipitation' else 'TMP'
        chosen = set(leads)
        if param == 'APCP':  # a step ending a 6-hour bucket needs the step before it
            chosen |= {s - 3 for s in leads if s % 6 == 0}
        for s in chosen:
            fetch.setdefault(init, {}).setdefault(s, set()).add(param)
    if args.plan:
        for init in sorted(fetch):
            d = fetch[init]
            print(f'{init:%Y-%m-%dT%HZ}', {p: sorted(s for s, ps in d.items() if p in ps) for p in ('APCP', 'TMP')})
        print(sum(len(ps) for d in fetch.values() for ps in d.values()) * MEMBERS, 'fields')
        return
    fetcher = Fetcher()
    raw, rng = {}, {}
    jobs = sorted((init, s, tuple(sorted(ps))) for init, d in fetch.items() for s, ps in d.items())
    done = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        for (init, s, ps), (vals, sr) in ex.map(lambda j: (j, fetcher.step(j[0], j[1], list(j[2]), cells)), jobs):
            for p in ps:
                raw.setdefault((init, p), {})[s] = vals[p]
                rng.setdefault((init, p), {})[s] = sr[p]
            done += 1
            if done % 20 == 0:
                print(f'  {done}/{len(jobs)} steps, {fetcher.bytes / 1e9:.2f} GB', flush=True)
    series = {}
    for (init, var) in need:
        p = 'APCP' if var == 'precipitation' else 'TMP'
        series[(init, var)] = run_series(raw[(init, p)], rng[(init, p)], var)
    report = {'when': datetime.now(timezone.utc).isoformat(timespec='seconds'), 'latest_run': f'{latest:%Y-%m-%dT%HZ}',
              'runs_used': {}, 'points': []}
    for (var, t), o in owners.items():
        if o is not None:
            report['runs_used'].setdefault(var, {}).setdefault(f'{o:%Y-%m-%dT%HZ}', []).append(f'{t:%Y-%m-%dT%HZ}')
    for var in report['runs_used']:
        report['runs_used'][var] = {k: f'{v[0]} .. {v[-1]} ({len(v)} steps)' for k, v in report['runs_used'][var].items()}
    for ci, p in enumerate(pts):
        clat, clon = coords(p['x'], p['y'])
        rp = {'id': p['id'], 'cell': [p['x'], p['y']], 'cell_elev_m': p['cell_elev'], 'ours_latlon': [clat, clon],
              'api_latlon': [p['api']['metric']['latitude'], p['api']['metric']['longitude']], 'results': {}}
        for var in ('precipitation', 'temperature_2m'):
            coarse = {}
            for t in coarse_times:
                o = owners[(var, t)]
                if o is None:
                    continue
                v = series[(o, var)].get((t - o) // timedelta(hours=1))
                if v is not None:
                    coarse[t] = v[:, ci]
            ours = read_hourly(var, coarse, pad_start, hours, p['cell_elev'], p['elev'], members=MEMBERS)
            for units in ('metric', 'site'):
                h = p['api'][units]['hourly']
                keys = [var] + [f'{var}_member{m:02d}' for m in range(1, MEMBERS)]
                assert all(k in h for k in keys) and f'{var}_member{MEMBERS:02d}' not in h
                dec = decimals(h[var])
                n = same = nullmis = 0
                worst = (0.0, None, None)
                diffs = {}
                for m, k in enumerate(keys):
                    conv = convert(var, ours[:, m], units)
                    for i, (tl, v) in enumerate(zip(h['time'], h[k])):
                        o = conv[i]
                        if v is None or np.isnan(o):
                            nullmis += (v is None) != bool(np.isnan(o))
                            continue
                        n += 1
                        mine = round(float(o), dec)
                        if mine == v:
                            same += 1
                        else:
                            d = round(abs(mine - v), dec + 2)
                            diffs[d] = diffs.get(d, 0) + 1
                            if d > worst[0]:
                                worst = (d, tl, m)
                rp['results'][f'{var}:{units}'] = {'api_decimals': dec, 'values': n, 'identical': same,
                                                   'null_mismatch': nullmis, 'worst_diff': worst[0],
                                                   'worst_at': worst[1], 'worst_member': worst[2],
                                                   'diff_counts': {str(k): v for k, v in sorted(diffs.items())}}
        report['points'].append(rp)
    report['measured'] = {'fields': fetcher.fields, 'idx_files': fetcher.idx_files, 'bytes': fetcher.bytes,
                          'download_s': round(fetcher.download_s, 1), 'decode_s': round(fetcher.decode_s, 1),
                          'decode_s_per_field': round(fetcher.decode_s / max(1, fetcher.fields), 4),
                          'wall_s': round(time.time() - t_start, 1)}
    path = OUT / f'gefs-ens-parity-{latest:%Y%m%d%H}.json'
    path.write_text(json.dumps(report, indent=1))
    for rp in report['points']:
        print(f"{rp['id']}: cell {rp['cell']} elev {rp['cell_elev_m']:.0f} m ours {rp['ours_latlon']} api {rp['api_latlon']}")
        for k, s in rp['results'].items():
            print(f"  {k:26} {s['identical']:>6}/{s['values']:<6} identical  worst {s['worst_diff']} at {s['worst_at']} m{s['worst_member']}  nulls≠{s['null_mismatch']}  {s['diff_counts']}")
    print(json.dumps(report['runs_used'], indent=1))
    print(json.dumps(report['measured']))
    print(f'report {path}')


if __name__ == '__main__':
    main()
