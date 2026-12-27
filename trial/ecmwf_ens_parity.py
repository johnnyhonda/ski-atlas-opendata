"""Phase 0 trial: rebuild Open-Meteo's ECMWF IFS 0.25° ensemble (`ecmwf_ifs025` on the ensemble API)
hourly precipitation and 2 m temperature, all 51 members, from ECMWF's own open data, and compare it with
the API value for value.

Inputs (anonymous, AWS Open Data):
  s3://ecmwf-forecasts/<date>/<HH>z/ifs/0p25/oper/...-oper-fc.grib2   member 0 (the control is the HRES run)
  s3://ecmwf-forecasts/<date>/<HH>z/ifs/0p25/enfo/...-enfo-ef.grib2   members 1-50
  only the tp and 2t messages, by byte range from each file's .index (JSON lines)
  s3://openmeteo/data/ecmwf_ifs025_ensemble/static/HSURF.om           model elevation, for the cell choice

Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code.
  files, steps, members:  Sources/App/Ecmwf/DownloadEcmwfCommand.swift (getUrl: oper-fc + enfo-ef),
                          Sources/App/Ecmwf/EcmwfDomain.swift (3-hourly to 144 h, 6-hourly to 360 h for
                          00/12z; 06/18z to 144 h; RegularGrid 1440 x 721 from -90/-180, 0.25°)
  decode, units:          Sources/App/Ecmwf/DownloadEcmwfEnsemble.swift, Helper/Download/Curl+Grib.swift
                          (doubles cast to Float32, latitude flipped; 2t - 273.15; tp hour 0 dropped,
                          deaccumulated in metres, then x 1000)
                          Sources/App/Helper/Writer/GribDeaverager.swift (current - previous)
                          Sources/App/Ecmwf/EcmwfVariable.swift (scale 10 for precipitation, 20 for
                          temperature; interpolation backwards_sum / hermite)
  6 h -> 3 h:             Sources/App/Helper/InterpolationInplace.swift (backwards fill divided by the gap;
                          Hermite through the neighbouring valid steps), applied to the run's values after
                          they are stored (quantized), then stored again: Helper/Writer/GenericVariableHandle.swift
                          re-reads each stored run and fills missing steps when merging. Proven by the API:
                          filling before quantizing differs by one storage step on ~7% of the 6-hourly part;
                          quantize, fill, quantize matches every value.
  storage rounding:       om-file-format c/src/om_common.c (roundf(value * scale), NaN kept)
  merging runs:           Sources/App/Helper/OmFileSplitter.swift (a newer run overwrites only where it
                          has a value: NaN is skipped, so older runs show through)
  3 h -> 1 h on read:     Sources/App/Helper/Interpolation.swift (backwardsSum: next step x 1/3; Hermite,
                          rounded to the scale), Helper/Reader/GenericReader.swift (time padding, then
                          +0.0065 K/m elevation correction), Helper/Reader/GenericDomain.swift (padding)
  cell choice:            Sources/App/Domains/Gridable.swift, RegularGrid.swift

Usage: .venv/bin/python -I trial/ecmwf_ens_parity.py --latest 2026-12-27T06 [--api out/ens]
  --latest  the newest run Open-Meteo had merged when the API replies were saved
            (s3://openmeteo/data/ecmwf_ifs025_ensemble/static/meta.json last_run_initialisation_time)
  The API replies (api-<point>-<metric|site>.json) are read from --api, saved by --fetch-api.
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

import eccodes
import fsspec
import numpy as np
import omfiles

UA = 'ski-atlas (https://github.com/johnnyhonda/ski-atlas)'
OUT = Path(__file__).resolve().parent.parent / 'out' / 'ens'
CACHE = OUT / 'cache'
NX, NY, DX = 1440, 721, np.float32(0.25)
MEMBERS = 51
f32 = np.float32
H = 3600

POINTS = [
    {'id': 'steamboat', 'lat': 40.4562, 'lon': -106.7657, 'ft': 8737, 'tz': 'America/Denver'},
    {'id': 'alta', 'lat': 40.5884, 'lon': -111.6386, 'ft': 9895, 'tz': 'America/Denver'},
    {'id': 'jackson-hole', 'lat': 43.5979, 'lon': -110.8497, 'ft': 8368, 'tz': 'America/Denver'},
]
SCALE = {'precipitation': f32(10), 'temperature_2m': f32(20)}


def roundf(x):
    """C roundf (half away from zero) for float32 values, exactly (done in float64)."""
    x = np.asarray(x, dtype=np.float64)
    return (np.sign(x) * np.floor(np.abs(x) + 0.5)).astype(np.float32)


def quantize(v, scale):
    """What storing in an .om file with this scale factor does: roundf(v * scale) / scale, NaN kept."""
    v = np.asarray(v, dtype=np.float32)
    return (roundf(v * scale) / scale).astype(np.float32)


# --- grid -------------------------------------------------------------------------------------------

def coords(x, y):
    return float(f32(-90) + f32(y) * DX), float(f32(-180) + f32(x) * DX)


def cell(lat, lon, elev, hsurf):
    """The API's default cell: the nearest if within 100 m of the elevation asked for, else the best
    elevation match in the 3x3 around it, each km away costing 30 m (Gridable.findPointTerrainOptimised)."""
    x = int(roundf((f32(lon) - f32(-180)) / DX))
    y = int(roundf((f32(lat) - f32(-90)) / DX))
    centre = hsurf[y, x]
    if abs(centre - f32(elev)) <= 100:
        return x, y, float(centre)
    best, pos, best_elev = abs(centre - f32(elev)), (x, y), np.nan
    for yy in range(max(0, y - 1), min(NY, y + 2)):
        for xx in range(max(0, x - 1), min(NX, x + 2)):
            e = hsurf[yy, xx]
            if np.isnan(e) or e <= -999:
                continue
            clat, clon = coords(xx, yy)
            km = np.sqrt(f32((f32(clat) - f32(lat)) ** 2 + (f32(clon) - f32(lon)) ** 2)) * f32(111)
            d = (0 if e >= 9999 else abs(e - f32(elev))) + km * f32(30)
            if d < best and km < 50:
                best, pos, best_elev = d, (xx, yy), e
    if np.isnan(best_elev) or best > 1500:
        return x, y, float(centre)
    return pos[0], pos[1], float(best_elev)


# --- runs ---------------------------------------------------------------------------------------------

def steps_of(init):
    if init.hour in (0, 12):
        return list(range(0, 145, 3)) + list(range(150, 361, 6))
    return list(range(0, 145, 3))


def owner(t, runs, var):
    """The run whose value the merged time series holds at time t (3-hourly): the newest run with a
    value there. A run has 2 m temperature from hour 0 and precipitation from hour 3 to its last step,
    every 3 h (the 6-hourly part is filled on write)."""
    for init in runs:  # newest first
        lead = (t - init) // timedelta(hours=1)
        last = steps_of(init)[-1]
        if (0 if var == 'temperature_2m' else 3) <= lead <= last and lead % 3 == 0:
            return init
    return None


# --- download and decode ----------------------------------------------------------------------------

class Fetcher:
    def __init__(self):
        self.fs = fsspec.filesystem('s3', anon=True)
        self.bytes = 0
        self.fields = 0
        self.decode_s = 0.0
        self.download_s = 0.0

    def _index(self, init, step, product):
        name = f"{init:%Y%m%d}/{init:%H}z/ifs/0p25/{product}/{init:%Y%m%d%H}0000-{step}h-{product}-{'fc' if product == 'oper' else 'ef'}"
        lines = [json.loads(l) for l in self.fs.cat_file(f'ecmwf-forecasts/{name}.index').decode().splitlines() if l]
        return f'ecmwf-forecasts/{name}.grib2', lines

    def step(self, init, step, params, cells):
        """Values at each cell for each member, for tp and/or 2t of one run and step: {param: [51][cells]}."""
        path = CACHE / f'{init:%Y%m%d%H}' / f'{step:03d}-{"-".join(params)}.json'
        if path.exists():
            c = json.loads(path.read_text())
            if c['cells'] == [list(x) for x in cells]:
                self.bytes += c['bytes']
                self.fields += c['fields']
                self.decode_s += c['decode_s']
                self.download_s += c['download_s']
                return {p: np.array(v, dtype=np.float32) for p, v in c['values'].items()}, c['meta']
        ranges = []  # (param, member, grib path, offset, length)
        for product in ('oper', 'enfo'):
            grib, lines = self._index(init, step, product)
            for l in lines:
                if l['param'] in params and l.get('levtype') == 'sfc':
                    member = int(l.get('number', 0)) if product == 'enfo' else 0
                    ranges.append((l['param'], member, grib, l['_offset'], l['_length']))
        assert len(ranges) == MEMBERS * len(params), (init, step, len(ranges))
        t0 = time.time()
        blobs = self.fs.cat_ranges([r[2] for r in ranges], [r[3] for r in ranges], [r[3] + r[4] for r in ranges])
        dl = time.time() - t0
        values = {p: np.full((MEMBERS, len(cells)), np.nan, dtype=np.float32) for p in params}
        meta = {}
        dec = 0.0
        for (param, member, _, _, length), blob in zip(ranges, blobs):
            assert len(blob) == length
            t1 = time.time()
            h = eccodes.codes_new_from_message(blob)
            try:
                ni, nj = eccodes.codes_get(h, 'Ni'), eccodes.codes_get(h, 'Nj')
                lat0, lon0 = eccodes.codes_get(h, 'latitudeOfFirstGridPointInDegrees'), eccodes.codes_get(h, 'longitudeOfFirstGridPointInDegrees')
                # first column at 180 E = 180 W, eastward: column x is longitude -180 + 0.25 x, as Open-Meteo reads it
                assert (ni, nj) == (NX, NY) and lat0 == 90 and lon0 in (180, -180), (ni, nj, lat0, lon0)
                assert eccodes.codes_get(h, 'iScansNegatively') == 0 and eccodes.codes_get(h, 'jScansPositively') == 0
                pn = eccodes.codes_get(h, 'perturbationNumber') if eccodes.codes_is_defined(h, 'perturbationNumber') else 0
                assert int(pn) == member
                meta[param] = {'stepType': eccodes.codes_get(h, 'stepType'), 'stepRange': eccodes.codes_get(h, 'stepRange')}
                vals = eccodes.codes_get_values(h)  # float64, rows north to south
            finally:
                eccodes.codes_release(h)
            grid = vals.reshape(NY, NX)
            values[param][member] = [f32(grid[NY - 1 - y, x]) for x, y in cells]  # Float32 cast, flipped
            dec += time.time() - t1
        path.parent.mkdir(parents=True, exist_ok=True)
        nbytes = sum(r[4] for r in ranges)
        path.write_text(json.dumps({'cells': [list(x) for x in cells], 'bytes': nbytes, 'fields': len(ranges),
                                    'decode_s': dec, 'download_s': dl, 'meta': meta,
                                    'values': {p: v.tolist() for p, v in values.items()}}))
        self.bytes += nbytes
        self.fields += len(ranges)
        self.decode_s += dec
        self.download_s += dl
        return values, meta


# --- one run's 3-hourly series, as Open-Meteo writes it ---------------------------------------------

def fill_backwards_sum(a):
    """InterpolationInplace backwards fill: each gap takes the next value divided by the gap's length."""
    a = a.copy()
    n = len(a)
    valid = [t for t in range(n) if not np.isnan(a[t])]
    if not valid:
        return a
    first = valid[0]
    if len(valid) > 1:
        first = max(first - (valid[1] - first - 1), 0)
    prev = first - 1
    t = first
    while t < n:
        if not np.isnan(a[t]):
            prev = t
            t += 1
            continue
        nxt = next((t2 for t2 in range(t, n) if not np.isnan(a[t2])), None)
        if nxt is None:
            break
        v = a[nxt]
        for k in range(t, nxt + 1):
            a[k] = f32(v / f32(nxt - prev))
        prev = nxt
        t = nxt + 1
    return a


def herm(A, B, C, D, f):
    """The cubic Hermite as written (Float32, same order of operations)."""
    two, three, five = f32(2), f32(3), f32(5)
    a = -A / two + (three * B) / two - (three * C) / two + D / two
    b = A - (five * B) / two + two * C - D / two
    c = -A / two + C / two
    d = B
    return a * f * f * f + b * f * f + c * f + d


def fill_hermite(a):
    """InterpolationInplace Hermite fill of missing steps, in place, left to right."""
    a = a.copy()
    n = len(a)
    width = 0
    for t in range(n):
        if not np.isnan(a[t]):
            continue
        C = D = f32(np.nan)
        pc = pd = 0
        for t2 in range(t, n):
            if np.isnan(a[t2]):
                continue
            if np.isnan(C):
                C, pc = a[t2], t2
                continue
            D, pd = a[t2], t2
            break
        if np.isnan(C):
            break
        if np.isnan(D):
            D, pd = C, pc
        else:
            width = pd - pc
        pb = max(pc - width, 0)
        pa = pb - width if pb - width >= 0 else pb
        A, B = a[pa], a[pb]
        for k in range(t, pc):
            a[k] = herm(A, B, C, D, f32(k - pb) / f32(pc - pb))
    return a


def run_series(init, raw, var):
    """raw: {step: float32 [51][cells]} for the steps fetched. Returns {lead(3h index): [51][cells]}:
    the run's 3-hourly series over the fetched span, deaccumulated, gap-filled and quantized."""
    steps = sorted(raw)
    first, last = steps[0], steps[-1]
    idx = list(range(first // 3, last // 3 + 1))
    shape = next(iter(raw.values())).shape
    arr = np.full((len(idx),) + shape, np.nan, dtype=np.float32)
    all_steps = steps_of(init)
    for s in steps:
        if var == 'temperature_2m':
            arr[s // 3 - first // 3] = raw[s] - f32(273.15)
        else:
            if s == 0:
                continue  # hour 0 is dropped
            p = all_steps[all_steps.index(s) - 1]
            if p == 0:
                v = raw[s]  # the first step after hour 0 is already an amount
            else:
                if p not in raw:
                    continue  # previous accumulation not fetched: this step is only a base
                v = raw[s] - raw[p]
            arr[s // 3 - first // 3] = v * f32(1000)
    arr = quantize(arr, SCALE[var])  # the run as stored: native steps only
    if var == 'precipitation':
        for m in range(shape[0]):
            for c in range(shape[1]):
                arr[:, m, c] = fill_backwards_sum(arr[:, m, c])
    else:
        for m in range(shape[0]):
            for c in range(shape[1]):
                arr[:, m, c] = fill_hermite(arr[:, m, c])
    arr = quantize(arr, SCALE[var])  # the merged time series as stored
    return {i * 3: arr[k] for k, i in enumerate(idx)}


# --- read side -----------------------------------------------------------------------------------------

def read_hourly(var, coarse, t0, hours, cell_elev, elev, members=MEMBERS):
    """coarse: {datetime (3-hourly): float32 [members]}; hours: UTC datetimes. Returns float32 [hours][members]."""
    third = f32(H) / f32(3 * H)
    out = np.full((len(hours), members), np.nan, dtype=np.float32)
    if var == 'precipitation':
        for i, t in enumerate(hours):
            k = t - timedelta(hours=1)
            nxt = k.replace(minute=0) - timedelta(hours=k.hour % 3) + timedelta(hours=3)
            v = coarse.get(nxt)
            if v is not None:
                out[i] = v * third
        return out
    # Hermite over the padded coarse range (GenericReader.forInterpolationTo, padding 2)
    start = hours[0] - timedelta(hours=hours[0].hour % 3) - timedelta(hours=3)
    end_excl = hours[-1] + timedelta(hours=1)
    end = end_excl + timedelta(hours=(-end_excl.hour) % 3) + timedelta(hours=6)
    times = []
    t = start
    while t < end:
        times.append(t)
        t += timedelta(hours=3)
    nan = np.full(members, np.nan, dtype=np.float32)
    series = [coarse.get(t, nan) for t in times]
    n = len(series)
    for i, t in enumerate(hours):
        index = (t - start) // timedelta(hours=3)
        frac = f32((t - start) % timedelta(hours=3) // timedelta(seconds=1)) / f32(3 * H)
        for m in range(members):
            B = series[index][m]
            C = series[index + 1][m] if index + 1 < n else f32(np.nan)
            if frac != 0 and np.isnan(C):
                continue
            A = B if index - 1 < 0 else (B if np.isnan(series[index - 1][m]) else series[index - 1][m])
            D = C if index + 2 >= n else (B if np.isnan(series[index + 2][m]) else series[index + 2][m])
            if frac == 0:
                h = B
            elif frac == 1:
                h = C
            else:
                h = herm(A, B, C, D, frac)
            out[i, m] = roundf(h * SCALE[var]) / SCALE[var]
    corr = (f32(cell_elev) - f32(elev)) * f32(0.0065)
    if f32(cell_elev) != f32(elev):
        out = out + corr
    return out


def convert(var, v, units):
    if units == 'metric':
        return v.astype(np.float64)
    if var == 'temperature_2m':
        return v.astype(np.float64) * 9 / 5 + 32
    return v.astype(np.float64) / 25.4


def decimals(values):
    return max((len(f'{v}'.split('.')[1]) if '.' in f'{v}' else 0) for v in values if v is not None)


def fetch_api(points, units):
    OUT.mkdir(parents=True, exist_ok=True)
    for pt in points:
        q = {'latitude': pt['lat'], 'longitude': pt['lon'], 'elevation': round(pt['ft'] * 0.3048), 'forecast_days': 16,
             'past_days': 1, 'timezone': pt['tz'], 'models': 'ecmwf_ifs025', 'hourly': 'precipitation,temperature_2m'}
        if units == 'site':
            q.update(temperature_unit='fahrenheit', wind_speed_unit='mph', precipitation_unit='inch')
        url = 'https://ensemble-api.open-meteo.com/v1/ensemble?' + urllib.parse.urlencode(q)
        with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': UA}), timeout=60) as r:
            (OUT / f"api-{pt['id']}-{units}.json").write_text(r.read().decode())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--latest', required=True, help='newest merged run, e.g. 2026-12-27T06')
    ap.add_argument('--api', default=str(OUT))
    ap.add_argument('--fetch-api', action='store_true')
    ap.add_argument('--plan', action='store_true', help='print the runs and steps to fetch, and stop')
    args = ap.parse_args()
    latest = datetime.fromisoformat(args.latest).replace(tzinfo=timezone.utc)
    if args.fetch_api:
        for u in ('metric', 'site'):
            fetch_api(POINTS, u)
    t_start = time.time()
    fs = fsspec.filesystem('s3', anon=True)
    hsurf = omfiles.OmFileReader.from_fsspec(fs, 'openmeteo/data/ecmwf_ifs025_ensemble/static/HSURF.om').read_array((slice(0, NY), slice(0, NX)))
    pts = []
    for pt in POINTS:
        elev = round(pt['ft'] * 0.3048)
        x, y, ce = cell(pt['lat'], pt['lon'], elev, hsurf)
        api = {u: json.loads((Path(args.api) / f"api-{pt['id']}-{u}.json").read_text()) for u in ('metric', 'site')}
        pts.append({**pt, 'elev': elev, 'x': x, 'y': y, 'cell_elev': ce, 'api': api})
    cells = [(p['x'], p['y']) for p in pts]
    # The API's hours, in UTC (all points share the time zone and window)
    tz = ZoneInfo(POINTS[0]['tz'])
    times_local = pts[0]['api']['metric']['hourly']['time']
    hours = [datetime.fromisoformat(t).replace(tzinfo=tz).astimezone(timezone.utc) for t in times_local]
    pad_start = hours[0] - timedelta(hours=hours[0].hour % 3) - timedelta(hours=3)
    last_needed = hours[-1] + timedelta(hours=9)
    runs = []
    r = latest
    while r >= pad_start - timedelta(hours=6):
        runs.append(r)
        r -= timedelta(hours=6)
    # Which run supplies each 3-hourly value, and so which steps to fetch
    coarse_times = []
    t = pad_start
    while t <= last_needed:
        coarse_times.append(t)
        t += timedelta(hours=3)
    need = {}  # (init, var) -> set of leads owned
    owners = {}
    for var in ('precipitation', 'temperature_2m'):
        for t in coarse_times:
            o = owner(t, runs, var)
            owners[(var, t)] = o
            if o is not None:
                need.setdefault((o, var), set()).add((t - o) // timedelta(hours=1))
    fetch = {}  # init -> {step: set(params)}
    for (init, var), leads in need.items():
        st = steps_of(init)
        param = 'tp' if var == 'precipitation' else '2t'
        gap = [l for l in leads if l not in st]
        chosen = {l for l in leads if l in st}
        if gap:  # owned values filled on write: fetch the contiguous span they are filled from
            lo = min(gap) - 12
            chosen |= {s for s in st if s >= lo}
        if param == 'tp':
            chosen |= {st[st.index(s) - 1] for s in list(chosen) if st.index(s) > 0}
            chosen.discard(0)  # precipitation at hour 0 is dropped; the first step after it is an amount
        for s in chosen:
            fetch.setdefault(init, {}).setdefault(s, set()).add(param)
    if args.plan:
        for init in sorted(fetch):
            d = fetch[init]
            print(f'{init:%Y-%m-%dT%HZ}', {p: sorted(s for s, ps in d.items() if p in ps) for p in ('tp', '2t')})
        print(sum(len(ps) for d in fetch.values() for ps in d.values()) * MEMBERS, 'fields')
        return
    fetcher = Fetcher()
    raw = {}  # (init, param) -> {step: [51][cells]}
    jobs = [(init, s, tuple(sorted(ps))) for init, d in fetch.items() for s, ps in d.items()]
    jobs.sort()
    done = 0

    def work(job):
        init, s, ps = job
        return job, fetcher.step(init, s, list(ps), cells)

    with ThreadPoolExecutor(max_workers=6) as ex:
        for (init, s, ps), (vals, meta) in ex.map(work, jobs):
            for p in ps:
                raw.setdefault((init, p), {})[s] = vals[p]
                if p == 'tp' and s > 0:
                    assert meta[p]['stepType'] == 'accum' and meta[p]['stepRange'] == f'0-{s}', meta
                if p == '2t':
                    assert meta[p]['stepType'] == 'instant', meta
            done += 1
            if done % 20 == 0:
                print(f'  {done}/{len(jobs)} steps, {fetcher.bytes / 1e9:.2f} GB', flush=True)
    # Each run's series, then the merged 3-hourly series per point
    series = {}
    for (init, var), _ in need.items():
        param = 'tp' if var == 'precipitation' else '2t'
        series[(init, var)] = run_series(init, raw[(init, param)], var)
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
            ours = read_hourly(var, coarse, pad_start, hours, p['cell_elev'], p['elev'])
            for units in ('metric', 'site'):
                h = p['api'][units]['hourly']
                keys = [var] + [f'{var}_member{m:02d}' for m in range(1, MEMBERS)]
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
    wall = time.time() - t_start
    report['measured'] = {'fields': fetcher.fields, 'bytes': fetcher.bytes, 'download_s': round(fetcher.download_s, 1),
                          'decode_s': round(fetcher.decode_s, 1),
                          'decode_s_per_field': round(fetcher.decode_s / max(1, fetcher.fields), 4),
                          'wall_s': round(wall, 1)}
    path = OUT / f'ecmwf-ens-parity-{latest:%Y%m%d%H}.json'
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
