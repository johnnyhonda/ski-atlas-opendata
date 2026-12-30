"""Past forecasts, as Open-Meteo's Previous Runs API gives them (docs/plan-replace-open-meteo.md in Ski Atlas,
Phase 4): temperature_2m_previous_dayN_<model>, each hour's forecast from the newest run that made it N days ahead
(N = whole days between the run and the hour, from runs that reach the end of that day), for the temperature correction Ski Atlas learns each night.

Open-Meteo's bucket keeps every run of each domain, each its own file per variable, under
  openmeteo/data_run/<domain>/<YYYY>/<MM>/<DD>/<HHMM>Z/<variable>.om    [y][x][the run's own steps]
with the steps listed in the run's meta.json (valid_times). For each domain, the hour's value is read as the API
reads its files: each run's steps on the domain's time grid with its gaps filled as Open-Meteo stores them (ECMWF's
6-hourly part), the runs merged per lead day (the newest run N days ahead of each step), then the same read as the
forecasts (ingest/det.py domain_hourly, the model's combine: interpolation, elevation correction, units, digits).

The archive keeps only every third NBM run, while the API uses all of them: NBM comes from our own record instead
(ingest/record.py). Checked against the API by tests/parity_previous.py.
"""
import hashlib
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
import omfiles

from . import det, ecmwf, ens, gem, gfs, nbm
from .numerics import f32, json_number, quantize

MODEL = 'previous_temperature'   # our files: <MODEL>/latest.json and <MODEL>/<made>.json
FORMAT = 1
BUCKET = 'openmeteo/data_run'
VAR = 'temperature_2m'
DAY = 86400
LEADS = range(1, 8)


class Nbm:
    """NBM as one more domain for the reads below: its grid and cell choice from ingest/nbm.py, hourly, read as
    stored, then nbm.py's elevation correction and units."""
    MODEL = nbm.MODEL
    DOMAINS = ['nbm']
    det.DOMAINS.setdefault('nbm', {'path': nbm.MODEL, 'grid': nbm.Grid(), 'reads': {VAR: None}})

    @staticmethod
    def combine(hourly, cells, elev):
        t = hourly['nbm'][VAR]
        return {VAR: (t + (f32(cells['nbm'][2]) - f32(elev)) * nbm.LAPSE).astype(np.float32)}

    to_site = staticmethod(nbm.to_site)


class Source(det.Source):
    """det.Source, with NBM's cells chosen as ingest/nbm.py chooses them"""
    _nbm = nbm.Source()

    def cell(self, dom, lat, lon, elev):
        if dom == 'nbm':
            return det.DOMAINS['nbm']['grid'].cell(lat, lon, elev, Source._nbm.hsurf_window)
        return super().cell(dom, lat, lon, elev)


ARCHIVED = {m.MODEL: m for m in (ecmwf, gfs, gem)}   # from Open-Meteo's archive of runs
MODELS = {m.MODEL: m for m in (Nbm, ecmwf, gfs, gem)}


def from_record(records, points, start_s, end_s):
    """NBM's past forecasts from our own record (ingest/record.py: every hourly run, each a file of the hourly °F
    the API gives at every station): NBM is stored hourly, so a run's value at an hour is the API's as it is.
    records: [{run, start, hours, points: {id: [°F]}}]. Same rules as merged(): at each hour the newest run that
    many whole days before it and reaching the end of that day. Hours no recorded run covers are null."""
    hours = np.arange(start_s, end_s + 3600, 3600, dtype=np.int64)
    recs = sorted(records, key=lambda r: r['run'])
    out = {}
    for p in points:
        o = {}
        for lead in LEADS:
            vals = [None] * len(hours)
            for r in recs:                                   # oldest first: newer runs overwrite
                last = r['start'] + (r['hours'] - 1) * 3600  # the run's last hour with a value
                if last - r['run'] < (lead + 1) * DAY:
                    continue
                series = r['points'].get(p['id'])
                if series is None:
                    continue
                for i, t in enumerate(hours):
                    if t >= r['run'] and (t - r['run']) // DAY == lead:
                        k = (t - r['start']) // 3600
                        if 0 <= k < r['hours'] and series[k] is not None:
                            vals[i] = series[k]
            o[f'{VAR}_previous_day{lead}'] = vals
        out[p['id']] = o
    return {'model': nbm.MODEL, 'start': int(hours[0]), 'hours': len(hours), 'points': out, 'missing': []}


def runs_of(fs, dom, start_s, end_s):
    """The runs the archive has for a domain, initialised in [start_s, end_s] (epoch seconds), oldest first."""
    path = det.DOMAINS[dom]['path']
    out = []
    day = start_s // DAY * DAY
    while day <= end_s:
        d = datetime.fromtimestamp(day, timezone.utc)
        try:
            names = fs.ls(f'{BUCKET}/{path}/{d:%Y/%m/%d}')
        except FileNotFoundError:
            names = []
        for n in names:
            hhmm = n.rstrip('/').split('/')[-1]
            r = day + int(hhmm[:2]) * 3600 + int(hhmm[2:4]) * 60
            if start_s <= r <= end_s:
                out.append(r)
        day += DAY
    return sorted(out)


class Runs:
    """Each run's stored series of one variable at a domain's cells, on the domain's time grid with its gaps
    filled (quantize, fill, quantize, as Open-Meteo merges a run): kept between reads, and in our store when one
    is given (<MODEL>/runs/<domain>/<run>.npz: a run never changes once archived), so a night reads only the
    runs it hasn't seen."""

    def __init__(self, src, store=None):
        self.src, self.store, self.cache = src, store, {}
        self.read = self.held = 0

    def series(self, dom, run, cells, dt):
        """{cell: float32 [steps from run]}, the scale factor; None if the run's file is missing."""
        key = (dom, run, tuple(cells))
        if key in self.cache:
            return self.cache[key]
        skey = f'{MODEL}/runs/{dom}/{ens.run_name(run)}.npz'
        raw = self.store.get_bytes(skey) if self.store else None
        if raw:
            z = np.load(io.BytesIO(raw))
            have = [tuple(int(v) for v in c) for c in z['cells']]
            if set(cells) <= set(have):
                self.held += 1
                self.cache[key] = ({c: z['values'][have.index(c)] for c in cells}, float(z['scale']))
                return self.cache[key]
        got = self._read(dom, run, cells, dt)
        self.cache[key] = got
        if got is not None and self.store:
            ser, scale = got
            b = io.BytesIO()
            np.savez_compressed(b, cells=np.array(cells, dtype=np.int32).reshape(-1, 2),
                                values=np.stack([ser[c] for c in cells]), scale=np.float64(scale))
            self.store.put_bytes(skey, b.getvalue())
        return got

    def _read(self, dom, run, cells, dt):
        self.read += 1
        d = datetime.fromtimestamp(run, timezone.utc)
        base = f'{BUCKET}/{det.DOMAINS[dom]["path"]}/{d:%Y/%m/%d/%H%M}Z'
        try:
            meta = json.loads(self.src.fs.cat_file(f'{base}/meta.json'))
            r = omfiles.OmFileReader.from_fsspec(self.src.fs, f'{base}/{VAR}.om')
        except FileNotFoundError:
            return None   # not archived (yet): not kept, so a later night looks again
        valid = [int(datetime.strptime(t, '%Y-%m-%dT%H:%MZ').replace(tzinfo=timezone.utc).timestamp())
                 for t in meta['valid_times']]
        assert r.shape[2] == len(valid), (base, r.shape, len(valid))
        n = (valid[-1] - run) // dt + 1
        idx = np.array([(t - run) // dt for t in valid])
        scale = f32(r.scale_factor)
        out = {}
        for (x, y) in cells:
            a = np.full(n, np.nan, dtype=np.float32)
            a[idx] = r.read_array((slice(y, y + 1), slice(x, x + 1), slice(0, len(valid)))).reshape(-1)
            if np.isnan(a).any():
                a = quantize(ens.fill_hermite(quantize(a, scale)), scale)
            out[(x, y)] = a
        return out, float(r.scale_factor)


def merged(runs, dom, run_list, cells, dt, lead, s, e):
    """The stored series of lead day `lead` on [s, e) (every dt): at each step the newest run `lead` whole days
    before it with a value there. {'start', 'dt', 'scale', cell: values}, as det.read gives a domain's series."""
    steps = np.arange(s, e, dt, dtype=np.int64)
    entry = {'start': int(s), 'dt': dt, 'scale': None}
    vals = {c: np.full(len(steps), np.nan, dtype=np.float32) for c in cells}
    for r in run_list:                                   # oldest first: newer runs overwrite
        sel = (steps - r) // DAY == lead
        sel &= steps >= r
        if not sel.any():
            continue
        got = runs.series(dom, r, cells, dt)
        if got is None:
            continue
        ser, scale = got
        # A run counts for a lead day only if it reaches that day's end (found by the parity test: GEM's regional
        # domain, 84 h, is no part of day 3; ECMWF's 06z and 18z runs, 144 h, of day 6)
        if (len(next(iter(ser.values()))) - 1) * dt < (lead + 1) * DAY:
            continue
        entry['scale'] = scale
        k = (steps[sel] - r) // dt
        for c in cells:
            a = ser[c]
            ok = k < len(a)
            v = np.full(len(k), np.nan, dtype=np.float32)
            v[ok] = a[k[ok]]
            cur = vals[c][sel]
            vals[c][sel] = np.where(np.isnan(v), cur, v)
    entry.update(vals)
    return entry


def build(spec, points, start_s, end_s, source=None, workers=16, store=None):
    """Each point's temperature_2m_previous_day1..7 for one model on the hours [start_s, end_s] (UTC epoch
    seconds, whole hours), in Ski Atlas's units: {start, hours, points: {id: {key: [values]}}, missing}."""
    src = source or Source()
    runs = Runs(src, store)
    doms = [d for d in spec.DOMAINS if VAR in det.DOMAINS[d]['reads']]
    hours = np.arange(start_s, end_s + 3600, 3600, dtype=np.int64)
    metas = {d: src.meta(d) for d in doms}
    cells = {d: {p['id']: src.cell(d, p['lat'], p['lon'], p['elevM']) for p in points} for d in doms}
    missing = [p['id'] for p in points if cells[spec.DOMAINS[0]][p['id']] is None]
    plan = {}
    for d in doms:
        dt = int(metas[d]['temporal_resolution_seconds'])
        kind = det.DOMAINS[d]['reads'][VAR]
        s, e = det.padded_range(kind, int(hours[0]), int(hours[-1]) + 3600, dt) if kind else (int(hours[0]), int(hours[-1]) + 3600)
        mine = sorted({c[:2] for c in cells[d].values() if c is not None})
        rl = runs_of(src.fs, d, s - (max(LEADS) + 1) * DAY, e)
        plan[d] = (dt, s, e, mine, rl)
    # read every run file once, in parallel
    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(lambda job: runs.series(job[0], job[1], plan[job[0]][3], plan[job[0]][0]),
                    [(d, r) for d, (dt, s, e, mine, rl) in plan.items() if mine for r in rl]))
    out = {p['id']: {} for p in points if p['id'] not in missing}
    for lead in LEADS:
        series = {d: {VAR: merged(runs, d, rl, mine, dt, lead, s, e)} for d, (dt, s, e, mine, rl) in plan.items() if mine}
        for p in points:
            if p['id'] in missing:
                continue
            pc = {d: cells[d][p['id']] if d in cells else None for d in spec.DOMAINS}
            hourly = {d: (det.domain_hourly(d, pc[d][:2], series[d], hours, [VAR])
                          if d in series and pc[d] is not None else None) for d in spec.DOMAINS}
            si = spec.combine(hourly, pc, p['elevM'])
            dec = det.OUTPUT[VAR][0]
            to_site = getattr(spec, 'to_site', det.to_site)
            out[p['id']][f'{VAR}_previous_day{lead}'] = [json_number(v, dec) for v in to_site(VAR, si[VAR])]
    return {'model': spec.MODEL, 'start': int(hours[0]), 'hours': len(hours), 'points': out, 'missing': missing,
            'runs': {'read': runs.read, 'held': runs.held}}


# --- the job ----------------------------------------------------------------------------------------------------

PAST_DAYS = 17      # Ski Atlas asks for its local today and the 16 days before; a UTC day more covers any zone


def job(store, now=None, log=print):
    """Every station's past forecasts for the four models, on the hours from PAST_DAYS before today (UTC) to the end
    of today, written as <MODEL>/<made>.json (a new name each time: Ski Atlas keeps a file of one name as never
    changing) and <MODEL>/latest.json. Started by Ski Atlas's nightly job before it learns the correction."""
    from .handler import PREFIX, run_name    # here: handler imports this module
    t0 = time.time()
    now = int(now or time.time())
    raw = store.get('points.json')
    if raw is None:
        raise RuntimeError(f'no {PREFIX}points.json: Ski Atlas writes it')
    points = [p for p in json.loads(raw)['points'] if p.get('kind') == 'station']
    today = now // DAY * DAY
    start_s, end_s = today - PAST_DAYS * DAY, today + DAY - 3600
    models, missing, runs = {}, {}, {}
    for m, spec in ARCHIVED.items():
        b = build(spec, points, start_s, end_s, store=store)
        models[m], missing[m], runs[m] = b['points'], b['missing'], b['runs']
    # NBM from our record: every run whose 7th lead day can reach the window
    keys = store.list(f'{nbm.MODEL}/record/')
    first = start_s - (max(LEADS) + 1) * DAY
    recs = []
    wanted = []
    for k in keys:
        name = k.rsplit('/', 1)[-1][:-len('.json')]
        r = int(datetime.strptime(name, '%Y%m%dT%H%MZ').replace(tzinfo=timezone.utc).timestamp())
        if first <= r <= end_s:
            wanted.append(k)
    with ThreadPoolExecutor(16) as ex:
        recs = [json.loads(b) for b in ex.map(store.get, wanted)]
    b = from_record(recs, points, start_s, end_s)
    models[nbm.MODEL], missing[nbm.MODEL], runs[nbm.MODEL] = b['points'], [], {'recorded': len(recs)}
    stations = {p['id']: {f'{key}_{m}': v for m, pts in models.items() for key, v in pts.get(p['id'], {}).items()}
                for p in points}
    body = {'format': FORMAT, 'model': MODEL, 'made': now, 'start': start_s, 'hours': (end_s - start_s) // 3600 + 1,
            'units': '°F', 'models': list(models), 'stations': stations, 'missing': missing}
    key = f'{MODEL}/{run_name(now)}.json'
    store.put(key, json.dumps(body, separators=(',', ':')))
    summary = {'format': FORMAT, 'model': MODEL, 'run': now // 3600 * 3600, 'modified': now, 'start': start_s,
               'hours': body['hours'], 'files': {'all': PREFIX + key}, 'missing': [i for v in missing.values() for i in v],
               'pointsHash': hashlib.sha256(raw).hexdigest()[:16], 'points': len(points), 'ingested': int(time.time()),
               'seconds': round(time.time() - t0, 1), 'runs': runs}
    store.put(f'{MODEL}/latest.json', json.dumps(summary, separators=(',', ':')))
    log(json.dumps({k: summary[k] for k in ('model', 'points', 'seconds', 'runs')}))
    return {k: summary[k] for k in ('model', 'run', 'points', 'missing', 'seconds')}
