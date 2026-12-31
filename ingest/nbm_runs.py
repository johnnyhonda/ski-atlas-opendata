"""NBM's past hours from NOAA's own files (Ski Atlas next-steps, section 2): the merged series Open-Meteo's bucket
holds, rebuilt from runs we build ourselves (ingest/nbm_raw.py).

Open-Meteo writes each run over one series per variable, only where the run has a value, so at every hour the
newest run with a value shows (docs/mathematics.md, 8 and 7.7). NBM runs every hour and starts at 1 h, so:
  - the newest run L gives every hour it reaches (1-264 h after it);
  - a past hour t comes from the newest run before t, at forecast hour t - run: usually 1 h, more where NOAA
    skipped runs;
  - at the far end, precipitation can show through from the cycle's 01/07/13/19z run, whose hourly amounts reach
    one hour past the others' last 6-hour amount.
So an older run is needed only for its first hours (until the next run takes over), plus that one tail. Building
just those hours (nbm_raw.build `last`) costs a few messages a run instead of 1,000, and gives exactly the values
of a whole build up to 36 h: before 36 h every step is native and hourly, the fills only fill gaps, and the
shortwave conversion goes in order of hours (tests/check_nbm_partial.py).

Built runs are kept at ncep_nbm_conus/runs/<run>.npz in the data bucket (a cache only: NOAA keeps every run since
2020-05-18, so any can be built again). A run already kept is built again only for cells or hours it lacks, so a
new point costs its cell from each run's first hours.
"""
import io
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import ens, nbm, nbm_raw

PREFIX = 'ncep_nbm_conus/runs/'
LOOKBACK = 6          # runs before the window considered, in case NOAA skipped some
PARTIAL_MAX = 36      # a partial build matches a whole one up to here (hourly native steps, shortwave included)
H = 3600
VARS = list(nbm_raw.FIELDS)


class Run:
    """One run's stored series at a set of cells: values[var] float32 [264][cells], NaN where not built;
    last[var] the forecast hours built."""

    def __init__(self, init, cells):
        self.init, self.cells = init, [tuple(c) for c in cells]
        self.values = {v: np.full((nbm_raw.LAST, len(self.cells)), np.nan, dtype=np.float32) for v in VARS}
        self.last = {v: 0 for v in VARS}

    def dumps(self):
        b = io.BytesIO()
        np.savez_compressed(b, init=np.int64(self.init), cells=np.array(self.cells, dtype=np.int32).reshape(-1, 2),
                            last=np.array([self.last[v] for v in VARS], dtype=np.int32),
                            **{f'v_{v}': self.values[v] for v in VARS})
        return b.getvalue()

    @classmethod
    def loads(cls, data):
        z = np.load(io.BytesIO(data))
        r = cls(int(z['init']), [tuple(int(x) for x in c) for c in z['cells']])
        r.values = {v: z[f'v_{v}'] for v in VARS}
        r.last = dict(zip(VARS, (int(x) for x in z['last'])))
        return r

    def lacks(self, cells, last):
        """The cells to build again and up to which hours: ([], {}) if everything asked for is here. Longer
        hours than kept are built for every cell (a partial build costs the same per message for any number)."""
        longer = {v: n for v, n in last.items() if n > self.last[v]}
        if longer:
            return sorted(set(self.cells) | set(cells)), {v: max(n, self.last[v]) for v, n in last.items()}
        new = [c for c in cells if c not in set(self.cells)]
        return new, (dict(self.last) if new else {})        # new cells to the hours the others have

    def add(self, cells, values, last):
        """A build of (cells, last) merged in: new cells appended, rebuilt ones replaced."""
        index = {c: i for i, c in enumerate(self.cells)}
        for c in cells:
            if c not in index:
                index[c] = len(self.cells)
                self.cells.append(c)
                for v in VARS:
                    self.values[v] = np.concatenate(
                        [self.values[v], np.full((nbm_raw.LAST, 1), np.nan, dtype=np.float32)], axis=1)
        cols = [index[c] for c in cells]
        for v, n in last.items():
            if n:
                self.values[v][:, cols] = values[v]
                if set(cells) >= set(self.cells):
                    self.last[v] = max(self.last[v], n)


def needs(runs, latest):
    """{run: {var: last forecast hour}} for the runs present (newest first): the newest whole; each older one
    until the next present run takes over (whole if that is past PARTIAL_MAX); precipitation whole on the
    cycle's 01/07/13/19z run when a later run of the cycle is the newest (the tail)."""
    out = {}
    for i, r in enumerate(runs):
        if r == latest:
            out[r] = {v: nbm_raw.LAST for v in VARS}
            continue
        gap = (runs[i - 1] - r) // H
        n = gap if gap <= PARTIAL_MAX else nbm_raw.LAST
        out[r] = {v: n for v in VARS}
    lh = time.gmtime(latest).tm_hour % 6
    extended = latest - (lh - 1) * H
    if lh >= 2 and extended in out:
        out[extended]['precipitation'] = nbm_raw.LAST
    return out


def present(fs, run_s):
    """Whether NOAA has the run (its first file's index)."""
    return fs.exists(nbm_raw.key(run_s, 1) + '.idx')


def ensure(store, fs, run_s, cells, last, workers, decoders, log, gate=None):
    """The run with at least these cells and hours, built and kept where it lacks them."""
    key = f'{PREFIX}{ens.run_name(run_s)}.npz'
    body = store.get_bytes(key) if store else None
    run = Run.loads(body) if body else Run(run_s, [])
    todo, upto = run.lacks(cells, last)
    if todo:
        values, _, stats = nbm_raw.build(run_s, todo, fs, workers=workers, decoders=decoders, last=upto,
                                         gate=gate, log=lambda s: None)
        run.add(todo, values, upto)
        if store:
            store.put_bytes(key, run.dumps())
        run.built = {'cells': len(todo), 'messages': stats['messages'], 'wall_s': stats['wall_s']}
    else:
        run.built = None
    return run


def merge(runs, cells, hours):
    """({var: float32 [hours][cells]}, {var: int64 owning run [hours][cells], 0 for none}): at each hour the
    newest run with a value. runs: [Run] newest first; hours: epoch hours."""
    hours = np.asarray(hours, dtype=np.int64)
    out = {v: np.full((len(hours), len(cells)), np.nan, dtype=np.float32) for v in VARS}
    own = {v: np.zeros((len(hours), len(cells)), dtype=np.int64) for v in VARS}
    for r in runs:
        idx = hours - r.init // H - 1
        ok = (idx >= 0) & (idx < nbm_raw.LAST)
        if not ok.any():
            continue
        col = {c: i for i, c in enumerate(r.cells)}
        cols = np.array([col.get(c, -1) for c in cells])
        have = cols >= 0
        for v in VARS:
            block = np.full((len(hours), len(cells)), np.nan, dtype=np.float32)
            block[np.ix_(ok, have)] = r.values[v][np.ix_(idx[ok], cols[have])]
            take = np.isnan(out[v]) & ~np.isnan(block)
            out[v][take] = block[take]
            own[v][take] = r.init
    return out, own


def series(store, fs, latest, cells, start_h, workers=16, decoders=2, log=print):
    """The merged series at the cells for every hour from start_h to the newest run's end, built from NOAA's
    files: ({var: [hours][cells]}, {var: owners}, hours, report)."""
    t0 = time.time()
    candidates = list(range(latest, (start_h - 1 - LOOKBACK) * H - 1, -H))
    with ThreadPoolExecutor(16) as ex:
        found = list(ex.map(lambda r: present(fs, r), candidates))
    runs_s = [r for r, ok in zip(candidates, found) if ok]
    absent = [ens.run_name(r) for r, ok in zip(candidates, found) if not ok]
    plan = needs(runs_s, latest)
    built = []

    gate = threading.Semaphore(decoders)            # one limit on whole fields decoded at once, for all runs

    def one(r):
        return ensure(store, fs, r, cells, plan[r], workers, decoders, log, gate)
    with ThreadPoolExecutor(4) as ex:                # a few runs fetch at once: most are a handful of messages
        runs = list(ex.map(one, runs_s))
    for r in runs:
        if r.built:
            built.append({'run': ens.run_name(r.init), **r.built})
    hours = list(range(start_h, latest // H + nbm_raw.LAST + 1))
    values, owners = merge(runs, cells, hours)
    report = {'runs': len(runs), 'absent': absent, 'built': built,
              'messages': sum(b['messages'] for b in built), 'wall_s': round(time.time() - t0, 1)}
    log(f'nbm runs: {len(runs)} runs, {len(built)} built, {report["messages"]} messages, {report["wall_s"]} s; '
        f'absent at NOAA: {absent}')
    return values, owners, hours, report
