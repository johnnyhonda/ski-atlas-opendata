"""Check (ingest/nbm_runs.py): building only a run's first hours gives exactly the values of a whole build.

  .venv/bin/python -m tests.check_nbm_partial

Builds a settled NBM run (3 h before the bucket's newest) whole at a few cells, then for its first 1, 2, 6 and 36
hours, and precipitation whole with the rest for 2 hours, and checks each against the whole build.
"""
import sys

import fsspec
import numpy as np

from ingest import nbm, nbm_raw

CELLS = [(700, 860), (520, 900), (300, 1300), (1100, 800), (1500, 600)]


def main():
    fs = fsspec.filesystem('s3', anon=True)
    run = int(nbm.Source().meta()['last_run_initialisation_time']) - 3 * 3600
    whole, _, _ = nbm_raw.build(run, CELLS, fs, log=lambda s: None)
    ok = True
    cases = [{v: n for v in nbm_raw.FIELDS} for n in (1, 2, 6, 36)]
    cases.append({**{v: 2 for v in nbm_raw.FIELDS}, 'precipitation': nbm_raw.LAST})
    for last in cases:
        part, _, st = nbm_raw.build(run, CELLS, fs, last=last, log=lambda s: None)
        same = all(np.array_equal(part[v][:n], whole[v][:n], equal_nan=True) and np.isnan(part[v][n:]).all()
                   for v, n in last.items())
        ok &= same
        print(f'run {run} last {sorted(set(last.values()))}: {st["messages"]} messages, identical {same}')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
