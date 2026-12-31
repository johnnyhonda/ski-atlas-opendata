"""NBM CONUS cell elevations of our own, in place of Open-Meteo's static HSURF.om (Ski Atlas next-steps, section
2). Choosing a point's cell (nbm.Grid.cell) needs every cell's height and which cells are water.

NOAA's NBM files carry no terrain. URMA, NOAA's 2.5 km analysis, is on the same grid (NDFD CONUS, 2345 x 1597,
Lambert conformal, first cell 19.229 N 233.723 E) and each analysis starts with it:

  s3://noaa-urma-pds/urma2p5.<YYYYMMDD>/urma2p5.t<HH>z.2dvaranl_ndfd.grb2_wexp (+ .idx)
    HGT:surface      the terrain, whole metres (about 7.5 MB)
    HTSGW:surface    significant wave height, defined only over water: its missing cells are land (about 2 MB)

Elevation = HGT, with -999 where HTSGW is defined (water), as Open-Meteo marks sea cells. Checked against
Open-Meteo's HSURF on 2026-12-31 (docs/mathematics.md, 7.6): the heights are identical at 2,324,789 of
2,324,807 land cells (the rest, at the Great Salt Lake's edge, 1 m apart and one 39 m), and every Ski Atlas
point gets the same cell and elevation. The masks differ where URMA has no waves: Open-Meteo marks the Great
Salt Lake, Hudson Bay and some coasts as water. Mountain lakes (Tahoe, Yellowstone, Flathead) are land in both.

The ingest keeps the result at static/nbm_elevation.npy beside the model files, with static/nbm_elevation.json
naming the URMA file it came from, and builds it again when it is missing (the folder expires after 31 days).
"""
import io
import json
import time

import eccodes
import fsspec
import numpy as np

from . import nbm

BUCKET = 'noaa-urma-pds'
KEY = 'static/nbm_elevation.npy'
META = 'static/nbm_elevation.json'
WATER = np.float32(-999)


def latest(fs, now=None):
    """The newest URMA analysis with its .idx: the bucket key without 's3://'. Looks back two days."""
    now = time.time() if now is None else now
    for back in range(3):
        day = time.strftime('%Y%m%d', time.gmtime(now - back * 86400))
        keys = sorted(k for k in fs.ls(f'{BUCKET}/urma2p5.{day}/', refresh=True)
                      if k.endswith('2dvaranl_ndfd.grb2_wexp.idx'))
        if keys:
            return keys[-1][:-len('.idx')]
    raise RuntimeError('no URMA analysis in the last two days')


def messages(idx_text, size):
    """{'HGT:surface': (start, end), ...} for every message of one .idx."""
    lines = idx_text.splitlines()
    out = {}
    for i, line in enumerate(lines):
        f = line.split(':')
        end = int(lines[i + 1].split(':')[1]) if i + 1 < len(lines) else size
        out[f'{f[3]}:{f[4]}'] = (int(f[1]), end)
    return out


def field(blob, short_name):
    """One URMA message as float32 [NY][NX], south-west first, NaN where it has no value; its name and grid
    checked (the grid against NBM's: URMA, unlike NBM, scans every row the same way)."""
    h = eccodes.codes_new_from_message(blob)
    try:
        assert eccodes.codes_get(h, 'shortName') == short_name, eccodes.codes_get(h, 'shortName')
        grid = {k: eccodes.codes_get(h, k) for k in ('Nx', 'Ny', 'gridType', 'iScansNegatively', 'jScansPositively',
                                                     'alternativeRowScanning')}
        assert grid == {'Nx': nbm.NX, 'Ny': nbm.NY, 'gridType': 'lambert', 'iScansNegatively': 0,
                        'jScansPositively': 1, 'alternativeRowScanning': 0}, grid
        first = (eccodes.codes_get(h, 'latitudeOfFirstGridPointInDegrees'),
                 eccodes.codes_get(h, 'longitudeOfFirstGridPointInDegrees'))
        assert abs(first[0] - 19.229) < 1e-3 and abs(first[1] - 233.723) < 1e-3, first
        assert abs(eccodes.codes_get(h, 'DxInMetres') - 2539.703) < 1e-2
        assert eccodes.codes_get(h, 'LoVInDegrees') == 265 and eccodes.codes_get(h, 'Latin1InDegrees') == 25
        values = eccodes.codes_get_values(h).astype(np.float32)
        if eccodes.codes_get(h, 'bitmapPresent'):
            values[values == eccodes.codes_get(h, 'missingValue')] = np.nan
    finally:
        eccodes.codes_release(h)
    return values.reshape(nbm.NY, nbm.NX)


def build(fs=None, source=None):
    """(elevation float32 [NY][NX], meta) from one URMA analysis: the newest unless source names one."""
    fs = fs or fsspec.filesystem('s3', anon=True)
    source = source or latest(fs)
    t0 = time.time()
    at = messages(fs.cat_file(source + '.idx').decode(), fs.size(source))
    def read(name, short):
        start, end = at[name]
        return field(fs.cat_file(source, start=start, end=end), short)
    hgt = read('HGT:surface', 'orog')
    waves = read('HTSGW:surface', 'swh')
    assert not np.isnan(hgt).any()
    elevation = np.where(np.isnan(waves), hgt, WATER).astype(np.float32)
    meta = {'source': f's3://{source}', 'built': int(time.time()), 'seconds': round(time.time() - t0, 1),
            'waterCells': int((elevation == WATER).sum()), 'shape': list(elevation.shape)}
    return elevation, meta


class Elevation:
    """The grid's elevations, read once per warm Lambda; built and stored when the store has none. Without a
    store (the owner's machine) it is built in memory. window(y0, y1, x0, x1) is what nbm.Grid.cell reads."""
    _grid, _meta = None, None

    def __init__(self, store=None, fs=None, log=print):
        self.store, self.fs, self.log = store, fs, log

    def grid(self):
        if Elevation._grid is None:
            body = self.store.get_bytes(KEY) if self.store else None
            if body is not None:
                Elevation._grid = np.load(io.BytesIO(body))
                Elevation._meta = json.loads(self.store.get(META) or b'{}')
            else:
                Elevation._grid, Elevation._meta = build(self.fs)
                self.log(f'nbm elevation built: {Elevation._meta}')
                if self.store:
                    buf = io.BytesIO()
                    np.save(buf, Elevation._grid)
                    self.store.put_bytes(KEY, buf.getvalue())
                    self.store.put(META, json.dumps(Elevation._meta))
        return Elevation._grid

    def meta(self):
        self.grid()
        return Elevation._meta

    def window(self, y0, y1, x0, x1):
        return self.grid()[y0:y1, x0:x1]
