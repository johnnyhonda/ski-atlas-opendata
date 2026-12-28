"""Writes ingest/spa_table.json: the sun's declination and equation of time every 20 days from 1950 to 2050, the
samples Open-Meteo's SolarPositonFastLookup reads (Helper/Solar/SolarPositionAlgorithm.swift: NREL SPA with
delta T 60 s), as Float32. The ingest reads the table, so its image needs no pvlib (and so no scipy or pandas).

Usage: .venv/bin/python -I tools/spa_table.py          # write the table
       .venv/bin/python -I tools/spa_table.py --check  # recompute every sample and compare with the file
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from pvlib import spa

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ingest.numerics import f32_text  # noqa: E402
from ingest.solar import REF_DT, REF_END, REF_START, TABLE_PATH  # noqa: E402


def sample(unix):
    """Declination (degrees) and equation of time (minutes), as SolarPositionAlgorithm.calculate."""
    jd = unix / 86400.0 + 2440587.5
    jde = spa.julian_ephemeris_day(jd, 60.0)
    jce = spa.julian_ephemeris_century(jde)
    jme = spa.julian_ephemeris_millennium(jce)
    l = spa.heliocentric_longitude(jme)
    b = spa.heliocentric_latitude(jme)
    r = spa.heliocentric_radius_vector(jme)
    theta = spa.geocentric_longitude(l)
    beta = spa.geocentric_latitude(b)
    x0, x1, x2 = spa.mean_elongation(jce), spa.mean_anomaly_sun(jce), spa.mean_anomaly_moon(jce)
    x3, x4 = spa.moon_argument_latitude(jce), spa.moon_ascending_longitude(jce)
    out = np.empty(2)
    spa.longitude_obliquity_nutation(jce, x0, x1, x2, x3, x4, out)
    del_psi, del_eps = out
    eps = spa.true_ecliptic_obliquity(spa.mean_ecliptic_obliquity(jme), del_eps)
    lamda = spa.apparent_sun_longitude(theta, del_psi, spa.aberration_correction(r))
    alpha = spa.geocentric_sun_right_ascension(lamda, eps, beta)
    delta = spa.geocentric_sun_declination(lamda, eps, beta)
    m = spa.sun_mean_longitude(jme) % 360.0
    e = 4.0 * (m - 0.0057183 - alpha + del_psi * math.cos(math.radians(eps)))
    e = e + 1440.0 if e < -20.0 else e - 1440.0 if e > 20.0 else e
    return np.float32(delta), np.float32(e)


def table():
    n = -(-(REF_END - REF_START) // REF_DT)
    rows = [sample(REF_START + i * REF_DT) for i in range(n)]
    return {'about': 'tools/spa_table.py: declination (degrees) and equation of time (minutes), Float32, every '
                     f'{REF_DT // 86400} days from {REF_START} (1950-01-01T00:00Z)',
            'start': REF_START, 'step': REF_DT,
            'declination': [f32_text(d) for d, _ in rows], 'equationOfTime': [f32_text(e) for _, e in rows]}


def main():
    t = table()
    if '--check' in sys.argv:
        f = json.loads(TABLE_PATH.read_text())
        same = all(np.float32(a) == np.float32(b) for k in ('declination', 'equationOfTime') for a, b in zip(f[k], t[k]))
        print('identical' if same and len(f['declination']) == len(t['declination']) else 'DIFFERENT')
        sys.exit(0 if same else 1)
    TABLE_PATH.write_text(json.dumps(t, separators=(',', ':')) + '\n')
    print(TABLE_PATH, len(t['declination']), 'samples')


if __name__ == '__main__':
    main()
