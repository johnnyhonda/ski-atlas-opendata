"""Open-Meteo's solar-aware interpolation of backwards-averaged shortwave radiation (e.g. ECMWF's 3-hourly means)
to hourly means, in Float32 like the API.

Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code.
  interpolation  Helper/Interpolation.swift interpolateSolarBackwards (solar_backwards_averaged): the
                 clearness index (stored mean / clear-sky mean) is Hermite-interpolated at the centres of the
                 source intervals, bounded by its two neighbours, and multiplied by the target hour's clear-sky
                 mean; padding and the half-step shift in Helper/Reader/GenericReader.swift forInterpolationTo
  clear sky      Helper/Solar/Zensun.swift SolarIntegral: horizontal projection a + b cos(hour angle), daylight
                 intervals, Haurwitz global profile integrated by 3-point Gauss-Legendre, divided by the step
                 width and the squared Earth-Sun distance; Helper/Solar/DirectNormalIrradiance.swift
                 horizontalProfile (mu * exp(-0.057 / mu), 0 below mu 0.005)
  sun position   Helper/Solar/SolarPositionAlgorithm.swift: NREL SPA (delta T 60 s) for declination and equation of
                 time, sampled every 20 days from 1950 to 2050 (SolarPositonFastLookup) and read with a Hermite
                 ring (OmTime/NumberExtensions.swift interpolateHermiteRing); Timestamp.getSunRadius,
                 hourWithFraction (Zensun.swift)
  coordinates    the model cell's (GenericReader modelLat / modelLon)

The SPA terms come from pvlib (pvlib.spa, the same NREL algorithm), not copied from Open-Meteo.

Float32 notes: Swift's Float.pi is rounded toward zero (0x40490FDA), and Open-Meteo's degreesToRadians is
x * .pi / 180 with it. Transcendentals are computed in float64 and rounded to float32.
"""
import math

import numpy as np
from pvlib import spa

f32 = np.float32
SPI = np.frombuffer(np.uint32(0x40490FDA).tobytes(), dtype=np.float32)[0]  # Swift Float.pi
SOLAR_CONSTANT = f32(1367.7)


def dr(x):
    return f32(x) * SPI / f32(180)


def fcos(x):
    return f32(math.cos(float(x)))


def fsin(x):
    return f32(math.sin(float(x)))


def facos(x):
    return f32(math.acos(float(x)))


def fexp(x):
    return f32(math.exp(float(x)))


def roundf(x):
    x = float(x)
    return f32(math.copysign(math.floor(abs(x) + 0.5), x))


def hermite(A, B, C, D, f):
    """Interpolations.hermite: B at fraction 0, C at 1, else the cubic (Float32)."""
    if f == 0:
        return B
    if f == 1:
        return C
    two, three, five = f32(2), f32(3), f32(5)
    a = -A / two + (three * B) / two - (three * C) / two + D / two
    b = A - (five * B) / two + two * C - D / two
    c = -A / two + C / two
    return a * f * f * f + b * f * f + c * f + B


# --- sun position: SPA every 20 days, 1950-2050 ------------------------------------------------------------------

REF_START = -631152000          # 1950-01-01T00:00Z
REF_END = 2524608000            # 2050-01-01T00:00Z
REF_DT = 86400 * 20


def _spa(unix):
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
    return delta, e


_TABLE = {}


def _entry(i):
    """The lookup table's i-th sample (lazily: only the few around the dates read)."""
    n = -(-(REF_END - REF_START) // REF_DT)
    i %= n
    if i not in _TABLE:
        d, e = _spa(REF_START + i * REF_DT)
        _TABLE[i] = (f32(d), f32(e))
    return _TABLE[i]


def sun_position(t):
    """SolarPositonFastLookup.position: (declination degrees, equation of time minutes), Float32."""
    q, r = divmod((t - REF_START) % (REF_END - REF_START), REF_DT)
    frac = f32(r) / f32(REF_DT)
    out = []
    for k in (0, 1):
        if frac == 0:
            out.append(_entry(q)[k])
            continue
        A, B, C, D = (_entry(q + o)[k] for o in (-1, 0, 1, 2))
        if frac == 1:
            out.append(C)
            continue
        two, three, five = f32(2), f32(3), f32(5)
        a = -A / two + (three * B) / two - (three * C) / two + D / two
        b = A - (five * B) / two + two * C - D / two
        c = -A / two + C / two
        out.append(a * frac * frac * frac + b * frac * frac + c * frac + B)
    return out[0], out[1]


def sun_radius(t):
    """Timestamp.getSunRadius: Earth-Sun distance in AU."""
    year = 31_557_600
    sec = ((t % year) + year) % year
    day = f32(sec) / f32(86400) - f32(4) + f32(1)
    return f32(1) - f32(0.01672) * fcos(dr((f32(360) / f32(365.256363)) * day))


# --- clear-sky integrals (Zensun.SolarIntegral) ------------------------------------------------------------------

class Location:
    def __init__(self, lat, lon):
        colat = dr(f32(90) - f32(lat))
        self.cos_colat, self.sin_colat, self.lon = fcos(colat), fsin(colat), dr(lon)


class Step:
    def __init__(self, t, dt):
        decl, eot = sun_position(t)
        colat = dr(f32(90) - decl)
        self.cos_sun, self.sin_sun = fcos(colat), fsin(colat)
        e = eot / f32(60)
        hour = f32(t % 86400) / f32(3600)
        self.lower = dr(f32(-15) * (hour - f32(12) + e))
        self.upper = dr(f32(-15) * (hour - f32(dt) / f32(3600) - f32(12) + e))
        self.width = self.upper - self.lower


class ClearSkyStep:
    def __init__(self, t, dt):
        self.step = Step(t, dt)
        r = sun_radius(t)
        self.denominator = r * r * self.step.width

    def factor(self, loc):
        return Integral(loc, self.step).clear_sky() / self.denominator


class Integral:
    def __init__(self, loc, step):
        self.cos_colat, self.cos_sun = loc.cos_colat, step.cos_sun
        self.b = max(f32(0), loc.sin_colat * step.sin_sun)
        self.lower, self.upper = step.lower, step.upper
        c = loc.lon
        if c < self.lower - SPI:
            c = c + f32(2) * SPI
        if c > self.lower + SPI:
            c = c - f32(2) * SPI
        self.lon = c

    @property
    def a(self):
        return self.cos_colat * self.cos_sun

    def daylight(self):
        threshold = f32(0) - self.a
        if not threshold < self.b:
            return None, None
        if threshold <= -self.b:
            return (self.lower, self.upper), None
        limit = facos(threshold / self.b)
        lo, hi = max(self.lower, self.lon - limit), min(self.upper, self.lon + limit)
        first = (lo, hi) if hi > lo else None
        nxt = self.lon + f32(2) * SPI
        s, e = max(self.lower, nxt - limit), min(self.upper, nxt + limit)
        return first, ((s, e) if e > s else None)

    def _proj(self, iv):
        if iv is None:
            return f32(0), f32(0)
        lo, hi = iv
        left = self.b * fsin(hi - self.lon) + hi * self.cos_colat * self.cos_sun
        right = self.b * fsin(lo - self.lon) + lo * self.cos_colat * self.cos_sun
        return max(f32(0), left - right), hi - lo

    def projection(self):
        first, second = self.daylight()
        cur = self._proj(first)
        if second is None:
            return cur
        nx = self._proj(second)
        return cur[0] + nx[0], cur[1] + nx[1]

    def horizontal_limit(self, denominator):
        return self.projection()[0] / denominator * SOLAR_CONSTANT

    def _haurwitz(self, angle):
        mu = self.a + self.b * fcos(angle - self.lon)
        return f32(0) if mu < f32(0.005) else mu * fexp(f32(-0.057) / mu)

    def _integral(self, iv):
        if iv is None:
            return f32(0)
        lo, hi = iv
        centre = (lo + hi) * f32(0.5)
        half = (hi - lo) * f32(0.5)
        off = half * f32(0.77459667)
        w5, w8 = f32(5) / f32(9), f32(8) / f32(9)
        return half * (w5 * (self._haurwitz(centre - off) + self._haurwitz(centre + off)) + w8 * self._haurwitz(centre))

    def clear_sky(self):
        first, second = self.daylight()
        return self._integral(first) + self._integral(second)


def clearness(value, factor):
    if not factor > f32(5) / SOLAR_CONSTANT:
        return f32(np.nan)
    return value / factor


# --- the interpolation --------------------------------------------------------------------------------------------

def interpolate_solar(low, low_start, dt_old, hours, scale, lat, lon):
    """interpolateSolarBackwards (global, not direct): low is the stored series of backwards-averaged means every
    dt_old seconds from low_start (the padded read); hours are the target hourly timestamps (epoch seconds)."""
    dt = 3600
    low = np.asarray(low, dtype=np.float32)
    loc = Location(lat, lon)
    n = len(low)
    last_off = (n - 1) * dt_old
    shift = dt_old // 2 - dt // 2
    kt_cache = {}

    def kt(i):
        i = min(i, n - 1)
        if i not in kt_cache:
            kt_cache[i] = clearness(low[i], ClearSkyStep(low_start + i * dt_old, dt_old).factor(loc))
        return kt_cache[i]

    out = np.full(len(hours), np.nan, dtype=np.float32)
    for k, t in enumerate(hours):
        off = t - low_start
        if not (dt - dt_old <= off <= last_off):
            continue
        mid = min(max(off + shift, 0), last_off)
        ib, rem = divmod(mid, dt_old)
        frac = f32(rem) / f32(dt_old)
        ic = min(ib + 1, n - 1)
        boundary = ib * dt_old
        if (np.isnan(low[ib]) and off - dt < boundary) or (np.isnan(low[ic]) and off > boundary):
            continue
        target = ClearSkyStep(t, dt)
        geo = Integral(loc, target.step)
        solar = geo.clear_sky() / target.denominator
        if not solar > 0:
            out[k] = f32(0)
            continue
        A = kt(ib - 1) if ib > 0 else kt(ib)
        B, C, D = kt(ib), kt(ib + 1), kt(ib + 2)
        if all(np.isnan(v) for v in (A, B, C, D)):
            if off <= boundary:
                mean = low[ib]
            elif off - dt >= boundary:
                mean = low[ic]
            else:
                fr = f32(off - boundary) / f32(dt)
                mean = low[ib] * (f32(1) - fr) + low[ic] * fr
            if not mean > 0:
                out[k] = f32(0)
                continue
            limit = geo.horizontal_limit(target.denominator)
            out[k] = roundf(min(mean, limit) * scale) / scale
            continue
        if np.isnan(A):
            A = B if not np.isnan(B) else C if not np.isnan(C) else D
        if np.isnan(B):
            B = A if not np.isnan(A) else C if not np.isnan(C) else D
        if np.isnan(C):
            C = B if not np.isnan(B) else D if not np.isnan(D) else A
        if np.isnan(D):
            D = C if not np.isnan(C) else B if not np.isnan(B) else A
        cubic = hermite(A, B, C, D, frac)
        k_t = min(max(cubic, min(B, C)), max(B, C))
        rad = k_t * solar
        if k_t > SOLAR_CONSTANT:
            rad = min(rad, geo.horizontal_limit(target.denominator))
        out[k] = roundf(rad * scale) / scale
    return out
