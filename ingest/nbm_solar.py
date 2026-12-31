"""NBM's shortwave radiation as Open-Meteo stores it (ingest/nbm_raw.py). NBM gives DSWRF as an instantaneous
value at each forecast hour; Open-Meteo stores backward averages over the hour (or the 2-3 hours before a
3-hourly step), then fills the hours between 3-hourly steps.

Open-Meteo's code (AGPL-3.0) was read as the reference for what each step does; this is our own code.
  to_average  Helper/Solar/InstantaneousSolarRadiation.swift (the converter and
              Zensun.instantaneousSolarRadiationToBackwardsAverage), called per forecast hour, in order, from
              Nbm/NbmDownload.swift; the clearness index of the previous call is carried per cell
  fill        Helper/InterpolationInplace.swift, solar_backwards_averaged: a quadratic clearness spline over
              each gap of at most 12 steps, scaled to keep the gap's mean, capped at the horizontal limit
Everything in Float32 except the low-sun limit (Double), as in the reference. The sun position, Earth-Sun
distance and clear-sky integrals are ingest/solar.py's (the same functions Open-Meteo uses for ECMWF).
"""
import math

import numpy as np

from . import solar
from .solar import Integral, Location, Step, ClearSkyStep, SOLAR_CONSTANT, SPI, dr, fsin, fcos, fexp

f32 = np.float32
LOW_SUN_TOLERANCE = 1.1
MIN_ELEV = fsin(dr(1))
FULL_ELEV = fsin(dr(3))
SIN10, SIN15 = math.sin(10 * math.pi / 180), math.sin(15 * math.pi / 180)


def haurwitz(mu):
    return f32(0) if mu < f32(0.005) else mu * fexp(f32(-0.057) / mu)


def low_sun_limit(value, limit, mu):
    """applyLowSunLimit, in Double: above `limit` only where the sun is above 15 degrees, smoothly from 10."""
    if value <= limit or mu >= SIN15:
        return value
    if mu <= SIN10:
        return limit
    t = min(max((mu - SIN10) / (SIN15 - SIN10), 0.0), 1.0)
    return limit + t * t * (3 - 2 * t) * (value - limit)


def to_average(values, t, dt, locs, prev_kt):
    """One forecast hour's instantaneous DSWRF (Float32 per cell) to the backward average over [t - dt, t].
    Returns (averages, clearness indices for the next call)."""
    r = solar.sun_radius(t)
    irradiance = SOLAR_CONSTANT / (r * r)
    step = Step(t, dt)
    scale_limit = f32(LOW_SUN_TOLERANCE)
    out = values.copy()
    kt_out = np.full(len(values), np.nan, dtype=np.float32)
    for i, v in enumerate(values):
        if not np.isfinite(v):
            continue
        geo = Integral(locs[i], step)
        mean = geo.clear_sky() / step.width
        if not mean > 0:
            out[i] = f32(0)
            continue
        mu = geo.a + geo.b * fcos(step.lower - geo.lon)
        prev = prev_kt[i] if prev_kt is not None else f32(np.nan)
        if mu > MIN_ELEV:
            instant = haurwitz(mu)
            kt = max(v, f32(0)) / (instant * irradiance)
            if kt > scale_limit:
                kt = f32(low_sun_limit(float(kt), LOW_SUN_TOLERANCE, float(mu)))
            if mu < FULL_ELEV and np.isfinite(prev):
                elev = f32(math.asin(float(mu))) * f32(180) / SPI
                w = (elev - f32(1)) / f32(2)
                kt = w * kt + (f32(1) - w) * min(max(prev, f32(0)), scale_limit)
        elif np.isfinite(prev):
            kt = min(max(prev, f32(0)), scale_limit)
        else:
            out[i] = min(max(v, f32(0)), scale_limit * irradiance * mean)
            continue
        kt_out[i] = kt
        out[i] = kt * irradiance * mean
    return out, kt_out


def fill(series, start_t, dt, locs):
    """interpolateInplaceSolarBackwardsAveraged on [hours][cells] (hour i ends at start_t + i * dt), in place on a
    copy. Gaps longer than 12 h and trailing gaps stay NaN."""
    a = series.copy()
    n, ncell = a.shape
    missing_steps = 12 * 3600 // dt
    rows = []
    first_missing, last_missing = n, -1
    for c in range(ncell):
        fin = np.flatnonzero(np.isfinite(a[:, c]))
        if len(fin) < 2:
            rows.append(None)
            continue
        start = max(fin[0] - (fin[1] - fin[0] - 1), 0)
        last = fin[-1]
        nan = [k for k in range(start, last) if not np.isfinite(a[k, c])]
        rows.append(start)
        if nan:
            first_missing = min(first_missing, nan[0])
            last_missing = max(last_missing, nan[-1] + 1)
    if first_missing >= last_missing:
        return a
    pad = missing_steps + 1
    s_low, s_high = max(0, first_missing - pad), min(n, last_missing + 1 + pad)
    steps = {k: ClearSkyStep(start_t + k * dt, dt) for k in range(s_low, s_high)}
    for c in range(ncell):
        if rows[c] is None:
            continue
        loc = locs[c]
        fcache, lcache = {}, {}

        def factor(k):
            if k not in fcache:
                st = steps[k]
                fcache[k] = Integral(loc, st.step).clear_sky() / st.denominator
            return fcache[k]

        def hlimit(k):
            if k not in lcache:
                st = steps[k]
                lcache[k] = Integral(loc, st.step).horizontal_limit(st.denominator)
            return lcache[k]

        def clearness(value, end, count):
            s = f32(0)
            for k in range(end + 1 - count, end + 1):
                s = s + factor(k)
            m = s / f32(count)
            return value / m if m > f32(5) / SOLAR_CONSTANT else f32(np.nan)

        col = a[:, c]
        cursor = rows[c]
        while True:
            gs = next((k for k in range(cursor, n) if not np.isfinite(col[k])), None)
            if gs is None:
                break
            ge = next((k for k in range(gs + 1, n) if np.isfinite(col[k])), None)
            if ge is None:
                break
            cursor = ge + 1
            if ge - gs > missing_steps:
                continue
            pb, pc = gs - 1, ge
            C = col[pc]
            width = pc - pb
            pa, pd = pb - width, pc + width
            kc = clearness(C, pc, width) if C > 0 else f32(np.nan)
            kb = f32(np.nan)
            if pa >= 0 and pa + 1 >= s_low and np.isfinite(col[pa]):
                s = f32(0)
                for k in range(pa + 1, pb + 1):
                    s = s + col[k]
                kb = clearness(s / f32(width), pb, width)
            kd = clearness(col[pd], pd, width) if pd < s_high and pd < n and np.isfinite(col[pd]) else f32(np.nan)
            if not (np.isfinite(kb) or np.isfinite(kc) or np.isfinite(kd)):
                col[gs:ge] = f32(0)
                continue
            b = kc if np.isfinite(kc) else kb if np.isfinite(kb) else kd if np.isfinite(kd) else f32(0)
            aa = kb if np.isfinite(kb) else b
            cc = kd if np.isfinite(kd) else b
            p0, p1, p2 = (aa + b) * f32(0.5), b, (b + cc) * f32(0.5)
            total = f32(0)
            for k in range(gs, pc + 1):
                t = min(max(f32(k - pb) / f32(width), f32(0)), f32(1))
                u = f32(1) - t
                kt = u * u * p0 + f32(2) * u * t * p1 + t * t * p2
                v = max(kt, f32(0)) * factor(k)
                col[k] = v
                total = total + v
            keep = C > f32(5)
            scale = (f32(0) if total <= f32(5) else C / total * f32(width)) if keep else f32(1)
            peak = max(p0, p1, p2)
            if peak * scale <= SOLAR_CONSTANT:
                if keep:
                    for k in range(gs, pc + 1):
                        col[k] = col[k] * scale
                continue
            excess = spare = f32(0)
            for k in range(gs, pc + 1):
                v = col[k] * scale
                lim = hlimit(k)
                col[k] = min(v, lim)
                excess = excess + max(v - lim, f32(0))
                spare = spare + max(lim - v, f32(0))
            if keep and excess > 0 and spare > 0:
                fr = min(excess / spare, f32(1))
                for k in range(gs, pc + 1):
                    col[k] = col[k] + (hlimit(k) - col[k]) * fr
        a[:, c] = col
    return a
