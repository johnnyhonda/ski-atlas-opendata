"""Float32 arithmetic, rounding and number formatting as the Open-Meteo API does them (docs/mathematics.md, 2)."""
import numpy as np

f32 = np.float32


def roundf(x):
    """C roundf: halves away from zero, exactly (float64 arithmetic on float32 values)."""
    x = np.asarray(x, dtype=np.float64)
    return (np.sign(x) * np.floor(np.abs(x) + 0.5)).astype(np.float32)


def quantize(v, scale):
    """Storing in an .om file with this scale factor: roundf(v * scale) / scale, NaN kept."""
    v = np.asarray(v, dtype=np.float32)
    return (roundf(v * f32(scale)) / f32(scale)).astype(np.float32)


def formatted(v, decimals):
    """The API's JSON text for a Float32 value with this many decimals; None for NaN (docs/mathematics.md, 13)."""
    if not np.isfinite(v):
        return None
    if decimals == 0:
        return str(int(roundf(v)))
    factor = 10 ** decimals
    scaled = int(roundf(f32(abs(v)) * f32(factor)))
    s = f'{scaled // factor}.{scaled % factor:0{decimals}d}'
    return '-' + s if v < 0 else s


def json_number(v, decimals):
    """The value a JSON reader gets from the API's text: an int for 0 decimals, else the float the text
    parses to, None for null."""
    s = formatted(v, decimals)
    if s is None:
        return None
    return int(s) if decimals == 0 else float(s)


def f32_text(v):
    """A Float32 written the shortest way that reads back as the same Float32, as Swift prints it."""
    return float(np.format_float_positional(f32(v), unique=True, trim='-'))


def json_numbers(v, decimals):
    """json_number for a whole Float32 array, the same values: an int for 0 decimals, else the float the API's
    text parses to (correctly rounded scaled / 10**decimals is the same double), None for NaN."""
    v = np.asarray(v, dtype=np.float32)
    ok = np.isfinite(v)
    if decimals == 0:
        r = roundf(np.where(ok, v, 0)).astype(np.int64)
        return [int(x) if k else None for x, k in zip(r.tolist(), ok.tolist())]
    factor = 10 ** decimals
    scaled = roundf(np.abs(np.where(ok, v, 0)) * f32(factor)).astype(np.float64)
    val = scaled / factor
    val = np.where(v < 0, -val, val)
    return [x if k else None for x, k in zip(val.tolist(), ok.tolist())]
