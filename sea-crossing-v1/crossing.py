"""A time-addressable causeway renderer. All public coordinates in metres, Z up."""

import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
FPS = 24
N = 8 * FPS
I, F, P = ct.c_int, ct.c_float, ct.c_void_p


@lru_cache(1)
def lib():
    dll = ct.CDLL(str(ROOT / "build/shoal.so"))
    dll.picture.argtypes = [I, F, F, F, I, I, I, I, I, P, P]
    dll.picture.restype = None
    dll.chart.argtypes = [F, F, F, I, I, P, P]
    dll.chart.restype = None
    dll.survey.argtypes = [I, F, F, F, I, P]
    dll.survey.restype = None
    return dll


def _validate(second, height_m, width_m, seed):
    if not 0 <= second <= 32 or not 4 <= height_m <= 18 or not 9 <= width_m <= 34:
        raise ValueError("time 0..32, height 4..18 m, width 9..34 m")
    if not isinstance(seed, int) or not 0 <= seed <= 9999:
        raise ValueError("integer seed 0..9999")


def field(x, y, second=20.0, height_m=10.5, width_m=17.0, seed=37):
    """Continuous global seconds from 0..32. Inputs broadcast as NumPy arrays.
    Return elevations, velocities, direct foam values, mix weight, and the
    unmodified sea. Ground is NaN outside the actual triangulated strand."""
    _validate(second, height_m, width_m, seed)
    xy = np.stack(np.broadcast_arrays(x, y), axis=-1).astype("f", order="C")
    if not np.isfinite(xy).all() or (np.abs(xy) > 10000).any() or xy.size > 2**31:
        raise ValueError("coordinates must be finite and local, within 10 km")
    out = np.empty((*xy.shape[:-1], 10), "f")
    lib().chart(second, height_m, width_m, seed, xy.size // 2, xy.ctypes.data, out.ctypes.data)
    keys = ["z", "u", "v", "foam", "weight", "ground", "sea_z", "sea_u", "sea_v", "sea_foam"]
    values = {name: out[..., i] for i, name in enumerate(keys)}
    land = (abs(xy[..., 0]) <= 23.52) & (xy[..., 1] >= -11.52) & (xy[..., 1] <= 108)
    values["ground"] = np.where(land, values["ground"], np.float32(np.nan))
    return values


def survey(shot=3, second=4.0, height_m=10.5, width_m=17.0, seed=37):
    """Camera in metres, horizontal lens in mm on a 36 mm gate."""
    _validate(second, height_m, width_m, seed)
    if shot not in range(1, 5) or second > 8:
        raise ValueError("shot/time")
    v = np.empty(13, "f")
    lib().survey(shot, second, height_m, width_m, seed, v.ctypes.data)
    return {
        "eye": v[:3].tolist(),
        "look": v[3:6].tolist(),
        "sun": v[6:9].tolist(),
        "lens": float(v[9]),
        "first_hit_m": float(v[10]),
        "above_water_m": float(v[11]),
        "above_land_m": float(v[12]),
    }


def image(
    shot=3,
    second=4.0,
    height_m=10.5,
    width_m=17.0,
    seed=37,
    pixels=960,
    samples=1,
    threads=4,
    report=None,
):
    if (
        shot not in range(1, 5)
        or not 0 <= second <= 8
        or not 4 <= height_m <= 18
        or not 9 <= width_m <= 34
    ):
        raise ValueError("invalid shot, time, height or width")
    if (
        pixels % 32
        or not 128 <= pixels <= 3840
        or not 1 <= threads <= 64
        or not 1 <= samples <= 16
        or not 0 <= seed <= 9999
    ):
        raise ValueError("invalid render setting")
    out = np.empty((pixels * 9 // 16, pixels, 3), np.uint8)
    record = np.empty(3, "f")
    lib().picture(
        shot,
        second,
        height_m,
        width_m,
        seed,
        pixels,
        out.shape[0],
        samples,
        threads,
        out.ctypes.data,
        record.ctypes.data,
    )
    if report is not None:
        report.update(people=int(record[0]), stance_error_m=float(record[1]), triangles=int(record[2]))
    return out
