"""Dry limestone drainage in metres. X runs across the frame, Y into it, Z up."""

import sys
from pathlib import Path

import numpy as np
from erosion import _hydraulic_erosion, _thermal_erosion
from erosion import _smoothstep as ramp
from scipy.interpolate import CubicSpline
from scipy.ndimage import distance_transform_edt, gaussian_filter, map_coordinates

F = np.float32


def noise(x, y, length, seed):
    """Rotated, cubic B-spline filtered fields. No change of seed at a LOD boundary."""
    rng = np.random.default_rng(seed)
    a = rng.uniform(0, 2 * np.pi)
    u, v = np.cos(a) / length, np.sin(a) / length
    lattice = rng.standard_normal((521, 521), dtype=F)
    return (
        map_coordinates(
            lattice,
            (u * x + v * y, v * x - u * y),
            order=3,
            mode="grid-wrap",
            prefilter=False,
        )
        * 2
    )


def soft_min(a, b, width):
    return np.minimum(a, b) - np.maximum(width - np.abs(a - b), 0) ** 2 / (4 * width)


def soft_max(a, b, width):
    return -soft_min(-a, -b, width)


def at(field, i, j, order=1):
    return map_coordinates(field, (i, j), order=order, mode="nearest")


def beds():
    """Bedding contacts in local dip coordinates, before any runoff.

    Each metre of lowering costs more work in competent cap rock. Undercut
    faces fail in blocks once the weak bed below them has retreated.
    """
    rng = np.random.default_rng(71)
    base = -175.0
    level, effort, resistance = [], [], []
    while base < 450:
        height = rng.uniform(1.2, 5.2) if rng.random() < 0.72 else rng.uniform(6, 12)
        top = base + height
        level.extend([base, top - 0.12 * height, top, top + 0.16 * height])
        effort.extend(
            [base, base + 0.20 * height, top - 0.55 * height, top + 0.16 * height]
        )
        resistance.extend([0.08, 0.92, 1, 0.05])
        base = top + rng.uniform(3, 13)
    return effort, level, resistance


BEDS = beds()


def expose(potential, dip, exposure):
    work, height, strength = BEDS
    cut = potential - dip
    z = np.interp(cut, work, height).astype(F)
    hard = np.interp(cut, work, strength).astype(F)
    return potential + exposure * (z - cut), hard * exposure


def drainage():
    # Square catchment for terramesh's batched droplet solver.
    n, cell = 1537, 1.25
    i, j = np.indices((n, n), dtype=F)
    x, y = cell * j - 960, cell * i - 320
    axis = CubicSpline(
        [-320, -100, 0, 115, 205, 300, 365, 435, 510, 602, 717, 805, 1040, 1240, 1600],
        [70, -24, -12, -9, -46, -46, 21, 47, 14, -48, 60, 126, 66, 218, 320],
    )
    # Distance to the river, not just a horizontal offset from it.
    line = np.ones_like(x, bool)
    line[np.arange(n), np.rint((axis(y[:, 0]) + 960) / cell).astype(int)] = False
    distance = distance_transform_edt(line).astype(F) * cell
    d = gaussian_filter(distance, 4)
    floor = -46 - y * 0.023 + 0.85 * noise(x, y, 44, 33)
    width = 7.2 + 1.4 * noise(x, y, 62, 37)
    toe = np.maximum(0, d - width)
    # Spurs and the deeply recessed heads of side valleys.
    wx = x + 22 * noise(x, y, 77, 48)
    wy = y + 26 * noise(x, y, 92, 49)
    flank = toe * (0.64 + 0.078 * noise(wx, wy, 120, 19))
    # Alluvial fan spreading below the right-hand tributary.
    fan = ramp(0, 15, x - axis(y).astype(F)) * np.exp(-(((y - 266) / 101) ** 4))
    flank *= 1 - 0.71 * fan * (1 - ramp(43, 110, toe))
    cuts = np.full_like(x, 400.0)
    for mouth, side, skew, grade, breadth in [
        (74, -1, -0.2, 0.16, 0.68),
        (120, 1, -0.57, 0.18, 0.64),
        (278, -1, -0.35, 0.22, 0.58),
        (375, 1, -0.50, 0.27, 0.76),
        (446, -1, 0.35, 0.18, 0.71),
        (493, 1, 0.16, 0.12, 0.65),
        (625, -1, 0.42, 0.14, 0.51),
        (728, 1, -0.24, 0.18, 0.65),
        (872, -1, -0.18, 0.17, 0.56),
        (1040, 1, 0.45, 0.19, 0.6),
        (1190, -1, -0.4, 0.16, 0.58),
    ]:
        along = side * (wx - float(axis(mouth)))
        offset = np.abs(wy - mouth - skew * along)
        v = np.maximum(0, along) * grade + offset * breadth + np.maximum(-along, 0) * 2
        cuts = soft_min(cuts, v, 13)
    crest = 143 + 25 * noise(wx, wy, 177, 50) + 13 * noise(wx, wy, 82, 84)
    surface = soft_min(soft_min(flank, cuts + 5, 23), crest, 48)
    relief = 7 * noise(wx, wy, 39, 2) + 2.5 * noise(x, y, 15, 3) + noise(x, y, 6, 4)
    surface += relief * ramp(0, 77, surface)
    power = floor + surface + 0.12 * noise(x, y, 3, 129)
    dip = -0.028 * y + 0.032 * x + 2.4 * noise(x, y, 152, 23)
    exposure = ramp(8, 41, surface) * ramp(-1.55, 0.75, noise(x, y, 82, 38) + 0.65)
    # Droplets see the beds at every pass. Rain collected in existing channels
    # incises the friable slopes further, leaving the harder ribs behind.
    rng = np.random.default_rng(6742)
    wash = np.zeros_like(x)
    for _ in range(4):
        z, hard = expose(power, dip, exposure)
        low, span = z.min(), np.ptp(z)
        out, flow = _hydraulic_erosion((z - low) / span, 0.81, 74, rng)
        delta = np.clip(out * span + low - z, -1.8, 1.2)
        wash += flow
        power += (1 - 0.84 * hard) * (delta - 1.6 * gaussian_filter(flow, 1.1))
    # A second, continuous rain sheet collects between the droplet paths.
    rain = np.ones_like(x)
    z, hard = expose(power, dip, exposure)
    gy, gx = np.gradient(gaussian_filter(z, 1.6))
    step = 0.91 / np.maximum(0.12, np.hypot(gx, gy))
    u, v = np.clip(j - gx * step, 0, n - 1.01), np.clip(i - gy * step, 0, n - 1.01)
    origin = (v.astype(np.int32) * n + u.astype(np.int32)).ravel()
    fu, fv = (u % 1).ravel(), (v % 1).ravel()
    weights = [
        (0, (1 - fu) * (1 - fv)),
        (1, fu * (1 - fv)),
        (n, (1 - fu) * fv),
        (n + 1, fu * fv),
    ]
    for _ in range(33):
        runoff = sum(
            np.bincount(origin + k, rain.ravel() * w, minlength=n * n)
            for k, w in weights
        )
        rain = 1 + 0.965 * runoff.reshape(x.shape).astype(F)
    channels = np.log1p(rain / 38)
    cut = 3.25 * gaussian_filter(channels, 1.5) + 0.75 * gaussian_filter(wash, 0.6)
    power -= cut * ramp(2, 24, surface) * (1 - 0.65 * hard)
    # Relax broken material below the cliff; protect intact, competent rock.
    loose = _thermal_erosion((power - low) / span, 7, talus=0.58 * cell / span)
    power += (1 - hard) * (loose * span + low - power)
    return (power, dip, exposure, distance - width, channels), cell


def horizon(x, y):
    # Offset watersheds across the far side of the basin.
    a = x + 75 * noise(x, y, 240, 71)
    b = y + 90 * noise(x, y, 330, 72)
    h = np.full_like(a, -240)
    for seed, center, peak, tilt, breadth, swing in [
        (17, 1390, 79, -0.18, 255, 48),
        (91, 2310, 179, 0.19, 380, 64),
        (53, 3610, 380, -0.08, 610, 86),
        (24, 5740, 810, 0.105, 950, 105),
    ]:
        cross = (b - center - tilt * a) / breadth
        crest = peak + swing * noise(a, b, breadth * 1.4, seed)
        h = soft_max(h, crest - 0.68 * breadth * (np.sqrt(0.045 + cross**2) - 0.21), 30)
    for k, wavelength in enumerate((350, 166, 78, 33, 15, 7)):
        h += wavelength * 0.086 * (0.58 - np.abs(noise(a, b, wavelength, 721 + k)))
    return h


def ledge(x, y, gravel):
    """A shoulder on the near bank with a strip of weathered fines."""
    track = np.abs(
        x - 0.55 - 0.11 * y - 0.033 * (y - 6) ** 2 + 0.21 * noise(x, y, 2.1, 29)
    )
    track = ramp(0.42, 1.65, track) * 0.85 + 0.15
    t = y + 0.42 * x + 0.86 * noise(x, y, 4, 245)
    shoulder = -0.041 * y - 0.115 * x - 0.63 * soft_max(t - 10, 0, 5)
    shoulder -= 0.43 * soft_max(np.abs(x + 1) - 7, 0, 4)
    shoulder += 0.13 * noise(x, y, 2.8, 200) + 0.045 * noise(x, y, 0.8, 201)
    shoulder += ramp(12, 40, t) * (
        1.95 * noise(x, y, 12, 215) + 0.54 * noise(x, y, 4, 237)
    )
    shoulder, rock = expose(shoulder, 0.038 * x - 0.032 * y, ramp(11, 25, t))
    shoulder += (
        0.027 * noise(x, y, 0.3, 202) + 0.014 * noise(x, y, 0.12, 203) + 0.009 * gravel
    ) * (0.33 + track)
    return shoulder, track, rock


def ground(profile=None):
    fields, cell = drainage()
    # Expanding trapezoid. Extra columns outside the lens catch lateral shadows.
    u = np.arange(-712, 713, dtype=F) / 750
    u += np.sign(u) * 24 * np.maximum(np.abs(u) - 0.74, 0) ** 2
    depth = 19 * np.expm1(np.arange(-201, 2401, dtype=F) / 400)
    x, y = np.meshgrid(u, depth)
    x *= 19 + y
    near = depth < 1430
    a, b = x[near], y[near]
    i, j = (b + 320) / cell, (a + 960) / cell
    power, dip, exposure, bed, channels = (at(m, i, j, 3) for m in fields)
    # Fractures disturb the retreat front at different scales.
    relief = ramp(-1.5, 27, bed)
    for length, amplitude, seed in [
        (3.5, 0.48, 19),
        (1.45, 0.28, 206),
        (0.68, 0.14, 72),
        (0.31, 0.073, 80),
    ]:
        power += (
            (1 - ramp(230 * length, 620 * length, b))
            * amplitude
            * noise(a, b, length, seed)
            * relief
        )
    dip += 0.16 * noise(a, b, 8, 248) + 0.075 * noise(a, b, 1.6, 232)
    z, hard = expose(power, dip, exposure)
    if profile is not None:
        z, hard, shift_x, shift_y = profile(a, b, power, z, hard, bed, channels)
    grit = noise(a, b, 0.052, 204)
    sill, bare, local = ledge(a, b, grit)
    lip = ramp(-3, 3, sill - z)
    z = soft_max(z, sill, 6.0)
    hard += (local - hard) * lip
    bed = bed * (1 - lip) + lip * 60
    channels *= 1 - lip
    # Rise into the up-valley country.
    h = np.zeros_like(x)
    h[near] = z
    far = depth > 835
    m = horizon(x[far], y[far])
    h[far] += (m - h[far]) * ramp(835, 1425, y[far])
    h -= h[201, 712]
    h[201, 712] = 0
    mask = np.zeros_like(h)
    mask[near] = hard * (1 - ramp(670, 1330, b))
    dy = np.gradient(h, depth, axis=0)
    dx = np.gradient(h, u, axis=1) / (19 + y)
    dy -= dx * u
    grade = np.hypot(dx, dy)
    stone = np.maximum(ramp(0.63, 1.25, grade), mask * 0.92)
    chalk = noise(x, y, 39, 324) * 0.08 + noise(x, y, 8.8, 920) * 0.062
    wear = noise(x, y, 2.5, 63) * 0.07 + noise(x, y, 0.95, 65) * 0.047
    # Linear diffuse reflectance; recessed gullies, alluvium, chert and chalk.
    sand = np.array([0.47, 0.331, 0.204], F)
    limestone = np.array([0.325, 0.249, 0.18], F)
    pale = np.array([0.62, 0.495, 0.364], F)
    tint = sand + (limestone - sand) * stone[..., None]
    tint += (pale - sand) * (
        ramp(265, 1050, y) * 0.68 + 0.28 * ramp(-0.07, 0.12, chalk)
    )[..., None]
    tint[near] += (pale - sand) * (
        0.85 * (1 - ramp(-1, 6, bed)) + 0.36 * lip * (1 - bare)
    )[..., None]
    tint[near] *= (1 - 0.18 * np.minimum(1, channels) * ramp(0, 12, bed))[..., None]
    tint *= (1 + chalk + wear + 0.042 * noise(x, y, 0.24, 441))[..., None]
    tint *= np.clip(
        1 + 1.85 * (h - gaussian_filter(h, 2.2)) / (0.04 + 0.0025 * y), 0.60, 1.15
    )[..., None]
    assert np.all(np.diff(x, axis=1) > 0)
    if profile is not None:
        # Keep the regular sampling grid for slope, colour and drainage.
        x[near] += shift_x
        y[near] += shift_y
    return x, y, h, tint, stone, grade, (bare, bed, channels)


def save_ground(directory, profile=None):
    x, y, z, color, rock, grade, (bare, bed, channels) = ground(profile)
    assert all(np.isfinite(v).all() for v in (x, y, z))
    assert z[201, 712] == 0
    np.savez(
        directory / "ground.npz",
        x=x,
        y=y,
        z=z,
        color=color.clip(0, 1),
        rock=rock,
        grade=grade,
        bare=bare,
        bed=bed,
        channels=channels,
    )
    print(f"Ground {x.shape} / {z.min():.2f} to {z.max():.2f} m")


if __name__ == "__main__":
    target = Path(sys.argv[1])
    target.mkdir(exist_ok=True, parents=True)
    save_ground(target)
