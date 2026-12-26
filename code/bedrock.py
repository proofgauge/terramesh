"""Carve one continuous escarpment in dipping strata. Distances in metres."""

import sys
from pathlib import Path

import numpy as np
from bank import dip
from cliffs import detail_grid, rockfall
from land import F, at, noise, ramp
from scipy.ndimage import gaussian_filter


def cut(x, y, z):
    east = x > 0
    u = np.where(east, 0.61 * x - 0.79 * y, 0.82 * x + 0.57 * y)
    d = np.where(east, 0.79 * x + 0.61 * y, -0.57 * x + 0.82 * y)
    h = z - dip(x, y)
    splinter = noise(u, h, 0.265, 281)
    scar = noise(u, h, 1.3, 621) + 0.28 * splinter
    level = h + 0.13 * noise(u, d, 7.9, 914) + 0.058 * splinter + 0.089 * scar
    # Most contacts are welded shut. A few resistant beds form angular
    # cantilevers. The underside weathers faster than the upper arris.
    a = np.where(east, level, level + 1.72)
    section = np.floor((a - 5.45) / 13.42)
    t = a - 5.45 - section * 13.42
    wear = noise(u, h * 2.7, 7.5, 881)
    retreat = 0.104 * scar + 0.054 * splinter
    stain = 0.066 * scar + 0.056 * wear
    for base, span, strength in (
        (1.21, 1.46, 0.49),
        (5.45, 1.17, 0.32),
        (10.11, 1.5, 0.57),
    ):
        q = t - base
        continuity = np.clip(0.8 + 0.59 * wear + 0.31 * scar, 0.06, 1.32)
        lip = np.clip(np.minimum(q / 0.092, (span - q) / 0.24), 0, 1)
        undercut = np.maximum(0, 1 - np.abs(q + 0.11) / 0.34)
        retreat += 1.38 * strength * continuity * (0.68 * undercut - lip)
        stain += 0.104 * lip - 0.38 * undercut * continuity
    for bottom, width in (
        (0.34, 0.12),
        (3.47, 0.05),
        (3.72, 0.21),
        (8.51, 0.17),
        (9.22, 0.065),
        (12.15, 0.10),
    ):
        cut = np.clip(1.0 - (np.abs(t - bottom) - 0.5 * width) / 0.099, 0, 1)
        trace = cut * np.clip(0.62 + 0.68 * wear + 0.15 * scar, 0, 1)
        retreat += trace * (0.18 + 0.55 * width)
        stain -= 0.51 * trace
    # Joint planes go straight across bedding contacts, separated by metres.
    # Two slopes produce wedge failures without assigning a block to each bed.
    rng = np.random.default_rng(628)
    breaks = -700 + np.cumsum(rng.uniform(6.4, 17.5, 190))
    breaks = np.sort(np.r_[breaks[abs(breaks + 110) > 13], -118.4, -107.3])
    v = u + 0.176 * (h - 12) + 0.128 * noise(u, h, 1.4, 762) + 0.065 * splinter
    k = np.searchsorted(breaks, v)
    dist = np.minimum(v - breaks[k - 1], breaks[k] - v)
    yoke = rng.uniform(-0.7, 0.7, len(breaks))[k]
    crack = np.maximum(0, 1 - dist / (0.24 + 0.11 * yoke + 0.054 * scar))
    open_fraction = np.clip(0.82 + 0.49 * noise(u, h, 9.6, 142), 0.04, 1)
    retreat += (0.83 * crack + 0.31 * yoke) * open_fraction
    stain -= 0.69 * crack * open_fraction
    # Intersections with sloping shears cut irregular, sharply bounded facets.
    cross = np.abs(v - breaks[k - 1] - 1.35 + 0.46 * (h - 12))
    broken = np.clip((1.05 - cross + 0.17 * scar) * 2.1, 0, 1) * np.clip(
        0.3 + wear * 0.75, 0, 1
    )
    plane = np.abs(0.69 * u + 0.42 * h + 0.19 * scar)
    chip = np.maximum(0, 1 - np.abs((plane % 6.83) - 2.9) / 1.43) * np.clip(
        0.42 - 0.85 * wear, 0, 1
    )
    retreat += 0.73 * broken + 0.54 * chip
    stain += 0.136 * broken + 0.11 * chip
    # Oblique, stepped losses where bedding meets a joint. A fracture can
    # remove the edge of one shelf and leave the neighbouring contact intact.
    flakes = noise(u, h * 2.4, 2.21, 921) + 0.48 * noise(u, h * 1.8, 0.97, 351)
    notch = np.clip((flakes + 0.3 * scar - 0.53) * 2.75, 0, 1)
    retreat += notch * (0.2 + 0.26 * np.maximum(0, wear))
    stain -= 0.24 * notch - 0.11 * flakes
    raw = 0.345 * (1 + stain + 0.099 * splinter + 0.067 * noise(u, h, 0.63, 342))
    rgb = np.maximum(0.035, raw)[:, None] * [1, 0.776, 0.564]
    return retreat.astype(F), rgb.astype(F), np.maximum(broken, chip)


def carve(source, soil_dir, output):
    output.mkdir(parents=True, exist_ok=True)
    with np.load(source / "ground.npz") as f:
        x, y, z, grade, rock, color = (
            f[k] for k in ("x", "y", "z", "grade", "rock", "color")
        )
    east = (
        ramp(27, 40, x)
        * (1 - ramp(136, 160, x))
        * ramp(63, 83, y)
        * (1 - ramp(259, 284, y))
    )
    west = (
        ramp(-242, -222, x)
        * (1 - ramp(-71, -55, x))
        * ramp(242, 267, y)
        * (1 - ramp(422, 458, y))
    )
    weight = (east + west) * ramp(1.13, 1.67, gaussian_filter(grade, (1.5, 2.8)))
    touched, faces, ids, i, j = detail_grid(weight)

    def sample(field):
        return at(field, i, j)

    a, b, h = map(sample, (x, y, z))
    region = sample(weight)
    offset, stone, broken = cut(a, b, h)
    dx, dy = np.where(a > 0, 0.79, -0.57), np.where(a > 0, 0.61, 0.82)
    pos = np.c_[a + offset * region * dx, b + offset * region * dy, h].astype(F)
    albedo = np.stack([sample(color[:, :, k]) for k in range(3)], axis=1)
    albedo += (stone - albedo) * region[:, None]
    spalls = np.zeros_like(z)
    np.maximum.at(spalls, (i.round().astype(int), j.round().astype(int)), broken)
    with np.load(soil_dir / "soil.npz") as soil:
        np.savez(
            output / "cliffs.npz",
            touched=touched,
            faces=faces,
            ids=ids,
            pos=pos,
            color=albedo,
            Outcrop=sample(rock),
            Cover=sample(soil["cover"]),
            Gravel=sample(soil["scarp"]),
            Wall=region,
            row=i,
            col=j,
        )
    print(f"{touched.sum()} faces refined into {len(faces)}")
    rockfall(source, output, weight, spalls)


if __name__ == "__main__":
    carve(*map(Path, sys.argv[1:]))
