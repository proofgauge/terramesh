"""Small-scale incision limited to the middle catchment. Retain the distant skyline."""

import sys
from pathlib import Path

import numpy as np
from land import noise, ramp
from scipy.ndimage import gaussian_filter


def middle(data):
    x, y, z, channel, grade = (data[k] for k in ("x", "y", "z", "channels", "grade"))
    rows = np.s_[1430:1925, 420:1010]
    a, b, h, water, g = (p[rows] for p in (x, y, z, channel, grade))
    strength = (
        ramp(455, 537, b)
        * (1 - ramp(1190, 1365, b))
        * (1 - ramp(0.247, 0.365, abs(a / b)))
    )
    # Incise the paths collected during the hydraulic pass. Add narrow
    # tributaries etched into the broad flanks of the chalk domes.
    pocket = np.maximum(0, gaussian_filter(h, (3.5, 6)) - h)
    rills = ramp(0.315, 0.94, water + 0.11 * pocket)
    relief = noise(a, b, 7.85, 558) * 0.37 + noise(a, b, 3.31, 559) * 0.21
    incise = 1.47 * rills + 1.45 * gaussian_filter(rills, (0.72, 1.35)) + 0.56 * pocket
    # The dip is local to this fold, and unrelated to the east wall.
    datum = h + 0.081 * a + 0.023 * b + 1.2 * noise(a, b, 36, 225) + relief * 0.71
    ribs = np.zeros_like(a)
    rng = np.random.default_rng(7481)
    mass = noise(a, b, 22, 541) + 0.32 * noise(a, b, 9.3, 767)
    for level in np.cumsum(rng.uniform(6, 15, 25)) - 105:
        height = rng.uniform(1.3, 3.8)
        strata = (datum - level) / height
        face = np.interp(strata, [-1.6, -0.16, 0.10, 1.65], [0, -0.44, 0.57, 0])
        ribs += face * height * ramp(-0.83, 0.43, mass + 0.34 * rng.normal())
    cut = strength * ramp(0.08, 0.39, g) * (1 - ramp(1.26, 1.81, g))
    # At 700 m a metre occupies less than two pixels. Offset a handful
    # of resistant lips towards the valley, revealing their undersides.
    section = h + 0.059 * a + 0.028 * b + 0.79 * noise(a, b, 18, 453) + 0.55 * relief
    bench = np.zeros_like(h)
    edge = noise(a, b, 9, 747) + 0.28 * noise(a, b, 3.7, 744)
    for datum0 in (-31, -16.5, -4, 6.8, 22.4, 35):
        f = section - datum0
        height = np.interp(f, [-4, -1, 1.0, 2.3, 5], [0, -0.61, 1, 0.69, 0])
        bench += height * ramp(-0.87, 0.58, 0.33 + mass + 0.41 * edge)
    wash = noise(a + 4.3 * noise(a, b, 26, 311), b * 0.31, 6.4, 632)
    tributary = np.maximum(0, 1 - abs(wash - 0.18) * 3.35)
    local = cut * (1 - ramp(868, 1090, b))
    h += cut * (ribs * 1.21 + relief * 1.67 - incise * 0.66 + 0.29)
    h += local * (3.21 * bench - 1.18 * tributary + 0.48 * edge)
    b -= local * np.maximum(0, bench) * 2.32
    # No tint applied to the new relief. Its shadows come from the scene sun.


def make_ground(source, out):
    out.mkdir(exist_ok=True, parents=True)
    with np.load(source / "ground.npz") as f:
        data = dict(f)
    middle(data)
    np.savez(out / "ground.npz", **data)


if __name__ == "__main__":
    make_ground(*map(Path, sys.argv[1:]))
