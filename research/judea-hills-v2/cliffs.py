"""Study 04. Cut local relief into the stratigraphic coordinates of both walls."""

import sys
from pathlib import Path

import numpy as np
from bank import add_batch, block, dip
from debris import Parts, Patch
from land import F, at, noise, ramp
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from study2 import limestone


def detail_grid(weight):
    """Dice just the cliff quads. Reuse shared edge samples on the two axes."""
    rows, cols = weight.shape
    active = weight > 0
    touched = active[1:, 1:] | active[:-1, 1:] | active[1:, :-1] | active[:-1, :-1]
    i, j = np.nonzero(touched)
    ny, nx = 12, 6
    stride = (cols - 1) * nx + 1
    corners = (i * ny * stride + j * nx).astype(np.int32)
    offsets = np.arange(ny + 1, dtype=np.int32)[:, None] * stride + np.arange(
        nx + 1, dtype=np.int32
    )
    keys, back = np.unique(corners[:, None, None] + offsets, return_inverse=True)
    r, c = np.divmod(keys, stride)
    existing = (r % ny == 0) & (c % nx == 0)
    ids = np.empty(len(keys), np.int32)
    ids[existing] = (r[existing] // ny) * cols + c[existing] // nx
    ids[~existing] = rows * cols + np.arange((~existing).sum())
    g = ids[back].reshape(-1, ny + 1, nx + 1)
    faces = np.stack([g[:, :-1, :-1], g[:, :-1, 1:], g[:, 1:, 1:], g[:, 1:, :-1]], axis=-1)
    return (touched.ravel(), faces.reshape(-1, 4), ids, r.astype(F) / ny, c.astype(F) / nx)


def plane_cuts(strike, high, depth, group):
    """A best-fit plane for each broken slab. Limit movement on folded faces."""

    def total(x):
        return np.bincount(group, x)

    n = np.bincount(group)

    def centered(x):
        return x - (total(x) / np.maximum(1, n))[group]

    u, v, w = map(centered, (strike, high, depth))
    a, b, c = total(u * u) + 0.01, total(u * v), total(v * v) + 0.01
    d, e = total(u * w), total(v * w)
    det = a * c - b * b
    residual = u * ((c * d - b * e) / det)[group] + v * ((a * e - b * d) / det)[group] - w
    return np.clip(residual, -0.32, 0.32).astype(F)


def broken_beds(x, y, z):
    rng = np.random.default_rng(1745)
    east = x > 0
    strike = np.where(east, 0.61 * x - 0.79 * y, 0.82 * x + 0.57 * y)
    depth = np.where(east, 0.79 * x + 0.61 * y, -0.57 * x + 0.82 * y)
    high = z - dip(x, y)
    chips = noise(strike, high, 0.38, 813)
    # Hard and friable beds vary in thickness and die out along the face.
    levels = -121 + np.cumsum(rng.uniform(0.34, 1.52, 300))
    datum = high + 0.102 * noise(strike, depth, 2.9, 914) + 0.051 * chips
    layer = np.searchsorted(levels, datum)
    thick = levels[layer] - levels[layer - 1]
    phase = (datum - levels[layer - 1]) / thick
    rim = np.minimum(phase, 1 - phase)
    width = np.minimum(0.18, 0.105 / thick)
    seam = 1 - ramp(0.0, 1.0, rim / width)
    # Some contacts have weathered flush with the face. Others form deep slots.
    worn = noise(strike, high * 3.6, 3.7, 432)
    seam *= ramp(-1.45, 0.3, worn + 0.24 * chips)
    # Sparse vertical joints drift slightly and close at different levels.
    faults = -690 + np.cumsum(rng.uniform(2.4, 10.8, 250))
    section = strike + 0.139 * high + 0.27 * noise(strike, high, 2.4, 196) + 0.078 * chips
    panel = np.searchsorted(faults, section)
    joint = np.minimum(faults[panel] - section, section - faults[panel - 1])
    open_joint = (1 - ramp(0.016, 0.22, joint)) * ramp(-0.58, 0.76, noise(strike, high, 4.3, 472))
    # Keep opposite faces of the valley separate even where strike and
    # elevation coincide. The interior of each block breaks along a plane.
    group = panel + len(faults) * (layer + len(levels) * east)
    residual = plane_cuts(strike, high, depth, group)
    face = rng.uniform(-1, 1, len(levels) * len(faults) * 2)[group]
    strength = rng.uniform(-0.95, 1, len(levels))[layer]
    strength = 0.69 * strength + 0.34 * noise(strike, high, 3.3, 321)
    # Each bed retreats by a different amount along strike. A few
    # unbroken projections shelter the weaker material beneath them.
    ledge = ramp(-0.64, 0.81, worn + 0.18 * chips)
    strength *= 0.29 + 0.98 * ledge
    broken = ramp(0.52, 1, face) * ramp(-0.7, 0.65, noise(strike, high, 2.9, 342))
    recess = 0.32 * strength + 0.128 * face + 0.8 * residual + 0.455 * broken
    recess += seam * (0.19 + 0.11 * thick) + open_joint * 0.67 + 0.06 * chips
    # Patina is darker below each rim. Fresh, planar spalls expose pale chalk.
    value = 0.316 - 0.059 * strength + 0.042 * face + 0.101 * broken + 0.020 * chips + 0.034 * worn
    value *= (1 - 0.41 * seam) * (1 - 0.69 * open_joint)
    rgb = value[:, None] * [1.0, 0.775, 0.562] + broken[:, None] * [0, 0.018, 0.037]
    return recess.astype(F), rgb.astype(F), broken, thick, phase


def projecting_blocks(source, output, ids, pos, region, broken, thick, phase):
    """Broken blocks keyed into the intact wall and aligned with the local dip."""
    patch = Patch(source)
    dy, dx = np.gradient(gaussian_filter(patch.z, (1.8, 3.5)))
    picks = np.flatnonzero((ids < patch.z.size) & (region > 0.62) & (broken < 0.22))
    i, j = np.divmod(ids[picks], patch.z.shape[1])
    x, y, z = pos[picks].T
    gx = dx[i, j] * 750
    gy = dy[i, j] * 400 - gx * patch.u[j]
    norm = np.hypot(gx, gy)
    nx, ny = gx / norm, gy / norm
    rng = np.random.default_rng(397)
    model = Parts()
    sites = np.c_[x, y, z]
    for scale in (1.0, 0.42):
        # Size exclusion in 3-D keeps the blocks irregular even on folded walls.
        tree = cKDTree(sites * [1.0, 1.0, 1.85])
        busy = np.zeros(len(x), bool)
        kept = []
        chance = noise(x, y, 3.7, 575) + 0.56 * noise(x, z, 1.6, 594)
        order = np.argsort(np.abs(phase[picks] - 0.52) + rng.random(len(x)) * 0.8)
        for k in order:
            if busy[k] or chance[k] < -0.53:
                continue
            kept.append(k)
            busy[tree.query_ball_point(tree.data[k], scale * rng.uniform(1.47, 3.55))] = True
        for sel in np.array_split(kept, 59):
            n = len(sel)
            angle = np.arctan2(ny[sel], nx[sel]) + rng.uniform(-0.36, 0.36, n)
            u, v = np.cos(angle), np.sin(angle)
            east = x[sel] > 0
            sx, sy = np.where(east, -0.122, 0.092), np.where(east, 0.046, 0.014)
            w = np.clip(thick[picks[sel]], 0.54, 1.5)
            a = scale * rng.uniform(0.68, 1.95, n)
            b = scale * rng.uniform(0.45, 1.16, n)
            h = scale * w * rng.uniform(0.31, 0.67, n)
            along = np.c_[-v, u, -v * sx + u * sy + rng.normal(0, 0.057, n)] * a[:, None]
            inward = np.c_[-u, -v, -u * sx - v * sy] * b[:, None]
            up = np.c_[u * 0.10, v * 0.10, np.ones(n)] * h[:, None]
            anchor = sites[sel] - inward * rng.uniform(0.24, 0.69, (n, 1))
            anchor[:, 2] += (0.5 - phase[picks[sel]]) * w * 0.64
            rgb = rng.uniform(0.21, 0.445, (n, 1)) * [1, 0.772, 0.548]
            add_batch(model, limestone(rng), anchor, np.stack([along, inward, up], 1), rgb)
    model.save(output / "blocks.npz")


def rockfall(source, output, weight, spalls):
    # Trace each spall down the local fall line to the first slope gentle
    # enough to collect the fallen blocks. Coalesce overlapping fans.
    patch = Patch(source)
    sites = np.argwhere((spalls > 0.26) & (weight > 0.6))
    rng = np.random.default_rng(909)
    seeds = sites[rng.permutation(len(sites))]
    i, j = seeds.T
    y = patch.depth[i]
    x = patch.u[j] * (19 + y)
    z = patch.z[i, j]
    dy, dx = np.gradient(gaussian_filter(patch.z, (2.2, 4.1)))
    gx = dx[i, j] * 750
    gy = dy[i, j] * 400 - gx * patch.u[j]
    norm = np.hypot(gx, gy)
    gx, gy = gx / norm, gy / norm
    run = np.zeros_like(x)
    for step in np.arange(1.0, 18.0, 0.55):
        px, py = x - gx * step, y - gy * step
        alt, grade, *_ = patch.sample(px, py)
        run[(run == 0) & (grade < 1.09) & (alt < z - 1.0)] = step
    ok = run > 0
    feet = np.c_[x - gx * run, y - gy * run][ok]
    tree = cKDTree(feet)
    busy = np.zeros(len(feet), bool)
    centers = []
    for k, foot in enumerate(feet):
        if not busy[k]:
            centers.append(k)
            busy[tree.query_ball_point(foot, rng.uniform(2.5, 5.8))] = True
    geom = Parts()
    for q in range(39):
        size = rng.uniform(0.39, 0.95) if q < 2 else rng.uniform(0.08, 0.34)
        idx = np.array(centers)
        dx, dy = gx[ok][idx], gy[ok][idx]
        reach = rng.gamma(1.6, 1.1, len(idx))
        width = rng.normal(0, 0.68 + 0.22 * reach, len(idx))
        px, py = feet[idx].T - np.array([dx, dy]) * reach + np.array([-dy, dx]) * width
        alt, grade, *_ = patch.sample(px, py)
        keep = grade < 1.23
        a = size * rng.uniform(0.49, 1.18, len(idx))
        b = a * rng.uniform(0.48, 1, len(idx))
        h = a * rng.uniform(0.22, 0.72, len(idx))
        pos = np.c_[px, py, alt + h * rng.uniform(-0.16, 0.50, len(idx))]
        angle = rng.uniform(-np.pi, np.pi, len(idx))
        u, v = np.cos(angle), np.sin(angle)
        axes = np.stack(
            [
                np.c_[u, v, rng.normal(0, 0.36, len(idx))] * a[:, None],
                np.c_[-v, u, rng.normal(0, 0.32, len(idx))] * b[:, None],
                np.c_[h * 0, h * 0, h],
            ],
            1,
        )
        tint = rng.uniform(0.21, 0.57, (len(idx), 1)) * [1, 0.78, 0.554]
        add_batch(geom, block(rng), pos[keep], axes[keep], tint[keep])
    print(f"{len(centers)} local deposits")
    geom.save(output / "fallen.npz")


def cut_faces(source, output):
    with np.load(source / "ground.npz") as f:
        x, y, z, grade, rock, color = (f[k] for k in ("x", "y", "z", "grade", "rock", "color"))
    east = ramp(27, 40, x) * (1 - ramp(136, 160, x)) * ramp(63, 83, y) * (1 - ramp(259, 284, y))
    west = (
        ramp(-242, -222, x) * (1 - ramp(-71, -55, x)) * ramp(242, 267, y) * (1 - ramp(422, 458, y))
    )
    weight = (east + west) * ramp(1.17, 1.72, gaussian_filter(grade, (1.5, 2.8)))
    touched, faces, ids, i, j = detail_grid(weight)

    def sample(field):
        return at(field, i, j)

    a, b, h = map(sample, (x, y, z))
    region = sample(weight)
    offset, stone, broken, thick, phase = broken_beds(a, b, h)
    dx, dy = np.where(a > 0, 0.79, -0.57), np.where(a > 0, 0.61, 0.82)
    pos = np.c_[a + offset * region * dx, b + offset * region * dy, h].astype(F)
    albedo = np.stack([sample(color[:, :, k]) for k in range(3)], axis=1)
    albedo += (stone - albedo) * region[:, None]
    spalls = np.zeros_like(z)
    np.maximum.at(spalls, (i.round().astype(int), j.round().astype(int)), broken)
    with np.load(output / "soil.npz") as soil:
        np.savez(
            output / "cliffs.npz",
            touched=touched,
            faces=faces,
            ids=ids,
            pos=pos,
            color=albedo,
            Outcrop=sample(rock),
            Cover=sample(soil["cover"]),
            Gravel=sample(soil["gravel"]),
            Wall=region,
        )
    print(f"{touched.sum()} faces refined into {len(faces)}")
    projecting_blocks(source, output, ids, pos, region, broken, thick, phase)
    rockfall(source, output, weight, spalls)


if __name__ == "__main__":
    cut_faces(*map(Path, sys.argv[1:]))
