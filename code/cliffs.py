"""Study 04. Cut local relief into the stratigraphic coordinates of both walls."""

import numpy as np
from bank import add_batch, block
from debris import Parts, Patch
from land import F
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree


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
    faces = np.stack(
        [g[:, :-1, :-1], g[:, :-1, 1:], g[:, 1:, 1:], g[:, 1:, :-1]], axis=-1
    )
    return (
        touched.ravel(),
        faces.reshape(-1, 4),
        ids,
        r.astype(F) / ny,
        c.astype(F) / nx,
    )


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
