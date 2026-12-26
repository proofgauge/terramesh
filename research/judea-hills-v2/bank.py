"""Study 03. Short bedding-plane remnants and graded gravel on the second study."""

import sys
from pathlib import Path

import numpy as np
from debris import Parts, Patch
from land import F, at, noise, ramp
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import ConvexHull, cKDTree
from study2 import limestone


def dip(x, y):
    """Local stratigraphic datum from study 02, in metres."""
    angle = np.where(
        x > 0, -0.122 * (x - 92) + 0.046 * (y - 190), 0.092 * (x + 125) + 0.014 * (y - 358)
    )
    return angle + 0.42 * noise(x, y, 33, 812) + 0.085 * noise(x, y, 3, 813)


class Bank:
    def __init__(self, source):
        self.patch = p = Patch(source)
        self.i, self.j = np.nonzero(
            (p.depth[:, None] > 42)
            & (p.depth[:, None] < 375)
            & (p.u[None, :] > -0.08)
            & (p.u[None, :] < 0.755)
        )
        self.y = p.depth[self.i]
        self.x = (19 + self.y) * p.u[self.j]
        self.z = self.take(p.z)
        self.grade = self.take(p.grade)
        self.area = (19 + self.y) ** 2 / (400 * 750)
        # Curvature at two scales and actual runoff from the original rain pass.
        pocket = self.take(gaussian_filter(p.z, (2.1, 3.9)) - p.z)
        hollow = self.take(gaussian_filter(p.z, (6.6, 12.3)) - p.z)
        water = self.take(gaussian_filter(p.channels, (1.2, 2.25)))
        self.trap = ramp(-0.20, 0.55, pocket * 1.4 + hollow * 0.4 + (water - 0.35) * 1.1)
        self.foot = self.take(p.fall)
        self.fan = ramp(
            -0.98, 1.1, noise(self.x, self.y, 3.3, 391) + 0.54 * noise(self.x, self.y, 0.84, 392)
        )
        self.cover = (
            ramp(-6, 8, self.x)
            * ramp(44, 65, self.y)
            * (1 - ramp(299, 368, self.y))
            * ramp(1, 12, self.take(p.bed))
            * (1 - ramp(1.23, 1.87, self.grade))
        )
        # Don't let a stone float on the projecting lip of the main scarp.
        with np.load(source / "ground.npz") as data:
            offset = np.abs(self.take(data["x"]) - self.x) + np.abs(self.take(data["y"]) - self.y)
        self.sites = self.cover * (self.x < 0.687 * self.y) * (offset < 0.005)
        dy, dx = np.gradient(p.z)
        self.gx = self.take(dx) * 750 / (19 + self.y)
        self.gy = (self.take(dy) * 400 - self.gx * self.x) / (19 + self.y)

    def take(self, array):
        return array[self.i, self.j]

    def field(self, values):
        full = np.zeros_like(self.patch.z)
        full[self.i, self.j] = values
        return full

    def ground(self, x, y):
        p = self.patch
        i = np.interp(y, p.depth, np.arange(len(p.depth)))
        j = np.interp(x / (19 + y), p.u, np.arange(len(p.u)))
        return at(p.z, i, j)


def facets(xyz):
    faces = ConvexHull(xyz).simplices
    a, b, c = xyz[faces].transpose(1, 0, 2)
    inside = np.sum(np.cross(b - a, c - a) * a, axis=1) < 0
    faces[inside] = faces[inside, ::-1]
    return xyz, faces


def block(rng):
    # Saw off uneven corners. Broad planar tops follow the bed, not the hill.
    edge = np.array(
        [
            [-1, -0.47],
            [-0.68, -1],
            [0.72, -1],
            [1, -0.61],
            [1, 0.63],
            [0.66, 1],
            [-0.75, 1],
            [-1, 0.58],
        ]
    )
    edge += rng.uniform(-0.11, 0.11, edge.shape)
    xyz = np.c_[np.tile(edge, (2, 1)), np.repeat([-1.0, 1.0], 8)]
    xyz += rng.uniform(-0.105, 0.105, xyz.shape)
    return facets(xyz)


def add_batch(model, shape, centers, axes, color):
    xyz, tri = shape
    points = (xyz @ axes) + centers[:, None, :]
    rgb = color[:, None, :] * (0.88 + 0.125 * xyz[None, :, 2:3])
    model.add(points, tri + len(xyz) * np.arange(len(centers))[:, None, None], rgb)


def ribs(bank, rng, model):
    # Select isolated intact stretches where the ground cuts a thin bed.
    x, y, z = bank.x, bank.y, bank.z
    levels = np.cumsum(rng.uniform(0.87, 3.7, 64)) - 61
    bed = z - dip(x, y)
    k = np.searchsorted((levels[:-1] + levels[1:]) * 0.5, bed)
    rank = (
        (np.abs(bed - levels[k]) < 0.18)
        * bank.sites
        * (bank.grade > 0.39)
        * (bank.grade < 1.13)
        * (1 - 0.84 * bank.trap)
        * rng.random(len(x))
    ).astype(F)
    candidates = np.flatnonzero(
        (rank > 0.44) & (rank == bank.take(maximum_filter(bank.field(rank), (4, 8))))
    )
    tree = cKDTree(np.c_[x[candidates], y[candidates]])
    busy = np.zeros(len(candidates), bool)
    selected = []
    for index in np.argsort(-rank[candidates]):
        if busy[index]:
            continue
        selected.append(candidates[index])
        busy[tree.query_ball_point(tree.data[index], rng.uniform(3.3, 6.6))] = True
    idx = np.array(selected)
    gx, gy = bank.gx[idx] + 0.122, bank.gy[idx] - 0.046
    norm = np.maximum(0.12, np.hypot(gx, gy))
    nx, ny = gx / norm, gy / norm
    correction = (levels[k[idx]] - bed[idx]) / norm
    cx, cy = x[idx] + nx * correction, y[idx] + ny * correction
    width = rng.uniform(1.15, 4.6, len(idx))
    height = 0.14 + 0.82 * rng.random(len(idx)) ** 1.16
    shade = rng.uniform(0.17, 0.376, len(idx))
    total = 0
    for q in range(-5, 6):
        off = (q + rng.uniform(-0.15, 0.15, len(idx))) * 1.16
        # Oriented tangent to the contact. Resample to bury each end naturally.
        u, v = cx - ny * off, cy + nx * off
        # Retreat a different distance at each fracture. Keep the same dip
        # across a run even where the eroded edges change direction.
        retreat = rng.uniform(-0.245, 0.305, len(idx))
        # Follow the curved contact instead of extending its tangent into space.
        rise = bank.ground(u, v) - dip(u, v) - levels[k[idx]]
        retreat -= 0.78 * np.clip(rise / norm, -0.92, 0.92)
        u, v = u + nx * retreat, v + ny * retreat
        h = levels[k[idx]] + dip(u, v) + height * 0.51
        a = 0.5 * height * rng.uniform(0.72, 1.15, len(idx))
        apron = np.maximum(0.17, a / np.maximum(0.42, norm))
        extent = rng.uniform(0.48, 1.07, len(idx))
        h += rng.uniform(-0.31, 0.28, len(idx)) * a
        gap = h - bank.ground(u, v)
        ok = (abs(off) < width) & (gap > -0.10) & (gap < 1.94 * a) & (rng.random(len(idx)) < 0.87)
        if not ok.any():
            continue
        c = np.column_stack([u, v, h - a])
        angle = np.arctan2(ny, nx) + rng.uniform(-0.30, 0.30, len(idx))
        dx, dy = np.cos(angle), np.sin(angle)
        along = np.column_stack([-dy, dx, 0.122 * dy + 0.046 * dx]) * extent[:, None]
        across = np.column_stack([-dx, -dy, 0.122 * dx - 0.046 * dy]) * (apron * 1.51)[:, None]
        up = np.column_stack([0.12 * a * nx, 0.12 * a * ny, a])
        rgb = (shade * rng.uniform(0.86, 1.14, len(idx)))[:, None] * [1, 0.784, 0.571]
        shape = block(rng) if q % 2 else limestone(rng)
        add_batch(model, shape, c[ok], np.stack([along, across, up], 1)[ok], rgb[ok])
        # Local fans of splinters soften the boundary between a shelf and the slope.
        for _ in range(7):
            ids = np.flatnonzero(ok)
            n = len(ids)
            reach = rng.uniform(0.16, 1.52, n) + apron[ids]
            side = rng.normal(0, 0.59, n)
            sx = u[ids] - nx[ids] * reach - ny[ids] * side
            sy = v[ids] - ny[ids] * reach + nx[ids] * side
            r = 0.055 + 0.29 * rng.random(n) ** 2.6
            site = np.column_stack([sx, sy, bank.ground(sx, sy) + r * 0.07])
            spin = rng.uniform(0, 2 * np.pi, n)
            da, db = np.cos(spin), np.sin(spin)
            axis1 = np.column_stack([da, db, rng.uniform(-0.61, 0.61, n)]) * r[:, None]
            axis2 = np.column_stack([-db, da, rng.uniform(-0.52, 0.52, n)]) * 0.65 * r[:, None]
            axis3 = np.column_stack([0 * r, 0 * r, r * rng.uniform(0.3, 0.71, n)])
            add_batch(
                model,
                limestone(rng),
                site,
                np.stack([axis1, axis2, axis3], 1),
                rgb[ids] * rng.uniform(0.48, 1.68, (n, 1)),
            )
        total += ok.sum()
    print(f"Short beds: {len(idx)} sites, {total} slabs")


def gravel(bank, rng, model):
    # Gravel continues between the coarse talus patches. Weight in world area.
    mix = np.clip(0.08 + 0.52 * bank.trap + 0.39 * bank.fan + 0.47 * bank.foot, 0, 1)
    for low, high, rate in [
        (0.018, 0.049, 23.0),
        (0.045, 0.103, 4.5),
        (0.103, 0.16, 1.03),
        (0.16, 0.315, 0.18),
        (0.39, 0.76, 0.008),
    ]:
        density = (
            (0.14 + 0.86 * mix**1.5) if high < 0.17 else (0.045 + bank.foot * 2.6 + 0.25 * mix**2)
        )
        w = density * bank.area * bank.sites * (bank.grade < 1.2)
        if high < 0.11:
            w *= 1 - ramp(158, 322, bank.y) * 0.91
        count = int(rate * w.sum())
        print(f"Angular clasts {2 * low:.3f}–{2 * high:.3f} m: {count}")
        ids = rng.choice(len(w), count, p=w / w.sum())
        for sel in np.array_split(ids, 64):
            n = len(sel)
            a = rng.uniform(low, high, n)
            b = a * rng.uniform(0.42, 0.96, n)
            c = a * rng.uniform(0.26, 0.76, n)
            y = bank.y[sel]
            x = bank.x[sel] + (19 + y) * rng.uniform(-0.5, 0.5, n) / 750
            y = y + (19 + y) * rng.uniform(-0.5, 0.5, n) / 400
            center = np.column_stack([x, y, bank.ground(x, y) + c * rng.uniform(-0.12, 0.53, n)])
            angle = rng.uniform(0, 2 * np.pi, n)
            u, v = np.cos(angle), np.sin(angle)
            axis1 = np.column_stack([u, v, rng.normal(0, 0.28, n)]) * a[:, None]
            axis2 = np.column_stack([-v, u, rng.normal(0, 0.24, n)]) * b[:, None]
            for axis in [axis1, axis2]:
                axis[:, 2] += 0.71 * (axis[:, 0] * bank.gx[sel] + axis[:, 1] * bank.gy[sel])
            up = np.column_stack([c * 0, c * 0, c])
            # Pale chips mixed with iron-stained surfaces and occasional dark chert.
            tone = rng.uniform(0.14, 0.61, n)
            tone[rng.random(n) < 0.184] *= 0.27
            stain = rng.uniform(-0.069, 0.066, n)
            color = tone[:, None] * np.column_stack(
                [np.ones(n), 0.79 + stain, 0.592 + 1.44 * stain]
            )
            if high < 0.11:
                shape = facets(
                    np.vstack([np.eye(3), -np.eye(3)]) + rng.uniform(-0.39, 0.39, (6, 3))
                )
            else:
                shape = limestone(rng)
            add_batch(model, shape, center, np.stack([axis1, axis2, up], 1), color)
    return mix


def make_bank(source, output):
    output.mkdir(parents=True, exist_ok=True)
    bank = Bank(source)
    model = Parts()
    ribs(bank, np.random.default_rng(333), model)
    mix = gravel(bank, np.random.default_rng(987), model)
    model.save(output / "bank.npz")
    np.savez(output / "soil.npz", cover=bank.field(bank.cover), gravel=bank.field(mix))


if __name__ == "__main__":
    make_bank(*map(Path, sys.argv[1:]))
