"""Jointed chalk blocks, talus, gravel and a few dry clumps; no imported assets."""

import sys
from pathlib import Path

import numpy as np
from land import F, at, noise, ramp
from scipy.ndimage import distance_transform_edt
from scipy.spatial import ConvexHull


class Patch:
    def __init__(self, path):
        with np.load(path / "ground.npz") as src:
            self.u = src["x"][201] / 19
            self.depth = src["y"][:, 0]
            self.z = src["z"]
            self.grade = src["grade"]
            self.bare = src["bare"]
            self.bed = src["bed"]
            self.channels = src["channels"]
        # Distance to a source scarp above the receiver, in local grid cells.
        dist, loc = distance_transform_edt(self.grade < 1.10, return_indices=True)
        drop = self.z[tuple(loc)] - self.z
        self.fall = (np.exp(-dist / 11) * ramp(-0.2, 0.5, drop)).astype(F)

    def sample(self, x, y):
        i = np.interp(y, self.depth, np.arange(len(self.depth)))
        j = np.interp(x / (19 + y), self.u, np.arange(len(self.u)))
        return [
            at(f, i, j)
            for f in (self.z, self.grade, self.bare, self.bed, self.channels, self.fall)
        ]


class Parts:
    def __init__(self):
        self.vertices = []
        self.faces = []
        self.tint = []
        self.n = 0

    def add(self, points, indices, color):
        self.vertices.append(points.astype(F).reshape(-1, 3))
        self.faces.append(indices.astype(np.int32).reshape(-1, 3) + self.n)
        self.tint.append(np.broadcast_to(color, points.shape).reshape(-1, 3).astype(F))
        self.n += self.vertices[-1].shape[0]

    def save(self, file):
        verts = np.concatenate(self.vertices)
        faces = np.concatenate(self.faces)
        rgb = np.concatenate(self.tint)
        assert (
            np.isfinite(verts).all() and faces.min() == 0 and faces.max() < len(verts)
        )
        assert verts.shape == rgb.shape
        np.savez(file, vertices=verts, faces=faces, color=rgb.clip(0, 1))
        print(file.name, len(verts), "points,", len(faces), "faces", flush=True)


def directions(level):
    phi = (np.sqrt(5.0) + 1) / 2
    unit = np.array([(0, a, b * phi) for a in [-1, 1] for b in [1, -1]])
    unit = np.concatenate([np.roll(unit, k, 1) for k in range(3)])
    unit /= np.linalg.norm(unit, axis=1, keepdims=True)
    for _ in range(level):
        tris = ConvexHull(unit).simplices
        edges = np.unique(
            np.sort(np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), 1),
            axis=0,
        )
        unit = np.vstack([unit, unit[edges].mean(1)])
        unit /= np.linalg.norm(unit, axis=1, keepdims=True)
    faces = ConvexHull(unit).simplices
    a, b, c = unit[faces].transpose(1, 0, 2)
    inside = np.sum(np.cross(b - a, c - a) * a, axis=1) < 0
    faces[inside] = faces[inside, ::-1]
    return unit, faces


def fracture(rng, rays, level):
    # Intersections of slightly skewed joint planes. Truncate the corners,
    # then chip the silhouette and erode narrow seams along bedding.
    ax = np.concatenate([np.eye(3), -np.eye(3)])
    joint = ax + rng.normal(0, [0.16, 0.16, 0.24], ax.shape)
    joint[[2, 5]] = ax[[2, 5]] + rng.normal(0, 0.085, (2, 3))
    normal = rng.normal(size=(23, 3))
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    planes = np.vstack([joint, normal / rng.uniform(0.94, 1.49, (len(normal), 1))])
    rays = rays + rng.normal(size=rays.shape) * 0.10 / 2**level
    xyz = rays / np.max(rays @ planes.T, axis=1, keepdims=True)
    if level > 1:
        phase = xyz[:, 2] + rng.normal() * 0.12 * xyz[:, 0] + rng.uniform(-0.72, 0.72)
        notch = np.maximum(0, 1 - np.abs(phase) * 7)
        xyz[:, :2] *= 1 - notch[:, None] * rng.uniform(0.035, 0.135)
        for frequency, amount in [(3, 0.055), (10, 0.023), (21, 0.018)]:
            xyz += (
                np.sin(xyz @ rng.normal(size=(3, 3)) * frequency + rng.uniform(0, 6, 3))
                * amount
            )
    return xyz


def stones(patch, path, rng, relocate=None):
    # Centre, two horizontal radii, height radius, angle, burial offset.
    # A broken, dipping bank enters the frame on the left.
    ledges = np.array(
        [
            [-3.5, 5.0, 1.15, 0.86, 0.40, 0.25, 0.09],
            [-2.48, 5.03, 0.87, 0.59, 0.27, 0.15, 0.04],
            [-2.56, 5.14, 0.82, 0.61, 0.16, 0.23, 0.39],
            [-2.05, 4.35, 0.54, 0.34, 0.17, -0.33, 0.02],
            [-1.41, 4.57, 0.29, 0.35, 0.13, 0.04, 0.05],
            [-3.86, 6.79, 1.16, 0.96, 0.30, -0.3, 0.07],
            [-4.12, 6.95, 0.94, 0.68, 0.19, -0.25, 0.45],
            [-3.24, 7.3, 0.59, 0.52, 0.22, -0.34, 0.09],
            [-2.47, 7.4, 0.49, 0.50, 0.18, -0.46, 0.04],
            [-2.18, 8.1, 0.39, 0.53, 0.18, -0.31, 0.00],
            [-4.78, 9, 1.07, 0.67, 0.32, 0.06, 0.03],
            [-4.20, 9.5, 0.62, 0.4, 0.24, 0.02, 0.13],
            [-0.99, 7.0, 0.37, 0.32, 0.12, 0.18, 0.02],
            [3.33, 5.96, 0.75, 0.71, 0.35, -0.43, 0.12],
            [3.61, 6.17, 0.67, 0.65, 0.17, -0.25, 0.51],
            [2.71, 5.55, 0.31, 0.5, 0.18, -0.41, 0.06],
            [4.4, 7.8, 0.89, 0.40, 0.23, 0.08, 0.12],
            [3.75, 7.31, 0.61, 0.46, 0.2, 0.0, 0.05],
            [3.65, 9.07, 0.56, 0.48, 0.19, 0.3, 0.09],
        ]
    )
    groups = [ledges]
    # A log-depth distribution gives the closest metre the smallest grains.
    for amount, low, high, rmin, rmax in [
        (1700, 3.5, 16, 0.09, 0.28),
        (6800, 3.2, 16, 0.026, 0.10),
        (26100, 3.0, 15, 0.004, 0.029),
        (63000, 40, 690, 0.55, 1.85),
        (130000, 30, 600, 0.18, 0.63),
        (169000, 20, 440, 0.06, 0.23),
    ]:
        y = np.exp(rng.uniform(np.log(low), np.log(high), amount))
        x = y * rng.uniform(-0.7, 0.7, amount)
        z, grade, bare, bed, _, source = patch.sample(x, y)
        a = np.exp(rng.uniform(np.log(rmin), np.log(rmax), amount))
        if low < 10:
            clustered = noise(x, y, 0.58, 56) + 0.52 * noise(x, y, 0.18, 57)
            keep = (0.45 + 0.26 * clustered) * bare * ramp(2.7, 5.1, y)
            if rmin > 0.08:
                keep *= 0.40
            if rmin < 0.01:
                keep += 0.17
        else:
            keep = (0.015 + 0.88 * source + 0.049 * (1 - ramp(0, 6, bed))) * ramp(
                0, 0.42, grade + 0.18
            )
            keep *= ramp(0.6, 1.25, a * 1000 / y)
        ok = (rng.random(amount) < keep) & (grade < 1.27) & (z > -y * 0.52)
        x, y, a = x[ok], y[ok], a[ok]
        b = a * rng.uniform(0.48, 1.17, len(x))
        c = a * rng.uniform(0.22, 0.79, len(x))
        rot = rng.uniform(0, np.pi * 2, len(x))
        groups.append(
            np.column_stack([x, y, a, b, c, rot, c * rng.uniform(-0.32, 0.56, len(x))])
        )
        print(f"radius {rmin}–{rmax} m: {len(x)}", flush=True)
    rocks = np.vstack(groups)
    z, grade, *_ = patch.sample(*rocks[:, :2].T)
    level = np.digitize(1000 * rocks[:, 2] / rocks[:, 1], [4.5, 12, 34, 78])
    library = {}
    for detail in range(5):
        model = Parts()
        rays, tri = directions(detail)
        ids = np.flatnonzero(level == detail)
        rng.shuffle(ids)
        for part, ix in enumerate(np.array_split(ids, min(85, len(ids)))):
            xyz = fracture(rng, rays, detail)
            x, y, a, b, c, angle, offset = rocks[ix].T
            da, db = np.cos(angle), np.sin(angle)
            skew = rng.normal(0, 0.17, (len(ix), 2))
            skew[ix < len(ledges)] *= 0.2
            local = xyz * np.column_stack([a, b, c])[:, None, :]
            local[:, :, 2] += (local[:, :, :2] * skew[:, None, :]).sum(axis=2)
            local[:, :, 0], local[:, :, 1] = (
                local[:, :, 0] * da[:, None] - local[:, :, 1] * db[:, None],
                local[:, :, 0] * db[:, None] + local[:, :, 1] * da[:, None],
            )
            local += np.column_stack([x, y, z[ix] + offset])[:, None, :]
            # Patina and a lighter fresh break above a darker, buried base.
            tone = rng.uniform(0.22, 0.58, (len(ix), 1))
            tone[ix < len(ledges)] = rng.uniform(
                0.335, 0.46, (np.sum(ix < len(ledges)), 1)
            )
            tone[rng.random(len(ix)) < 0.053] *= 0.36
            ochre = rng.uniform(-0.068, 0.069, tone.shape)
            col = tone * np.column_stack(
                [np.ones_like(tone), 0.782 + ochre, 0.575 + 1.42 * ochre]
            )
            swatch = col
            col = col[:, None, :] * (0.89 + 0.16 * xyz[None, :, 2:3])
            col *= rng.uniform(0.925, 1.075, (1, len(xyz), 1))
            # Preserve the original seeded shapes and colours even when replacing
            # a subset of the stones. Filtering earlier changes all subsequent draws.
            if relocate is not None:
                local, col, keep, adjust = relocate(local, col, x, y)
                if keep.any() and detail < 3:
                    center = np.c_[x, y, z[ix] + offset + adjust][keep]
                    q = np.c_[0 * x, 0 * x, np.sin(angle / 2), np.cos(angle / 2)][keep]
                    size = np.c_[a, b, c][keep]
                    tone = swatch[keep]
                    tint = col[0] / tone[0] * tone.mean(0)
                    factors = tone / tone.mean(0)
                    for key, arr in zip(
                        "vfcpqsht",
                        (xyz, tri, tint, center, q, size, skew[keep], factors),
                        strict=True,
                    ):
                        library[f"{detail}_{part}_{key}"] = arr.astype(
                            np.int32 if key == "f" else F
                        )
            model.add(
                local, tri + len(rays) * np.arange(len(local))[:, None, None], col
            )
        model.save(path / f"chips{detail}.npz")
    if library:
        np.savez(path / "shared.npz", **library)


def brush(patch, path, rng):
    plants = Parts()

    # Small wind-bent blades in straw/olive with dark woody centres.
    def tuft(x, y, height, count):
        z = patch.sample(x, y)[0] - 0.08 * height
        n = len(x)
        col = np.array(
            [
                [0.33, 0.23, 0.089],
                [0.22, 0.177, 0.078],
                [0.38, 0.268, 0.114],
                [0.174, 0.155, 0.085],
                [0.49, 0.348, 0.139],
            ]
        )[rng.integers(5, size=n)]
        size = (n, count)
        a = rng.uniform(0, 2 * np.pi, size)
        axis = np.stack([np.cos(a), np.sin(a), np.zeros(size)], 2)
        lateral = np.stack([-np.sin(a), np.cos(a), np.zeros(size)], 2)
        length = rng.uniform(0.42, 1.2, size) * height[:, None]
        reach = rng.uniform(0.06, 1.18, size)[..., None]
        root = np.column_stack([x, y, z])[:, None, :] + axis * (
            0.18 * length[..., None]
        )
        v = length[..., None]
        stem = axis * reach
        shoulder = root + (stem * 0.30 + [0.035, 0, 0.47]) * v
        tip = root + (stem + [0.15, 0, 1] - reach**2 * [0, 0, 0.52]) * v
        width = lateral * v * (0.012 if count > 30 else 0.079)
        pts = np.stack(
            [root - width, root + width, shoulder - width, shoulder + width, tip], 2
        )
        tr = (
            np.array([[0, 1, 2], [2, 1, 3], [2, 3, 4]])
            + 5 * np.arange(n * count)[:, None, None]
        )
        colors = col[:, None, None, :] * rng.uniform(0.42, 1.47, (n, count, 1, 1))
        plants.add(pts, tr, colors * np.array([0.25, 0.25, 0.78, 0.78, 1.33])[:, None])

    x = np.array([-1.79, -2.2, -3.22, -3.94, -0.72, 2.71, 3.24, 4.21, 4.5, 0.87])
    y = np.array([5.04, 6.69, 8.43, 8.29, 8.7, 6.56, 6.92, 8.18, 10.77, 9.78])
    for _ in range(6):
        tuft(
            x + rng.normal(0, 0.12, len(y)),
            y + rng.normal(0, 0.12, len(y)),
            rng.uniform(0.09, 0.30, len(y)),
            94,
        )
    for lo, hi, count, blades in [(3, 15, 380, 50), (38, 680, 32000, 14)]:
        y = rng.uniform(lo, hi, count)
        x = y * rng.uniform(-0.7, 0.7, count)
        _, grade, bare, bed, runoff, _ = patch.sample(x, y)
        density = (
            0.025 + 0.41 * ramp(0.48, 1.8, runoff) + 0.7 * np.exp(-np.abs(bed) / 6)
        )
        if lo < 10:
            density = 0.22 * bare
        keep = (grade < 0.77) & (rng.random(count) < density)
        h = (
            rng.uniform(0.055, 0.19, count)
            if lo < 10
            else rng.uniform(0.21, 0.81, count)
        )
        tuft(x[keep], y[keep], h[keep], blades)
    plants.save(path / "brush.npz")


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    terrain = Patch(directory)
    stones(terrain, directory, np.random.default_rng(56))
    brush(terrain, directory, np.random.default_rng(25))
