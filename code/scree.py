"""Detached, angular talus. Store rigid transforms, not one mesh per stone."""

import sys
from pathlib import Path

import numpy as np
from bank import Bank, facets
from land import F, ramp
from scipy.spatial.transform import Rotation
from study2 import limestone


def scatter(source, output):
    b = Bank(source)
    rng = np.random.default_rng(75)
    mix = np.clip(0.19 + 0.51 * b.trap + 0.39 * b.fan + 0.31 * b.foot, 0, 1)
    # Keep the original cover field in the narrow transition into the scarp.
    foot = np.clip(0.08 + 0.52 * b.trap + 0.39 * b.fan + 0.47 * b.foot, 0, 1)
    np.savez(
        output / "soil.npz",
        cover=b.field(b.cover),
        gravel=b.field(mix),
        scarp=b.field(foot),
    )
    weight = b.area * b.sites * (b.grade < 1.16)
    pool = {}
    # Real gravel clusters include tiny satellite chips sharing a small
    # nearly planar patch. Individual blocks have independent orientations.
    for group, (count, r0, r1, templates, cluster) in enumerate(
        [
            (17700, 0.035, 0.092, 25, 15),
            (13800, 0.074, 0.174, 19, 1),
            (3250, 0.165, 0.35, 27, 1),
            (716, 0.34, 0.71, 24, 1),
            (81, 0.72, 1.24, 18, 1),
        ]
    ):
        w = weight * (0.074 + mix**2.4 + (0.14 if group < 2 else 1.38) * b.foot)
        if group <= 1:
            w *= 1 - 0.94 * ramp(140, 311, b.y)
        if group >= 3:
            w *= ramp(0.0, 0.05, b.foot) + 0.12
        ids = rng.choice(len(w), count, p=w / w.sum())
        for idx, sel in enumerate(np.array_split(ids, templates)):
            n = len(sel)
            radius = r0 + (r1 - r0) * rng.random(n) ** 1.61
            y = b.y[sel]
            x = b.x[sel] + rng.uniform(-0.5, 0.5, n) * (19 + y) / 750
            y = y + rng.uniform(-0.5, 0.5, n) * (19 + y) / 400
            # Estimate a supporting plane at the actual radius, not the
            # normal of a sub-millimetre facet.
            r = radius * (2.35 if cluster > 1 else 0.74)
            gx = (b.ground(x + r, y) - b.ground(x - r, y)) / (2 * r)
            gy = (b.ground(x, y + r) - b.ground(x, y - r)) / (2 * r)
            spin = rng.uniform(-np.pi, np.pi, n)
            across = np.c_[
                np.cos(spin), np.sin(spin), gx * np.cos(spin) + gy * np.sin(spin)
            ]
            across /= np.linalg.norm(across, axis=1, keepdims=True)
            up = np.c_[-gx, -gy, np.ones(n)]
            up /= np.linalg.norm(up, axis=1, keepdims=True)
            axes = np.stack([across, np.cross(up, across), up], 2)
            cant = 0.05 if cluster > 1 else 0.26
            att = Rotation.from_matrix(axes) * Rotation.from_rotvec(
                rng.normal(0, cant, (n, 3))
            )
            scale = (
                radius[:, None]
                * np.c_[
                    np.ones(n), rng.uniform(0.63, 1.16, n), rng.uniform(0.44, 0.93, n)
                ]
            )
            if cluster == 1:
                verts, faces = limestone(rng)
                gradient = rng.uniform(0.18, 0.56) * (0.86 + 0.19 * verts[:, 2:3])
            else:
                bits, indices, shades = [], [], []
                for j in range(cluster):
                    v, t = facets(
                        np.r_[np.eye(3), -np.eye(3)] + rng.uniform(-0.44, 0.44, (6, 3))
                    )
                    a = rng.uniform(0.27, 1.02)
                    bits.append(v * a + [*rng.normal(0, 3.21, 2), 0.39 * a])
                    indices.append(t + j * 6)
                    shades.append((0.87 + 0.12 * v[:, 2:3]) * rng.uniform(0.065, 0.58))
                verts, faces, gradient = map(np.concatenate, (bits, indices, shades))
            color = gradient * [1, 0.77, 0.546]
            pos = np.c_[x, y, b.ground(x, y)]
            # Seat the low corners in the soil and leave light visible under
            # overhanging edges. The resting height is set by the local slope.
            if cluster == 1:
                v = (verts[None, :, :] * scale[:, None, :]) @ att.as_matrix().transpose(
                    0, 2, 1
                )
                delta = (
                    b.ground(x[:, None] + v[:, :, 0], y[:, None] + v[:, :, 1])
                    - v[:, :, 2]
                )
                pos[:, 2] = delta.max(1) - scale[:, 2] * rng.uniform(0.17, 0.65, n)
            key = f"{group}_{idx}_"
            for field, val in zip(
                ["v", "f", "c", "p", "q", "s"],
                [verts, faces, color, pos, att.as_quat(), scale],
                strict=True,
            ):
                pool[key + field] = np.asarray(val, np.int32 if field == "f" else F)
    np.savez(output / "scree.npz", **pool)


if __name__ == "__main__":
    scatter(*map(Path, sys.argv[1:]))
