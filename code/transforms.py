"""Mesh transforms shared by Blender, the generator, and glTF."""

import numpy as np


def rotate(q):
    x, y, z, w = q.T
    return np.stack(
        [
            np.stack(
                [1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)], 1
            ),
            np.stack(
                [2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)], 1
            ),
            np.stack(
                [2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)], 1
            ),
        ],
        axis=1,
    )


def groups(path):
    with np.load(path) as d:
        for name in d.files:
            if name.endswith("_v"):
                yield tuple(d[name[:-1] + k] for k in "vfcpqs")


def combine(groups):
    pts, idx, rgb = [], [], []
    offset = 0
    for v, f, c, p, q, s in groups:
        n = len(p)
        arr = (v[None] * s[:, None]) @ rotate(q) + p[:, None]
        pts.append(arr.reshape(-1, 3))
        idx.append(
            (offset + f + len(v) * np.arange(n, dtype=np.int32)[:, None, None]).reshape(
                -1, 3
            )
        )
        rgb.append(np.tile(c, (n, 1)))
        offset += len(v) * n
    return tuple(np.concatenate(a) for a in (pts, idx, rgb))
