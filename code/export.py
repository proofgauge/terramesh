"""Portable metre-scale release. Full-resolution texture masters are kept alongside the GLB."""

import sys
from pathlib import Path

import numpy as np
from landmesh import maps, normals, sample_grid, terrain
from pack import GLB
from transforms import groups


def add_mesh(glb, parent, name, path, smooth, mat=1):
    with np.load(path) as f:
        v, t, col = f["vertices"], f["faces"], f["color"]
    for i, faces in enumerate(np.array_split(t, max(1, int(np.ceil(len(v) / 57000))))):
        ids, tri = np.unique(faces, return_inverse=True)
        pts = v[ids]
        tri = tri.reshape(-1, 3)
        n = normals(pts, tri) if smooth else None
        glb.mesh(parent, f"{name} {i + 1}", pts, tri, col[ids], n, mat=mat)


def rocks(glb, base, detail, face):
    ridge = glb.group("04 Rocks and gravel")
    for n in (3, 4):
        add_mesh(glb, ridge, "Ledge " + str(n), base / f"chips{n}.npz", True)
    print("ledges", len(glb.data))
    count = 0
    with np.load(base / "shared.npz") as f:
        for k in f.files:
            if k.endswith("_v"):
                group = k[:-1]
                v, t, c, p, q, s, h, b = (f[group + a] for a in "vfcpqsht")
                # Keep shear and colour variation for Cycles. Any conforming
                # instancing reader can still use scale, position and rotation.
                normal = normals(v, t) if k.startswith("2_") else None
                glb.mesh(
                    ridge,
                    "Flint " + group,
                    v,
                    t,
                    c,
                    normal,
                    instance=(p, q, s, {"_SHEAR": h, "_TINT": b}),
                )
                count += len(p)
    print("chips", len(glb.data))
    for i, (v, t, c, p, q, s) in enumerate(groups(detail / "scree.npz")):
        glb.mesh(ridge, f"Talus {i}", v, t, c, instance=(p, q, s))
        count += len(p)
    print("scree", len(glb.data), count, "instances")
    add_mesh(glb, ridge, "Rockfall", face / "fallen.npz", False)
    print("rockfall", len(glb.data))
    straw = glb.group("05 Dry grass")
    add_mesh(glb, straw, "Tufts", base / "brush.npz", False, 2)
    print("grass", len(glb.data))


def build(base, detail, face, out):
    out.mkdir(parents=True, exist_ok=True)
    d, m, c = (
        dict(np.load(p))
        for p in (detail / "ground.npz", detail / "soil.npz", face / "cliffs.npz")
    )
    sample = sample_grid(d, m, c)
    maps(out / "maps", d, m, sample[-1])
    glb = GLB(out / "maps")
    print("Embedded images", len(glb.data))
    terrain(glb, sample)
    print("Terrain", len(glb.data))
    rocks(glb, base, detail, face)
    glb.write(out / "Judea.glb")


if __name__ == "__main__":
    build(*map(Path, sys.argv[1:]))
