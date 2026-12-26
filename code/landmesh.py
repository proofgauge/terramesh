"""Screen-weighted sampling on the original expanding survey grid."""

from itertools import pairwise

import numpy as np
from land import F, at
from pack import rgba, y_up
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.spatial import Delaunay


def maps(folder, d, m, wall):
    folder.mkdir(parents=True, exist_ok=True)
    base = d["color"].copy()
    rock = np.maximum(d["rock"], wall)
    weight = m["cover"] * (1 - wall)
    mix = m["gravel"]
    rng = np.random.default_rng(319)
    loam = np.array([0.514, 0.368, 0.216], F)
    scree = np.array([0.185, 0.134, 0.091], F)
    grain = rng.normal(0, 1, rock.shape).astype(F)
    soil = (loam + mix[:, :, None] * (scree - loam)) * (1 + 0.26 * grain[:, :, None])
    base += (soil - base) * weight[:, :, None]
    base += (np.array([0.34, 0.264, 0.191], F) - base) * wall[:, :, None]
    k = np.clip(base, 0, 1)
    srgb = np.where(k < 0.0031308, 12.92 * k, 1.055 * k ** (1 / 2.4) - 0.055)
    Image.fromarray(rgba(srgb[::-1])).save(folder / "albedo.png")
    Image.fromarray(rgba((rock * (1 - weight))[::-1])).save(folder / "rock-mask.png")
    # Tangent-space +Y points up the image, toward the far end of the valley.
    z = d["z"]
    step = (19 + d["y"]) / 750
    fine = (z - gaussian_filter(z, (1.2, 2.2))) / step
    detail = 0.47 * fine + (0.052 + 0.11 * rock + 0.26 * weight) * grain
    v, u = np.gradient(detail)
    n = np.stack([-u, -v * 0.53, np.ones_like(v)], 2)
    n /= np.linalg.norm(n, axis=2, keepdims=True)
    Image.fromarray(rgba(0.5 + 0.5 * n[::-1])).save(folder / "normal.png")
    Image.fromarray(rgba(0.5 + 0.27 * detail[::-1])).save(folder / "height.png")


def selection(x, y):
    i, j = np.indices(x.shape, dtype=np.int32)
    a = np.abs(x)
    in_frame = (a < 0.692 * y + 2.7) & (y > 1.2)
    near = (y < 14) & (a < 0.71 * y + 2.25) & (y > 2.0)
    mid = (y > 462) & (y < 924) & (a < 0.286 * y)
    step = np.where(in_frame, 3, 8)
    step[(y < 182) & in_frame] = 2
    step[(y > 950) & (y < 1340) & (a < 0.363 * y)] = 2
    step[mid] = 2
    step[mid & (abs(y - 660) < 135) & (a < 0.231 * y) | near] = 1
    step[(i == 475) | (i == 1405)] = 1
    return (
        ((i % step == 0) & (j % step == 0))
        | ((i % 4 == 0) & ((j == 0) | (j == x.shape[1] - 1)))
        | ((j % 4 == 0) & ((i == 0) | (i == x.shape[0] - 1)))
    )


def sample_grid(d, m, c):
    x, y, z = (d[k] for k in "xyz")
    # Add actual carved points (including overhangs) in grid coordinates.
    # Together with regular samples they form one triangulation, with no
    # T-junctions or separate floating shelves.
    mask = selection(x, y)
    rows, cols = c["row"], c["col"]
    border = (rows % 1 == 0) & (cols % 1 == 0)
    wall = np.zeros_like(x)
    wall.ravel()[c["ids"][border]] = c["Wall"][border]
    mask[wall > 0] = False
    # The tall faces are close to vertical. Uniform XY decimation can
    # remove an entire contact at once. Keep *every* original row on
    # the two main scarps and retain the complete central break.
    a, b, h = c["pos"].T
    h = h - 1.7
    depth = 0.9962 * b - 0.0872 * h
    px = 640 + 995.5 * a / depth
    py = 360 - 995.5 * (0.9962 * h + 0.0872 * b) / depth
    u, v = (rows * 12).round().astype("i"), (cols * 6).round().astype("i")
    steep = c["Wall"] > 0.39
    inc = (u % 12 == 0) & (v % 6 == 0)
    inc |= (px > -10) & (px < 1290) & steep & (u % 3 == 0) & (v % 3 == 0)
    crown = (px >= 978) & (px <= 1187) & (py >= 169) & (py <= 248) & (b <= 241)
    west = (px > 183) & (px < 388) & (py > 216) & (py < 267) & (b < 407)
    inc |= (crown | west) & steep & (v % 2 == 0)
    core = (px >= 988) & (px <= 1153) & (py >= 174) & (py <= 243) & (b <= 219)
    inc |= core & (c["Wall"] > 0.76)
    inc &= c["Wall"] > 0
    i, j = np.nonzero(mask)
    grid = np.c_[np.r_[j, cols[inc]], np.r_[i, rows[inc]]].astype(F)
    pos = np.r_[np.c_[x[mask], y[mask], z[mask]], c["pos"][inc]]
    tint = np.r_[d["color"][mask], c["color"][inc]]
    material = np.stack(
        [at(k, grid[:, 1], grid[:, 0]) for k in (d["rock"], m["cover"], m["gravel"])]
        + [np.r_[np.zeros(len(i), F), c["Wall"][inc]]],
        1,
    )
    # Use the original orientation in glTF's top-left UV convention.
    uv = (grid + 0.5) / [x.shape[1], x.shape[0]]
    uv[:, 1] = 1 - uv[:, 1]
    print("Ground", len(i), "refinement", inc.sum(), flush=True)
    return grid, pos, tint, material, uv, wall


def normals(p, t):
    a, b, c = p[t].transpose(1, 0, 2)
    cross = np.cross(b - a, c - a)
    area = np.linalg.norm(cross, axis=1)
    assert np.min(area) > 0
    # Weight by angle approximation instead of area squared, to avoid
    # coarse neighbouring faces controlling a sharp, finely cut edge.
    cross = cross / area[:, None]
    n = np.zeros_like(p)
    for k in t.T:
        np.add.at(n, k, cross)
    return n / np.linalg.norm(n, axis=1, keepdims=True)


def terrain(glb, samples):
    grid, pos, tint, material, uv, _ = samples
    # Narrower strips keep all indices under the 16-bit limit. Boundary
    # rows share coordinates and are assigned common vertex normals.
    vals = grid[:, 1]
    all_faces = []
    limits = [0, 475, 1405, 2601]
    for lo, hi in pairwise(limits):
        ids = np.flatnonzero((vals >= lo) & (vals <= hi))
        g = grid[ids].astype(float)
        g[:, 1] *= 1.86
        tri = Delaunay(g)
        assert len(tri.coplanar) == 0
        f = ids[tri.simplices]
        all_faces.append(f)
        del tri
    norm = normals(pos, np.vstack(all_faces))
    assert np.isfinite(norm).all()
    # Accumulate the local UV derivatives, then Gram-Schmidt the tangent.
    tangent = np.zeros_like(pos)
    for t in all_faces:
        a, b, c = t.T
        first = pos[b] - pos[a]
        second = pos[c] - pos[a]
        u, v = (uv[b] - uv[a]).T
        U, V = (uv[c] - uv[a]).T
        det = u * V - U * v
        assert (det < 0).all()
        axis = (first * V[:, None] - second * v[:, None]) / det[:, None]
        axis /= np.linalg.norm(axis, axis=1, keepdims=True)
        for idx in t.T:
            np.add.at(tangent, idx, axis)
    tangent -= np.sum(tangent * norm, axis=1, keepdims=True) * norm
    tangent /= np.linalg.norm(tangent, axis=1, keepdims=True)
    t4 = np.c_[y_up(tangent), -np.ones(len(tangent))]
    packed = np.rint(t4 * 127).astype("i1")
    for name, tri in zip(
        ("01 Foreground", "02 Near hills", "03 Distant hills"), all_faces, strict=True
    ):
        parent = glb.group(name)
        tri = tri[np.argsort(vals[tri].mean(1))]
        for k, faces in enumerate(np.array_split(tri, int(np.ceil(len(tri) / 108000)))):
            ids, t = np.unique(faces, return_inverse=True)
            assert len(ids) < 65535
            fields = {
                "TANGENT": glb.acc(packed[ids]),
                "TEXCOORD_0": glb.acc(np.rint(uv[ids] * 65535).astype("<u2")),
                "_ALBEDO": glb.acc(rgba(np.c_[tint[ids], np.ones(len(ids))])),
                "_SURFACE": glb.acc(rgba(material[ids])),
            }
            glb.mesh(
                parent,
                f"{name} {k + 1:02d}",
                pos[ids],
                t.reshape(-1, 3),
                normal=norm[ids],
                attrs=fields,
                mat=0,
            )
