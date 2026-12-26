"""Fast batched Blender loader specifically for Judea.glb (local coordinates in metres)."""

import json
import struct

import numpy as np
from transforms import rotate


def xyz(a):
    return a[:, [0, 2, 1]] * np.array([1, -1, 1], np.float32)


class Model:
    def __init__(self, path):
        blob = path.read_bytes()
        sig, version, size, n, typ = struct.unpack_from("<4s4I", blob)
        assert (sig, version, size, typ) == (b"glTF", 2, len(blob), 0x4E4F534A)
        self.d = json.loads(blob[20 : 20 + n])
        self.buf = memoryview(blob)[28 + n :]
        assert len(self.buf) == self.d["buffers"][0]["byteLength"]

    def array(self, i):
        a = self.d["accessors"][i]
        v = self.d["bufferViews"][a["bufferView"]]
        dt = np.dtype(
            {5120: "i1", 5121: "u1", 5123: "<u2", 5125: "<u4", 5126: "<f4"}[
                a["componentType"]
            ]
        )
        size = {"VEC2": 2, "VEC3": 3, "VEC4": 4, "SCALAR": 1}[a["type"]]
        k = dt.itemsize
        x = np.ndarray(
            (a["count"], size),
            dt,
            self.buf,
            offset=v["byteOffset"],
            strides=(v.get("byteStride", size * k), k),
        )
        if a.get("normalized"):
            return np.maximum(-1, x.astype(np.float32) / np.iinfo(dt).max)
        return x

    def pieces(self):
        for node in self.d["nodes"]:
            if "mesh" not in node:
                continue
            mesh = self.d["meshes"][node["mesh"]]
            prim = mesh["primitives"][0]
            attr = {k: self.array(a) for k, a in prim["attributes"].items()}
            p = xyz(attr["POSITION"])
            t = self.array(prim["indices"]).reshape(-1, 3).astype("i")
            if prim["material"] == 0:
                # The first set of UVs samples the PBR texture set on disk.
                # The same surface has procedural close-up detail in Cycles.
                yield "Slope", True, p, t, attr["_ALBEDO"][:, :3], attr["_SURFACE"]
                continue
            c = attr["COLOR_0"][:, :3]
            normal = "NORMAL" in attr
            name = node["name"]
            kind = (
                "Straw"
                if prim["material"] == 2
                else (
                    "Limestone" if name.startswith(("Flint", "Ledge")) else "Fragments"
                )
            )
            if "extensions" in node:
                ext = node["extensions"]["EXT_mesh_gpu_instancing"]
                inst = {k: self.array(i) for k, i in ext["attributes"].items()}
                tr = xyz(inst["TRANSLATION"])
                q = inst["ROTATION"][:, [0, 2, 1, 3]].copy()
                q[:, 1] *= -1
                s = inst["SCALE"][:, [0, 2, 1]]
                n = len(tr)
                assert all(len(a) == n for a in inst.values())
                assert (
                    np.all(s > 0) and np.max(abs(np.linalg.norm(q, axis=1) - 1)) < 1e-5
                )
                v = p[None] * s[:, None]
                rgb = np.broadcast_to(c, (n, *c.shape))
                if "_SHEAR" in inst:
                    v[:, :, 2] += np.sum(v[:, :, :2] * inst["_SHEAR"][:, None], axis=2)
                    rgb = rgb * inst["_TINT"][:, None]
                t = (t + len(p) * np.arange(n, dtype="i")[:, None, None]).reshape(-1, 3)
                p = (v @ rotate(q) + tr[:, None]).reshape(-1, 3)
                c = rgb.reshape(-1, 3)
            yield kind, normal, p, t, c, None


def load(path):
    from morning import mesh, surface

    batches = {}
    for kind, smooth, p, t, c, f in Model(path).pieces():
        batches.setdefault((kind, smooth), []).append((p, t, c, f))
    for (kind, smooth), pieces in batches.items():
        p, t, c, f = zip(*pieces, strict=True)
        idx = np.cumsum([0] + [len(a) for a in p[:-1]])
        faces = np.concatenate([a + int(j) for a, j in zip(t, idx, strict=True)])
        tint = np.concatenate(c)
        points = np.concatenate(p)
        attrs = {}
        if kind == "Slope":
            attrs = dict(
                zip(
                    ("Outcrop", "Cover", "Gravel", "Wall"),
                    np.concatenate(f).T,
                    strict=True,
                )
            )
            # Adjacent export strips share boundary positions and UVs.
            # Weld these before calculating vertex normals in Blender.
            pts, first, ids = np.unique(
                points, axis=0, return_index=True, return_inverse=True
            )
            points = pts
            faces = ids.ravel()[faces]
            tint = tint[first]
            attrs = {k: val[first] for k, val in attrs.items()}
        mat = surface(kind, True, True, True) if attrs else surface(kind)
        mesh(kind, points, faces, tint, mat, smooth, attrs)
