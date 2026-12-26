"""Write a self-contained glTF 2.0 scene. Local coordinates are X right, Y forward, Z up."""

import json
import struct
from io import BytesIO

import numpy as np
from PIL import Image


def y_up(p):
    return p[:, [0, 2, 1]] * np.array([1, 1, -1], np.float32)


def rgba(c):
    return np.rint(np.clip(c, 0, 1) * 255).astype("u1")


def aligned(b, pad=b"\0"):
    return b + pad * (-len(b) % 4)


class GLB:
    def __init__(self, folder):
        self.data = bytearray()
        self.doc = {
            "asset": {"version": "2.0", "generator": "Terramesh | Judean wilderness"},
            "scene": 0,
            "scenes": [{"name": "Judean wilderness / metres", "nodes": []}],
            "extensionsUsed": ["EXT_mesh_gpu_instancing", "KHR_mesh_quantization"],
            "extensionsRequired": ["EXT_mesh_gpu_instancing", "KHR_mesh_quantization"],
            "nodes": [],
            "meshes": [],
            "accessors": [],
            "bufferViews": [],
            "materials": [],
            "textures": [],
            "images": [],
        }
        # Meter-scale camera for a viewer that supports glTF perspective cameras.
        self.doc["cameras"] = [
            {
                "name": "Eye 1.7m",
                "type": "perspective",
                "perspective": {
                    "yfov": float(2 * np.arctan(20.25 / 56)),
                    "aspectRatio": 16 / 9,
                    "znear": 0.08,
                    "zfar": 15000,
                },
            }
        ]
        angle = np.deg2rad(-2.5)
        eye = self.add(
            "nodes",
            {
                "name": "Eye 1.7m",
                "translation": [0, 1.7, 0],
                "rotation": [float(np.sin(angle)), 0, 0, float(np.cos(angle))],
                "camera": 0,
            },
        )
        self.doc["scenes"][0]["nodes"].append(eye)
        for name in ["albedo", "normal"]:
            data = BytesIO()
            with Image.open(folder / (name + ".png")) as im:
                im.save(
                    data,
                    format="JPEG",
                    quality=92 if name == "albedo" else 87,
                    subsampling=0,
                    optimize=True,
                )
            i = self.add(
                "images",
                {
                    "name": name,
                    "bufferView": self.view(data.getvalue()),
                    "mimeType": "image/jpeg",
                },
            )
            self.add("textures", {"source": i})
        for i, name in enumerate(["Chalk and soil", "Fractured stone", "Dry grass"]):
            pbr = {"roughnessFactor": 0.96, "metallicFactor": 0}
            mat = {"name": name, "pbrMetallicRoughness": pbr, "doubleSided": True}
            if not i:
                pbr["baseColorTexture"] = {"index": 0}
                mat["normalTexture"] = {"index": 1, "scale": 0.84}
            self.add("materials", mat)

    def add(self, key, item):
        self.doc[key].append(item)
        return len(self.doc[key]) - 1

    def view(self, b, target=None):
        v = {"buffer": 0, "byteOffset": len(self.data), "byteLength": len(b)}
        if target:
            v["target"] = target
        self.data.extend(aligned(b))
        return self.add("bufferViews", v)

    def acc(self, a, position=False, element=False, instance=False):
        a = np.ascontiguousarray(a)
        assert np.isfinite(a).all() and len(a)
        item = {
            "componentType": {"f": 5126, "I": 5125, "H": 5123, "B": 5121, "b": 5120}[
                a.dtype.char
            ],
            "count": len(a),
            "type": "SCALAR" if a.ndim == 1 else "VEC" + str(a.shape[1]),
        }
        if position:
            item.update(min=a.min(0).tolist(), max=a.max(0).tolist())
        if not element and a.dtype.kind != "f":
            assert a.strides[0] % 4 == 0
            item["normalized"] = True
        item["bufferView"] = self.view(
            a.tobytes(), None if instance else 34963 if element else 34962
        )
        return self.add("accessors", item)

    def group(self, name):
        i = self.add("nodes", {"name": name, "children": []})
        self.doc["scenes"][0]["nodes"].append(i)
        return i

    def mesh(
        self,
        group,
        name,
        p,
        t,
        color=None,
        normal=None,
        attrs=None,
        instance=None,
        mat=1,
    ):
        attrs = {} if attrs is None else dict(attrs)
        attrs["POSITION"] = self.acc(y_up(p).astype("<f4"), True)
        if normal is not None:
            if mat == 0:
                # Signed, unit-length normals padded to a 4-byte stride.
                a = np.c_[y_up(normal), np.zeros(len(p))]
                accessor = self.acc(np.rint(127 * a).astype("i1"))
                spec = self.doc["accessors"][accessor]
                spec["type"] = "VEC3"
                self.doc["bufferViews"][spec["bufferView"]]["byteStride"] = 4
                attrs["NORMAL"] = accessor
            else:
                attrs["NORMAL"] = self.acc(y_up(normal).astype("<f4"))
        if color is not None:
            attrs["COLOR_0"] = self.acc(rgba(np.c_[color, np.ones(len(p))]))
        assert t.min() >= 0 and t.max() < len(p)
        elem = t.ravel().astype("<u2" if len(p) < 65536 else "<u4")
        primitive = {
            "attributes": attrs,
            "indices": self.acc(elem, element=True),
            "material": mat,
        }
        node = {
            "name": name,
            "mesh": self.add("meshes", {"name": name, "primitives": [primitive]}),
        }
        if instance is not None:
            pos, q, scale, *extra = instance
            rot = q[:, [0, 2, 1, 3]].copy()
            rot[:, 2] *= -1
            transforms = {
                "TRANSLATION": y_up(pos),
                "ROTATION": rot,
                "SCALE": scale[:, [0, 2, 1]],
            }
            if extra:
                transforms.update(extra[0])
            node["extensions"] = {
                "EXT_mesh_gpu_instancing": {
                    "attributes": {
                        k: self.acc(a.astype("<f4"), instance=True)
                        for k, a in transforms.items()
                    }
                }
            }
        self.doc["nodes"][group]["children"].append(self.add("nodes", node))

    def write(self, path):
        self.doc["buffers"] = [{"byteLength": len(self.data)}]
        meta = aligned(
            json.dumps(self.doc, separators=(",", ":"), allow_nan=False).encode(), b" "
        )
        with path.open("wb") as f:
            f.write(
                struct.pack(
                    "<4s4I",
                    b"glTF",
                    2,
                    28 + len(meta) + len(self.data),
                    len(meta),
                    0x4E4F534A,
                )
            )
            f.write(meta)
            f.write(struct.pack("<I4s", len(self.data), b"BIN\0"))
            f.write(self.data)
        print(path, path.stat().st_size, "bytes")
