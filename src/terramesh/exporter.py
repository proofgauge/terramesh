"""Exporters for binary glTF 2.0 (.glb), Wavefront (.obj/.mtl), and 16-bit heightmap (.png)."""

from __future__ import annotations

import io
import json
import struct
from pathlib import Path

import numpy as np
from PIL import Image

from .generator import TerrainData


def _pad4(data: bytes, pad_byte: bytes = b"\x00") -> bytes:
    rem = len(data) % 4
    return data if rem == 0 else data + pad_byte * (4 - rem)


def build_glb_bytes(terrain: TerrainData) -> bytes:
    """Serialize TerrainData to a standards-compliant binary glTF 2.0 (.glb) buffer."""
    positions = np.ascontiguousarray(terrain.positions, dtype="<f4")
    normals = np.ascontiguousarray(terrain.normals, dtype="<f4")
    colors = np.ascontiguousarray(terrain.colors, dtype="<f4")
    indices = np.ascontiguousarray(terrain.indices.reshape(-1), dtype="<u4")

    pos_bytes = _pad4(positions.tobytes())
    nrm_bytes = _pad4(normals.tobytes())
    col_bytes = _pad4(colors.tobytes())
    idx_bytes = _pad4(indices.tobytes())

    pos_offset = 0
    nrm_offset = pos_offset + len(pos_bytes)
    col_offset = nrm_offset + len(nrm_bytes)
    idx_offset = col_offset + len(col_bytes)
    bin_blob = pos_bytes + nrm_bytes + col_bytes + idx_bytes

    pos_min = [float(v) for v in positions.min(axis=0)]
    pos_max = [float(v) for v in positions.max(axis=0)]

    gltf = {
        "asset": {
            "version": "2.0",
            "generator": "terramesh 1.0.0",
            "copyright": "MIT License - Commercial Use Permitted",
        },
        "scene": 0,
        "scenes": [{"name": terrain.preset.title, "nodes": [0]}],
        "nodes": [{"name": f"terramesh_{terrain.preset.key}", "mesh": 0}],
        "materials": [
            {
                "name": f"{terrain.preset.key}_terrain_mat",
                "pbrMetallicRoughness": {
                    "baseColorFactor": [1.0, 1.0, 1.0, 1.0],
                    "metallicFactor": 0.0,
                    "roughnessFactor": 0.86,
                },
                "doubleSided": False,
            }
        ],
        "meshes": [
            {
                "name": f"{terrain.preset.key}_mesh",
                "primitives": [
                    {
                        "attributes": {
                            "POSITION": 0,
                            "NORMAL": 1,
                            "COLOR_0": 2,
                        },
                        "indices": 3,
                        "material": 0,
                        "mode": 4,
                    }
                ],
            }
        ],
        "buffers": [{"byteLength": len(bin_blob)}],
        "bufferViews": [
            {
                "buffer": 0,
                "byteOffset": pos_offset,
                "byteLength": positions.nbytes,
                "target": 34962,
            },
            {
                "buffer": 0,
                "byteOffset": nrm_offset,
                "byteLength": normals.nbytes,
                "target": 34962,
            },
            {
                "buffer": 0,
                "byteOffset": col_offset,
                "byteLength": colors.nbytes,
                "target": 34962,
            },
            {
                "buffer": 0,
                "byteOffset": idx_offset,
                "byteLength": indices.nbytes,
                "target": 34963,
            },
        ],
        "accessors": [
            {
                "bufferView": 0,
                "componentType": 5126,
                "count": int(positions.shape[0]),
                "type": "VEC3",
                "min": pos_min,
                "max": pos_max,
            },
            {
                "bufferView": 1,
                "componentType": 5126,
                "count": int(normals.shape[0]),
                "type": "VEC3",
            },
            {
                "bufferView": 2,
                "componentType": 5126,
                "count": int(colors.shape[0]),
                "type": "VEC3",
            },
            {
                "bufferView": 3,
                "componentType": 5125,
                "count": int(indices.shape[0]),
                "type": "SCALAR",
            },
        ],
    }

    json_bytes = _pad4(json.dumps(gltf, separators=(",", ":")).encode("utf-8"), b" ")
    total_length = 12 + 8 + len(json_bytes) + 8 + len(bin_blob)

    header = struct.pack("<4sII", b"glTF", 2, total_length)
    json_chunk = struct.pack("<II", len(json_bytes), 0x4E4F534A) + json_bytes
    bin_chunk = struct.pack("<II", len(bin_blob), 0x004E4942) + bin_blob
    return header + json_chunk + bin_chunk


def export_glb(terrain: TerrainData, output_path: str | Path) -> Path:
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(build_glb_bytes(terrain))
    return path


def build_obj_mtl_strings(terrain: TerrainData, mtl_filename: str = "terrain.mtl") -> tuple[str, str]:
    """Serialize TerrainData to Wavefront .obj (with vertex RGB colors) and .mtl strings."""
    pos = terrain.positions
    nrm = terrain.normals
    col = terrain.colors
    idx = terrain.indices + 1  # Wavefront OBJ is 1-indexed

    lines: list[str] = [
        f"# terramesh 1.0.0 — {terrain.preset.title} (seed={terrain.seed}, res={terrain.resolution})",
        "# MIT License — Commercial Use Permitted",
        f"mtllib {mtl_filename}",
        f"o terramesh_{terrain.preset.key}",
        "usemtl terrain_mat",
    ]

    # Extended OBJ vertex lines with RGB color (supported by Blender, MeshLab, Three.js)
    lines.extend(
        f"v {p[0]:.5f} {p[1]:.5f} {p[2]:.5f} {c[0]:.4f} {c[1]:.4f} {c[2]:.4f}"
        for p, c in zip(pos, col, strict=True)
    )
    lines.extend(f"vn {n[0]:.5f} {n[1]:.5f} {n[2]:.5f}" for n in nrm)
    lines.extend(
        f"f {f[0]}//{f[0]} {f[1]}//{f[1]} {f[2]}//{f[2]}"
        for f in idx
    )

    mtl = "\n".join(
        [
            f"# terramesh 1.0.0 material — {terrain.preset.title}",
            "newmtl terrain_mat",
            "Ka 0.1500 0.1500 0.1500",
            "Kd 0.8500 0.8500 0.8500",
            "Ks 0.0800 0.0800 0.0800",
            "Ns 24.0000",
            "d 1.0000",
            "illum 2",
            "",
        ]
    )
    return "\n".join(lines) + "\n", mtl


def export_obj(terrain: TerrainData, output_path: str | Path) -> tuple[Path, Path]:
    obj_path = Path(output_path)
    obj_path.parent.mkdir(parents=True, exist_ok=True)
    mtl_path = obj_path.with_suffix(".mtl")
    obj_text, mtl_text = build_obj_mtl_strings(terrain, mtl_filename=mtl_path.name)
    obj_path.write_text(obj_text, encoding="utf-8")
    mtl_path.write_text(mtl_text, encoding="utf-8")
    return obj_path, mtl_path


def build_heightmap_png_bytes(terrain: TerrainData) -> bytes:
    """Serialize TerrainData heightfield to a 16-bit grayscale PNG (0..65535)."""
    arr16 = np.clip(np.round(terrain.heightfield * 65535.0), 0, 65535).astype("<u2")
    img = Image.frombytes("I;16", (arr16.shape[1], arr16.shape[0]), arr16.tobytes())
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()


def export_heightmap_png(terrain: TerrainData, output_path: str | Path) -> Path:
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(build_heightmap_png_bytes(terrain))
    return path
