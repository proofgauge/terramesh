"""Comprehensive test suite for terramesh."""

from __future__ import annotations

import json
import struct
from pathlib import Path

import numpy as np
import pytest
from PIL import Image

from terramesh import (
    PRESETS,
    build_glb_bytes,
    export_glb,
    export_heightmap_png,
    export_obj,
    generate_terrain,
    get_preset,
    list_presets,
    render_demo_gif,
    render_proof_sheet,
    render_terrain,
)
from terramesh.cli import main as cli_main
from terramesh.studio import handle_studio_request


def test_presets_catalog() -> None:
    expected = {
        "alpine-peaks",
        "volcanic-caldera",
        "grand-canyon",
        "martian-valles",
        "fjord-coast",
        "archipelago-atoll",
    }
    assert set(PRESETS.keys()) == expected
    assert len(list_presets()) == 6
    assert get_preset("alpine-peaks").title == "Alpine Peaks"
    with pytest.raises(ValueError):
        get_preset("nonexistent-biome")


@pytest.mark.parametrize("preset_key", list(PRESETS.keys()))
def test_generate_all_presets_valid_geometry(preset_key: str) -> None:
    t = generate_terrain(preset_key, resolution=48)
    assert t.heightfield.shape == (48, 48)
    assert np.isfinite(t.heightfield).all()
    assert float(t.heightfield.min()) >= 0.0
    assert float(t.heightfield.max()) <= 1.0
    assert float(t.heightfield.std()) > 0.08

    assert np.isfinite(t.positions).all()
    assert np.isfinite(t.normals).all()
    norms = np.linalg.norm(t.normals, axis=-1)
    assert np.allclose(norms, 1.0, atol=1e-3)
    assert float(t.colors.min()) >= 0.0
    assert float(t.colors.max()) <= 1.0
    assert int(t.indices.max()) < t.vertex_count
    assert t.triangle_count > 4000


def test_deterministic_seed() -> None:
    a = generate_terrain("alpine-peaks", seed=777, resolution=48)
    b = generate_terrain("alpine-peaks", seed=777, resolution=48)
    c = generate_terrain("alpine-peaks", seed=778, resolution=48)
    assert np.array_equal(a.heightfield, b.heightfield)
    assert np.array_equal(a.positions, b.positions)
    assert not np.array_equal(a.heightfield, c.heightfield)


def test_hydraulic_erosion_effect() -> None:
    eroded = generate_terrain("alpine-peaks", seed=1042, resolution=64, erosion_strength=0.8)
    diff = np.abs(eroded.heightfield - eroded.pre_erosion_heightfield)
    assert float(diff.mean()) > 0.002
    assert float(eroded.flow_map.max()) > 0.5

    uneroded = generate_terrain("alpine-peaks", seed=1042, resolution=64, erosion_strength=0.0)
    assert np.allclose(uneroded.heightfield, uneroded.pre_erosion_heightfield, atol=1e-6)
    assert float(uneroded.flow_map.max()) == 0.0


def test_glb_binary_header_and_schema_roundtrip(tmp_path: Path) -> None:
    t = generate_terrain("volcanic-caldera", resolution=48)
    glb_path = export_glb(t, tmp_path / "caldera.glb")
    raw = glb_path.read_bytes()
    assert raw == build_glb_bytes(t)

    # 12-byte GLB header
    magic, version, total_length = struct.unpack_from("<4sII", raw, 0)
    assert magic == b"glTF"
    assert version == 2
    assert total_length == len(raw)

    # Chunk 0: JSON
    json_len, json_type = struct.unpack_from("<II", raw, 12)
    assert json_type == 0x4E4F534A
    assert json_len % 4 == 0
    gltf = json.loads(raw[20 : 20 + json_len].decode("utf-8"))
    assert gltf["asset"]["version"] == "2.0"
    assert len(gltf["meshes"]) == 1
    prim = gltf["meshes"][0]["primitives"][0]
    assert set(prim["attributes"].keys()) == {"POSITION", "NORMAL", "COLOR_0"}
    assert prim["indices"] == 3

    # Chunk 1: BIN
    bin_header_off = 20 + json_len
    bin_len, bin_type = struct.unpack_from("<II", raw, bin_header_off)
    assert bin_type == 0x004E4942
    assert bin_len % 4 == 0
    bin_data = raw[bin_header_off + 8 : bin_header_off + 8 + bin_len]
    assert len(bin_data) == gltf["buffers"][0]["byteLength"]

    # Round-trip check POSITION and indices from BIN chunk
    pos_bv = gltf["bufferViews"][0]
    pos_arr = np.frombuffer(
        bin_data[pos_bv["byteOffset"] : pos_bv["byteOffset"] + pos_bv["byteLength"]],
        dtype="<f4",
    ).reshape(-1, 3)
    assert np.allclose(pos_arr, t.positions)
    assert np.allclose(gltf["accessors"][0]["min"], t.positions.min(axis=0).tolist(), atol=1e-5)
    assert np.allclose(gltf["accessors"][0]["max"], t.positions.max(axis=0).tolist(), atol=1e-5)

    idx_bv = gltf["bufferViews"][3]
    idx_arr = np.frombuffer(
        bin_data[idx_bv["byteOffset"] : idx_bv["byteOffset"] + idx_bv["byteLength"]],
        dtype="<u4",
    ).reshape(-1, 3)
    assert np.array_equal(idx_arr, t.indices)


def test_obj_and_mtl_export(tmp_path: Path) -> None:
    t = generate_terrain("grand-canyon", resolution=32)
    obj_path, mtl_path = export_obj(t, tmp_path / "canyon.obj")
    assert obj_path.exists() and mtl_path.exists()
    obj_text = obj_path.read_text(encoding="utf-8")
    mtl_text = mtl_path.read_text(encoding="utf-8")
    assert "mtllib canyon.mtl" in obj_text
    assert "usemtl terrain_mat" in obj_text
    assert obj_text.count("\nv ") == t.vertex_count
    assert obj_text.count("\nvn ") == t.vertex_count
    assert obj_text.count("\nf ") == t.triangle_count
    assert "newmtl terrain_mat" in mtl_text


def test_heightmap_16bit_png_export(tmp_path: Path) -> None:
    t = generate_terrain("martian-valles", resolution=64)
    out = export_heightmap_png(t, tmp_path / "mars_hm.png")
    assert out.exists()
    img = Image.open(out)
    assert img.mode == "I;16"
    assert img.size == (64, 64)
    arr = np.array(img)
    assert int(arr.min()) == 0
    assert int(arr.max()) == 65535


def test_renderer_preview_sheet_and_gif(tmp_path: Path) -> None:
    t = generate_terrain("fjord-coast", resolution=48)
    img = render_terrain(t, width=320, height=200, show_hud=True)
    assert img.mode == "RGB"
    assert img.size == (320, 200)
    arr = np.array(img)
    assert float(arr.std()) > 15.0

    sheet_path = render_proof_sheet(tmp_path / "sheet.png", resolution=32, tile_width=240, tile_height=160)
    assert sheet_path.exists()
    sheet_img = Image.open(sheet_path)
    assert sheet_img.size[0] > 700 and sheet_img.size[1] > 360

    gif_path = render_demo_gif(tmp_path / "demo.gif", width=240, height=135, fps=10, resolution=32)
    assert gif_path.exists()
    gif_img = Image.open(gif_path)
    assert getattr(gif_img, "is_animated", False)
    assert getattr(gif_img, "n_frames", 1) >= 24


def test_cli_subcommands(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    assert cli_main(["list"]) == 0
    out = capsys.readouterr().out
    assert "alpine-peaks" in out and "archipelago-atoll" in out

    glb_out = tmp_path / "cli.glb"
    assert cli_main(["export", "--preset", "archipelago-atoll", "--resolution", "32", "--format", "glb", "-o", str(glb_out)]) == 0
    assert glb_out.exists() and glb_out.read_bytes()[:4] == b"glTF"

    obj_out = tmp_path / "cli.obj"
    assert cli_main(["export", "--preset", "alpine-peaks", "--resolution", "32", "--format", "obj", "-o", str(obj_out)]) == 0
    assert obj_out.exists() and obj_out.with_suffix(".mtl").exists()

    hm_out = tmp_path / "cli_hm.png"
    assert cli_main(["export", "--preset", "martian-valles", "--resolution", "32", "--format", "heightmap", "-o", str(hm_out)]) == 0
    assert Image.open(hm_out).mode == "I;16"

    ren_out = tmp_path / "cli_ren.png"
    assert cli_main(["render", "--preset", "grand-canyon", "--resolution", "32", "--width", "240", "--height", "160", "-o", str(ren_out)]) == 0
    assert Image.open(ren_out).size == (240, 160)


def test_studio_endpoints() -> None:
    status, ctype, body, _ = handle_studio_request("/")
    assert status == 200 and "text/html" in ctype and b"TERRAMESH STUDIO" in body

    status, ctype, body, _ = handle_studio_request("/api/presets")
    assert status == 200 and ctype == "application/json"
    assert len(json.loads(body.decode("utf-8"))) == 6

    status, ctype, body, _ = handle_studio_request("/api/render.png?preset=alpine-peaks&resolution=48")
    assert status == 200 and ctype == "image/png" and body[:8] == b"\x89PNG\r\n\x1a\n"

    status, ctype, body, _ = handle_studio_request("/api/export.glb?preset=alpine-peaks&resolution=48")
    assert status == 200 and ctype == "model/gltf-binary" and body[:4] == b"glTF"

    status, ctype, body, _ = handle_studio_request("/api/export.obj?preset=alpine-peaks&resolution=48")
    assert status == 200 and b"usemtl terrain_mat" in body

    status, ctype, body, _ = handle_studio_request("/api/export.png?preset=alpine-peaks&resolution=48")
    assert status == 200 and body[:8] == b"\x89PNG\r\n\x1a\n"

    status, _, _, _ = handle_studio_request("/api/unknown")
    assert status == 404
