"""The ground shell closes after exact coordinate welding; water is separate."""
from collections import Counter, defaultdict
import io
import json
import struct

import numpy as np
import pytest
from PIL import Image

from terramesh import (
    PRESETS, build_glb_bytes, build_heightmap_png_bytes,
    build_obj_mtl_strings, generate_terrain,
)


def _solid_indices(terrain):
    n = terrain.resolution
    top_count = 2 * (n - 1) ** 2
    wall_count = 8 * (n - 1)
    cap_count = 4 * (n - 1)
    # Mesh builder order is top, optional open water, walls, bottom.
    return np.concatenate((
        terrain.indices[:top_count],
        terrain.indices[-(wall_count + cap_count):],
    ))


def _assert_closed_ground(terrain):
    n = terrain.resolution
    cap_count = 4 * (n - 1)
    solid = _solid_indices(terrain)
    used, inverse = np.unique(solid, return_inverse=True)
    positions, welding = np.unique(terrain.positions[used], axis=0, return_inverse=True)
    tris = welding[inverse].reshape(-1, 3)

    # Intentional shading seam vertices collapse only on exactly matching
    # coordinates. Every undirected edge must have two opposite incidences.
    directed = Counter()
    adjacent = defaultdict(set)
    links = defaultdict(list)
    for tri in tris:
        assert len(set(tri)) == 3
        a, b, c = map(int, tri)
        links[a].append((b, c))
        links[b].append((c, a))
        links[c].append((a, b))
        for a, b in zip(tri, np.roll(tri, -1), strict=True):
            a, b = int(a), int(b)
            directed[a, b] += 1
            adjacent[a].add(b)
            adjacent[b].add(a)
    assert all(count == 1 and directed[b, a] == 1 for (a, b), count in directed.items())
    edges = len(directed) // 2
    assert len(positions) - edges + len(tris) == 2
    seen = {0}
    stack = [0]
    while stack:
        here = stack.pop()
        for other in adjacent[here] - seen:
            seen.add(other)
            stack.append(other)
    assert len(seen) == len(positions)

    # Edge incidence alone can miss a pinched vertex. Each vertex link
    # must be one cycle, not two disconnected rings sharing that vertex.
    for pairs in links.values():
        link = defaultdict(set)
        for a, b in pairs:
            link[a].add(b)
            link[b].add(a)
        assert len(link) >= 3 and all(len(neighbors) == 2 for neighbors in link.values())
        start = next(iter(link))
        visited = {start}
        pending = [start]
        while pending:
            here = pending.pop()
            for other in link[here] - visited:
                visited.add(other)
                pending.append(other)
        assert len(visited) == len(link)

    # All bottom seam segments exactly agree with the generated top grid;
    # cap covers the square exactly once, with its true outward orientation.
    grid = terrain.positions[:n*n].reshape(n, n, 3)
    expected_ring = np.concatenate((
        grid[0, :], grid[1:, -1], grid[-1, -2::-1], grid[-2:0:-1, 0],
    ))
    expected_ring[:, 1] = np.float32(terrain.base_y)
    np.testing.assert_array_equal(terrain.positions[-(cap_count + 1):-1], expected_ring)
    np.testing.assert_array_equal(terrain.positions[-1], np.array([0, terrain.base_y, 0], np.float32))
    cap = terrain.positions[terrain.indices[-cap_count:]].astype(np.float64)
    cross = np.cross(cap[:, 1] - cap[:, 0], cap[:, 2] - cap[:, 0])
    assert np.all(cross[:, 1] < 0)
    assert np.all(cross[:, [0, 2]] == 0)
    assert np.sum(-cross[:, 1] / 2) == pytest.approx(4, abs=1e-12)
    assert np.all(terrain.normals[-(cap_count + 1):] == [0, -1, 0])
    assert np.all(terrain.colors[-(cap_count + 1):] == terrain.colors[-1])

    # Outward signed shell volume equals the independently integrated
    # piecewise-linear height field between the original bottom and top.
    xyz = terrain.positions[solid].astype(np.float64)
    volume = np.sum(np.einsum("ij,ij->i", xyz[:, 0], np.cross(xyz[:, 1], xyz[:, 2]))) / 6
    top = terrain.positions[terrain.indices[:2 * (n - 1) ** 2]].astype(np.float64)
    area = np.cross(top[:, 1] - top[:, 0], top[:, 2] - top[:, 0])[:, 1] / 2
    expected_volume = np.sum(area * (top[:, :, 1].mean(axis=1) - np.float32(terrain.base_y)))
    assert volume > 0
    assert volume == pytest.approx(expected_volume, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize("preset", list(PRESETS))
def test_coordinate_welded_solid_ground_shell(preset):
    terrain = generate_terrain(preset, resolution=32)
    _assert_closed_ground(terrain)


def test_wider_grid_explicit_dry_water_setting():
    terrain = generate_terrain("archipelago-atoll", resolution=48, water_level=0)
    _assert_closed_ground(terrain)
    n = terrain.resolution
    assert len(terrain.indices) == 2 * (n - 1)**2 + 12 * (n - 1)


def test_actual_glb_and_heightmap_and_obj_include_valid_cap():
    terrain = generate_terrain("fjord-coast", resolution=32)
    n = terrain.resolution
    raw = build_glb_bytes(terrain)
    assert struct.unpack_from("<4sII", raw) == (b"glTF", 2, len(raw))
    json_length, kind = struct.unpack_from("<II", raw, 12)
    assert kind == 0x4E4F534A
    gltf = json.loads(raw[20:20 + json_length])
    blob = raw[28 + json_length:]
    for accessor, dtype, width, expected in (
        (0, "<f4", 3, terrain.positions),
        (1, "<f4", 3, terrain.normals),
        (2, "<f4", 3, terrain.colors),
        (3, "<u4", 3, terrain.indices),
    ):
        info = gltf["accessors"][accessor]
        view = gltf["bufferViews"][info["bufferView"]]
        begin = view["byteOffset"]
        arr = np.frombuffer(blob[begin:begin + view["byteLength"]], dtype).reshape(-1, width)
        assert arr.tobytes() == expected.astype(dtype).tobytes()
    assert np.max(terrain.indices) < terrain.vertex_count
    assert np.array_equal(terrain.positions[terrain.indices[-4*(n-1):, 0]], np.tile(terrain.positions[-1], (4*(n-1), 1)))
    with Image.open(io.BytesIO(build_heightmap_png_bytes(terrain))) as image:
        assert image.mode == "I;16"
        expected = np.clip(np.round(terrain.heightfield * 65535.0), 0, 65535).astype(np.uint16)
        assert np.array_equal(np.asarray(image), expected)
    obj, mtl = build_obj_mtl_strings(terrain)
    assert obj.count("\nv ") == terrain.vertex_count
    assert obj.count("\nf ") == terrain.triangle_count
