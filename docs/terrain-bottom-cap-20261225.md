# Conforming terrain bottom cap (2026-12-25 JST)

**Narrow topology correction**, based on main `85af96b8d7d9f0a91b9b238b6a8d096bdd20e868`. No new packages, geometry libraries, external assets, online service, cost, heightfield algorithm, water, shading or renderer changes.

## Problem and correction

The old bottom uses four corner vertices and two large triangles. Each of
the four skirt walls has a *segmented* bottom edge. The long cap edges do
not match those segments. At resolution 32, independent measurement on
Martian Valles, Alpine Peaks, Fjord Coast and Archipelago Atoll found
128 unmatched ground-shell edges even after exact coordinate welding
(124 short wall edges + four long cap edges), all at the bottom plane,
and Euler characteristic -2. The geometric surface looks filled from
above; this is a topological T-junction, **not** a verified large visible
hole in an image.

Take the original top grid perimeter in a consistent order, reuse its
exact float32 X/Z coordinates, place it at the original float32 base Y,
and triangulate a fan to the center. The cap now contains `4*(res-1)`
boundary vertices and one center, and the same number of triangles as
boundary segments. Each triangle faces outward down (-Y). The crisp
separate shading normals and existing bottom color remain. No top,
water, or skirt vertex, color, normal, face ordering or heightmap changes.
The extra work/size is linear in grid side length.

The [CGAL Polygon Mesh Processing manual](https://doc.cgal.org/latest/Polygon_mesh_processing/)
describes face/edge connectivity in orientable polygonal surface meshes
(accessed 2026-12-25). Its library is **not** used here. We test each
undirected welded edge for two opposite incidences, all vertex links for
a single cycle, one connected component, Euler characteristic 2,
negative-Y nondegenerate cap faces and projected cap area 4. An independent
signed-volume computation from all outward shell triangles must equal
the integral of the piecewise-linear terrain height above the bottom.
The [glTF 2.0 specification](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html)
(accessed 2026-12-25) separately describes primitive attribute arrays and
indices; retaining different vertex normals means the exported mesh still
has intentional split vertices at sharp shading seams. Thus the claim is a
closed manifold **ground shell after exact positional welding**, not a
single raw-index-connected triangle mesh or a solid containing water.
No welding of unrelated near vertices, threshold changes or normal
averaging is performed in the exporter.

## Actual scope evidence

Baseline generator blob `300dab91a3ecdb2de7eb4b5cc51f1ec9f1a4563a`, new
generator blob `fec3c137763b9401579b7f6c46c62a5a6a83d4be`, regression
test blob `a0dfd20c22a6824937728ccb3500612adeeed9f2`. The exact
baseline and candidate Python sources were executed in memory using
Python 3.12.16, NumPy 2.3.5, existing Pillow and pytest 9.2.0, no sockets or
writes. Six real procedural presets at their default seeds, resolution
32:

| Preset | Vertices old → new | Triangles old → new | GLB bytes old → new |
|---|---:|---:|---:|
| alpine-peaks | 2308 → 2429 | 2332 → 2454 | 112296 → 118116 |
| volcanic-caldera | 2308 → 2429 | 2752 → 2874 | 117352 → 123172 |
| grand-canyon | 2308 → 2429 | 2206 → 2328 | 110784 → 116604 |
| martian-valles | 1284 → 1405 | 2172 → 2294 | 73520 → 79340 |
| fjord-coast | 2308 → 2429 | 2976 → 3098 | 120020 → 125840 |
| archipelago-atoll | 2308 → 2429 | 3738 → 3860 | 129192 → 135012 |

All six produced a coordinate-welded solid ground shell with 3,441
undirected edges, each used by exactly two opposite oriented faces, no
bad vertex links, and Euler characteristic 2; projected cap area and
signed-volume reference passed. On all six the old and new heightfield,
pre-erosion field, moisture, slope, flow, surface colors, surface normals,
all existing non-cap positions/normals/colors and indices, and exported
16-bit heightmap PNG bytes are exactly equal. Each actual existing
128×96 CPU preview (HUD disabled) has all RGB pixels exactly unchanged.
The preview raymarches the heightfield: this is evidence against a
preview regression, **not** actual imported-GLB rasterization evidence.

An additional real resolution-48 no-water archipelago ground shell and
the actual small Fjord Coast GLB/OBJ/heightmap roundtrip tests passed
(accessor bytes equal source, correct vertex/face counts and 16-bit
image values). In total eight scoped case invocations passed in the final
3.69-second direct run. Pytest assertions and parametrized case bodies
were executed directly with the fixed source; actual full pytest
collection/CI, imported GLB viewport and independently judged art are
not claimed. See [machine evidence](terrain-bottom-cap-evidence-20261225.json).

Reproduction on an authorized checkout with the existing test dependency:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python -m pytest tests/test_terrain_bottom_cap.py
```

## Remaining faults, worst first

1. The old water overlay is a deliberately separate open surface. Its
   any-corner-per-cell rule still extends across dry parts of mixed
   triangles; clipping to the real shoreline should be its own correction.
2. The raw GLB and OBJ preserve duplicate shading vertices, so the
   single-index topology before exact welding is not closed. An importer
   needing simulation solids must handle seams and keep water separate.
3. The geometry and artistic look of the synthetic mountain, cliff,
   archipelago and material profiles remain unvalidated against real scans
   or photographs; no visual quality rating is claimed. The small preview
   test is an invariance test, not proof of an improved picture.

No main merge. Candidate source/test/doc changes only; no paid operation.
