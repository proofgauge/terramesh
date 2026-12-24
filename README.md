# terramesh

**Commercial-use, MIT-licensed procedural 3D terrain & biome mesh generator** (CPU-only, pure Python + NumPy + Pillow).

Synthesize eroded 3D landscapes from a deterministic seed and export **standards-compliant binary glTF 2.0 (`.glb`)**, **Wavefront (`.obj` + `.mtl`)**, and **16-bit grayscale heightmaps (`.png`)** ready for **Blender, Unity, Unreal Engine, Godot, and Three.js** — with zero licensing restrictions and zero external 3D runtime dependencies.

![terramesh 3D turntable demo](docs/demo.gif)

## 6 Declarative Biome Presets

![terramesh 6-preset proof sheet](docs/proof-sheet.png)

| Preset | Geological Profile |
| --- | --- |
| `alpine-peaks` | Glaciated snow-capped massif ridges, carved cirques, granite cliffs & emerald glacial lake |
| `volcanic-caldera` | Stratovolcano cone with breached caldera rim, radial basalt ribs & glowing molten lava lake |
| `grand-canyon` | Layered red-sandstone terraced mesas sliced by a sinuous meandering river gorge |
| `martian-valles` | Valles Marineris-inspired tectonic rift canyon & impact-cratered iron-oxide highlands |
| `fjord-coast` | Sheer glaciated Nordic coastal cliffs plunging straight into a deep teal fjord |
| `archipelago-atoll` | Tropical volcanic island chain with turquoise shallow lagoon, sandy beaches & lush peaks |

## Key Features

- **Vectorized Procedural Synthesis & Erosion**: Domain-warped fBm + ridged multifractal macro-topography refined by batched NumPy **hydraulic droplet erosion** and **thermal talus relaxation**, carving branching gullies, ridges, and alluvial fans.
- **Slope × Elevation × Moisture Biome Classification**: Crisp per-vertex RGB coloring (snow peaks, granite/basalt cliffs, pine forest, lush meadows, sandstone strata, iron-oxide Martian regolith, coral sand, glowing magma fissures).
- **Closed 3D Ground Cutaway Shell**: Top terrain, four stratified skirt walls and bottom cap form a closed oriented shell after exact coincident-position welding. Split normals at the shading seams are preserved. The optional depth-tinted water/lava overlay is a separate open surface, not a watertight liquid volume. It is clipped against each actual top terrain triangle; shared shoreline intersections are computed once and rounded to float32. No intentionally dry-side polygons; rounding and fluid/material limits remain. [Geometry evidence](docs/shoreline-clipped-water-20261225.md).
- **Production-Ready Exporters**:
  - **Binary glTF 2.0 (`.glb`)**: Valid 4-byte-aligned JSON + BIN chunks with `POSITION`, `NORMAL`, `COLOR_0`, `indices`, and PBR material.
  - **Wavefront (`.obj` + `.mtl`)**: Extended vertex RGB colors, vertex normals, and companion material file.
  - **16-bit Grayscale Heightmap (`.png`)**: Full `uint16` (0–65535) precision for native terrain engines.
- **CPU 3D Raymarched Preview Renderer & Local Studio**: Render cutaway dioramas with soft directional shadows, water Fresnel highlights, and launch an interactive dark-mode web studio (`terramesh studio`).

## Installation

```bash
pip install -e .
```

Requires Python 3.11+, `numpy`, and `Pillow`.

## Quick Start (CLI)

```bash
# List all 6 biome presets
terramesh list

# Export a commercial-use binary glTF 2.0 (.glb) terrain mesh
terramesh export --preset alpine-peaks --seed 1042 --resolution 128 --format glb -o alpine.glb

# Export Wavefront .obj + .mtl
terramesh export --preset grand-canyon --format obj -o canyon.obj

# Export a 16-bit grayscale heightmap .png (for Unity/Unreal/Godot terrain)
terramesh export --preset martian-valles --resolution 256 --format heightmap -o mars_heightmap.png

# Render a crisp 3D cutaway preview image
terramesh render --preset volcanic-caldera -o caldera_preview.png

# Generate the 3x2 proof sheet or 3D turntable GIF
terramesh sheet -o docs/proof-sheet.png
terramesh demo -o docs/demo.gif

# Launch the interactive dark-mode local studio
terramesh studio --port 8765
```

## Python API

```python
from terramesh import generate_terrain, export_glb, export_heightmap_png, render_terrain

terrain = generate_terrain("alpine-peaks", seed=1042, resolution=128, erosion_strength=0.75)
export_glb(terrain, "alpine.glb")
export_heightmap_png(terrain, "alpine_heightmap.png")
render_terrain(terrain, width=960, height=600).save("alpine_preview.png")
```

## Engine Import Guide

- **Blender**: `File → Import → glTF 2.0 (.glb/.gltf)` (or `.obj`). Vertex colors are bound to `COLOR_0` and render automatically in Material Preview / Cycles via a *Color Attribute* node.
- **Unity**: Drag `.glb` (with glTFast / UnityGLTF) or `.obj` directly into `Assets/`, or import the 16-bit `.png` heightmap into a Unity `Terrain` object.
- **Unreal Engine**: Drag `.glb` / `.obj` into the Content Browser, or open **Landscape Mode → Import from File** and select the 16-bit grayscale `.png` heightmap.
- **Godot 4**: Drop `.glb` straight into `res://` for instant `MeshInstance3D` import with vertex colors enabled (`vertex_color_use_as_albedo = true`).
- **Three.js**: Load with `GLTFLoader`; set `material.vertexColors = true` if overriding the default PBR material.

## License

MIT License — free for personal and commercial use. See [LICENSE](LICENSE).


The open exported water/lava overlay is clipped against the actual top triangles, separate from the closed ground shell; float32 shoreline rounding remains.