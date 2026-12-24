"""terramesh: Commercial-use procedural 3D terrain & biome mesh generator."""

from .exporter import (
    build_glb_bytes,
    build_heightmap_png_bytes,
    build_obj_mtl_strings,
    export_glb,
    export_heightmap_png,
    export_obj,
)
from .generator import TerrainData, generate_terrain
from .presets import PRESETS, BiomePreset, get_preset, list_presets
from .renderer import render_demo_gif, render_proof_sheet, render_terrain

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "BiomePreset",
    "PRESETS",
    "TerrainData",
    "build_glb_bytes",
    "build_heightmap_png_bytes",
    "build_obj_mtl_strings",
    "export_glb",
    "export_heightmap_png",
    "export_obj",
    "generate_terrain",
    "get_preset",
    "list_presets",
    "render_demo_gif",
    "render_proof_sheet",
    "render_terrain",
]
