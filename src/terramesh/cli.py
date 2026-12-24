"""Command-line interface for terramesh."""

from __future__ import annotations

import argparse
from pathlib import Path

from . import __version__
from .exporter import export_glb, export_heightmap_png, export_obj
from .generator import generate_terrain
from .presets import list_presets
from .renderer import render_demo_gif, render_proof_sheet, render_terrain
from .studio import run_studio


def _add_terrain_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--preset", default="alpine-peaks", help="Biome preset key (see 'terramesh list')")
    p.add_argument("--seed", type=int, default=None, help="Deterministic RNG seed")
    p.add_argument("--resolution", type=int, default=128, help="Grid resolution (32..256, default: 128)")
    p.add_argument("--erosion", type=float, default=None, help="Erosion strength 0.0..1.0")
    p.add_argument("--relief", type=float, default=None, help="Vertical relief scale (0.15..1.5)")
    p.add_argument("--water", type=float, default=None, help="Normalized water level (0.0..0.85)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="terramesh",
        description="Commercial-use procedural 3D terrain & biome mesh generator (.glb, .obj/.mtl, 16-bit heightmap .png).",
    )
    parser.add_argument("--version", action="version", version=f"terramesh {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("list", help="List available biome presets")

    p_exp = sub.add_parser("export", help="Export terrain as .glb, .obj/.mtl, or 16-bit heightmap .png")
    _add_terrain_args(p_exp)
    p_exp.add_argument("--format", choices=["glb", "obj", "heightmap"], default="glb", help="Output format")
    p_exp.add_argument("-o", "--output", required=True, help="Output file path")

    p_ren = sub.add_parser("render", help="Render a 3D cutaway preview PNG")
    _add_terrain_args(p_ren)
    p_ren.add_argument("--width", type=int, default=900, help="Image width in pixels")
    p_ren.add_argument("--height", type=int, default=580, help="Image height in pixels")
    p_ren.add_argument("--azimuth", type=float, default=None, help="Camera azimuth angle in degrees")
    p_ren.add_argument("--elevation", type=float, default=None, help="Camera elevation angle in degrees")
    p_ren.add_argument("--no-hud", action="store_true", help="Disable HUD overlay")
    p_ren.add_argument("-o", "--output", required=True, help="Output PNG path")

    p_sheet = sub.add_parser("sheet", help="Render 3x2 comparison proof sheet for all 6 presets")
    p_sheet.add_argument("--resolution", type=int, default=128, help="Heightfield grid resolution")
    p_sheet.add_argument("-o", "--output", default="docs/proof-sheet.png", help="Output PNG path")

    p_demo = sub.add_parser("demo", help="Render 3D turntable demo GIF")
    p_demo.add_argument("--resolution", type=int, default=96, help="Heightfield grid resolution")
    p_demo.add_argument("-o", "--output", default="docs/demo.gif", help="Output GIF path")

    p_studio = sub.add_parser("studio", help="Launch dark-mode local web studio")
    p_studio.add_argument("--host", default="127.0.0.1", help="Bind address")
    p_studio.add_argument("--port", type=int, default=8765, help="Port number")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "list":
        for p in list_presets():
            print(f"{p.key:20s}  {p.title:20s}  {p.subtitle}")
        return 0

    if args.command == "export":
        terrain = generate_terrain(
            args.preset,
            seed=args.seed,
            resolution=args.resolution,
            erosion_strength=args.erosion,
            relief_scale=args.relief,
            water_level=args.water,
        )
        if args.format == "glb":
            out = export_glb(terrain, args.output)
            print(f"Exported GLB: {out} ({terrain.vertex_count:,} verts, {terrain.triangle_count:,} tris)")
        elif args.format == "obj":
            obj_p, mtl_p = export_obj(terrain, args.output)
            print(f"Exported OBJ: {obj_p} + {mtl_p} ({terrain.vertex_count:,} verts, {terrain.triangle_count:,} tris)")
        else:
            out = export_heightmap_png(terrain, args.output)
            print(f"Exported 16-bit heightmap PNG: {out} ({terrain.resolution}x{terrain.resolution})")
        return 0

    if args.command == "render":
        terrain = generate_terrain(
            args.preset,
            seed=args.seed,
            resolution=args.resolution,
            erosion_strength=args.erosion,
            relief_scale=args.relief,
            water_level=args.water,
        )
        img = render_terrain(
            terrain,
            width=args.width,
            height=args.height,
            azimuth_deg=args.azimuth,
            elevation_deg=args.elevation,
            show_hud=not args.no_hud,
        )
        out = Path(args.output)
        out.parent.mkdir(parents=True, exist_ok=True)
        img.save(out, format="PNG")
        print(f"Rendered preview: {out} ({args.width}x{args.height})")
        return 0

    if args.command == "sheet":
        out = render_proof_sheet(args.output, resolution=args.resolution)
        print(f"Rendered proof sheet: {out}")
        return 0

    if args.command == "demo":
        out = render_demo_gif(args.output, resolution=args.resolution)
        print(f"Rendered demo GIF: {out}")
        return 0

    if args.command == "studio":
        run_studio(host=args.host, port=args.port)
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
