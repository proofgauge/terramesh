"""Render a still from the portable GLB, or from a regenerated full-detail cache."""

import argparse
import sys
import time
from math import radians
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from mathutils import Vector
from morning import camera_setup, daylight, landscape, scene, still
from read_scene import load


def main():
    root = Path(__file__).resolve().parent.parent
    cli = argparse.ArgumentParser(description=__doc__)
    geo = cli.add_mutually_exclusive_group()
    geo.add_argument("--model", type=Path, default=root / "Judea.glb")
    geo.add_argument("--full", type=Path, help="Working directory from generate.py")
    cli.add_argument("--output", type=Path, required=True, help="A new .png file")
    cli.add_argument(
        "--camera", nargs=3, type=float, metavar=("X", "Y", "Z"), default=[0, 0, 1.7]
    )
    cli.add_argument("--pitch", type=float, default=-5, help="Elevation in degrees")
    cli.add_argument("--yaw", type=float, default=0, help="Left from +Y in degrees")
    cli.add_argument("--lens", type=float, default=28)
    cli.add_argument("--noon", action="store_true")
    cli.add_argument(
        "--sun",
        nargs=3,
        type=float,
        metavar=("X", "Y", "Z"),
        help="Vector towards the sun, Z up",
    )
    cli.add_argument("--energy", type=float, help="Sun strength in W/m²")
    cli.add_argument("--samples", type=int, default=48)
    args = cli.parse_args(sys.argv[sys.argv.index("--") + 1 :])
    if args.sun and not any(args.sun):
        cli.error("Sun vector is zero")
    if args.output.exists() or args.output.suffix.lower() != ".png":
        cli.error("Use a new PNG filename")
    start = time.monotonic()
    daylight(args.noon)
    camera_setup()
    scene.camera.location = args.camera
    scene.camera.name = f"Eye at {args.camera[2]:.2f} m"
    scene.camera.rotation_euler = (radians(90 + args.pitch), 0, radians(args.yaw))
    scene.camera.data.lens = args.lens
    sun = next(o for o in scene.objects if o.type == "LIGHT")
    if args.sun:
        sun.location = args.sun
        sun.rotation_euler = Vector(args.sun).to_track_quat("Z", "Y").to_euler()
    if args.energy is not None:
        sun.data.energy = args.energy
    scene.cycles.samples = args.samples
    scene.cycles.adaptive_min_samples = min(12, args.samples)
    if args.full:
        c = args.full
        landscape(c / "base", c / "detail", c / "face")
    else:
        load(args.model)
    print("camera", list(scene.camera.location), "sun", sun.data.energy, flush=True)
    args.output.parent.mkdir(exist_ok=True, parents=True)
    still(args.output.resolve())
    print(f"Total scene setup and render: {time.monotonic() - start:.1f} s")


if __name__ == "__main__":
    main()
