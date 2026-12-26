"""Build the full geometry and a compact glTF from deterministic, local inputs."""

import argparse
from pathlib import Path

import land
from bedrock import carve
from country import make_ground
from export import build
from scree import scatter
from study2 import outcrops, place_debris


def generate(run):
    run.mkdir(parents=True)
    raw, base, detail, face = (run / k for k in ("original", "base", "detail", "face"))
    for p in [raw, base]:
        p.mkdir()
    land.save_ground(raw)
    land.save_ground(base, outcrops)
    place_debris(raw, base)
    make_ground(base, detail)
    scatter(detail, detail)
    carve(base, detail, face)
    build(base, detail, face, run)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "output",
        type=Path,
        help="A new folder for the model, texture set and high-resolution render cache",
    )
    args = cli.parse_args()
    generate(args.output)
