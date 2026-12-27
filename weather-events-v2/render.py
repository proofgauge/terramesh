"""Render the demonstration and its paired daylight baseline before encoding."""

import csv
import sys
from time import perf_counter

from PIL import Image

from weather import CUES, FPS, ROOT, TIMES, frame, coverage

OUT = ROOT / "build"
VIDEO = OUT / "show"
VIDEO.mkdir(exist_ok=True, parents=True)
N = 10 * FPS


def make(scene):
    # Prebuild both variants. No per-frame measurements include I/O.
    for day in (True, False):
        frame(scene, 0, day=day)
    result = []
    foam = []
    raw = OUT / f"{scene}.rgb"
    with raw.open("wb") as stream:
        for i in range(N):
            elapsed = []
            for day in (bool(i % 2), not bool(i % 2)):
                before = perf_counter()
                pixels = frame(scene, i / FPS, day=day)
                elapsed.append(perf_counter() - before)
                if not day:
                    actual = pixels
                    if scene == 1:
                        foam.append((i, *coverage()))
            stream.write(actual)
            if i % 2:
                elapsed.reverse()
            result.append((i, *elapsed))
            if i % 48 == 47:
                print(scene, i + 1, flush=True)
    if foam:
        with (OUT / "surface.csv").open("w") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["frame", "sea_px", "foam_px", "max_alpha", "alpha_sum"])
            w.writerows(foam)
    totals = [sum(row[k] for row in result) for k in (1, 2)]
    with (OUT / f"{scene}.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["frame", "events_s", "day_s"])
        writer.writerows(result)
    print("render seconds", scene, totals, totals[0] / totals[1], flush=True)
    for letter, t in zip("ab", TIMES[scene - 1]):
        img = frame(scene, t, width=1600, height=900, samples=2)
        Image.fromarray(img).save(
            VIDEO / f"{scene}{letter}.jpg", quality=94, subsampling=0
        )
    assert totals[0] <= 2 * totals[1], "excess cost"


if __name__ == "__main__":
    for i in map(int, sys.argv[1:]) if len(sys.argv) > 1 else CUES:
        make(i)
