"""Independently re-render a selection of frames, then check every frame for whole-screen pulses."""

import csv
import sys
import subprocess as sp
from hashlib import sha256
import json
import numpy as np
from weather import ROOT, CUES, FPS, frame

QA = ROOT / "checks"
OUT = ROOT / "build"
N = 10 * FPS
H, W = 540, 960
lut = np.arange(256, dtype=np.float32) / 255
lut = np.where(lut <= 0.04045, lut / 12.92, ((lut + 0.055) / 1.055) ** 2.4)


def inspect(stream):
    previous = None
    largest = 0.0
    repeats = []
    for i in range(N):
        b = stream.read(W * H * 3)
        image = np.frombuffer(b, dtype=np.uint8).reshape(H, W, 3)
        y = (
            lut[image[:, :, 0]] * 0.2126
            + lut[image[:, :, 1]] * 0.7152
            + lut[image[:, :, 2]] * 0.0722
        )
        if previous is not None:
            delta = y - previous
            count = max(np.count_nonzero(delta >= 0.1), np.count_nonzero(delta <= -0.1))
            largest = max(largest, count / (H * W))
            if np.array_equal(y, previous):
                repeats.append(i)
        previous = y
    assert not stream.read(1)
    assert largest < 1.0 and not repeats, (largest, repeats)
    return largest, len(repeats)


def check(i):
    with (OUT / f"{i}.rgb").open("rb") as f:
        for k in (0, 91, 219):
            f.seek(k * H * W * 3)
            saved = np.frombuffer(f.read(W * H * 3), np.uint8).reshape(H, W, 3)
            rerun = frame(i, k / FPS)
            np.testing.assert_array_equal(saved, rerun)
        f.seek(0)
        source = inspect(f)
    movie = OUT / "show" / f"{i}.mp4"
    result = json.loads((QA / f"{i}.json").read_text())
    assert result["sha256"] == sha256(movie.read_bytes()).hexdigest()
    with sp.Popen(
        [
            "ffmpeg",
            "-loglevel",
            "error",
            "-threads",
            "2",
            "-i",
            str(movie),
            "-pix_fmt",
            "rgb24",
            "-f",
            "rawvideo",
            "-",
        ],
        stdout=sp.PIPE,
    ) as p:
        encoded = inspect(p.stdout)
    assert p.returncode == 0
    print(i, source, encoded, flush=True)
    with (QA / f"{i}-repeat.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            [
                "scene",
                "matched_frames",
                "raw_peak_fraction",
                "raw_duplicate",
                "decoded_peak_fraction",
                "decoded_duplicate",
            ]
        )
        writer.writerow([i, "0 91 219", *source, *encoded])


if __name__ == "__main__":
    for i in map(int, sys.argv[1:]) if len(sys.argv) > 1 else CUES:
        check(i)
