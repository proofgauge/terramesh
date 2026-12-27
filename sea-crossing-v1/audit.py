"""Encode and separately check source and decoded frames. No external files."""

import csv
import json
import resource
import subprocess as sp
import sys
from hashlib import sha256
from tempfile import TemporaryFile
from time import perf_counter

import numpy as np
from PIL import Image

from crossing import FPS, ROOT, N, image

OUT = ROOT / "build"
VIDEO = OUT / "show"
VIDEO.mkdir(exist_ok=True)
QA = ROOT / "checks"
QA.mkdir(exist_ok=True)
RATES = [3920, 4260, 4010, 4610]
BASE = ["ffmpeg", "-nostdin", "-loglevel", "error", "-y", "-threads", "2"]
AREA = 320 * 240 // 4


def analyse(scene, kind, stream):
    name = f"{scene}-{kind}"
    table = QA / f"{name}.csv"
    with table.open("wb") as dst:
        sp.run([str(OUT / "analyse")], stdin=stream, stdout=dst, check=True)
    arr = np.genfromtxt(table, delimiter=",", names=True)
    assert len(arr) == N and np.all(np.arange(N) == arr["frame"])
    signal = arr["mean_diff_rgb"]
    y = arr["mean_y"]
    # Whole-frame cuts, pulses and out-and-back errors on a single frame.
    bad = (signal > 0.13) | (np.abs(np.diff(y, prepend=y[0])) > 0.07)
    bad[1:-1] |= (
        np.minimum(signal[1:-1], signal[2:])
        > 0.032 + 2.2 * np.maximum(signal[:-2], np.r_[signal[3:], signal[-1]])
    ) & (np.abs((y[:-2] + y[2:]) * 0.5 - y[1:-1]) > 0.012)
    general = arr["max_reversal_px"] > AREA
    red = arr["max_red_px"] > AREA
    rapid = arr["max_fast_px"] > AREA
    # Bound any red transition via *all* saturated pixels seen in a second.
    # Even without a measured transition, check their union's upper bound.
    windows = []
    for start in range(N - FPS + 1):
        w = slice(start, start + FPS)
        counts = [int(np.sum(f[w])) for f in (general, red, rapid)]
        bound = int(np.sum(arr["max_saturated_px"][w]))
        invalid = counts[0] > 3 or counts[1] > 3 or counts[2] > 0 or bound > AREA
        windows.append([start, start + FPS - 1, *counts, bound, int(invalid)])
    with (QA / f"{name}-windows.csv").open("w") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(["from", "to", "general", "red", "rapid_frames", "saturated_upper_px", "fail"])
        wr.writerows(windows)
    worst = np.asarray(windows).max(axis=0)
    return {
        "peak_general": int(worst[2]),
        "peak_red": int(worst[3]),
        "peak_rapid": int(worst[4]),
        "peak_saturated": int(worst[5]),
        "failed_windows": sum(row[-1] for row in windows),
        "peak_reversal_px": int(max(arr["max_reversal_px"])),
        "peak_fast_px": int(max(arr["max_fast_px"])),
        "frame_jumps": np.flatnonzero(bad).tolist(),
        "max_rgb_delta": round(float(max(signal)), 5),
        "max_light_delta": round(float(max(abs(np.diff(y)))), 5),
    }


def validate(scene, raw, timing):
    assert raw.tell() == 960 * 540 * 3 * N
    raw.seek(0)
    dst = VIDEO / f"{scene}.mp4"
    sp.run(
        [
            *BASE,
            "-f",
            "rawvideo",
            "-pix_fmt",
            "rgb24",
            "-video_size",
            "960x540",
            "-framerate",
            "24",
            "-i",
            "-",
            "-an",
            "-map_metadata",
            "-1",
            "-c:v",
            "libx264",
            "-b:v",
            f"{RATES[scene - 1]}k",
            "-threads",
            "2",
            "-preset",
            "slow",
            "-pix_fmt",
            "yuv420p",
            "-movflags",
            "+faststart",
            str(dst),
        ],
        stdin=raw,
        check=True,
    )
    raw.seek(0)
    source = analyse(scene, "raw", raw)
    with sp.Popen(
        [*BASE, "-i", str(dst), "-pix_fmt", "rgb24", "-f", "rawvideo", "-"], stdout=sp.PIPE
    ) as p:
        decoded = analyse(scene, "movie", p.stdout)
    assert p.returncode == 0
    probe = json.loads(
        sp.check_output(
            [
                "ffprobe",
                "-loglevel",
                "error",
                "-show_streams",
                "-show_frames",
                "-select_streams",
                "v:0",
                "-show_entries",
                "frame=best_effort_timestamp_time",
                "-of",
                "json",
                str(dst),
            ]
        )
    )
    st = probe["streams"][0]
    assert (st["width"], st["height"], st["avg_frame_rate"], float(st["duration"])) == (
        960,
        540,
        "24/1",
        8.0,
    )
    times = [float(row["best_effort_timestamp_time"]) for row in probe["frames"]]
    assert np.max(abs(np.array(times) - np.arange(N) / FPS)) < 0.000001
    timing = np.asarray(timing)
    assert np.all(timing[:, 0] == np.arange(N))
    assert (timing[:, 1:3] > 0).all()
    assert timing[:, 4].max() <= 0.01
    assert (timing[:, 3] > 0).all() if scene == 3 else (timing[:, 3] == 0).all()
    result = {
        "scene": scene,
        "frames": len(times),
        "raw": source,
        "movie": decoded,
        "sha256": sha256(dst.read_bytes()).hexdigest(),
        "mean_seconds": round(float(timing[:, 1].mean()), 5),
        "max_seconds": round(float(timing[:, 1].max()), 5),
        "peak_RSS_MiB": round(float(timing[:, 2].max()) / 1024, 2),
        "stance_error_m": float(timing[:, 4].max()),
        "figures": int(timing[:, 3].max()),
    }
    print(json.dumps(result), flush=True)
    (QA / f"{scene}.json").write_text(json.dumps(result, indent=2) + "\n")
    for q in (source, decoded):
        assert q["failed_windows"] == 0 and not q["frame_jumps"]
        assert q["peak_general"] == q["peak_red"] == 0


def movie(scene):
    with TemporaryFile(dir=OUT) as raw, (QA / f"{scene}-times.csv").open("w") as f:
        timing = []
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(["frame", "seconds", "peak_rss_KiB", "people", "stance_error_m", "triangles"])
        hashes = set()
        for i in range(N):
            report = {}
            start = perf_counter()
            a = image(scene, i / FPS, samples=2, report=report)
            elapsed = perf_counter() - start
            hashes.add(sha256(a).digest())
            row = [
                i,
                round(elapsed, 6),
                resource.getrusage(0).ru_maxrss,
                report["people"],
                report["stance_error_m"],
                report["triangles"],
            ]
            timing.append(row)
            wr.writerow(row)
            raw.write(a)
            if i % 32 == 0:
                print(scene, *row, flush=True)
                f.flush()
        assert len(hashes) == N
        validate(scene, raw, timing)


def stills():
    with (QA / "stills.csv").open("w") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(["picture", "shot", "second", "seconds", "peak_rss_KiB"])
        for i, (scene, t) in enumerate(
            [(1, 1.5), (1, 7.625), (2, 2.75), (2, 7.375), (3, 1.125), (3, 5.25), (4, 2.25), (4, 6.75)], 1
        ):
            start = perf_counter()
            a = image(scene, t, pixels=1600, samples=4)
            elapsed = perf_counter() - start
            Image.fromarray(a).save(VIDEO / f"{i:02d}.jpg", quality=94, subsampling=0, optimize=True)
            row = (i, scene, t, round(elapsed, 6), resource.getrusage(0).ru_maxrss)
            print(*row, flush=True)
            wr.writerow(row)


if __name__ == "__main__":
    for key in sys.argv[1:] or ["1", "2", "3", "4", "stills"]:
        if key == "stills":
            stills()
        elif key in ("1", "2", "3", "4"):
            movie(int(key))
        else:
            raise SystemExit("specify 1, 2, 3, 4, stills")
