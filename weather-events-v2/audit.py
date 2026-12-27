"""Encode and separately check source and decoded frames. No external files."""

import csv
import json
import subprocess as sp
import sys
from hashlib import sha256

import numpy as np

from render import OUT, VIDEO, N
from weather import CUES, EFFECTS, FPS, ROOT, controls

QA = ROOT / "checks"
QA.mkdir(exist_ok=True)
RATES = [3420, 1060, 1450, 2850, 1690, 2140]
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
    times = np.arange(N) / FPS
    lightning = np.array([controls(scene, t)[EFFECTS.index("bolt")] for t in times]) > 0
    starts = np.diff(lightning.astype(int), prepend=0) > 0
    windows = []
    for start in range(N - FPS + 1):
        w = slice(start, start + FPS)
        counts = [int(np.sum(f[w])) for f in (general, red, rapid, starts)]
        bound = int(np.sum(arr["max_saturated_px"][w]))
        invalid = (
            counts[0] > 3
            or counts[1] > 3
            or counts[2] > 0
            or counts[3] > 1
            or bound > AREA
        )
        windows.append([start, start + FPS - 1, *counts, bound, int(invalid)])
    with (QA / f"{name}-windows.csv").open("w") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(
            "from,to,general,red,rapid_frames,bolt_starts,saturated_upper_px,fail".split(
                ","
            )
        )
        wr.writerows(windows)
    worst = np.asarray(windows).max(axis=0)
    return dict(
        peak_general=int(worst[2]),
        peak_red=int(worst[3]),
        peak_bolts=int(worst[5]),
        peak_saturated=int(worst[6]),
        failed_windows=sum(row[-1] for row in windows),
        peak_reversal_px=int(max(arr["max_reversal_px"])),
        peak_fast_px=int(max(arr["max_fast_px"])),
        frame_jumps=np.flatnonzero(bad).tolist(),
        max_rgb_delta=round(float(max(signal)), 5),
        max_light_delta=round(float(max(abs(np.diff(y)))), 5),
    )


def validate(scene):
    raw = OUT / f"{scene}.rgb"
    assert raw.stat().st_size == 960 * 540 * 3 * N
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
            str(raw),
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
        check=True,
    )
    with raw.open("rb") as src:
        source = analyse(scene, "raw", src)
    with sp.Popen(
        [*BASE, "-i", str(dst), "-pix_fmt", "rgb24", "-f", "rawvideo", "-"],
        stdout=sp.PIPE,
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
        10.0,
    )
    times = [float(row["best_effort_timestamp_time"]) for row in probe["frames"]]
    assert np.max(abs(np.array(times) - np.arange(N) / FPS)) < 0.000001
    path = OUT / f"{scene}.csv"
    (QA / f"{scene}-times.csv").write_bytes(path.read_bytes())
    timing = np.loadtxt(path, delimiter=",", skiprows=1)
    assert np.all(timing[:, 0] == np.arange(N)) and np.all(timing[:, 1:] > 0)
    event, day = timing[:, 1:].sum(axis=0)
    result = dict(
        scene=scene,
        event_s=round(float(event), 4),
        day_s=round(float(day), 4),
        ratio=round(float(event / day), 4),
        raw=source,
        movie=decoded,
        sha256=sha256(dst.read_bytes()).hexdigest(),
        frames=len(times),
    )
    print(json.dumps(result), flush=True)
    (QA / f"{scene}.json").write_text(json.dumps(result, indent=2) + "\n")
    assert event <= 2 * day
    for q in (source, decoded):
        assert q["failed_windows"] == 0 and not q["frame_jumps"]


if __name__ == "__main__":
    for scene in map(int, sys.argv[1:]) if len(sys.argv) > 1 else CUES:
        validate(scene)
