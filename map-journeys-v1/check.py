"""Read back exact PTS, cuts, illumination, route constraints and sizes."""

import csv
import json
import subprocess
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import cv2
import numpy as np
from gate import eye
from maps import FPS, H, N, W, names
from relief import km
from tracks import Journey, coordinates, grid, places, point


def cinematics():
    d, angle, h = np.array([eye(t) for t in np.linspace(0, 1, N)]).T
    assert np.max(np.diff(h)) < 1e-7 and abs(h[-1] - 1.7) < 1e-6
    assert np.all(np.diff(angle) > -1e-6) and np.max(np.diff(angle)) < 0.04
    assert np.max(d[:-1] / d[1:]) < 1.065
    # Forward motion only: both world distance and height must decrease.
    assert np.max(np.diff(d * np.sin(angle))) < 1e-6
    for i in range(6):
        g = grid(i)
        coords = np.array(list(places.values()))
        assert np.max(abs(g.inverse(g.xy(coords)) - coords)) < 1e-11
        j = Journey(i)
        if i == 4:
            continue
        assert np.all(np.diff(j.clock) > 0)
        assert km(j.pts[-1], point(j.anchors[-1])) < 1.0e-7
        if i == 1:
            idx, b, n = j.position(j.at * 0.835 * 0.94 + 0.024 + 0.083)
            assert n > 0.79 and km(b, j.pts[round(idx)]) < 0.1
        if i == 0:
            other = Journey(i, 0)
            assert np.max(abs(j.pts - other.pts)) > 0.02
            assert j.speed[j.ship].min() > j.speed[~j.ship].max()
        assert np.ptp(j.speed[~j.ship]) > 0.05
    coordinates()


def review(folder, k):
    mp = folder / (k + ".mp4")
    info = json.loads(
        subprocess.check_output(
            [
                "ffprobe",
                "-loglevel",
                "error",
                "-show_frames",
                "-show_streams",
                "-show_entries",
                "frame=pts_time:stream=duration,r_frame_rate,codec_type",
                "-of",
                "json",
                str(mp),
            ]
        )
    )
    frames = info["frames"]
    st = info["streams"]
    assert len(st) == 1 and st[0]["codec_type"] == "video"
    assert (
        float(st[0]["duration"]) == 8 and st[0]["r_frame_rate"] == f"{FPS}/1" and len(frames) == N
    )
    err = max(abs(float(r["pts_time"]) - i / FPS) for i, r in enumerate(frames))
    assert err < 0.000001
    cap = cv2.VideoCapture(str(mp))
    means = []
    steps = []
    red = []
    still = []
    for _ in range(N):
        ok, f = cap.read()
        assert ok and f.shape == (H, W, 3)
        v = cv2.resize(f, (360, 203), interpolation=cv2.INTER_AREA)
        if still:
            steps.append(float(cv2.absdiff(still[-1], v).mean()))
        still = [v]
        y = cv2.cvtColor(v, cv2.COLOR_BGR2GRAY)
        means.append(y.mean() / 255)
        r = v[:, :, 2].astype("f")
        red.append(np.maximum(0, r - v[:, :, 0] - v[:, :, 1]).mean() / 255)
    assert not cap.read()[0]
    cap.release()
    assert cv2.absdiff(f, cv2.imread(str(folder / (k + ".jpg")))).mean() < 12
    stats = json.loads((folder / (k + ".json")).read_text())
    dy = np.diff(means)
    flash = np.count_nonzero(
        (dy[1:] * dy[:-1] < 0) & (np.minimum(abs(dy[1:]), abs(dy[:-1])) > 0.025)
    )
    assert max(abs(dy)) < 0.08 and flash == 0 and max(abs(np.diff(red))) < 0.025, (
        k,
        max(abs(dy)),
        flash,
    )
    assert max(steps) < 32, (k, max(steps))
    assert (
        stats["frames"] == N and stats["label_height_px"] >= 36 and stats["max_marker_step_px"] < 25
    )
    row = [
        k,
        N,
        stats["setup_s"],
        stats["per_frame_s"],
        stats["night_stop_frames"],
        stats["label_height_px"],
        stats["max_marker_step_px"],
        stats["max_zoom_ratio"],
        round(max(abs(dy)), 6),
        round(max(steps), 4),
        round(err, 8),
        flash,
    ]
    print(row, flush=True)
    return row


def pack(root):
    dest = Path("preview/map-journeys-v1.zip")
    dest.parent.mkdir(exist_ok=True)
    src = [root / (k + "." + suffix) for k in names for suffix in ["jpg", "mp4"]]
    src += list(Path().glob("*.md")) + [
        Path("LICENSE"),
        Path("coordinates.csv"),
        Path("measurements.csv"),
    ]
    with ZipFile(dest, "w", compression=ZIP_DEFLATED) as z:
        for f in src:
            z.write(f, f.name)
    with ZipFile(dest) as z:
        assert not z.testzip()
        assert all(z.read(f.name) == f.read_bytes() for f in src)
    assert dest.stat().st_size <= 25000000
    print(dest.stat().st_size)


if __name__ == "__main__":
    base = Path(sys.argv[1] if len(sys.argv) > 1 else "out")
    cinematics()
    rows = [review(base, name) for name in names]
    with open("measurements.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "title",
                "frames",
                "setup_s",
                "draw_s",
                "rest_frames",
                "min_label_px",
                "step_px",
                "zoom_ratio",
                "luma_step",
                "mean_abs_diff_255",
                "pts_error_s",
                "flash",
            ]
        )
        w.writerows(rows)
    pack(base)
