"""Decode the actual deliverables. Report sudden changes, single-frame reversals and camera continuity."""

import argparse, csv, json, subprocess
from pathlib import Path
import numpy as np
from PIL import Image
from views import NAMES, SECONDS, camera
from render import CODES, FPS


def safety(frames):
    previous = None
    delta = None
    stat = dict(
        bright_area=0.0,
        mean_change=0.0,
        panel_reversal=0.0,
        global_reversal=0.0,
        flashes=0,
        jumps=0,
        duplicates=0,
    )
    for image in frames:
        y = image.astype(np.int16)
        if previous is not None:
            change = y - previous
            if not np.any(change):
                stat["duplicates"] += 1
            f = np.abs(change)
            area = (f >= 26).mean()
            stat["bright_area"] = max(stat["bright_area"], area)
            stat["mean_change"] = max(stat["mean_change"], f.mean())
            if area >= 0.25:
                stat["flashes"] += 1
            if delta is not None:
                # Only count changes that return towards the previous level immediately.
                rev = np.maximum(
                    np.minimum(-change, delta), np.minimum(change, -delta)
                ).clip(0)
                a = rev.mean()
                h, w = rev.shape
                panel = rev.reshape(h // 24, 24, w // 24, 24).mean(axis=(1, 3)).max()
                stat["global_reversal"] = max(stat["global_reversal"], a)
                stat["panel_reversal"] = max(stat["panel_reversal"], panel)
                if panel >= 26:
                    stat["flashes"] += 1
                if a >= 6 or f.mean() >= 26:
                    stat["jumps"] += 1
            delta = change
        previous = y
    return {
        k: round(float(v), 6) if isinstance(v, (np.floating, float)) else v
        for k, v in stat.items()
    }


def clip(path, i):
    count = SECONDS[i] * FPS
    meta = json.loads(
        subprocess.check_output(
            ["ffprobe", "-loglevel", "error", "-show_streams", "-of", "json", str(path)]
        )
    )
    assert len(meta["streams"]) == 1
    v = meta["streams"][0]
    assert (v["width"], v["height"], v["r_frame_rate"], v["codec_name"]) == (
        768,
        432,
        "24/1",
        "h264",
    )
    assert float(v["duration"]) == SECONDS[i]

    def read(proc):
        size = 768 * 432
        for _ in range(count):
            yield np.frombuffer(proc.stdout.read(size), np.uint8).reshape(432, 768)
        assert not proc.stdout.read(1)

    with subprocess.Popen(
        [
            "ffmpeg",
            "-v",
            "error",
            "-nostdin",
            "-threads",
            "1",
            "-i",
            str(path),
            "-vf",
            "scale=in_range=tv:out_range=pc:flags=accurate_rnd",
            "-pix_fmt",
            "gray",
            "-threads",
            "1",
            "-f",
            "rawvideo",
            "pipe:1",
        ],
        stdout=subprocess.PIPE,
    ) as proc:
        report = safety(read(proc))
        assert not proc.wait()
    track = np.array([camera(i, j / (count - 1)) for j in range(count)])
    xyz = track[:, :3]
    d = track[:, 3:6] - xyz
    d /= np.linalg.norm(d, axis=1)[:, None]
    ratios = []
    for group in (xyz, d):
        v = np.diff(group, axis=0)
        ratios.append(
            np.linalg.norm(np.diff(v, axis=0), axis=1).max()
            / max(1.0e-9, np.linalg.norm(v, axis=1).max())
        )
    report["relative_accel"] = round(max(ratios), 6)
    if max(ratios) > 0.10:
        report["jumps"] += 1
    return dict(name=NAMES[i], frames=count, **report)


def negative():
    base = np.full((432, 768), 80, np.uint8)
    change = base.copy()
    change[30:150, 70:210] += 80
    assert safety([base, base + 60, base])["flashes"] > 0
    assert safety([base, change, base])["flashes"] > 0
    assert safety([base, base + 18, base])["jumps"] > 0
    assert not safety([base, base + 1, base + 2])["jumps"]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--only", nargs="+", choices=NAMES)
    opt = p.parse_args()
    negative()
    rows = []
    for name in opt.only or NAMES:
        i = NAMES.index(name)
        for suffix in ["a", "b"]:
            with Image.open(opt.folder / (CODES[i] + suffix + ".jpg")) as im:
                assert im.size == (1280, 720) and not im.getexif()
                im.verify()
        row = clip(opt.folder / (CODES[i] + ".mp4"), i)
        print(row, flush=True)
        assert row["flashes"] == row["jumps"] == 0
        rows.append(row)
    if opt.out:
        with opt.out.open("x", newline="") as f:
            w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
