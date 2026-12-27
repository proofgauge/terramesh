import argparse
import json
import subprocess
from pathlib import Path
from time import perf_counter

import cv2
import numpy as np
from maps import FPS, H, N, Plate, W, names


def scene(i, **kw):
    if i == 5:
        from gate import Gate

        return Gate()
    return Plate(i, **kw)


def overlap(a, b):
    return min(a[2], b[2]) > max(a[0], b[0]) and min(a[3], b[3]) > max(a[1], b[1])


def check(s, index):
    for group in ["rect", "boxes"]:
        for n, r in enumerate(s[group]):
            x, y, X, Y = r[:4]
            assert 0 <= x < X <= W and 0 <= y < Y <= H, (index, r)
            for q in s[group][:n]:
                assert not overlap(r, q), (index, r, q)
            if group == "boxes":
                assert y > 108 and Y < 714, (index, r)
                if s["xy"] is not None:
                    a, b = s["xy"]
                    assert np.hypot(max(x - a, a - X, 0), max(y - b, b - Y, 0)) > 25, (
                        index,
                        r,
                        a,
                        b,
                    )


def render(i, out, post=False, spread="教会"):
    start = perf_counter()
    sc = scene(i, mail=post, spread=spread)
    setup = perf_counter() - start
    stem = "letters" if post else names[i]
    out.mkdir(exist_ok=True, parents=True)
    cmd = [
        "ffmpeg",
        "-loglevel",
        "error",
        "-y",
        "-f",
        "rawvideo",
        "-pix_fmt",
        "rgb24",
        "-s",
        f"{W}x{H}",
        "-r",
        str(FPS),
        "-i",
        "-",
        "-an",
        "-c:v",
        "libx264",
        "-threads",
        "3",
        "-preset",
        "fast",
        "-crf",
        "21",
        "-pix_fmt",
        "yuv420p",
        "-movflags",
        "+faststart",
        str(out / (stem + ".mp4")),
    ]
    readings = []
    last = []
    tcost = 0.0
    text_h = H
    with subprocess.Popen(cmd, stdin=subprocess.PIPE) as p:
        for f in range(N):
            t = f / (N - 1)
            a = perf_counter()
            frame, s = sc.frame(t)
            tcost += perf_counter() - a
            check(s, f)
            assert frame.shape == (H, W, 3)
            for r in s["rect"]:
                if r[-1] != "km":
                    text_h = min(text_h, r[3] - r[1])
            readings.append((s["u"], s["zoom"], s["night"]))
            if s["xy"] is not None:
                last.append(s["xy"])
            p.stdin.write(frame.tobytes())
        p.stdin.close()
        if p.wait() != 0:
            raise RuntimeError(stem)
    cv2.imwrite(str(out / (stem + ".jpg")), frame[:, :, ::-1], [cv2.IMWRITE_JPEG_QUALITY, 93])
    u, z, night = np.array(readings).T
    assert np.all(np.diff(z) >= -1.0e-8)
    assert np.all(np.diff(u) >= -1.0e-8)
    stop = 0
    if i < 4:
        stop = int(np.sum((abs(np.diff(u)) < 1.0e-8) & (night[:-1] > 0.8)))
        assert stop >= 5, stop
    step = 0 if not last else float(np.max(np.linalg.norm(np.diff(last, axis=0), axis=1)))
    assert step < 25, step
    assert text_h >= 36
    report = dict(
        title=stem,
        setup_s=round(setup, 4),
        per_frame_s=round(tcost / N, 5),
        frames=N,
        night_stop_frames=stop,
        max_marker_step_px=round(step, 3),
        label_height_px=text_h,
        max_zoom_ratio=round(float(np.max(z[1:] / z[:-1])), 5),
    )
    (out / (stem + ".json")).write_text(json.dumps(report, indent=2) + "\n")
    print(report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("numbers", nargs="*", type=int, default=list(range(1, 7)))
    parser.add_argument("--out", type=Path, default=Path("out"))
    parser.add_argument("--post", action="store_true")
    parser.add_argument("--spread", choices=["教会", "本", "うわさ"], default="教会")
    args = parser.parse_args()
    for n in args.numbers:
        render(n - 1, args.out, args.post, args.spread)
