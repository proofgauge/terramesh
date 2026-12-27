"""Timed effects. Source frames are deterministic RGB8, Z up, +Y forward."""

import argparse
import ctypes as ct
from pathlib import Path
from threading import Lock

import numpy as np

ROOT = Path(__file__).resolve().parent
lib = ct.CDLL(str(ROOT / "build/events.so"))
arr = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
rgb = np.ctypeslib.ndpointer(dtype=np.uint8, flags="C_CONTIGUOUS")
lib.render.argtypes = [ct.c_int] * 3 + [ct.c_float, arr, rgb, ct.c_int]
lib.render.restype = ct.c_float
lib.camera.argtypes = [ct.c_int, arr]
lib.camera.restype = None
lib.ground.argtypes = [ct.c_int, ct.c_float, ct.c_float]
lib.ground.restype = ct.c_float
lock = Lock()
EFFECTS = "swell rain spray dark fracture slide dust flood sand column flame snow fog bow bolt".split()
# Strength, first second, last second, envelope. A hold persists after the end.
CUES = {
    1: dict(
        swell=(1, 5.7, 7.4, "fall"), rain=(1, 5.8, 7, "fall"), spray=(1, 6, 7.3, "fall")
    ),
    2: dict(dark=(1, 0, 10, "eclipse")),
    3: dict(
        fracture=(1, 1.2, 5.8, "rise"),
        slide=(1, 1.3, 6.4, "rise"),
        dust=(1, 1.38, 9.61, "pulse"),
    ),
    4: dict(flood=(1, 0.2, 9.8, "rise"), rain=(0.89, 0, 10, "level")),
    5: dict(
        sand=(1, 0, 5.8, "pulse"),
        column=(1, 1.4, 8, "pulse"),
        flame=(1, 5, 7.5, "rise"),
    ),
    6: dict(
        snow=(1, 2.2, 5.5, "fall"),
        fog=(0.88, 0, 6.81, "pulse"),
        bow=(1, 5.1, 8.8, "rise"),
        bolt=(0.93, 3.81, 4.43, "bolt"),
    ),
}
FPS = 24
TIMES = [(2.2, 9.3), (0.2, 5), (0.52, 5.5), (0.1, 9.52), (1.31, 8.52), (4.12, 9.6)]


def smooth(t):
    t = max(0.0, min(t, 1.0))
    return t * t * (3 - 2 * t)


def controls(scene, seconds, cues=None, day=False):
    if scene not in CUES or not np.isfinite(seconds):
        raise ValueError("Invalid scene or time")
    tracks = CUES[scene]
    cues = cues or {}
    if set(cues) - tracks.keys():
        raise ValueError("Unsupported cue for scene")
    values = np.zeros(len(EFFECTS), np.float32)
    for k, spec in tracks.items():
        supplied = cues.get(k, spec[:3])
        power, start, end = supplied[:3]
        if len(supplied) not in (3, 4) or (
            len(supplied) == 4 and supplied[3] != "window"
        ):
            raise ValueError("Expected power, start, end and optional window")
        if not (
            0 <= power <= 1 and np.isfinite([start, end]).all() and end - start >= 0.5
        ):
            raise ValueError("Power must be in [0,1], duration at least 0.5s")
        v = (seconds - start) / (end - start)
        shape = "pulse" if len(supplied) == 4 and k != "bolt" else spec[3]
        a = {
            "rise": smooth(v),
            "fall": 1 - smooth(v),
            "pulse": smooth(v * (5.17 if k == "sand" else 3.41))
            * smooth((1 - v) * 2.64),
            "eclipse": smooth(v * 2.06) * smooth((1 - v) * 2.06),
            "level": smooth(1 + v * 6) * smooth(1 + (1 - v) * 6),
            "bolt": smooth(v * 2.4) * smooth((1 - v) * 1.93),
        }[shape]
        if not day:
            values[EFFECTS.index(k)] = power * a
    return values


def view(scene):
    if scene not in CUES:
        raise ValueError("Unknown scene")
    a = np.empty(10, np.float32)
    lib.camera(scene, a)
    return a.tolist()


def ground(scene, x, y):
    if scene not in (2, 3, 5):
        raise ValueError("No fixed stand")
    with lock:
        return lib.ground(scene, x, y)


def frame(
    scene=1,
    seconds=2.2,
    width=960,
    height=540,
    cues=None,
    day=False,
    samples=1,
    measure=False,
):
    if not (16 <= width <= 7680 and 16 <= height <= 4320 and samples in (1, 2)):
        raise ValueError("Invalid resolution or ray count")
    parameters = controls(scene, seconds, cues, day)
    if scene == 5:
        _, start, end = (cues or {}).get("sand", CUES[5]["sand"])[:3]
        clock = 5.8 * max(0.0, min(1.0, (seconds - start) / (end - start)))
        parameters = np.append(parameters, np.float32(clock))
    pixels = np.empty((height, width, 3), np.uint8)
    with lock:
        depth = lib.render(scene, width, height, seconds, parameters, pixels, samples)
    return (pixels, depth) if measure else pixels


if __name__ == "__main__":
    from subprocess import PIPE, Popen

    from PIL import Image

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scene", type=int, choices=CUES)
    p.add_argument("output", type=Path)
    p.add_argument("--time", type=float)
    p.add_argument("--width", type=int, default=960)
    p.add_argument("--day", action="store_true")
    p.add_argument("--samples", type=int, default=1)
    p.add_argument(
        "--cue",
        nargs=4,
        action="append",
        default=[],
        metavar=("NAME", "STRENGTH", "START", "END"),
    )
    p.add_argument(
        "--window",
        nargs=4,
        action="append",
        default=[],
        metavar=("NAME", "STRENGTH", "START", "END"),
    )
    a = p.parse_args()
    if a.output.suffix.lower() == ".mp4" and (
        a.width % 2 or round(a.width * 9 / 16) % 2
    ):
        p.error("MP4 needs even width and height")
    args = dict(
        width=a.width,
        height=round(a.width * 9 / 16),
        cues={k: tuple(map(float, data)) for k, *data in a.cue},
        day=a.day,
        samples=a.samples,
    )
    for key, *data in a.window:
        args["cues"][key] = (*map(float, data), "window")
    if a.output.suffix.lower() == ".mp4":
        with Popen(
            [
                "ffmpeg",
                "-loglevel",
                "error",
                "-y",
                "-f",
                "rawvideo",
                "-pix_fmt",
                "rgb24",
                "-video_size",
                f"{a.width}x{args['height']}",
                "-framerate",
                "24",
                "-i",
                "-",
                "-c:v",
                "libx264",
                "-crf",
                "18",
                "-pix_fmt",
                "yuv420p",
                str(a.output),
            ],
            stdin=PIPE,
        ) as proc:
            for j in range(240):
                proc.stdin.write(frame(a.scene, (a.time or 0) + j / FPS, **args))
        if proc.returncode:
            raise RuntimeError("Encoding failed")
    else:
        t = TIMES[a.scene - 1][0] if a.time is None else a.time
        Image.fromarray(frame(a.scene, t, **args)).save(a.output, quality=96)
lib.person.argtypes = [ct.c_int, arr]
lib.person.restype = None


def people():
    result = []
    for i in range(6):
        values = np.empty(7, np.float32)
        lib.person(i, values)
        result.append(values.tolist())
    return result


lib.surface.argtypes = [arr]
lib.surface.restype = None


def coverage():
    """Surface pixels, nonzero froth, maximum alpha, integrated alpha of last frame."""
    with lock:
        values = np.empty(4, np.float32)
        lib.surface(values)
        return values.tolist()
