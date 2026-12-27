"""Write one image, one 8 second film, or the sea field at the same time."""

import argparse
import subprocess as sp
from pathlib import Path

import numpy as np
from PIL import Image

from crossing import FPS, N, field, image


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("file", type=Path)
    cli.add_argument("--shot", type=int, choices=range(1, 5), default=3)
    cli.add_argument("--second", type=float)
    for name, default in [
        ("height", 10.5),
        ("width", 17.0),
        ("seed", 37),
        ("pixels", 960),
        ("samples", 2),
        ("threads", 4),
    ]:
        cli.add_argument("--" + name, type=type(default), default=default)
    args = cli.parse_args()
    out = args.file
    second = 4.0 if args.second is None else args.second
    if not 0 <= second <= 8:
        cli.error("second must be in [0,8]")
    mode = out.suffix.lower()
    shape = {"seed": args.seed, "height_m": args.height, "width_m": args.width}
    render = dict(
        **shape, shot=args.shot, pixels=args.pixels, samples=args.samples, threads=args.threads
    )
    if mode == ".npz":
        t = (args.shot - 1) * 8 + second
        x, y = np.linspace(-64, 64, 513, dtype="f"), np.linspace(-60, 200, 521, dtype="f")
        np.savez_compressed(
            out, x=x, y=y, time_s=t, **shape, **field(x[None, :], y[:, None], t, **shape)
        )
    elif mode == ".mp4":
        if args.second is not None:
            cli.error("mp4 covers the whole shot, omit --second")
        initial = image(second=0, **render)
        with sp.Popen(
            [
                "ffmpeg",
                "-nostdin",
                "-loglevel",
                "error",
                "-n",
                "-f",
                "rawvideo",
                "-pix_fmt",
                "rgb24",
                "-s",
                f"{initial.shape[1]}x{initial.shape[0]}",
                "-framerate",
                str(FPS),
                "-i",
                "-",
                "-an",
                "-c:v",
                "libx264",
                "-crf",
                "17",
                "-pix_fmt",
                "yuv420p",
                "-movflags",
                "+faststart",
                str(out),
            ],
            stdin=sp.PIPE,
        ) as proc:
            for i in range(N):
                proc.stdin.write(initial if i == 0 else image(second=i / FPS, **render))
        if proc.returncode:
            raise SystemExit(proc.returncode)
    elif mode in (".png", ".jpg"):
        Image.fromarray(image(second=second, **render)).save(out, quality=96)
    else:
        cli.error("use .mp4, .png, .jpg or .npz")


if __name__ == "__main__":
    main()
