"""Produce a clip, a still or the full contact set. Existing output is protected."""

import argparse, csv, subprocess, time
from pathlib import Path
from PIL import Image
from views import View, NAMES, MODES

FPS = 24
CODES = ("04", "06", "01", "05", "02", "03")
STILL_TIME = (
    (0.12, 0.88),
    (0.12, 0.85),
    (0.59, 0.95),
    (0.36, 0.97),
    (0.10, 0.95),
    (0.045, 0.953),
)


def movie(view, out, width=768, samples=4):
    frames = FPS * view.seconds
    args = [
        "ffmpeg",
        "-n",
        "-nostdin",
        "-loglevel",
        "error",
        "-f",
        "rawvideo",
        "-pix_fmt",
        "rgb24",
        "-s",
        f"{width}x{width*9//16}",
        "-r",
        str(FPS),
        "-i",
        "pipe:0",
        "-an",
        "-vcodec",
        "libx264",
        "-threads",
        "2",
        "-pix_fmt",
        "yuv420p",
        "-crf",
        "17",
        "-maxrate",
        "2120k",
        "-bufsize",
        "3100k",
        "-movflags",
        "+faststart",
        str(out),
    ]
    times = []
    with subprocess.Popen(args, stdin=subprocess.PIPE) as proc:
        try:
            for i in range(frames):
                t = time.perf_counter()
                data = view.draw(i / (frames - 1), width, samples)
                times.append(time.perf_counter() - t)
                proc.stdin.write(data.tobytes())
        finally:
            proc.stdin.close()
        if proc.wait():
            raise RuntimeError("encoder failed")
    return times


def still(view, out, u, width=1536, samples=4):
    pic = Image.fromarray(view.draw(u, width, samples))
    with out.open("xb") as f:
        if out.suffix == ".png":
            pic.save(f, "PNG")
        else:
            pic.save(f, "JPEG", quality=94, optimize=True, subsampling=0)


def series(folder, ids):
    folder.mkdir(exist_ok=True, parents=True)
    for i in ids:
        code = CODES[i]
        name = NAMES[i]
        clock = time.perf_counter()
        with View(name) as v:
            times = movie(v, folder / (code + ".mp4"))
            print(
                name,
                len(times),
                round(sum(times) / len(times), 4),
                round(max(times), 4),
                flush=True,
            )
            still(v, folder / (code + "b.jpg"), STILL_TIME[i][1], 1280)
        with View(name, True) as v:
            still(v, folder / (code + "a.jpg"), STILL_TIME[i][0], 1280)
        with (folder / (code + ".csv")).open("x", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(("index", "draw_s"))
            for j, v in enumerate(times):
                w.writerow((j, round(v, 6)))
        print(code, round(time.perf_counter() - clock, 1), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("name", choices=(*NAMES, "series"))
    parser.add_argument("out", type=Path)
    parser.add_argument("--person", action="store_true")
    parser.add_argument("--width", type=int, default=768)
    parser.add_argument("--at", type=float, default=0.5)
    parser.add_argument("--samples", type=int, choices=(1, 4), default=4)
    parser.add_argument("--mode", choices=MODES, default="cycle")
    args = parser.parse_args()
    if args.name == "series":
        series(args.out, range(6))
    else:
        with View(args.name, args.person, args.mode) as view:
            if args.out.suffix == ".mp4":
                movie(view, args.out, args.width, args.samples)
            elif args.out.suffix in (".jpg", ".png"):
                still(view, args.out, args.at, args.width, args.samples)
            else:
                parser.error("choose .jpg, .png or .mp4")
