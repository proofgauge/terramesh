"""Wall time for one warm draw, frame preparation included, encoding excluded."""

import argparse, csv, time
from pathlib import Path
from statistics import median
import terramesh
from views import NAMES, View


def clock(fn):
    start = time.perf_counter()
    fn()
    return time.perf_counter() - start


def measure(width, out):
    scene = terramesh.generate_terrain("fjord-coast", seed=42, resolution=192)

    def ordinary():
        return terramesh.render_terrain(
            scene, width=width, height=width * 9 // 16, show_hud=False
        )

    ordinary()
    rows = []
    for name in NAMES:
        with View(name) as v, View(name, mode="day") as neutral:
            v.draw(0.5, width)
            neutral.draw(0.5, width)
            for rep, u in enumerate((0, 0.25, 0.5, 0.75, 1)):

                def test():
                    return v.draw(u, width)

                def day():
                    return neutral.draw(u, width)

                tasks = [ordinary, test, day]
                if rep % 2:
                    tasks.reverse()
                result = {f: clock(f) for f in tasks}
                base = result[ordinary]
                dt = result[test]
                equal = result[day]
                rows.append((name, u, width, base, dt, equal, dt / base, dt / equal))
        print(
            name,
            round(median(x[-2] for x in rows[-5:]), 3),
            round(max(x[-2] for x in rows[-5:]), 3),
            flush=True,
        )
    with Path(out).open("x", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "scene fraction width ordinary_s draw_s same_day_s vs_ordinary vs_same_day".split()
        )
        for row in rows:
            w.writerow([row[0], *(round(k, 6) for k in row[1:])])
    if max(row[-2] for row in rows) > 1.5:
        raise RuntimeError("Day budget exceeded")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("--width", type=int, default=768)
    args = p.parse_args()
    measure(args.width, args.out)
