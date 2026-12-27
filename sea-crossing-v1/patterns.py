"""Screen-space checks for duplicate frames, tiling and animation loops."""

import csv
import json
import subprocess
import sys
from hashlib import sha256

import numpy as np

from crossing import FPS, ROOT, N

QA = ROOT / "checks"


def unit(a):
    a = a.reshape(len(a), -1)
    a = a - a.mean(1, keepdims=True)
    length = np.linalg.norm(a, axis=1, keepdims=True)
    assert length.min() > 0, "static patch in the sampling window"
    return a / length


def distance_check(scene, path):
    patches = [[], []]
    unique = set()
    # Two fixed windows in the opposing banks, or below the horizon at sea.
    y = [414, 184, 173, 248][scene - 1]
    with subprocess.Popen(
        [
            "ffmpeg",
            "-nostdin",
            "-v",
            "error",
            "-threads",
            "2",
            "-i",
            str(path),
            "-pix_fmt",
            "gray",
            "-f",
            "rawvideo",
            "-",
        ],
        stdout=subprocess.PIPE,
    ) as ff:
        for i in range(N):
            a = np.frombuffer(ff.stdout.read(960 * 540), dtype=np.uint8).reshape(540, 960)
            unique.add(sha256(a).digest())
            for k, x in enumerate((8, 792)):
                p = a[y : y + 120, x : x + 160].astype("f")
                # Use the mixed difference to remove the horizon gradient.
                patches[k].append(np.diff(np.diff(p, axis=0), axis=1))
        assert not ff.stdout.read(1)
    assert ff.returncode == 0 and len(unique) == N
    result = []
    for k, items in enumerate(patches):
        a = np.asarray(items)
        flat = unit(a)
        temporal = flat @ flat.T
        dt = np.abs(np.subtract.outer(np.arange(N), np.arange(N)))
        t = float(temporal[dt >= FPS].max())
        spatial = []
        for axis in (1, 2):
            p = np.swapaxes(a, axis, 1)
            scores = []
            for shift in range(12, p.shape[1] // 2 + 1):
                left = unit(p[:, :-shift, ::2])
                right = unit(p[:, shift:, ::2])
                scores.append((left * right).sum(1))
            spatial.append(np.asarray(scores).max(0))
        with (QA / f"{scene}-{'left' if k == 0 else 'right'}.csv").open("w") as f:
            wr = csv.writer(f, lineterminator="\n")
            wr.writerow(["frame", "best_later_or_earlier", "best_vertical", "best_horizontal"])
            for i in range(N):
                wr.writerow([i, float(temporal[i][dt[i] >= FPS].max()), *[float(p[i]) for p in spatial]])
        s = float(np.max(spatial))
        assert s < 0.95 and t < 0.95, (scene, k, s, t)
        result.append({"temporal_max": t, "spatial_max": s})
    return {"scene": scene, "distinct": len(unique), "left": result[0], "right": result[1]}


if __name__ == "__main__":
    folder = ROOT / "build/show" if len(sys.argv) == 1 else ROOT / sys.argv[1]
    for i in range(1, 5):
        result = distance_check(i, folder / f"{i}.mp4")
        print(result, flush=True)
        (QA / f"{i}-patterns.json").write_text(json.dumps(result, indent=2) + "\n")
