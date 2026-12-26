"""Measure motion-compensated temporal error on all frames of the encoded shot."""

import subprocess
import sys
from pathlib import Path

import cv2
import numpy as np
from temporal import STEP, N, X, read, sample


def audit(movie, root):
    regions = {
        "foreground": np.s_[402:708, 16:538],
        "bank": np.s_[352:533, 869:1260],
        "scarps": np.s_[178:289, 964:1210],
        "valley": np.s_[156:388, 395:955],
    }
    command = [
        "ffmpeg",
        "-v",
        "error",
        "-threads",
        "2",
        "-i",
        str(movie),
        "-f",
        "rawvideo",
        "-pix_fmt",
        "gray",
        "-",
    ]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as stream:
        before = last = None
        measurements = []
        for i in range(1, N + 1):
            data = stream.stdout.read(1280 * 720)
            frame = np.frombuffer(data, np.uint8).reshape(720, 1280).astype(np.float32)
            _, z = read(root, i)
            assert frame.std() > 5 and (z > 0).all()
            if before is not None:
                assert not np.array_equal(frame, before)
                # Look right into the previous frame, rejecting the areas
                # where a nearer surface replaced a far surface or vice versa.
                x = X + STEP / z
                mask = (np.abs(sample(last, x) - z) < 0.009 * z) & (x < 1279)
                error = cv2.absdiff(frame, sample(before, x))
                values = [float(error[s][mask[s]].mean()) for s in regions.values()]
                global_change = abs(float(frame.mean() - before.mean()))
                measurements.append(values + [global_change])
                print(i - 1, i, *[round(v, 4) for v in measurements[-1]], flush=True)
            before, last = frame, z
        assert not stream.stdout.read(1)
        assert stream.wait() == 0
    m = np.array(measurements)
    assert np.isfinite(m).all() and len(m) == N - 1
    for col, field in enumerate([*regions, "brightness"]):
        a = m[:, col]
        k = int(a.argmax()) + 1
        print(
            f"{field}: median {np.median(a):.3f}, peak {a.max():.3f}/255 at {k} to {k + 1}"
        )


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
