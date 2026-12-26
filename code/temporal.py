"""Depth-aware temporal denoising of 96 real Cycles frames in scene-linear light.

The parallel track has no camera rotation. Its image velocity is exactly the
focal length in pixels times the lateral step divided by the Cycles Z pass.
Only sub-samples of the same visible surface contribute to the filter.
"""

import sys
from functools import lru_cache
from pathlib import Path

import cv2
import numpy as np
import OpenEXR

N = 96
FX = 1280 * 28 / 36
STEP = FX * 1.5 / (N - 1)
Y, X = np.indices((720, 1280), dtype=np.float32)
cv2.setNumThreads(1)


@lru_cache(maxsize=35)
def read(root, i):
    with OpenEXR.File(str(root / f"{i:04d}.exr"), separate_channels=True) as f:
        d = f.channels()
        im = np.stack([d["ViewLayer.Combined." + c].pixels for c in "RGB"], axis=2)
        depth = d["ViewLayer.Depth.Z"].pixels
        assert np.isfinite(im).all() and (depth > 0).all()
        return im, depth


def sample(a, x):
    return cv2.remap(a, x, Y, cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)


def filtered(root, idx):
    image, z = read(root, idx)
    speed = STEP / z
    # Tight visibility gates prevent the stones smearing across their background.
    weight = np.full_like(z, 1.35)
    total = image * weight[:, :, None]
    for j in range(max(1, idx - 16), min(N, idx + 16) + 1):
        if idx == j:
            continue
        rgb, depth = read(root, j)
        x = X + (idx - j) * speed
        dz = cv2.absdiff(sample(depth, x), z)
        confidence = 1 / (1 + (dz / (z * 0.0035)) ** 2)
        confidence[(x < 0) | (x > 1279)] = 0
        confidence *= 0.5 + 0.5 * np.cos((idx - j) * np.pi / 18)
        total += sample(rgb, x) * confidence[:, :, None]
        weight += confidence
    out = total / weight[:, :, None]
    # A short effective shutter for the fastest foreground motion.
    # Never sample across a depth discontinuity.
    acc = out.copy()
    w = np.ones_like(z)
    for phase in [-0.22, -0.11, 0.11, 0.22]:
        off = X + phase * speed
        valid = (cv2.absdiff(z, sample(z, off)) < z * 0.006).astype("f")
        acc += sample(out, off) * valid[:, :, None]
        w += valid
    result = acc / w[:, :, None]
    # Very thin grass tips or newly revealed edges have few accepted samples.
    # Reconstruct their subpixel coverage with a small spatial filter.
    falloff = np.clip((5.4 - weight) / 4.1, 0, 1)[:, :, None]
    soft = cv2.GaussianBlur(result, (5, 3), 0.78, sigmaY=0.54)
    return result + falloff * (soft - result)


def process(root, out, first=1, last=N):
    out.mkdir(parents=True, exist_ok=True)
    for idx in range(first, last + 1):
        img = filtered(root, idx)
        assert np.isfinite(img).all()
        channels = {
            ch: np.ascontiguousarray(img[:, :, i], np.float16)
            for i, ch in enumerate("RGB")
        }
        OpenEXR.File({}, channels).write(str(out / f"{idx:04d}.exr"))
        print(f"{idx:04d}   linear mean {img.mean():.5f}", flush=True)


if __name__ == "__main__":
    process(Path(sys.argv[1]), Path(sys.argv[2]), *map(int, sys.argv[3:]))
