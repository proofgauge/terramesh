"""From the projected centroids in actual sky pixels back to angular separations."""

import csv, math, sys
from pathlib import Path
from unittest.mock import patch
import numpy as np
from views import View, camera
import vault


def location(view, u, width):
    # Difference with the same sky with the catalogue disabled isolates the stars,
    # including all attenuation, terrain silhouettes, supersampling and quantization.
    img = view.draw(u, width, 4).astype(float)
    with patch.object(vault, "batch", return_value=np.zeros((0, 5), np.float32)):
        sky = view.draw(u, width, 4)
    delta = (img - sky).mean(2)
    h, w = delta.shape
    c = camera(1, u)
    aim = np.array(c[3:6]) - np.array(c[:3])
    aim /= np.linalg.norm(aim)
    right = np.cross(aim, [0, 0, 1])
    right /= np.linalg.norm(right)
    up = np.cross(right, aim)
    pixel = 36 / width
    directions = vault.independent(u)
    r, s, t = (directions @ np.stack((right, up, aim), axis=1)).T
    xp = w * 0.5 + c[6] / pixel * r / t - 0.5
    yp = h * 0.5 - c[6] / pixel * s / t - 0.5
    inside = (
        (t > 0)
        & (xp > 5)
        & (yp > 5)
        & (xp < w - 6)
        & (yp < h - 6)
        & (directions[:, 2] > 0)
    )
    bright = inside & (vault.catalog()[:, 5] < 4.5)
    errors = []
    for i in np.flatnonzero(bright):
        x, y = xp[i], yp[i]
        if np.count_nonzero(inside & ((xp - x) ** 2 + (yp - y) ** 2 < 6**2)) != 1:
            continue
        xx, yy = round(x), round(y)
        patch_y, patch_x = np.mgrid[yy - 2 : yy + 3, xx - 2 : xx + 3]
        scale = delta[patch_y, patch_x]
        if scale.sum() <= 0:
            continue
        fx = (patch_x * scale).sum() / scale.sum() + 0.5 - w * 0.5
        fy = h * 0.5 - (patch_y * scale).sum() / scale.sum() - 0.5
        seen = aim * c[6] + (right * fx + up * fy) * pixel
        seen /= np.linalg.norm(seen)
        errors.append(
            math.degrees(
                math.atan2(
                    np.linalg.norm(np.cross(seen, directions[i])),
                    np.dot(seen, directions[i]),
                )
            )
        )
    assert len(errors) > 50
    assert max(errors) <= 0.2
    return len(errors), round(max(errors), 7)


def run(out):
    rows = []
    with View("stars") as v:
        for rec in vault.check():
            if rec[0] in (0, 90, 180):
                test = location(v, rec[0] / vault.SPAN, 768)
            else:
                test = ("", "")
            rows.append([*rec, *test])
            print(*rows[-1], flush=True)
    with Path(out).open("x", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            (
                "elapsed_s",
                "catalogue",
                "above_horizon",
                "max_degrees",
                "worst_HIP",
                "isolated_centroids",
                "max_centroid_degrees",
            )
        )
        w.writerows(rows)


if __name__ == "__main__":
    run(sys.argv[1])
