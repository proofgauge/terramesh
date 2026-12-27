"""Record geometry, surface, depth and replacement-point checks without a viewer."""

import csv
import ctypes as ct
import sys

import numpy as np
from weather import CUES, EFFECTS, FPS, ROOT, arr, controls, ground, lib, people

OUT = ROOT / "build"
QA = ROOT / "checks"
QA.mkdir(exist_ok=True)
N = FPS * 10
probe = ct.CDLL(str(OUT / "measure.so"))
F, I = ct.c_float, ct.c_int


def bind(name, sig, mod=probe):
    func = getattr(mod, name)
    func.argtypes = sig
    func.restype = None
    return func


def save(name, cols, rows):
    with (QA / (name + ".csv")).open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(cols.split())
        for row in rows:
            w.writerow(
                [
                    round(float(x), 7) if isinstance(x, (float, np.floating)) else x
                    for x in row
                ]
            )


def compare():
    old = ct.CDLL(str(OUT / "previous.so"))
    methods = [bind("shapes", [I, F, arr, arr], mod) for mod in (old, probe)]
    rows = []
    for scene in CUES:
        for t in (0, 2.2, 5.5, 9.5):
            values = np.append(controls(scene, t), np.float32(min(t, 5.8)))
            data = np.zeros((2, 4, 5), np.float32)
            for j, fn in enumerate(methods):
                fn(scene, t, values, data[j])
            for i, name in enumerate(["background", "land_total", "moving", "water"]):
                a, b = data[:, i, :]
                same = np.array_equal(a[:2], b[:2]) and np.allclose(
                    a[2:], b[2:], atol=1e-5, rtol=0
                )
                keep = i in (0, 3) or i == 1 and scene != 4 or i == 2 and scene == 4
                if keep:
                    assert same, (scene, t, name, a, b)
                rows.append([scene, t, name, int(keep), int(same), *a, *b])
    save(
        "dimensions",
        "scene seconds group preserve equal v1_vertices v1_faces v1_x_m v1_y_m v1_z_m v2_vertices v2_faces v2_x_m v2_y_m v2_z_m",
        rows,
    )
    print("retained geometry", sum(r[3] for r in rows), "of", len(rows))


def terrain():
    layers = np.zeros(12, np.float32)
    bind("strata", [arr])(layers)
    assert layers[0] >= 10 and np.all((layers[1:] >= 0.15) & (layers[1:] <= 1.5))
    assert np.unique(layers[1:]).size == 11
    save(
        "layers",
        "slot depth_m thickness_m",
        [[i, layers[0], z] for i, z in enumerate(layers[1:])],
    )
    house = bind("survey", [F, arr, arr])
    sand = bind("loss", [F, F, arr])
    water = np.zeros((N, 3, 6), np.float32)
    dust = np.zeros((N, 4), np.float32)
    for i in range(N):
        t = i / FPS
        house(t, controls(4, t), water[i])
    for i in range(N):
        t = i / FPS
        sand(min(t, 5.8), controls(5, t)[EFFECTS.index("sand")], dust[i])
    save(
        "levels",
        "frame feature x_m y_m top_m stone_m surface_m sight_error_m",
        [
            [i, k, *a]
            for i, row in enumerate(water)
            for k, a in zip(["road", "wall", "roof"], row)
        ],
    )
    save(
        "visibility",
        "frame front_m horizon_alpha distant_alpha near_alpha",
        [[i, *a] for i, a in enumerate(dust)],
    )
    hidden = water[:, :, 4] > water[:, :, 3]
    assert not hidden[0].any() and np.all(hidden[-1])
    assert np.max(abs(water[:, :, 2] - water[:, :, 3])) < 0.002
    assert np.max(water[:, :, 5]) < 0.012
    losses = dust[:, 1:] > 0.95
    assert np.all(losses.any(axis=0))
    for series in [hidden, losses]:
        frames = np.argmax(series, axis=0)
        print("first crossings", frames, frames / FPS)
        assert np.all(np.diff(frames) > 0)


def stands():
    lib.sole.argtypes = [I] + [F] * 4
    lib.sole.restype = F
    rows = []
    for j, (scene, x, y, a, h, color, trim) in enumerate(people()):
        i = int(scene)
        z = ground(i, x, y)
        error = lib.sole(i, x, y, a, z)
        assert error <= 0.01 and np.isfinite(z)
        rows.append(
            [i, j, x, y, z, a, h, f"{int(color):06x}", f"{int(trim):06x}", 1000 * error]
        )
    for j in (5, 6, 7):
        assert len(set(r[j] for r in rows)) == 6
    save(
        "people",
        "scene style x_m y_m z_m yaw_deg height_m robe_rgb trim_rgb probe_170cm_error_mm",
        rows,
    )


def breakers():
    f = bind("crests", [F, arr, arr])
    q = np.zeros((N, 3), np.float32)
    for i, a in enumerate(q):
        f(i / FPS, controls(1, i / FPS), a)
    n = (q > 0).sum(axis=1)
    save(
        "breakers",
        "frame phase0 phase1 phase2 count",
        [[k, *map(int, a), n[k]] for k, a in enumerate(q)],
    )
    print("crests", int(min(n[:137])), int(max(n)), flush=True)
    assert max(n) <= 2 and min(n[:137]) >= 1


def sea():
    data = np.loadtxt(OUT / "surface.csv", delimiter=",", skiprows=1)
    i, a, b, alpha, total = data.T
    assert np.array_equal(i, np.arange(N))
    assert np.all(a > 0) and np.all(b <= 0.2 * a) and np.all(alpha <= 0.705)
    assert np.all((b / a)[i / FPS <= 5.7] >= 0.10)
    assert np.all(b[i / FPS >= 7.4] == 0)
    save(
        "foam",
        "frame sea_px covered_px alpha_peak integrated_alpha area_percent",
        [[int(k), int(x), int(y), z, h, 100 * y / x] for k, x, y, z, h in data],
    )
    print("maximum area, opacity", max(b / a), max(alpha))


if __name__ == "__main__":
    stands()
    terrain()
    if "--compare" in sys.argv:
        compare()
    if "--sea" in sys.argv:
        breakers()
        sea()
