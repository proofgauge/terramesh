"""Continuous inclined descent through the map anchor to a 1.70 m eye."""

import ctypes as ct
import math
import subprocess
import tempfile
from pathlib import Path

import cv2
import numpy as np
from maps import H, W, callout, dots, info, labels, mix, track
from relief import Grid, byte, clip, ease, paint
from tracks import Journey, places


def mesh():
    rng = np.random.default_rng(731)
    U = rng.uniform
    triangles = []

    def face(q, c):
        q = np.array(q)
        n = np.cross(q[1] - q[0], q[2] - q[0])
        n = n / max(0.000001, np.linalg.norm(n))
        value = 0.72 + 0.41 * max(0, np.dot(n, [-0.61, -0.37, 0.70]))
        if n[2] < -0.8:
            value *= 0.66
        color = np.array(c) * value
        for j in range(1, len(q) - 1):
            triangles.append([*q[0], *q[j], *q[j + 1], *color])

    def box(x, y, z, w, d, h, c, top=False):
        a = np.array([[x, y, z], [x + w, y, z], [x + w, y + d, z], [x, y + d, z]])
        b = a + [0, 0, h]
        face(b, c)
        if not top:
            for k in range(4):
                face([a[k - 1], a[k], b[k], b[k - 1]], c)

    def limestone():
        return np.array([215, 178, 132]) * U(0.83, 1.13) + np.array([0, U(-7, 7), U(-7, 7)])

    def course(x, X, y, z, depth, h, avg=1.06):
        n = max(1, round((X - x) / avg + U(-0.5, 0.5)))
        v = np.r_[0, np.cumsum(U(0.55, 1.38, n))]
        v = x + v / v[-1] * (X - x)
        for a, b in zip(v[:-1], v[1:], strict=True):
            box(a, y - U(0.01, 0.07), z, b - a - 0.013, depth + 0.01, h - 0.018, limestone())

    def wall(a, b, y, d, n):
        box(a, y + 0.05, 0, b - a, d - 0.11, n * 0.55 - 0.045, [119, 91, 67])
        for i in range(n):
            course(a, b, y, i * 0.55, d, 0.55)
        course(a - 0.11, b + 0.11, y - 0.14, n * 0.55, d + 0.27, 0.23, 1.26)
        for x in np.arange(a, b - 0.55, 1.48):
            box(x, y, n * 0.55 + 0.2, 0.71, 0.67, 0.89, limestone())

    # brown mortar beds behind stone. Front towers and high portal.
    wall(-28, -9, 1.8, 2.6, 13)
    wall(9, 28, 1.8, 2.6, 13)
    for x in [-9, 4.2]:
        wall(x, x + 4.8, -2.2, 6.8, 17)
        course(x - 0.08, x + 4.88, -2.35, 7.9, 7, 0.19)
        for z in [3.37, 6.72]:
            box(x + 2.2, -2.3, z, 0.29, 0.055, 0.82, [33, 25, 18])
            box(x + 2.095, -2.36, z - 0.12, 0.52, 0.17, 0.13, limestone())
    for side in [-1, 1]:
        a, b = (-4.2, -2) if side < 0 else (2, 4.2)
        box(a, 0.07, 0, b - a, 3.85, 3.29, [107, 83, 65])
        for n in range(6):
            course(a, b, 0, 0.55 * n, 4, 0.55)
        course(a - 0.09, b + 0.09, -0.17, 3.15, 4.28, 0.22)
    for i in range(19):
        a = i * math.pi / 19 - 0.00001
        b = (i + 1) * math.pi / 19 + 0.00001
        h = 2.68 + (0.24 if i == 9 else 0)
        c = limestone()
        q = np.array(
            [
                (r * math.cos(t), -0.23 if i == 9 else -0.14, 3.3 + r * math.sin(t))
                for r, t in [(2, a), (h, a), (h, b), (2, b)]
            ]
        )
        face(q, c)
        face([q[3], q[0], q[0] + [0, 4.2, 0], q[3] + [0, 4.2, 0]], c * 0.78)
        face(
            [q[1], q[2], [2.67 * math.cos(b), 0.04, 6.4], [2.67 * math.cos(a), 0.04, 6.4]],
            limestone() * 0.9,
        )
        face(q + [0, 4.2, 0], c)
    for a in [-4.2, 2.65]:
        for i in range(5):
            course(a, a + 1.55, 0.008, 3.3 + 0.55 * i, 4, 0.55)
    for i in range(5):
        course(-4.2, 4.2, 0, 6.05 + i * 0.55, 4, 0.55)
    course(-4.23, 4.23, -0.16, 8.79, 4.3, 0.27)
    for a in np.arange(-4, 4, 1.42):
        box(a, 0, 9, 0.72, 0.72, 0.84, limestone())
    for side in [-1, 1]:
        x = -2 if side < 0 else 1.76
        for j in range(8):
            box(x, 0.16 + j * 0.268, 0, 0.24, 0.253, 3.02, [97, 50, 26])
        for z in [0.3, 1.45, 2.68]:
            box(x - 0.06, 0.14, z, 0.36, 2.25, 0.12, [65, 43, 32])
        # flanking cypresses
        for i in range(12):
            x = side * U(10.6, 38.4)
            y = U(-11, 1)
            box(x, y, 0, 0.23, 0.23, 2.3, [97, 62, 33])
            h = U(3.2, 7.7)
            for _ in range(8):
                # clusters of faceted foliage with separate crowns
                xx = x + U(-0.98, 0.98)
                yy = y + U(-0.8, 0.8)
                zz = U(1.8, 3.8)
                w = U(0.7, 1.36)
                crown_height = U(0.64, 1.32)
                col = np.array([84, 91, 50]) * U(0.72, 1.21)
                ring = np.array(
                    [
                        [
                            xx + math.cos(j * math.pi / 4) * w,
                            yy + math.sin(j * math.pi / 4) * w,
                            zz + U(-0.24, 0.24),
                        ]
                        for j in range(8)
                    ]
                )
                for j in range(8):
                    face([ring[j - 1], ring[j], [xx, yy, zz + crown_height]], col)
                    face([ring[j], ring[j - 1], [xx, yy, zz - crown_height]], col * 0.73)
            if i % 5 != 1:
                continue
            for j in range(13):
                k = j * math.pi * 2 / 13
                next_angle = (j + 1) * math.pi * 2 / 13
                face(
                    [
                        [x + math.cos(k), y + math.sin(k), 1.5],
                        [x + math.cos(next_angle), y + math.sin(next_angle), 1.5],
                        [x, y, h],
                    ],
                    [81, 99, 58],
                )
    for side in [-1, 1]:
        box(-290 if side < 0 else 28, 1.75, 0, 262, 3, 7, [205, 167, 118])
        box(-290 if side < 0 else 288, 2, 0, 2.5, 486, 7, [205, 167, 118])
        for z in np.arange(24, 481, 43):
            box(-290 if side < 0 else 286, z, 0, 6, 8, 9, limestone())
    box(-290, 485, 0, 580, 3, 7, limestone())
    # dense roofscape with continuous roadway
    for i in range(-25, 25):
        for j in range(38):
            if U() < 0.2:
                continue
            x = i * 11.25 + U(0.25, 2.2) + 3.3 * math.sin(0.43 * j + 0.28 * i)
            if i in (-1, 0):
                x += 6.21 if i == 0 else -6.21
            y = j * 12.5 + U(6, 8) + 2 * math.cos(0.5 * i + 0.23 * j)
            h = U(3, 10.2)
            w = U(5.7, 9.6)
            c = limestone()
            box(x, y, 0, w, U(7.4, 9.6), h, c)
            if y < 65 and abs(x) < 48:
                for off in [1.2, 3.7]:
                    box(x + off, y - 0.06, h - 2.25, 1, 0.08, 1.14, [49, 42, 32])
                box(x - 0.16, y - 0.18, h, w + 0.38, 0.29, 0.53, limestone())
            if U() < 0.27:
                box(x + 1, y + 1, h, w * 0.54, 3.9, 1.2, c * 0.82)
    for _ in range(39):
        x = U(-200, 200)
        y = U(490, 770)
        box(x, y, 0, U(11, 22), 43, U(8, 32), [167, 152, 127])
    return np.array(triangles, dtype="f")


def field(width, rng):
    n = 1496
    im = np.empty((n, n, 3), "u1")
    im[:] = [181, 153, 102]
    for j in range(0, n, 37):
        for i in range(0, n, 41):
            c = rng.uniform(0.73, 1.12)
            x = i + rng.integers(-11, 17)
            y = j + rng.integers(-9, 5)
            col = np.array([172, 155, 100]) * c
            cv2.rectangle(
                im,
                (x, y),
                (x + int(rng.uniform(26, 71)), y + int(rng.uniform(27, 49))),
                tuple(col),
                -1,
            )
            if rng.random() < 0.19:
                for u in range(4):
                    for v in range(3):
                        cv2.circle(im, (x + 3 + u * 8, y + 3 + v * 8), 2, (94, 99, 56), -1)

    def noise(s):
        return cv2.resize(
            rng.standard_normal((s, s), dtype="f"), (n, n), interpolation=cv2.INTER_CUBIC
        )

    yy, xx = np.indices((n, n), dtype="f")
    a = xx + noise(12) * 11 + noise(47) * 2
    b = yy + noise(11) * 13 + noise(42) * 3
    im = cv2.remap(im, a, b, cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)
    grain = noise(n) * 4 + noise(511) * 5 + noise(64) * 7 + noise(11) * 9
    slope = (a - n / 2) * 0.32 - (b - n / 2)
    grain -= np.minimum((abs(slope) / 235) ** 2, 1) * 11
    if width <= 550:
        im[:] = [174, 148, 99]
    im = byte(im + grain[..., None])
    if width < 2000:
        m = n / width
        u = (xx - n / 2) / m
        v = (yy - n / 2) / m
        road = clip(
            (3.6 + np.maximum(0, v) * 0.021 - abs(u - 0.022 * v + noise(31) * 0.064)) * 0.94
        )
        streak = abs(np.sin(u * 1.91 + 0.015 * v + noise(6) * 0.083))
        roadcolor = (
            np.array([188, 151, 103], "f") + grain[..., None] * 0.82 - (14 * streak)[..., None]
        )
        im = byte(im * (1 - road[..., None]) + roadcolor * road[..., None])
    else:
        cv2.polylines(
            im,
            [np.int32([[0, n * 0.35], [410, 530], [605, 660], [740, 777], [748, 748], [748, 656]])],
            False,
            (204, 175, 125),
            4,
        )
    return im


def eye(t):
    # zoom starts with the map and ends looking just over eye level
    p = clip((t - 0.125) / 0.86)
    a = 0.115

    def ramp(x):
        return x * x / (2 * a) if x < a else x - a / 2

    f = (ramp(p) - ramp(max(0, p - 1 + a))) / (1 - a)
    d = 24.6 * math.exp((1 - f) * math.log(139200 / 24.6))
    phi = math.acos((1.7 - 4.72) / 24.6)
    theta = phi * (24.6 / d) ** 0.35
    return d, theta, d * math.cos(theta) + 4.72


class Gate:
    def __init__(self):
        self.j = Journey(5)
        self.g = self.j.grid
        self.terrain, _ = paint(self.g)
        self.hills, _ = paint(Grid(self.g.center, self.g.span * 49000 / (self.g.km * 1000)))
        self.lower, _ = paint(Grid(self.g.center, self.g.span * 15100 / (self.g.km * 1000)))
        self.temp = tempfile.TemporaryDirectory()
        lib = Path(self.temp.name) / "facets.so"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-fPIC",
                "-shared",
                "-O3",
                str(Path(__file__).with_name("facets.cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        self.code = ct.CDLL(str(lib))
        self.temp.cleanup()
        self.code.project.argtypes = [
            ct.c_void_p,
            ct.c_int,
            ct.c_void_p,
            ct.c_void_p,
            ct.c_int,
            ct.c_int,
            ct.c_float,
            ct.c_float,
            ct.c_float,
        ]
        self.code.cast.argtypes = self.code.project.argtypes[:3]
        self.code.project.restype = self.code.cast.restype = None
        self.tris = mesh()
        self.depth = np.zeros((3072, 3072), "f")
        self.code.cast(self.tris.ctypes.data, len(self.tris), self.depth.ctypes.data)
        rng = np.random.default_rng(614)
        self.far = field(5300, rng)
        self.medium = field(550, rng)
        self.plain = field(1760, rng)
        self.dirt = field(97, rng)
        for tx, m in [(self.medium, 550), (self.dirt, 97)]:
            r = len(tx)
            A = np.array(
                [
                    [r / (m * 18), 0, r / 2 - 1536 * r / (m * 18)],
                    [0, -r / (m * 18), r / 2 + 1536 * r / (m * 18)],
                ]
            )
            shadow = cv2.warpAffine((self.depth > 0).astype("u1") * 255, A, (r, r))
            tx[:] = byte(tx * (1 - 0.42 * shadow[..., None] / 255))
        self.focal = W * 139200 / (self.g.km * 1000)

    def frame(self, t):
        d, theta, height = eye(t)
        sc = 1 if d > 1000 else 2
        w, h = W * sc, H * sc
        c, s = math.cos(theta), math.sin(theta)
        f = self.focal * sc
        u = ease(clip(t / 0.262))
        sky = clip((np.arange(h, dtype="f") / h) ** 0.6)
        im = np.tile(byte([100, 153, 184] + sky[:, None, None] * [191, 114, 43]), (1, w, 1))

        def projection(width, tex):
            dh, dw = tex.shape[:2]
            z = d + c * 4.72
            mat = np.array(
                [
                    [f, w * 0.5 * s, w * 0.5 * z],
                    [0, h * 0.5 * s - f * c, h * 0.5 * z + f * s * 4.72],
                    [0, s, z],
                ]
            )
            return mat @ np.array(
                [[width / dw, 0, -width / 2], [0, -width / dw, width * dh / (2 * dw)], [0, 0, 1]]
            )

        def ground(tx, m):
            mat = projection(m, tx)
            screen = cv2.warpPerspective(
                tx, mat, (w, h), flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE
            )
            cutoff = h / 2 - f * c / s
            alpha = clip((np.arange(h) - cutoff) / (0.18 * h)) if d < 97 else np.ones(h)
            return byte(screen * alpha[:, None, None] + im * (1 - alpha[:, None, None]))

        bounds = [
            (139201, self.g.km * 1000, self.terrain),
            (44700, 49000, self.hills),
            (14300, 15100, self.lower),
            (5740, 5300, self.far),
            (1700, 1760, self.plain),
            (558, 550, self.medium),
            (118, 97, self.dirt),
        ]
        # Height band blends prevent a cut between survey scales
        j = sum(d < k[0] for k in bounds) - 1
        a, m, tex = bounds[j]
        flat = ground(tex, m)
        if j > 0 and d > a * 0.37:
            _, m2, b = bounds[j - 1]
            flat = mix(flat, ground(b, m2), ease((d / a - 0.37) / 0.63))
        if d < 5300:
            under = flat.copy() if d > 2350 else None
            self.code.project(
                self.tris.ctypes.data,
                len(self.tris),
                self.depth.ctypes.data,
                flat.ctypes.data,
                w,
                h,
                f,
                theta,
                d,
            )
            if under is not None:
                flat = mix(under, flat, ease((5300 - d) / 2950))
        im = cv2.resize(flat, (W, H), interpolation=cv2.INTER_AREA) if sc > 1 else flat
        rec = []
        boxes = []
        visibility = 1 - ease((t - 0.093) / 0.10)

        def project(xys):
            pts = np.atleast_2d(xys)
            q = np.c_[pts, np.ones(len(pts))] @ projection(self.g.km * 1000, self.terrain).T
            return q[:, :2] / q[:, 2, None] / sc

        if t < 0.31:
            layer = im.copy()
            g = project(self.j.main[::7])
            if u > 0:
                dots(layer, g[: max(2, round(len(g) * u))], track, 15, 5)
            center = tuple(np.rint(g[-1]).astype("i"))
            cv2.circle(layer, center, 14, (72, 39, 20), -1, cv2.LINE_AA)
            cv2.circle(layer, center, 10, (245, 184, 85), -1, cv2.LINE_AA)
            im = mix(im, layer, 1 - ease((t - 0.206) / 0.104))
        if visibility > 0:
            for name, msg, side, dy in labels[5]:
                p = project(self.g.xy(places[name]))[0]
                boxes.append(callout(im, p, msg, side, dy, rec, visibility))
        info(im, self.j, t, rec, u, fraction=t)
        return im, dict(
            rect=rec, boxes=boxes, xy=None, zoom=139200 / d, u=u, night=0, height=height
        )
