"""Plate carree on the local standard parallel. Analytic relief, no raster inputs."""

import math

import cv2
import numpy as np
from legacy import RIVERS

cv2.setNumThreads(2)

W, H = 1440, 810


def clip(a):
    return np.clip(a, 0, 1)


def ease(t):
    t = clip(t)
    return t * t * (3 - 2 * t)


def byte(a):
    return np.clip(a, 0, 255).astype("u1")


def km(a, b):
    # maps-v1 uses a spherical 6371 km Earth
    p, q = np.deg2rad(np.asarray(a)).T
    u, v = np.deg2rad(np.asarray(b)).T
    return 12742 * np.arcsin(
        np.sqrt(np.sin((v - q) / 2) ** 2 + np.cos(q) * np.cos(v) * np.sin((u - p) / 2) ** 2)
    )


class Grid:
    def __init__(self, center, span, width=W, height=H):
        self.center = np.array(center)
        self.span = span
        self.w = width
        self.h = height
        self.origin = np.array([width / 2, height / 2])
        self.k = math.cos(math.radians(center[1]))
        self.s = np.array([self.k, -1]) * width / (span * self.k)
        self.km = span * self.k * 111.195

    def xy(self, coords):
        return (np.array(coords) - self.center) * self.s + self.origin

    def inverse(self, xy):
        return (np.array(xy) - self.origin) / self.s + self.center


# coast, lakes and islands, drawn as successive control points
sea = [
    [
        (0, 36),
        (7, 38),
        (9, 41.5),
        (11, 44),
        (12.35, 41.73),
        (13.1, 41.2),
        (14.1, 40.87),
        (15.4, 40),
        (16.2, 38.7),
        (15.7, 38),
        (16.12, 37.9),
        (17.15, 38.9),
        (16.55, 40.1),
        (17.44, 40.5),
        (18.5, 39.87),
        (18.4, 40.6),
        (16, 41.7),
        (15.12, 42),
        (13, 44),
        (12.3, 45.4),
        (13.5, 45.69),
        (14.7, 44.92),
        (16, 43.5),
        (18.5, 42.47),
        (19.47, 41.5),
        (19.4, 40.53),
        (20.6, 39.14),
        (21, 38.8),
        (21.6, 38.36),
        (22.93, 37.97),
        (21.49, 38.2),
        (21.09, 37.8),
        (21.68, 37.34),
        (21.64, 36.8),
        (22.1, 37.04),
        (22.43, 36.4),
        (22.74, 36.75),
        (23.2, 36.47),
        (22.99, 37.48),
        (23.49, 37.49),
        (23.21, 37.76),
        (23.05, 37.9),
        (23.6, 37.97),
        (24.05, 37.65),
        (24.1, 38.2),
        (23.65, 38.45),
        (22.65, 38.87),
        (23.14, 39.21),
        (22.55, 40),
        (22.96, 40.6),
        (23.49, 39.93),
        (23.4, 40.32),
        (24.02, 40),
        (23.74, 40.36),
        (24.41, 40.1),
        (23.97, 40.57),
        (24.6, 40.92),
        (25.86, 40.88),
        (26.7, 40.48),
        (28.75, 41.07),
        (29.99, 40.74),
        (28, 40.35),
        (27.36, 40.39),
        (26.06, 39.97),
        (26.16, 39.51),
        (26.85, 39.56),
        (26.87, 38.95),
        (27.16, 38.52),
        (26.3, 38.33),
        (27.24, 37.94),
        (27.14, 37.72),
        (27.5, 37.55),
        (27.28, 37.03),
        (28.27, 37),
        (27.43, 36.7),
        (28.63, 36.82),
        (29, 36.22),
        (30.39, 36.18),
        (30.64, 36.8),
        (31.79, 36.55),
        (32.85, 36.01),
        (33.55, 36.13),
        (34.79, 36.78),
        (35.63, 36.59),
        (36.2, 36.9),
        (35.78, 36.02),
        (35.81, 35.45),
        (35.98, 34.73),
        (35.48, 33.88),
        (35.21, 33.27),
        (35.06, 32.85),
        (34.96, 32.81),
        (34.88, 32.5),
        (34.74, 32.05),
        (34.55, 31.65),
        (34.45, 31.51),
        (34.19, 31.24),
        (33.74, 31.14),
        (33.1, 31.11),
        (32.59, 31.09),
        (31.89, 31.39),
        (31.05, 31.55),
        (30.4, 31.45),
        (29.91, 31.22),
        (29.3, 30.83),
        (26.8, 31.43),
        (24.1, 31.71),
        (20.1, 32.3),
        (18.4, 30.54),
        (15.25, 31.68),
        (11, 33.6),
        (10.8, 36.35),
        (10.35, 36.83),
        (9.83, 37.36),
        (4, 36.9),
        (0, 35),
    ],
    [
        (28.99, 41.11),
        (27, 42.23),
        (28.4, 43.44),
        (29.62, 45.1),
        (37.2, 45.21),
        (42, 44.1),
        (41.7, 41.62),
        (40.28, 40.95),
        (38.5, 40.94),
        (36.1, 41.66),
        (35, 42.02),
        (33.24, 41.99),
        (31.31, 41.17),
        (29.9, 41.14),
    ],
    [
        (32.54, 29.95),
        (32.52, 29.54),
        (32.68, 29.23),
        (32.95, 28.53),
        (33.5, 27.84),
        (35.8, 23.7),
        (39.1, 23.6),
        (36, 27.7),
        (34.96, 28.11),
        (34.99, 29.55),
        (34.88, 29.5),
        (34.67, 28.95),
        (34.4, 28.25),
        (34.27, 27.73),
        (33.86, 27.78),
        (33.24, 28.64),
        (32.73, 29.74),
    ],
    [(48.27, 30.16), (47.9, 29.49), (48.52, 27.7), (52, 26.4), (53, 27.03), (50.1, 29.83)],
    [
        (35.51, 32.862),
        (35.575, 32.875),
        (35.636, 32.863),
        (35.668, 32.82),
        (35.598, 32.715),
        (35.563, 32.701),
        (35.535, 32.77),
        (35.51, 32.815),
    ],
    [
        (35.48, 31.78),
        (35.57, 31.772),
        (35.61, 31.55),
        (35.49, 31.3),
        (35.44, 31.07),
        (35.34, 31.04),
        (35.36, 31.28),
        (35.4, 31.49),
    ],
]
isles = [
    [
        (32.27, 35.07),
        (32.75, 34.57),
        (33.74, 34.94),
        (34.57, 35.68),
        (33.51, 35.34),
        (32.98, 35.1),
        (32.92, 35.27),
    ],
    [
        (23.49, 35.58),
        (24.6, 35.45),
        (25.6, 35.3),
        (26.33, 35.21),
        (26.22, 35),
        (24.92, 34.91),
        (23.51, 35.26),
    ],
    [(12.39, 37.86), (13.3, 38.18), (15.65, 38.27), (15.08, 37.51), (15.08, 36.6), (13.27, 37.22)],
]
for u, v, r in [
    (28, 36.19, 0.23),
    (26.33, 39.21, 0.2),
    (25.2, 37.04, 0.108),
    (25.86, 40.46, 0.105),
    (25.12, 39.93, 0.16),
    (24.65, 40.67, 0.104),
    (23.78, 38.53, 0.195),
    (26.05, 38.4, 0.159),
    (27, 37.73, 0.124),
    (25.3, 37.5, 0.08),
    (25.93, 36.58, 0.061),
    (9.02, 40.05, 0.99),
]:
    isles.append(
        [(u + r * 0.7 * math.cos(a), v + r * math.sin(a)) for a in np.arange(0, 6.28, 0.37)]
    )

# Ridge crests and foothills in geographical coordinates. Elevations are scenarios.
ridges = [
    (35.13, 31.78, 1.4, 0.19, 86, 790),
    (35.29, 32.29, 0.4, 0.16, 44, 436),
    (35.28, 32.78, 0.7, 0.19, 13, 520),
    (35.392917, 32.68625, 0.041, 0.033, 25, 279),
    (35.87, 31.8, 2.2, 0.17, 89, 830),
    (35.76, 32.93, 0.58, 0.14, 69, 610),
    (35.85, 33.4, 0.19, 0.19, 0, 1680),
    (36.1, 34.35, 1.35, 0.26, 65, 1740),
    (36.37, 35.62, 1, 0.34, 92, 681),
    (35.47, 30, 1.2, 0.43, 80, 990),
    (33.76, 28.53, 0.80, 0.34, 48, 2010),
    (33.8, 29.56, 0.59, 0.24, -14, 652),
    (32.27, 29.14, 1.6, 0.19, -55, 660),
    (34.68, 30.32, 0.6, 0.32, -13, 524),
    (30.1, 37.34, 2, 0.53, 12, 1752),
    (33.72, 37.27, 2.4, 0.39, 26, 2176),
    (37, 37.7, 3, 0.42, 16, 1620),
    (29.04, 39.37, 2.3, 0.53, -25, 1290),
    (33, 40.07, 2.4, 0.8, 4, 1290),
    (37.87, 40.44, 2.37, 0.51, 0, 1548),
    (43, 37.8, 3, 0.61, 16, 1970),
    (45, 35, 3.9, 0.58, -39, 2020),
    (41.18, 35, 0.95, 0.28, 24, 511),
    (22.35, 40.08333, 0.32, 0.39, 40, 2216),
    (22.3, 39, 3, 0.51, -65, 1307),
    (23.9, 41.5, 2, 0.45, 0, 1540),
    (17, 44.35, 3, 0.7, -39, 1940),
    (13, 42, 3.2, 0.49, -45, 1790),
    (27, 27, 3, 1, -7, 472),
    (37, 24, 5, 0.44, -60, 1190),
]


def altitude(lon, lat):
    z = np.full(np.broadcast_shapes(lon.shape, lat.shape), 60, "f")
    for x, y, a, b, deg, h in ridges:
        if (
            x + max(a, b) * 2.7 < np.min(lon)
            or x - max(a, b) * 2.7 > np.max(lon)
            or y + max(a, b) * 2.7 < np.min(lat)
            or y - max(a, b) * 2.7 > np.max(lat)
        ):
            continue
        u = lon - x
        v = lat - y
        si, co = math.sin(math.radians(deg)), math.cos(math.radians(deg))
        z += h * np.exp(-(((u * co + v * si) / a) ** 2) - ((u * si - v * co) / b) ** 2)
    z -= 512 * np.exp(-(((lon - 35.54) / 0.084) ** 2) - ((lat - 31.55) / 0.95) ** 2)
    return z


def paint(g):
    h, w = g.h, g.w
    rng = np.random.default_rng(651)

    def noise(size):
        return cv2.resize(
            rng.standard_normal((max(2, int(h / size)), max(2, int(w / size))), dtype="f"),
            (w, h),
            interpolation=cv2.INTER_CUBIC,
        )

    target = np.zeros((h, w), "u1")
    for paths, value in [(sea, 255), (isles, 0)]:
        for path in paths:
            cv2.fillPoly(target, [np.rint(g.xy(path)).astype("i")], value)

    def warp(p):
        xx, yy = np.meshgrid(np.arange(w, dtype="f"), np.arange(h, dtype="f"))
        return cv2.remap(
            p,
            xx + noise(46) * 2.7 + noise(12) * 1.56 + noise(3) * 0.65,
            yy + noise(32) * 2.7 + noise(7) * 1.08 + noise(2) * 0.7,
            cv2.INTER_NEAREST,
            borderMode=cv2.BORDER_REPLICATE,
        )

    water = warp(target) > 0
    lon = g.center[0] + ((np.arange(w, dtype="f") - w / 2) / g.s[0])[None, :]
    lat = g.center[1] + ((np.arange(h, dtype="f") - h / 2) / g.s[1])[:, None]
    z = altitude(lon, lat)
    # multiscale ridged field, warm light hits the northwest slope
    field = np.zeros_like(z)
    for size, v in [
        (213, 1),
        (93, 0.65),
        (44, 0.44),
        (19, 0.245),
        (8, 0.124),
        (4, 0.053),
        (2, 0.024),
    ]:
        field += abs(noise(size)) * v
    rough = clip((z + 35) / 910) ** 0.68
    relief = z * 0.067 + rough * (3 - field) * 36
    nx = cv2.Sobel(relief, cv2.CV_32F, 1, 0, scale=0.125)
    ny = cv2.Sobel(relief, cv2.CV_32F, 0, 1, scale=0.125)
    diff = (0.9 + 0.47 * nx + 0.48 * ny) / np.sqrt(1 + nx * nx + ny * ny)
    grain = noise(1) * 4.1 + noise(6) * 2.6 + noise(65) * 3.6
    coast = cv2.distanceTransform(1 - water.astype("u1"), cv2.DIST_L2, 5)
    river = np.zeros((h, w), "u1")
    for path in RIVERS:
        line = g.xy(path)
        pts = []
        for a, b in zip(line, line[1:], strict=False):
            count = int(np.clip(np.linalg.norm(a - b) / 4, 3, 250))
            t = np.arange(count) / count
            pts.extend(
                a
                + (b - a) * t[:, None]
                + np.sin(np.pi * t[:, None]) * rng.normal(0, 0.95, (count, 2))
            )
        cv2.polylines(river, [np.rint(pts).astype("i")], False, 255, 5 if g.span < 4 else 3)
    distance = cv2.distanceTransform(255 - river, cv2.DIST_L2, 5)
    green = clip((lat - 30) * 0.30 + noise(124) * 0.15)
    fertile = 0.71 * clip(1 - distance / 43) + 0.65 * clip(1 - coast / 59)
    green = clip(green + fertile - 0.34 * rough)
    land = (
        np.array([232, 191, 122], "f")
        + green[..., None] * np.array([-82, -38, -24], "f")
        + clip((relief - 75) / 112)[..., None] * [48, 33, 41]
    )
    land += ((diff - 0.78) * (61 + 36 * rough) + grain)[..., None]
    land[river > 0] = [54, 127, 132]
    d = cv2.distanceTransform(water.astype("u1"), cv2.DIST_L2, 5)
    ocean = np.array([19, 71, 88], "f") + np.exp(-d[..., None] / 79) * np.array([72, 110, 80], "f")
    ocean += (grain * 0.75 + np.sin(d * 0.35) * 8 * clip(1 - d / 65))[..., None]
    ocean[d < 2.1] = [234, 216, 159]
    land[coast < 2.2] = [56, 50, 33]
    land[water] = ocean[water]
    return byte(land), water
