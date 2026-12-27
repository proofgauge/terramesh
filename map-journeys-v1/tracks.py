"""Route stations, uncertainty, wind drift and an invertible journey clock."""

import csv
from pathlib import Path

import numpy as np
from legacy import TOWNS
from relief import Grid, altitude, clip, ease, km
from scipy.interpolate import PchipInterpolator

places = {
    **TOWNS,
    "Sinai": (33.97, 28.54),
    "Shore": (32.47, 30.12),
    "Troas": (26.16, 39.75),
    "Philippi": (24.285, 41.01),
    "Iconium": (32.49, 37.87),
    "Aleppo": (37.15, 36.20),
    "Samaria": (35.266, 32.214),
}
loop = [
    "Antioch",
    (36.37, 36.91),
    (35.57, 37.05),
    "Tarsus",
    (34.78, 37.31),
    (33.45, 37.5),
    "Iconium",
    (31.56, 38.41),
    (29.94, 38.98),
    (28.1, 39.61),
    (27.05, 39.79),
    "Troas",
    (25.59, 40.06),
    (25.46, 40.48),
    (24.39, 40.48),
    (24.39, 40.82),
    "Philippi",
    (23.85, 40.82),
    "Thessalonica",
    (22.55, 40.58),
    (22.25, 40.02),
    (22.5, 39.46),
    (22.52, 39.02),
    (23.16, 38.38),
    "Athens",
    "Corinth",
    (23.09, 37.86),
    (23.59, 37.66),
    (23.76, 37.44),
    (24.25, 37.08),
    (25.52, 37.38),
    (26.86, 37.9),
    "Ephesus",
    (26.86, 37.9),
    (26.73, 36.28),
    (27.66, 35.44),
    (29.54, 34.77),
    (32.47, 33.75),
    (34.6, 32.62),
    "Caesarea",
    (34.98, 32.08),
    "Jerusalem",
    (35.238, 31.926),
    (35.29, 32.208),
    (35.28, 32.53),
    (35.16, 32.93),
    "Tyre",
    (35.62, 33.89),
    (36.07, 34.55),
    (36.1, 35.31),
    "Antioch",
]
places["Tyre"] = (35.197, 33.27)
sinai = [
    "Delta capital",
    (32.13, 30.69),
    (32.29, 30.46),
    "Shore",
    (32.71, 29.96),
    (32.85, 29.64),
    (33.04, 29.2),
    (33.34, 28.91),
    (33.62, 28.83),
    "Sinai",
]
pursuit = ["Delta capital", (32.0, 30.58), (32.14, 30.38), (32.34, 30.25), "Shore"]
exile = [
    "Babylon",
    (44.1, 32.79),
    (43.7, 33.31),
    (42.84, 33.63),
    (41.91, 34.16),
    (40.95, 34.44),
    (40.12, 35.29),
    (39, 35.91),
    (38.15, 35.95),
    "Aleppo",
    (36.74, 35.68),
    (36.59, 34.7),
    "Damascus",
    (35.86, 32.91),
    (35.68, 32.51),
    (35.56, 32.23),
    "Jericho",
    "Jerusalem",
]
galilee = [
    "Jerusalem",
    "Bethel",
    (35.29, 32.123),
    "Samaria",
    (35.32, 32.47),
    (35.27, 32.63),
    "Nazareth",
    (35.402, 32.77),
    (35.49, 32.808),
    (35.484, 32.885),
    "Capernaum",
]
gate = ["Joppa", (34.88, 31.92), (35.001, 31.84), (35.148, 31.806), "Jerusalem"]
paths = [loop, sinai, exile, galilee, [], gate]
# (town, display onset, confidence, parent index)
lights = [
    ("Jerusalem", 30, 1, None),
    ("Damascus", 35, 0.52, 0),
    ("Antioch", 43, 1, 0),
    ("Philippi", 50, 1, 2),
    ("Thessalonica", 51, 1, 3),
    ("Corinth", 52, 1, 4),
    ("Ephesus", 54, 1, 5),
    ("Rome", 57, 1, 5),
    ("Alexandria", 76, 0.33, 0),
]
period = [150, 60, 120, 6, 70, 2]
titles = [
    "アンティオキア → コリント → 一周",
    "エジプト → シナイ山",
    "バビロン → エルサレム",
    "エルサレム → ガリラヤ湖",
    "エルサレム → ローマ",
    "ヨッパ → エルサレム",
]
areas = [
    ((29.7, 36.37), 34.5),
    ((32.94, 29.65), 7.7),
    ((39.36, 34.03), 16.5),
    ((35.22, 32.31), 3.95),
    ((24.7, 36.78), 36.8),
    ((35.2345, 31.777), 2.1),
]


def point(p):
    return places[p] if isinstance(p, str) else p


def grid(i, w=1440, h=810):
    return Grid(*areas[i], w, h)


def windcurve(P, S, strength):
    pts = [P[0]]
    legs = []
    for i, (a, b) in enumerate(zip(P[:-1], P[1:], strict=True)):
        if i in S:
            t = np.arange(1, 13) / 12.0
            diff = b - a
            # smooth crosswind, zero at each control point
            pts.extend(
                a
                + t[:, None] * diff
                + np.sin(t[:, None] * np.pi) * np.array([-diff[1], diff[0]]) * 0.081 * strength
            )
            legs.extend([True] * 12)
        else:
            pts.append(b)
            legs.append(False)
    return np.array(pts), np.array(legs)


def trace(p, S=(), wind=1):
    q, sea = windcurve(np.array([point(r) for r in p]), S, wind)
    ab = np.r_[0, np.cumsum(km(q[:-1], q[1:]))]
    lin = np.linspace(0, ab[-1], 6001)
    pts = PchipInterpolator(ab, q, axis=0)(lin)
    d = km(pts[:-1], pts[1:])
    z = altitude(*pts.T).astype("d")
    ships = sea[np.searchsorted(ab[1:], lin[:-1])]
    rough = np.clip(z[:-1] / 1350, 0, 2)
    weight = 1 + 0.55 * rough + np.minimum(1.16, abs(np.diff(z)) * 0.018 / np.maximum(d, 0.0001))
    speed = np.where(ships, 1.43, 1 / weight)
    clock = np.r_[0, np.cumsum(d / speed)]
    return (
        pts,
        clock / clock[-1],
        np.r_[ships, ships[-1]],
        np.r_[speed, speed[-1]],
        np.r_[0, np.cumsum(d)],
    )


def sailing(i):
    return [11, 12, 13, 14, *range(26, 39)] if i == 0 else []


class Journey:
    def __init__(self, i, wind=1.0, mail=False):
        self.i = i
        self.grid = grid(i)
        self.mail = mail
        self.anchors = paths[i]
        self.stops = period[i]
        if i == 4:
            return
        self.pts, self.clock, self.ship, self.speed, self.dist = trace(
            self.anchors, sailing(i), wind
        )
        self.main = self.grid.xy(self.pts)
        self.arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(self.main, axis=0), axis=1))]
        if i == 1:
            self.second, self.times, *_ = trace(pursuit)
            self.meet = np.argmin(np.linalg.norm(self.pts - places["Shore"], axis=1))
            self.at = self.clock[self.meet]
        if mail and i != 3:
            raise ValueError("mail uses the lake road")

    def progress(self, t):
        # compressed calendar with one explicit rest. All paths share this clock.
        t = clip((t - 0.024) / 0.94)
        start = 0.43
        if self.i == 1:
            start = self.at * 0.835
        if self.i == 5:
            return float(ease(t)), 0.0
        wait = 0.132

        # C1 ramp into and out of a stationary interval
        def ramp(x):
            if x <= 0:
                return 0.0
            if x < 0.076:
                return x * x / 0.152
            return x - 0.038

        raw = ramp(t) - ramp(t - start) + ramp(t - start - wait) - ramp(t - 1 + 0.076)
        u = raw / (1 - wait - 0.076)
        if self.i == 1:
            u = float(np.interp(u, [0, start / (1 - wait - 0.076), 1], [0, self.at, 1]))
        night = float(
            ease((t - start - 0.018) / 0.056) * (1 - ease((t - start - wait + 0.014) / 0.06))
        )
        return float(clip(u)), night

    def position(self, t):
        u, night = self.progress(t)
        a = float(np.interp(u, self.clock, np.arange(len(self.clock))))
        b = None
        if self.i == 1:
            chased = ease((u / self.at - 0.195) / 0.805)
            b = np.array([np.interp(chased, self.times, c) for c in self.second.T])
        if self.mail:
            b = self.pts[round((1 - u) * 6000)]
        return a, b, night

    def details(self):
        ll = self.pts
        return round(self.dist[-1]), round(float(np.sum(km(ll[:-1], ll[1:]) * self.ship[:-1])))


def coordinates(path="coordinates.csv"):
    with Path(path).open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "map",
                "n",
                "point",
                "lon",
                "lat",
                "next",
                "basis",
                "elapsed_days_model",
                "year_example",
                "weight",
            ]
        )
        for i, line in enumerate([*paths, pursuit]):
            if i == 4:
                for n, (name, y, weight, _) in enumerate(lights):
                    w.writerow(
                        [
                            5,
                            n,
                            name,
                            *point(name),
                            "spread",
                            "v1" if name in TOWNS else "estimate",
                            "",
                            y,
                            weight,
                        ]
                    )
                continue
            _path, clock, *_ = trace(line, sailing(i))
            if i == 6:
                unit = np.linspace(0, 1, 10001)
                clock = np.interp(clock, ease(unit), unit)
            days = period[i] if i != 6 else period[1] * Journey(1).at
            for n, p in enumerate(line):
                q, _ = windcurve(np.array([point(row) for row in line]), sailing(i), 1)
                lens = np.r_[0, np.cumsum(km(q[:-1], q[1:]))]
                idx = round(6000 * lens[n + 11 * sum(j < n for j in sailing(i))] / lens[-1])
                mode = "wind" if n in sailing(i) else "foot"
                w.writerow(
                    [
                        i + 1 if i < 6 else "2B",
                        n,
                        p if isinstance(p, str) else "",
                        *point(p),
                        mode if n < len(line) - 1 else "end",
                        "v1" if isinstance(p, str) and p in TOWNS else "estimate",
                        round(days * (clock[idx] if i != 6 else 0.195 + 0.805 * clock[idx]), 3),
                        "",
                        "",
                    ]
                )


if __name__ == "__main__":
    coordinates()
    for i in range(6):
        j = Journey(i)
        if i == 4:
            continue
        print(i, j.details(), j.main.min(0), j.main.max(0), j.progress(1))
        for p in paths[i]:
            if isinstance(p, str):
                print(p, j.grid.xy(point(p)).round())
    print(list(enumerate(loop)))
