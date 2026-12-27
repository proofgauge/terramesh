"""1440 x 810 travel plates. Display coordinates are in pixels."""

import cv2
import numpy as np
from letter import width, words
from relief import H, W, byte, clip, ease, paint
from tracks import Journey, lights, period, places, titles

ink = (17, 44, 51)
deep = (12, 34, 39)
bone = (255, 244, 211)
gold = (242, 186, 85)
brown = (65, 33, 19)
track = (160, 34, 22)
blue = (24, 68, 134)
navy = (24, 57, 69)
AA = cv2.LINE_AA
FPS = 24
N = 8 * FPS
names = ["circuit", "desert", "return", "lake", "spread", "gate"]
# Always offset labels from the same geographic control points.
labels = [
    [
        ("Antioch", "アンティオキア", 1, 0),
        ("Corinth", "コリント", -1, 0),
        ("Troas", "トロアス", 1, -68),
        ("Ephesus", "エフェソ", 1, 64),
        ("Jerusalem", "エルサレム", 1, 0),
    ],
    [("Delta capital", "デルタ", -1, 13), ("Shore", "接近", 1, -47), ("Sinai", "シナイ山", 1, 0)],
    [
        ("Babylon", "バビロン", 1, 0),
        ("Damascus", "ダマスコ", -1, -36),
        ("Jerusalem", "エルサレム", -1, 0),
        ("Aleppo", "アレッポ", -1, 6),
    ],
    [
        ("Jerusalem", "エルサレム", -1, 0),
        ("Capernaum", "カペナウム", 1, 12),
        ("Samaria", "サマリア", -1, 0),
        ("Nazareth", "ナザレ", -1, -14),
    ],
    [
        ("Jerusalem", "エルサレム", -1, -9),
        ("Rome", "ローマ", 1, 18),
        ("Antioch", "アンティオキア", -1, 14),
        ("Corinth", "コリント", -1, 0),
        ("Alexandria", "アレクサンドリア", -1, -25),
    ],
    [("Joppa", "ヨッパ", -1, 12), ("Jerusalem", "エルサレム", 1, 0)],
]


def line(im, p, c, thick=1, close=False):
    cv2.polylines(im, [np.rint(np.array(p) * 16).astype("i")], close, c, thick, AA, 4)


def disc(im, pos, r, c, w=-1):
    cv2.circle(im, tuple(np.rint(np.array(pos) * 16).astype("i")), round(r * 16), c, w, AA, 4)


def poly(im, p, c):
    cv2.fillPoly(im, [np.rint(p).astype("i")], c, lineType=AA)


def mix(im, source, a):
    return cv2.addWeighted(im, 1 - a, source, a, 0.0)


def sun(im, pos, strength, r=56):
    x, y = np.rint(pos).astype("i")
    x0, y0, x1, y1 = max(0, x - r), max(0, y - r), min(W, x + r), min(H, y + r)
    if x1 <= x0 or y1 <= y0:
        return
    roi = im[y0:y1, x0:x1]
    gy, gx = np.ogrid[y0 - y : y1 - y, x0 - x : x1 - x]
    power = clip(1 - np.hypot(gy, gx) / r) ** 2
    roi[:] = byte(roi + strength * power[..., None] * [208, 130, 33])


def beacon(im, pos, power=1.0, r=9):
    sun(im, pos, power, 57)
    disc(im, pos, r + 2, brown)
    disc(im, pos, r, gold if power > 0.6 else (192, 143, 93))
    disc(im, pos, r * 0.56, bone if power > 0.6 else (207, 178, 126))


def traveller(im, p, mode, night=0.0, color=track):
    x, y = p
    disc(im, p + [1, 3], 24, ink)
    disc(im, p, 24, bone)
    disc(im, p, 21, color if night < 0.45 else deep)
    a = np.array(p)
    if mode == "ship":
        poly(im, a + [(-15, 4), (15, 4), (10, 11), (-8, 11)], bone)
        poly(im, a + [(-1, -14), (-1, 2), (-13, 2)], gold)
        poly(im, a + [(2, -10), (2, 2), (11, 2)], bone)
    elif mode == "mail":
        cv2.rectangle(
            im, (round(x - 12), round(y - 8)), (round(x + 12), round(y + 8)), bone, -1, AA
        )
        line(im, a + [(-12, -7), (0, 2), (12, -7)], color, 2)
    elif mode == "chase":
        for b in [-4, 5]:
            line(im, a + [(b - 6, -9), (b + 3, 0), (b - 6, 9)], bone, 3)
    else:
        disc(im, a + [3, -11], 3.4, bone)
        line(im, a + [(2, -5), (-2, 3), (-10, 12)], bone, 4)
        line(im, a + [(-2, 2), (6, 6), (8, 12)], bone, 3)
        line(im, a + [(-10, 0), (-6, -6), (1, -6), (6, 0), (11, -5)], bone, 3)
    if night > 0:
        layer = im.copy()
        disc(layer, p, 19, deep)
        sun(layer, p, 1, 93)
        poly(layer, p + [(0, -15), (-3, -5), (-7, 3), (-4, 9), (4, 9), (7, 4), (7, 0)], gold)
        disc(layer, p + [0, 5], 4, bone)
        line(layer, p + [(-12, 10), (12, 10)], gold, 3)
        im[:] = mix(im, layer, night)


def compass(im):
    x, y = 84, 188
    disc(im, (x, y), 47, ink)
    for r in (43, 36):
        disc(im, (x, y), r, gold, 1)
    for j in range(16):
        a = j * np.pi / 8
        d = np.array([np.sin(a), -np.cos(a)])
        b = np.array([-d[1], d[0]])
        p = np.array([x, y])
        if j % 2:
            line(im, [p + d * 31, p + d * 36], gold, 1)
        else:
            e = p + d * (37 if j % 4 == 0 else 23)
            poly(im, [p + b * 6, p, e], gold)
            poly(im, [p - b * 6, p, e], bone if j else (220, 75, 38))
    disc(im, (x, y), 4, (202, 81, 31))


def info(im, j, t, rec, u=0.0, night=0.0, spread="教会", fraction=0.0):
    i = j.i
    im[:108] = deep
    im[714:] = deep
    for y in (9, 100, 715, 801):
        line(im, [(18, y), (1422, y)], gold, 1)
    title = titles[i]
    if j.mail:
        title = "手紙  " + title
    size = min(57, round(974 / width(title, 100) * 100))
    words(im, title, 39, 55, size, bone, 1.02, "left", rec=rec)
    sub = "約" + str(period[i]) + "日"
    if i == 4:
        sub = "30〜100年"
    if i == 5:
        sub = "約2日"
    words(im, sub, 1399, 56, 52, gold, 0.99, "right", rec=rec)
    if i != 5:
        compass(im)

    def marker(s, x, y, c=gold, size=40, align="left"):
        words(im, s, x, y, size, c, 0.93, align, rec=rec)

    value = "約" + str(round(j.dist[-1])) if i != 4 else spread
    if i == 4:
        marker(value, 51, 758, bone, 43)
        day = str(30 + 5 * round(14 * u)) + "年"
    else:
        if i == 5:
            value = "町の門"
        marker(value, 48, 758, bone, 44)
        if value.startswith("約"):
            off = width(value, 44) + 60
            # original km symbol
            for seg in [
                [(0, 0), (0, 32)],
                [(16, 10), (0, 21), (18, 32)],
                [(28, 32), (28, 10), (36, 10), (41, 14), (41, 32)],
                [(41, 16), (48, 10), (56, 13), (56, 32)],
            ]:
                line(im, np.array(seg) + [off, 740], bone, 4)
            rec.append((off, 738, off + 60, 776, "km"))
        step = [15, 6, 12, 1, 1, 1][i]
        day = str(max(1, step * round(u * period[i] / step))) + "日目"
    if night > 0.03:
        words(im, "夜", 1092, 757, 42, gold, 1.0, rec=rec, fade=night)
    marker(day, 1392, 758, gold, 48, "right")
    line(im, [(378, 759), (1014, 759)], (91, 108, 102), 6)
    line(im, [(378, 759), (378 + 636 * u, 759)], gold, 5)
    for x in np.linspace(378, 1014, 9):
        line(im, [(x, 751), (x, 767)], bone, 1)
    disc(im, (378 + 636 * u, 759), 9, bone)
    return im


def callout(im, p, text, side, dy, rec, opacity=1):
    size = 36 if text == "エフェソ" else 45
    w = width(text, size)
    cx = (
        p[0]
        + side * (w * 0.5 + 49)
        - {"アレクサンドリア": 137, "エフェソ": 9, "アレッポ": 38, "ナザレ": 12}.get(text, 0)
    )
    cy = p[1] + dy
    x, y = round(cx - w / 2), round(cy - size / 2)
    roi = im[y - 10 : y + size + 10, x - 12 : x + w + 12]
    if not roi.size:
        raise ValueError(text)
    roi[:] = mix(roi, np.full_like(roi, deep), 0.84 * opacity)
    roi[:, :3] = mix(roi[:, :3], np.full_like(roi[:, :3], gold), opacity)
    words(im, text, cx, cy, size, bone, 0.96, rec=rec, fade=opacity)
    return x - 12, y - 10, x + w + 12, y + size + 10


def dots(im, points, c, dist=18, r=4.2):
    arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    u = np.arange(0, arc[-1], dist)
    for x, y in zip(*(np.interp(u, arc, xy) for xy in points.T), strict=True):
        disc(im, (x, y), r + 1.7, bone)
        disc(im, (x, y), r, c)


class Plate:
    def __init__(self, i, wind=1, mail=False, spread="教会"):
        self.j = Journey(i, wind, mail)
        self.i = i
        self.g = self.j.grid
        self.spread = spread
        self.events = {
            "教会": lights,
            "本": [
                ("Jerusalem", 30, 1, None),
                ("Antioch", 47, 0.85, 0),
                ("Ephesus", 58, 1, 1),
                ("Corinth", 71, 0.72, 2),
                ("Alexandria", 85, 0.36, 0),
                ("Rome", 97, 0.9, 3),
            ],
            "うわさ": [
                ("Jerusalem", 30, 1, None),
                ("Damascus", 34, 0.9, 0),
                ("Antioch", 41, 0.6, 1),
                ("Alexandria", 53, 0.68, 0),
                ("Corinth", 68, 0.55, 2),
                ("Rome", 84, 0.35, 4),
            ],
        }[spread]
        self.day, self.wet = paint(self.g)
        self.day = cv2.convertScaleAbs(self.day, alpha=1.014)
        self.path = self.j.main if i != 4 else None
        if i == 1 or mail:
            b = self.g.xy(self.j.second) if i == 1 else self.j.main + [1, 21]
            dots(self.day, b, blue, 13, 3.8)
        if i != 4:
            dots(self.day, self.path, (97, 62, 38), 15, 3)

        self.orig = np.array([720, 405])

    def zoom(self, t):
        return 1 + 0.037 * ease(t)

    def frame(self, t):
        rec = []
        boxes = []
        j = self.j
        i = self.i
        z = self.zoom(t)
        night = 0

        def xy(p):
            return self.orig + (self.g.xy(places[p]) - self.orig) * z

        route = None
        second_marker = None
        if i == 4:
            u = ease(t)
            base = self.day
        else:
            u, night = j.progress(t)
            idx, other, n = j.position(t)
            k = int(idx)
            pos = np.array([np.interp(idx, np.arange(len(j.main)), v) for v in j.main.T])

            # Draw only the part travelled, leaving gaps along every uncertain section
            base = self.day.copy()
            pts = np.vstack([self.path[: k + 1 : 3], pos])
            if len(pts) > 1:
                dots(base, pts, track, 15, 5.3)
            if i == 1:
                f = clip((u / j.at - 0.195) / 0.805)
                points = self.g.xy(j.second[: int(np.searchsorted(j.times, ease(f))) + 1 : 3])
                if len(points) > 1:
                    dots(base, points, blue, 13, 5)
            if j.mail:
                points = self.g.xy(j.pts[::-1][: int(6000 * u) + 1 : 3]) + [1, 21]
                if len(points) > 1:
                    dots(base, points, blue, 16, 4.6)
            if night > 0:
                base = cv2.transform(
                    base, np.diag([1 - 0.59 * night, 1 - 0.46 * night, 1 - 0.22 * night])
                )
        M = cv2.getRotationMatrix2D((720, 405), 0, z)
        im = cv2.warpAffine(base, M, (W, H))
        if i == 4:
            year = 30 + 70 * u
            for name, start, w, prev in self.events:
                q = xy(name)
                f = ease((year - start + 3) / 6)
                if prev is not None:
                    a = xy(self.events[prev][0])
                    m = (a + q) * 0.5 + [0, -65]
                    v = np.linspace(0, 1, 120)[:, None]
                    points = (1 - v) ** 2 * a + 2 * v * (1 - v) * m + v**2 * q
                    layer = im.copy()
                    dots(layer, points, track, 17, 3.5)
                    im = mix(im, layer, w * 0.88 * ease((year - start + 8) / 7))
            for name, start, w, _ in self.events:
                q = xy(name)
                f = ease((year - start + 3) / 6)
                disc(im, q, 6, brown)
                if f:
                    layer = im.copy()
                    beacon(layer, q, 1, 14)
                    im = mix(im, layer, w * f)
        else:
            for name, *_ in labels[i]:
                disc(im, xy(name), 11, brown)
                disc(im, xy(name), 8, bone)
                disc(im, xy(name), 4, track)
            if other is not None:
                q = self.orig + (self.g.xy(other) - self.orig) * z
                if j.mail:
                    q += np.array([1, 21]) * z
                second_marker = q
                traveller(im, q, "mail" if j.mail else "chase", 0.0, blue)
            route = self.orig + (pos - self.orig) * z
            mode = "mail" if j.mail else "ship" if j.ship[k] else "walk"
            traveller(im, route, mode, n)
            if i == 1 and n > 0.1:
                disc(im, xy("Shore"), 29, gold, 2)
        for name, s, side, dy in labels[i]:
            boxes.append(callout(im, xy(name), s, side, dy, rec))
        info(im, j, t, rec, u, night, self.spread)
        return im, dict(
            rect=rec, boxes=boxes, xy=route, secondary=second_marker, zoom=z, u=u, night=night
        )
