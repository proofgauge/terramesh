"""Build and exercise the six offline descriptors, without eval or importing from a card."""

import ast, csv, json
from pathlib import Path
import numpy as np
from views import View, NAMES, camera
from render import STILL_TIME

HOME = Path(__file__).resolve().parent
NOTES = (
    (
        "月明かりと朝の海峡",
        "雲 光芒 山 海 月 朝 山並み dawn moonlight sea mountains god-rays",
        "月明かりを映す海と島",
        "雲間の朝日と海峡",
        "天体配置の復元や実在海岸の測量には使わない",
    ),
    (
        "春の天の川",
        "星空 夜 天の川 星座 春 30年 Jerusalem stars galaxy night",
        "丘と南東の天の川",
        "3分間の星の動き",
        "惑星や月を含む完全な夜空、現在の夜空、測地用には使わない",
    ),
    (
        "石の間の芽",
        "双葉 発芽 早回し 岩 土 芽 seedling stones leaves timelapse",
        "石のすき間から立ち上がる芽",
        "開いた双葉と水滴",
        "個別の種の成長速度の証拠には使わない",
    ),
    (
        "雨後の花野",
        "雨 花 荒れ野 草原 開花 wildflowers steppe rain meadow bloom",
        "乾いた草地と遠くで開く花",
        "色ごとに群れた花",
        "雨粒が降っている場面や植物種の同定には使わない",
    ),
    (
        "森から砂丘へ",
        "朝 木漏れ日 森 滝 水しぶき 風 砂丘 oasis morning forest waterfall wind dunes",
        "木漏れ日と滝",
        "風が砂を運ぶ尾根",
        "実在の地形の復元、水量や風速の測定には使わない",
    ),
    (
        "川を見下ろす上昇",
        "上昇 谷 川 雲 海岸 空撮 ascent aerial valley clouds river",
        "岸辺の草と谷",
        "雲を越えた川の全景",
        "飛行の速度訓練や実地の航法に使わない",
    ),
)


def card(view):
    i = view.idx
    ja, words, one, two, limit = NOTES[i]
    dates = [("night", "day"), ("night", "night")][i] if i in (0, 1) else ("day", "day")
    poses = []
    for t, h, s in zip(STILL_TIME[i], dates, (one, two)):
        c = camera(i, t)
        poses.append({"eye": c[:3], "look": c[3:6], "lens": c[6], "hour": h, "says": s})
    row = dict(
        name=view.name,
        kind="sky" if i == 1 else "place",
        ja=ja,
        words=words.split(),
        module="views.py",
        call=f'View("{view.name}", person=False, mode="cycle")',
        hours=sorted(set(dates)),
        ground="ground(x, y) -> z",
        stand=[[*view.stand, 0]],
        views=poses,
        never=[limit],
        **{"from": "Original procedural geometry and light, MIT. See SOURCES.md."},
    )
    if i == 1:
        row.update(world="bible")
        row["from"] = (
            "Hipparcos numeric data, CC0 1.0. Procedural landscape and galactic light, MIT. See SOURCES.md."
        )
    else:
        row["light"] = {"sun": view.sun()}
    return row


def filename(name):
    return HOME / (name + ".part.json")


def load(desc, person):
    if desc["module"] != "views.py":
        raise ValueError("module")
    expr = ast.parse(desc["call"], mode="eval").body
    if (
        not isinstance(expr, ast.Call)
        or not isinstance(expr.func, ast.Name)
        or expr.func.id != "View"
    ):
        raise ValueError("call")
    args = [ast.literal_eval(node) for node in expr.args]
    opts = {node.arg: ast.literal_eval(node.value) for node in expr.keywords}
    if opts["person"] is not False or len(opts) != 2 or args != [desc["name"]]:
        raise ValueError("description")
    opts["person"] = person
    return View(*args, **opts)


def test_card(name):
    data = json.loads(filename(name).read_text(encoding="utf8"))
    assert data["name"] == name
    with load(data, False) as v:
        assert data == card(v)
        # Slice the view cone around the optical axis. No surface may cover its near part.
        dist = []
        frames = []
        for u, shot in zip(STILL_TIME[v.idx], data["views"]):
            cam = [*shot["eye"], *shot["look"], shot["lens"]]
            frame = v.draw(u, 320, 1, cam)
            frames.append(frame)
            assert frame.std() > 8
            if name == "stars":
                assert v.visible > 800
            a = np.array(cam[:3])
            d = np.array(cam[3:6]) - a
            right = np.cross(d, [0, 0, 1])
            up = np.cross(right, d) / np.linalg.norm(d)
            for i in (-1, 0, 1):
                for j in (-1, 0, 1):
                    depth = v.depth(
                        [*a, *(a + d + (i * right + j * up) * 0.12), cam[6]]
                    )
                    dist.append(depth)
                    assert depth > (0.05 if name == "sprout" else 0.8), (name, depth)
        for u in np.linspace(0, 1, 97):
            x, y, z, *_ = camera(v.idx, u)
            assert z > v.ground(x, y)
    with load(data, True) as test:
        assert not data.get("seat")
        for x, y, angle in data["stand"]:
            assert (x, y) == test.stand and angle == 0
            stature, foot = test.support()
            assert abs(stature - 1.70) < 0.0001
            assert max(map(abs, foot)) <= 0.01, (name, foot)
            appear = test.draw(STILL_TIME[test.idx][0], 320, 1)
            pixels = int(np.any(appear != frames[0], axis=2).sum())
            assert pixels > 1, (name, pixels)
            yield (
                name,
                x,
                y,
                round(test.ground(x, y), 6),
                round(stature, 6),
                *[round(h * 1000, 5) for h in foot],
                round(min(dist), 5),
                pixels,
            )


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--report", type=Path)
    opt = ap.parse_args()
    rows = []
    for name in NAMES:
        if opt.write:
            with View(name) as v:
                with filename(name).open("x", encoding="utf8") as f:
                    print(json.dumps(card(v), ensure_ascii=False, indent=2), file=f)
        for item in test_card(name):
            print(item, flush=True)
            rows.append(item)
    if opt.report:
        with opt.report.open("x", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(
                "name x y ground_m height_m left_mm right_mm nearest_m changed_pixels".split()
            )
            w.writerows(rows)
