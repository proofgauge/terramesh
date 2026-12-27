"""Export the six machine-readable part cards from the actual camera data."""

import ctypes as ct
import json

from weather import ROOT, TIMES, lib, view, people

PARTS = [
    ("squall", "海の嵐と凪", "海 嵐 大波 雨 しぶき 凪 boat storm waves calm"),
    ("noon", "昼の暗闇", "昼 空 暗闇 地平線 noon darkness horizon"),
    ("rift", "岩が裂ける地震", "地震 石 亀裂 粉じん earthquake fissure rock dust"),
    ("deluge", "洪水と箱舟", "洪水 増水 雨 箱舟 flood rain ark"),
    (
        "pillars",
        "砂嵐と雲と火の柱",
        "砂漠 砂嵐 雲の柱 火の柱 dust storm cloud fire pillar",
    ),
    ("thaw", "雪と霧と稲妻と虹", "雪 霧 雷 稲妻 虹 snow fog lightning rainbow"),
]
DESCRIPTION = [
    "帆と舷を洗う波の奥に雨の幕がかかる",
    "石造りの街の奥に地平線が光る",
    "石畳の奥で岩が左右に割れ、粉じんが落ちる",
    "遠くの箱舟と、村の屋根を超えた水面が見える",
    "砂丘の上に立つ雲の柱を二人が見上げる",
    "雪の湖の右上で稲妻が枝分かれする",
]
lib.yaw.argtypes = [ct.c_int]
lib.yaw.restype = ct.c_float


def card(scene):
    name, ja, words = PARTS[scene - 1]
    values = view(scene)
    t = TIMES[scene - 1][1 if scene in (2, 3, 4) else 0]
    if scene == 5:
        t = 5.46
    eye, target, lens = values[:3], values[3:6], values[6]
    obj = dict(
        name=name,
        kind="act" if scene in (3, 4) else "sky",
        ja=ja,
        words=words.split(),
        module="weather.py",
        call=f"frame(scene={scene}, seconds={t}, width=960, height=540)",
        world="bible",
        hours=["day"],
        views=[
            dict(
                eye=eye, look=target, lens=lens, hour="day", says=DESCRIPTION[scene - 1]
            )
        ],
        never=["実測映像としての利用", "点滅や露出の追加後に検査せずに上映すること"],
    )
    if scene in (2, 3, 5):
        obj["ground"] = f"ground({scene}, x, y) -> z"
        obj["stand"] = [p[1:4] for p in people() if p[0] == scene]
    obj["from"] = (
        "手続き生成。terramesh の空・水・火のコードを組み込み。利用条件は SOURCES.md を参照"
    )
    return obj


if __name__ == "__main__":
    for scene in range(1, len(PARTS) + 1):
        obj = card(scene)
        (ROOT / f"{obj['name']}.part.json").write_text(
            json.dumps(obj, ensure_ascii=False, indent=2) + "\n"
        )
