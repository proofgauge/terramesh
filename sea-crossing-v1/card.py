"""Extract measured camera transforms from the same frame constructor."""

import json

from crossing import ROOT, survey

PATH = ROOT / "sea-crossing-v1.part.json"


def card():
    views = []
    for i, label in enumerate(
        (
            "風の立つ沖と雲の柱",
            "浅瀬に露出した砂と両岸",
            "背中に荷を負った人の列と左右の水",
            "閉じる流れを見下ろす",
        ),
        1,
    ):
        v = survey(i)
        views.append(
            {"eye": v["eye"], "look": v["look"], "lens": v["lens"], "hour": "night", "says": label}
        )
    return dict(
        name="sea-crossing-v1",
        kind="act",
        ja="風と浅瀬の道",
        words=[
            "海",
            "風",
            "砂州",
            "水の壁",
            "干出",
            "渡る",
            "夜明け前",
            "sea",
            "wind",
            "shoal",
            "crossing",
            "parting water",
        ],
        module="crossing.py",
        call="image(shot=3, second=4.0, height_m=10.5, width_m=17.0)",
        world="bible",
        hours=["night"],
        views=views,
        light={"sun": survey()["sun"]},
        never=["水理・避難・航路の判断", "渡った地点や時刻の同定", "人物の接写"],
        **{
            "from": "SOURCES.md / LICENSE, procedural generation, terramesh delivery-water-v1 + delivery-weather-events-v1"
        },
    )


if __name__ == "__main__":
    PATH.write_text(json.dumps(card(), ensure_ascii=False, indent=2) + "\n")
