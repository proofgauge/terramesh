"""Entry points for the two-dimensional inserts. t runs from 0.0 through 1.0."""

import json
from pathlib import Path

from maps import names
from render import scene


def motion(key="circuit", wind=1.0):
    if key == "letters":
        return scene(3, wind=wind, mail=True)
    if key in ["books", "news"]:
        return scene(4, spread={"books": "本", "news": "うわさ"}[key])
    return scene(names.index(key), wind=wind)


def cards():
    for key, title, words in [
        ("circuit", "東地中海の一周", ["アンティオキア", "コリント", "Mediterranean circuit"]),
        ("desert", "半島への道と追跡", ["エジプト", "シナイ", "Sinai route", "pursuit"]),
        ("return", "川沿いの帰路", ["バビロン", "帰還", "Babylon return"]),
        ("lake", "湖への山道", ["エルサレム", "ガリラヤ", "Galilee"]),
        ("spread", "町の灯が広がる", ["教会", "広がり", "town lights"]),
        ("gate", "港から町の門へ", ["ヨッパ", "門", "gate descent"]),
        ("letters", "手紙と返事", ["伝令", "手紙", "mail"]),
        ("books", "本が広がる例", ["本", "流通", "books"]),
        ("news", "うわさの広がり", ["うわさ", "町", "news"]),
    ]:
        yield dict(
            name=key,
            kind="act",
            ja=title,
            words=words,
            module="parts.py",
            call=f"motion('{key}', 1.0)",
            world="bible",
            never=["実測経路", "日程・人数の根拠", "実寸配置"],
            **{
                "from": "Original drawing and motion MIT, maps-v1 control coordinates and river lines, Wikidata CC0. See 資料.md."
            },
        )


if __name__ == "__main__":
    Path("cards").mkdir(exist_ok=True)
    for c in cards():
        Path("cards", c["name"] + ".part.json").write_text(
            json.dumps(c, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
