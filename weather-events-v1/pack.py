"""Build a self-contained gallery, tables and a verified, size-limited ZIP."""

import csv
import json
import zipfile
from hashlib import sha256

import numpy as np
from PIL import Image

from audit import QA
from cards import PARTS, card
from render import OUT, VIDEO, N
from weather import CUES, FPS, ROOT, TIMES, frame

CAPTIONS = [
    "波に持ち上げられた船首を見てください。雨が先にやみ、白い波頭が消え、帆の影が水面に戻ります。",
    "街並みがいったん暗くなってから戻ります。最も暗い時にも屋根と山の間には細く光が残ります。",
    "手前の石畳がずれ、崖の奥に空がのぞきます。カメラを固定して、落ちる小石と舞う粉じんを見せています。",
    "左の木の幹と右の石段が水に沈みます。遠くの屋根の付いた箱舟は水面と一緒に上がります。",
    "砂の幕が左から二人の前を横切り、白い雲が立ち上がります。火の柱が現れると稜線にも明かりが移ります。",
    "雪、霧、右上の稲妻が一度。霧が晴れて、舟の上に虹がかかります。",
]


def gallery():
    entries = [dict(n=i, ja=PARTS[i - 1][1], text=CAPTIONS[i - 1]) for i in CUES]
    page = (
        (ROOT / "gallery.html")
        .read_text()
        .replace("__ENTRIES__", json.dumps(entries, ensure_ascii=False))
    )
    (VIDEO / "index.html").write_text(page)


def tables(records):
    rows = [
        "# 10 秒間の測定結果",
        "",
        "各動画は 960 × 540、24 fps。時刻は 0 から 239/24 秒までで表示時間は 10 秒。ffprobe で復号時刻と長さを検査した。座標は m。秒数はこの実行の実測。",
        "",
        "|場面|基準にした大きさ|静止画の秒|効果あり 240 枚（秒）|昼 240 枚（秒）|倍率|",
        "|---|---|---|---:|---:|---:|",
    ]
    ref = ["帆船 7.12 m", "人 1.70 m", "人 1.70 m", "箱舟 19.30 m", "人 1.70 m", "帆船 7.12 m"]
    for r in records:
        i = r["scene"] - 1
        rows.append(
            f"|{PARTS[i][1]}|{ref[i]}|{TIMES[i][0]}、{TIMES[i][1]}|{r['event_s']:.2f}|{r['day_s']:.2f}|{r['ratio']:.3f}|"
        )
    rows += [
        "",
        "各時刻で通常と効果ありを 1 回ずつ、偶数と奇数のコマで順番を反転。地形、カメラ、光線数、解像度は共通。初期構築後に各呼び出しを perf_counter で計り、出力書き込みと符号化を除外。合計時間で 2 倍を超える場面は失敗とする。環境や同時実行で秒数は変わる。",
        "",
        "## 点滅と飛び",
        "",
        "1 秒の窓を 1 コマずつずらして各 217 窓を走査した。面積の単位は画素。一般・赤・稲妻は 1 秒内の最大回数、違反窓と飛びは全編の件数。明るさの変化は画面全体の平均相対輝度の隣接差の絶対値の最大。",
        "",
        "|番号|対象|反転の最大面積|高速反転の最大面積|一般|赤|稲妻|違反窓|飛び|明るさの変化|",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in records:
        for label, key in [("元の絵", "raw"), ("動画", "movie")]:
            q = r[key]
            rows.append(
                f"|{r['scene']}|{label}|{q['peak_reversal_px']}|{q['peak_fast_px']}|{q['peak_general']}|{q['peak_red']}|{q['peak_bolts']}|{q['failed_windows']}|{len(q['frame_jumps'])}|{q['max_light_delta']:.5f}|"
            )
    rows += ["", (ROOT / "method.md").read_text().strip(), ""]
    (ROOT / "CHECKS.md").write_text("\n".join(rows))


def verify():
    for i in CUES:
        r = json.loads((QA / f"{i}.json").read_text())
        assert r["scene"] == i and r["frames"] == N and r["ratio"] <= 2
        assert sha256((VIDEO / f"{i}.mp4").read_bytes()).hexdigest() == r["sha256"]
        name = PARTS[i - 1][0]
        assert json.loads((ROOT / f"{name}.part.json").read_text()) == card(i)
        for kind in ("movie", "raw"):
            assert r[kind]["failed_windows"] == 0 and not r[kind]["frame_jumps"]
            with (QA / f"{i}-{kind}-windows.csv").open() as f:
                records = list(csv.DictReader(f))
            assert len(records) == N - FPS + 1 and all(int(row["fail"]) == 0 for row in records)
        for letter in "ab":
            with Image.open(VIDEO / f"{i}{letter}.jpg") as pic:
                assert pic.size == (1600, 900)
                pic.verify()
        # Reject old caches. Rebuild three non-consecutive source frames.
        raw = np.memmap(OUT / f"{i}.rgb", mode="r", dtype=np.uint8, shape=(N, 540, 960, 3))
        for index in (0, 91, 219):
            np.testing.assert_array_equal(frame(i, index / FPS), raw[index])
        yield r


def write_archive():
    records = list(verify())
    tables(records)
    gallery()
    files = [VIDEO / "index.html", ROOT / "LIMITS.md", ROOT / "CHECKS.md", ROOT / "SOURCES.md"]
    for i in CUES:
        files += [VIDEO / f"{i}.mp4", VIDEO / f"{i}a.jpg", VIDEO / f"{i}b.jpg"]
        files += [QA / f"{i}-movie-windows.csv"]
    path = ROOT / "preview/weather-events-v1.zip"
    path.parent.mkdir(exist_ok=True)
    temp = OUT / path.name
    with zipfile.ZipFile(temp, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for p in files:
            z.write(p, p.name)
    with zipfile.ZipFile(temp) as z:
        assert len(z.namelist()) == len(files) and z.testzip() is None
        assert temp.stat().st_size <= 25_000_000
    temp.replace(path)
    print(path, path.stat().st_size, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    write_archive()
