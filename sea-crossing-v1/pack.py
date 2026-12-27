"""Build the local gallery only when its metrics match the four reviewed clips."""

import json
from hashlib import sha256
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np
from PIL import Image

from crossing import FPS, ROOT, N, field

QA = ROOT / "checks"
MEDIA = ROOT / "build/show"


def table():
    notes = [
        """# 既定値での計測

## 無音動画

| 番号 | 枚数 | 秒/枚 平均 | 秒/枚 最大 | ピーク MiB | 点滅の不合格区間 生/復号 | 飛び 生/復号 | 反転面積の最大 px 生/復号 | 空間相関 最大 | 時間相関 最大 |
|---|---|---|---|---|---|---|---|---|---|"""
    ]
    for i in range(1, 5):
        record = json.loads((QA / f"{i}.json").read_text())
        assert record["sha256"] == sha256((MEDIA / f"{i}.mp4").read_bytes()).hexdigest()
        assert record["frames"] == N
        repeat = json.loads((QA / f"{i}-patterns.json").read_text())
        assert repeat["distinct"] == N
        scores = [
            max(repeat[side][axis + "_max"] for side in ("left", "right"))
            for axis in ("spatial", "temporal")
        ]
        assert max(scores) < 0.95
        a, b = record["raw"], record["movie"]
        for label, data in (("raw", a), ("movie", b)):
            assert not data["failed_windows"] and not data["frame_jumps"]
            assert data["peak_general"] == data["peak_red"] == data["peak_rapid"] == 0
            windows = np.loadtxt(QA / f"{i}-{label}-windows.csv", delimiter=",", skiprows=1)
            assert len(windows) == N - FPS + 1 and not windows[:, -1].any()
        notes.append(
            f"""| {i} | {N} | {record["mean_seconds"]:.4f} | {record["max_seconds"]:.4f} | {record["peak_RSS_MiB"]:.2f} | {a["failed_windows"]}/{b["failed_windows"]} | {len(a["frame_jumps"])}/{len(b["frame_jumps"])} | {a["peak_reversal_px"]}/{b["peak_reversal_px"]} | {scores[0]:.3f} | {scores[1]:.3f} |"""
        )
    stills = np.genfromtxt(QA / "stills.csv", delimiter=",", names=True)
    assert len(stills) == 8
    notes.append(f"""
動画は 960×540、2 光線/画素、24 fps、8 秒。各ファイルの時刻を ffprobe で 192 枚すべて照合。静止画 8 枚は 1600×900、4 光線/画素、平均 {stills["seconds"].mean():.3f} 秒/枚、ピーク {stills["peak_rss_KiB"].max() / 1024:.2f} MiB。Linux x86-64、CPU 4 論理コア相当、OpenMP 4。初回準備を含む image の経過時間を取り、圧縮と検査は除いた。メモリーは描画を行う Python プロセスの起動以来の最大常駐量で、共有ライブラリと C++ の領域を含む。ffmpeg 等の別プロセスは含めない。

- 検査は各動画の圧縮前と復号後に独立に実施。sRGB を線形化し、暗い側が 0.8 未満、輝度差 0.1 以上の方向転換を追った。画面内の全 320×240 矩形のうち面積 19,200 px 超の一般反転、飽和赤の変化、1 秒で 7 回以上反転した画素群を検出。24 枚ずつ 1 枚ずらした 169 区間を調べた。飽和赤の面積の上限も確認。表は閾値を超えた区間で、小さな反射の輝度変動は残る。
- 1 コマの飛びは正規化した全画面 RGB 平均絶対差 0.13 超、平均相対輝度の差 0.07 超、または中央の 1 枚だけが両隣から大きく外れる往復を検出。往復は前後の差の大きい側の 2.2 倍 + 0.032 を往復とも超え、かつ中央輝度が両隣平均から 0.012 超外れた場合。局所の微小な変化やカット間の視点切替は対象外。
- 元の RGB と復号した濃淡画像で、各動画の同一コマは 0。左右端から 8 px 内側の 160×120 領域を 2 か所固定して水の繰り返しを調べた。上端 y は順に 414、184、173、248。濃淡の縦横混合差分を正規化し、12 px 以上の平行移動、24 枚以上離れた全組の時間差を検査。空間は移動と直交する向きに 1 点おき。最大相関 0.95 以上を反復の疑いとする。岸や空が一部入るため全画面の全周期を否定する試験ではない。

## 砂面とカメラ
""")
    contact = np.genfromtxt(QA / "contact.csv", delimiter=",", names=True)
    assert len(contact) == 4 * N and contact["eye_above_m"].min() > 0
    r = contact[contact["shot"] == 3]
    assert len(r) == N and r["max_sole_gap_m"].max() <= 0.01 and r["above_tide_m"].min() > 0
    notes.append(f"""全カットを各 192 枚で調べ、目と砂・水面の鉛直差は最小 {contact["eye_above_m"].min():.3f} m。列には {int(r["people"].max())} 人。最後に離れていく手前の一人を 1.70 m に設定。歩行中の足元から頭頂まで {r["reference_height_m"].min():.3f}〜{r["reference_height_m"].max():.3f} m。支持足延べ {int(r["supports"].sum()):,} 点で、靴の最下頂点と砂面の差は最大 {r["max_sole_gap_m"].max() * 1000:.3f} mm。全歩行点の砂と変形水面の差は最小 {r["above_tide_m"].min():.3f} m。水が戻る俯瞰で人物は 0 人。札の視線は中心光線の最初の障害まで 10 m より遠く、目は地面・水面の両方より 0.2 m 以上高いことを実行時に検査した。

## 寸法

全体 20 秒、y=0〜62 m に 2 m 間隔の 32 断面。横は 5 cm 間隔。原点から左右で最初に砂より水面が高くなる点の間隔と両側のピークを測り、中央値を記載した。

| 公称の高さ m | 公称の幅 m | 露出幅 m | 左の峰 m | 右の峰 m |
|---|---|---|---|---|""")
    x, y = np.linspace(-25, 25, 1001), np.linspace(0, 62, 32)
    for h, w in [(10.5, 17), (4, 17), (18, 17), (10.5, 9), (10.5, 34), (18, 9), (4, 34)]:
        d = field(x[None, :], y[:, None], height_m=h, width_m=w)
        z = d["z"]
        wet = z > d["ground"]
        width = 0.05 * (np.argmax(wet[:, 500:], axis=1) + np.argmax(wet[:, 500::-1], axis=1))
        notes.append(
            f"| {h} | {w} | {np.median(width):.2f} | {np.median(z[:, :500].max(1)):.2f} | {np.median(z[:, 500:].max(1)):.2f} |"
        )
    companion = json.loads((QA / "companion.json").read_text())
    assert max(companion["maximum_abs_dz_du_dv"]) < 1e-5
    notes.append(f"""
外海は delivery-water-v1 の Water.field と、4 方向、各 9 時点、各 129×129 点の合計 {companion["outside_points"]:,} 点で比較。高さに +1.34 m を加えた後の高さ・水平速度 2 成分の最大絶対差は順に {companion["maximum_abs_dz_du_dv"]}。同梱の checks フォルダに表の根拠を収録した。第三者の初見評は未実施。
""")
    return "\n".join(notes)


def pack():
    dst = ROOT / "preview" / "sea-crossing-v1.zip"
    dst.parent.mkdir(exist_ok=True)
    (ROOT / "CHECKS.md").write_text(table())
    files = [ROOT / n for n in ("index.html", "CHECKS.md", "LIMITS.md", "SOURCES.md", "LICENSE")]
    for i in range(1, 9):
        p = MEDIA / f"{i:02d}.jpg"
        with Image.open(p) as a:
            assert a.size == (1600, 900)
            a.verify()
        files.append(p)
    files.extend(MEDIA / f"{i}.mp4" for i in range(1, 5))
    tmp = MEDIA / "pack.tmp"
    with ZipFile(tmp, "w", ZIP_DEFLATED, compresslevel=6) as zipfile:
        for p in files:
            zipfile.write(p, p.name)
        for p in sorted(QA.glob("*")):
            if p.suffix in (".json", ".csv"):
                zipfile.write(p, "checks/" + p.name)
    assert tmp.stat().st_size <= 25000000, tmp.stat().st_size
    with ZipFile(tmp) as archive:
        assert archive.testzip() is None
    tmp.replace(dst)
    print(dst.name, dst.stat().st_size, sha256(dst.read_bytes()).hexdigest())


if __name__ == "__main__":
    pack()
