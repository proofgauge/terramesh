# 六つの風景

地形と天候を同じ視点で描く CPU 用の部品。Python から時刻を秒で渡すと、静止画 1 枚を返す。地形、衣服、舟、空、水、炎をすべてコードで作る。

[見本をまとめた ZIP](preview/weather-events-v1.zip) を展開し、`index.html` を開く。6 本は各 10 秒、音なし、24 fps、960 × 540。再生は手動。雪山には細い稲妻が 1 回入る。静止画は各 2 枚、1600 × 900。最初に題名を伏せ、見るたびに順番を変える。

## 動かす

Debian 13 の例。C++17、OpenMP、Embree **4** のヘッダと共有ライブラリ、Python 3.10 以上、NumPy、Pillow、FFmpeg と ffprobe が必要。作業場所はこの README のあるディレクトリ。

```sh
sudo apt-get install g++ make libembree-dev python3-venv ffmpeg
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
make build/events.so build/analyse
python3 weather.py 1 storm.jpg --time 2.2 --width 1600 --samples 2
python3 weather.py 1 still.jpg --time 9.3
python3 weather.py 4 water.mp4 --cue flood 0.85 1 9 --window rain 0.7 0 8
python3 weather.py 6 snow.jpg --time 3 --cue bolt 0 3.81 4.43
```

MP4 は指定した秒から 10 秒、画像はその時点の 1 枚。幅は 16 の倍数を推奨。全体を 16:9 とし、動画は縦横とも偶数にする。`--samples 2` は画素内に 2 本の光線を通す。`--day` で全効果を 0 にして、同じ地形とカメラを使った昼を描く。単独で作った MP4 は画質指定で、見本の一括出力は容量を考えて場面別にビットレートを指定している。

## 時間と強さ

`--cue 効果名 強さ 開始秒 終了秒` を複数指定できる。強さは 0～1、区間は 0.5 秒以上。上昇は終了後に保持、下降は開始前に保持。山形は上がってから下がる。一定は指定区間の外側で徐々に変化。区間の外を 0 にするには `--window` を使う。稲妻はどちらでも 1 回だけ発光する。

|番号|見えるもの|既定の効果と区間（秒）|
|---|---|---|
|1|木の舟、高波、横なぐりの雨、飛沫がやんで凪になる|swell 5.7–7.4、rain 5.8–7、spray 6–7.3 が下降|
|2|昼の街が暗くなって地平線の光が残り、明るさが戻る|dark 0–10 の山形。正午から 15 時までの 3 時間を 10 秒に圧縮。中心で最も暗い|
|3|石畳と崖に亀裂。岩がずれて粉じんが落ちる。視点は固定|fracture 1.2–5.8、slide 1.3–6.4 が上昇。dust 1.38–9.61 が山形|
|4|雨の奥に屋根の付いた箱舟。石段の水位が 3.54 m 上昇|flood 0.2–9.8 が上昇。rain 0–10 は 0.89 で一定|
|5|二人の前に砂嵐、雲の柱、火の柱が現れる|sand 0–5.8 と column 1.4–8 が山形。flame 5–7.5 が上昇|
|6|雪と霧の湖、細い稲妻、晴れ間に虹|snow 2.2–5.5 が下降。fog 0–6.81 が山形で 0.88。bow 5.1–8.8 が上昇。bolt 3.81–4.43 が 0.93|

表に強さの記載がない効果は 1。下例で波は時間とともに低くなり、雨は 1～6 秒に限られる。

```python
from weather import frame
from PIL import Image

rgb = frame(scene=1, seconds=3.25, width=960, height=540,
            cues={"swell": (0.8, 4, 7), "rain": (0.6, 1, 6, "window")})
Image.fromarray(rgb).save("frame.png")
```

返り値は高さ × 幅 × RGB、uint8、上から下の順。`measure=True` なら画像と中央の光線が形に当たるまでの m を返す。背景だけのときは 8000。見本の札は `*.part.json`。単位は m、+X が右、+Y が前、+Z が上。レンズは横 36 mm 換算。立ち位置は静止した床のある場面に限り、方位は +Y を基準に上から見て反時計回り。`ground(番号, x, y)` は高さ 12 m から下向きに静止物に当てた最初の点を返す。登録した立ち位置の付近で使う。水面や動く石の上を歩かせる計算には使えない。

## 検査と一括出力

```sh
make checks
python3 cards.py
python3 render.py
python3 audit.py
python3 pack.py
```

`make checks` は配布された札の読み込みと場面の実行を含む。札の数値を直す場合は生成元を直してから `python3 cards.py` で再生成し、再度検査する。全 6 本の計算には作業領域に約 2.4 GB と時間が必要。例として `python3 render.py 3`、`python3 audit.py 3` で 3 番だけを更新できる。ファイルは build/、checks/ と preview/ に上書きされる。検査では Python の最適化オプションを使わない。

[数値と判定](CHECKS.md)　[弱い所](LIMITS.md)　[直し方](直し方.md)　[出どころ](SOURCES.md)
