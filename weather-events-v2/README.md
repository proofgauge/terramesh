# 六つの風景と天候

同じ時刻の風景を繰り返し描ける CPU レンダラー。メートル、右手系、上は +Z、前は +Y。Python から呼ぶと RGB8 の配列を返す。音声を扱わない。6 本目の標準設定には短い稲妻が 1 回ある。

## 最初の一枚

Debian 13、Python 3.10 以上、C++17、OpenMP、Embree **4**、FFmpeg と ffprobe を使う。このフォルダを作業場所にする。

```sh
sudo apt-get install g++ make libembree-dev python3-venv ffmpeg
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
make build/events.so build/analyse build/measure.so
python3 weather.py 1 sea.jpg --time 2.2 --width 1600 --samples 2
python3 weather.py 6 snow.jpg --time 4.1 --cue bolt 0 3.81 4.43
python3 weather.py 4 rise.mp4 --cue flood 0.85 1 9 --window rain 0.7 0 8
```

通常は 960 × 540、24 コマ毎秒。動画は指定時刻から 10 秒間。縦横を偶数にする。静止画は `--time` を省くと下表の先の時刻を描く。`--day` でその場の全効果を切り、日中の見え方を確かめられる。

|番号|札|場面|比較の時刻（秒）|変えられる項目|
|---|---|---|---|---|
|1|squall|嵐から凪へ、帆船|2.2 / 9.3|swell rain spray|
|2|noon|街の上の昼の暗闇|0.2 / 5|dark|
|3|rift|岩と石畳が裂ける|0.52 / 5.5|fracture slide dust|
|4|deluge|水が上がり、村を覆う|0.1 / 9.52|flood rain|
|5|pillars|砂嵐、雲の柱、火の柱|1.31 / 8.52|sand column flame|
|6|thaw|雪、霧、稲妻、晴れ間の虹|4.12 / 9.6|snow fog bolt bow|

`--cue` の後に項目、強さ（0〜1）、開始秒、終了秒の順で渡す。区間は 0.5 秒以上。変化の方向は `weather.CUES` に従う。例えば flood は区間の後も水位を保つ。`--window` は区間内で強まり弱まる。稲妻だけは専用の立ち上がりと減衰を使う。

```python
from weather import frame, ground, people

image, metres = frame(scene=3, seconds=5.5, width=960, height=540, measure=True)
for scene, x, y, yaw, height, robe, trim in people():
    z = ground(int(scene), x, y)
    print(int(scene), x, y, z, yaw, height)
```

`metres` はカメラ正面の最初の交点までの距離。空まで抜けると 8000。札の `stand` の向きは +Y から +Z 軸回りの右手回転、単位は度。`checks/people.csv` に原点の標高、身長、二色の16進値もある。6 人は静止地面上の差し替え対象で、各場面 2 人。船内の乗員は舟の傾きに従う局所部品。固定の足場を持たない。札は各場面の一時点の入口で、時刻の変更は呼び出し側から行う。実行時に外部素材を取得しない。

## 再検査

```sh
python3 cards.py
python3 -m unittest -v
python3 render.py
python3 audit.py
python3 measure.py --sea
python3 repeat.py
python3 report.py
```

`build` に元の RGB、`build/show` に動画と静止画、`checks` に表を作る。全て作る場合は空き容量を 3 GB 以上見込む。`render.py 4`、`audit.py 4`、`repeat.py 4` で番号を限定できる。`--sea` には 1 の描画結果が要る。遮蔽、地層、足元だけなら `python3 measure.py` でよい。`--sea` では全 240 コマに対し波頭の見通しも調べる。

旧版との比較を再現するには [出どころ](SOURCES.md) の固定版から `weather-events-v1` を別の場所に展開する。`OLD` は旧版の Makefile があるディレクトリ。例ではこのディレクトリを `old-weather` として参照する。

```sh
make previous OLD=old-weather
python3 measure.py --compare --sea
```

[測定方法と限界](CHECKS.md) ・ [直し方](直し方.md) ・ [出どころ](SOURCES.md)
