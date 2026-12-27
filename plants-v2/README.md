# 地中海の木と草 v2

![オリーブ園の昼](preview/day.jpg)

[比較14組、昼と月夜の園、5秒の動画2本](preview/plants-v2.zip) ・ [13種のGLB](models/) ・ [結果と制約](CHECKS.md) ・ [直し方](直し方.md) ・ [根拠と利用条件](SOURCES.md)

ZIP全体を展開し、`index.html` を開く。比較は左が初版、右が第2版。画像をクリックすると元の画素数で見られる。動画には音声がない。

## 植物を使う

GLBは1単位が1m。Blenderの「ファイル → インポート → glTF 2.0」で開き、地面を高さ0に置く。根元が原点で、地中の根や茎も含む。GLBでは東がX、上がY、北が−Z。生成器の内部では東・北・上をX・Y・Zとする。頂点色と拡散透過を使う。オリーブは表と銀色の裏が独立した面なので片面カリングを有効にする。陰影、空、土や水面は配置先で用意する。

|立体|既定高|変更点|
|---|---:|---|
|[fig](models/fig.glb)|4.6m|丸い3裂と5裂の葉、薄い縁、波打ち、灰色の皮、葉柄の付け根の実|
|[reed](models/reed.glb)|2.3m|水位より下に始まる17本の茎と薄茶～銀の穂|
|[olive](models/olive.glb)|5m|枝先ごとの明暗、葉の寸法、幹の裾と根|
|[wheat](models/wheat.glb)|0.96m|1区画35本。風向きに合わせて穂が傾く|
|[dry_grass](models/dry_grass.glb)|0.40m|48本に低い草と落ちた茎を重ねた群落|
|[cypress](models/cypress.glb)|12m|細い頂芽、透けにくい樹冠|

ほかに palm、acacia、poplar、tamarisk、grape、thorn、spring_grass を収録した。すべて近景、春、種値7、風速3m/sの設定。夏のいちじくや麦を使う場合は下のコマンドで生成する。

## 生成する

このREADMEと同じフォルダから実行する。Linux、Python 3.10以上、C++17、NumPy、Pillowを使用。動画にはlibx264付きFFmpegとffprobeを用意する。初回に `.build/` へC++の実行ファイルを作る。

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python plant.py olive --age 300 --height 5 --seed 7 --lod near --wind 3 tree.glb
python plant.py fig --season summer --seed 7 fruit.glb
python plant.py wheat --season summer --direction 18 --origin 4 0 field.glb
python plant.py reed --direction 18 --wind 2.5 bank.glb
```

- `--lod` は near、medium、far。個別の葉の寸法はnearで見る。遠景では複数の葉を束ねて面を減らす。
- `--direction` は風下。東を0°として北に向かって増える。麦と葦は茎の配置を保ったまま穂を同じ方角にそろえる。複数株を植えるときは各GLBの向きをそろえ、`--seed` と `--origin` を変える。`--origin` は位相用の東・北の距離mで、モデルの原点は動かない。
- `--wind` は0～12。0は静止。既存の再生環境に合わせて、GLBには4秒周期の `Wind 4s` がある。24fpsでは0～95コマを再生し、96は閉じるキー。ZIPはこの1周を0.8倍速で5秒にしたもの。すべての株で再生時計を合わせる。
- `--height` は静止時の最高点。`--age` はオリーブの樹齢表現で1～1500。季節は spring、summer、autumn、winter。冬は落葉する種がある。

## 描画と検査

```sh
python render.py fig --mode plate --season summer --lod medium plate.jpg
python render.py reed --mode bank --camera .081 0 1.04 2.774 5.43 .32 .133 reeds.jpg
python distance.py olive --distance 13 --time0 .375 olive.png
python build_models.py
python tests/models.py
python tests/botany.py
python tests/area.py
python tests/silhouette.py
python tests/transitions.py
npm install --no-save --no-package-lock gltf-validator@2.0.0-dev.3.10
node tests/validate.cjs
```

`build_models.py` は配布GLBを同名で再生成する。上書きしたくない編集物は別名で保存しておく。カメラは注視点の3成分、縦幅m、距離m、方位と仰角radの順。画像の `--height` は縦の画素数で植物高には `--size` を使う。距離切替の境界は画面上の高さ68～170pxと310～610px。

## 比較を再作成する

旧版は [e491e54](https://github.com/proofgauge/terramesh/tree/e491e54fab278620f55173e950a4b9caf7148074) のスナップショット。別フォルダに展開する。初版のコードと第2版のコードを同じ描画器につなぎ、光・視点・種値・季節を固定する。比較用画像は無風。

```sh
git clone --depth 1 -b delivery-plants-v1 https://github.com/proofgauge/terramesh.git ../base
python tests/benchmark.py ../base
python compare.py --base ../base
python render.py olive --mode grove --lod auto --light day --width 1920 --height 1080 --ss 2 --atlas 4096 out/album/day.jpg
python render.py olive --mode grove --lod auto --light moon --width 1920 --height 1080 --ss 2 --atlas 4096 out/album/moon.jpg
python movies.py
python tests/wind.py
python bundle.py
```

既存の動画だけを検査する場合は、ZIPを展開して `python tests/wind.py 展開先`。生成時間は同じ環境をほかの描画で占有していない状態で測る。
