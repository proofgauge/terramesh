# 地中海の木と草 v3

![オリーブ園の昼](preview/day.jpg)

[比較20組、昼と月夜の園、5秒の動画2本](preview/plants-v3.zip) ・ [13種のGLB](models/) ・ [結果と制約](CHECKS.md) ・ [直し方](直し方.md) ・ [根拠と利用条件](SOURCES.md)

ZIP全体を展開し、`index.html` を開く。比較は左が第2版、右が第3版。画像をクリックすると元の画素数で見られる。動画には音声がない。

## 植物を使う

GLBは1単位が1m。Blenderの「ファイル → インポート → glTF 2.0」で開き、地面を高さ0に置く。根元が原点で、地中の根や茎も含む。GLBでは東がX、上がY、北が−Z。生成器の内部では東・北・上をX・Y・Zとする。頂点色と拡散透過を使う。オリーブは表と銀色の裏が独立した面なので片面カリングを有効にする。陰影、空、土や水面は配置先で用意する。

|立体|既定高|変更点|
|---|---:|---|
|[fig](models/fig.glb)|4.6m|丸い3裂と5裂の葉、裏の太い脈、灰色の樹皮。夏には内側にも葉をつける|
|[reed](models/reed.glb)|2.3m|水位より下に始まる20本。若い穂12、開いた穂6、折れた茎2|
|[olive](models/olive.glb)|5m|房ごとに垂れる灰緑の葉と銀の裏、樹皮と枝痕|
|[wheat](models/wheat.glb)|0.96m|1区画35本。風下へ傾く穂、別々の粒と芒|
|[dry_grass](models/dry_grass.glb)|0.40m|48本に低い草と落ちた茎を重ねた群落|
|[cypress](models/cypress.glb)|12m|種値ごとに変わる枝の割れ目、緑の頂芽|

ほかに palm、acacia、poplar、tamarisk、grape、thorn、spring_grass を収録した。同梱のGLBはすべて近景、春、種値7、風速3m/sの設定。夏のいちじくや麦を使う場合は下のコマンドで生成する。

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

## Pythonから使う

各 `*.part.json` に種名、呼出し例、全体の寸法と視点を収めた。札は東・北・上の順で、寸法は地中を含む。カメラは横36mm、16対9。植物には立つ場所や座る場所がない。

```python
from plant import generate
meshes, placements, design_scale = generate("olive", seed=7)
```

各メッシュは頂点と三角形の組。頂点は座標3、法線3、線形RGB、揺れの係数、風による変位6組の順。三角形の4列目は材質番号。配置はメッシュ番号、位置、向きrad、倍率、風の変位。初版の幹に別の葉群を移すときは同じ樹種・種値・年齢・精細度に合わせる。配置の位置をその版の `design_scale` で割ると高さ合わせ前の座標になる。受け側の倍率を掛けて載せる。GLBでは `nodes[0].extras.designScale` を使う。葉群の拡縮と地中の根、表皮の厚みは版ごとに異なる。

## 描画と検査

```sh
python render.py fig --mode plate --season summer --lod medium plate.jpg
python render.py reed --mode bank --camera .081 0 1.04 2.774 5.43 .32 .133 reeds.jpg
python distance.py olive --distance 13 --time0 .375 olive.png
python build_models.py
python tests/models.py
python tests/botany.py
python tests/area.py
python tests/growth.py
python cards.py
python tests/cards.py
python tests/silhouette.py
python tests/transitions.py
npm install --no-save --no-package-lock gltf-validator@2.0.0-dev.3.10
node tests/validate.cjs
```

`build_models.py` は配布GLBを同名で再生成する。上書きしたくない編集物は別名で保存しておく。カメラは注視点の3成分、縦幅m、距離m、方位と仰角radの順。画像の `--height` は縦の画素数で植物高には `--size` を使う。距離切替の境界は画面上の高さ68～170pxと310～610px。

## 比較を再作成する

骨格の基準は [e491e54](https://github.com/proofgauge/terramesh/tree/e491e54fab278620f55173e950a4b9caf7148074) のスナップショット。別フォルダに展開する。比較は [第2版](https://github.com/proofgauge/terramesh/tree/d4d0eec3cedfca96a0a1b6f4753752426c43dd4e/plants-v2) とこの版をそれぞれのCPU描画器で生成する。光・視点・種値・季節を固定する。比較用画像は無風。

```sh
git clone --depth 1 -b delivery-plants-v1 https://github.com/proofgauge/terramesh.git ../v1
git clone --depth 1 -b delivery-plants-v2 https://github.com/proofgauge/terramesh.git ../v2
python tests/sockets.py ../v1
python tests/benchmark.py ../v2/plants-v2
python compare.py --base ../v2/plants-v2
python render.py olive --mode grove --lod auto --light day --width 1920 --height 1080 --ss 2 --atlas 4096 out/album/day.jpg
python render.py olive --mode grove --lod auto --light moon --width 1920 --height 1080 --ss 2 --atlas 4096 out/album/moon.jpg
python movies.py
python tests/wind.py
python bundle.py
```

既存の動画だけを検査する場合は、ZIPを展開して `python tests/wind.py 展開先`。生成時間は同じ環境をほかの描画で占有していない状態で測る。
