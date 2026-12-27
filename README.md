# Terramesh Plants

地中海域の樹木と草を、メートル単位のアニメーション付き GLB で生成する。配布用の 13 種は [models](models/) にある。植木の中心を原点、地表を高さ 0 とする。プレビューは [plants-v1.zip](preview/plants-v1.zip) を展開して `index.html` を開く。

![オリーブの園](preview/grove.jpg)

## 1 本生成する

Linux、Python 3.10 以上、C++17 対応の `c++`、NumPy が必要。画像には Pillow、動画には libx264 対応 FFmpeg と ffprobe を使う。外部アセット、GPU、Blender は生成に不要。以下はリポジトリの直下で実行する。

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python plant.py olive --age 300 --height 5 --season spring --seed 7 --wind 3 olive.glb
python plant.py olive --age 18 --height 2.6 --lod medium young.glb
python plant.py olive --age 1000 --height 5 --lod near old.glb
python plant.py wheat --height 0.96 --season summer --wind 3 --origin 4 0 --direction 18 wheat.glb
```

初回に `.build/` へ自動コンパイルする。別のコンパイラは `CXX=g++` などで選ぶ。既定の `--seed 7` は同じツール環境で同じ形になる。木ごとに変えると枝ぶりと葉の配列が変わる。`python build_models.py` で配布した 13 個を再生成できる。

| 種 | 既定高 m | 種 | 既定高 m |
|---|---:|---|---:|
| olive オリーブ | 5 | grape ブドウ | 1.6 |
| fig イチジク | 4.6 | reed アシ | 2.3 |
| cypress イトスギ | 12 | thorn イバラ | 1.2 |
| palm ナツメヤシ | 11.5 | dry_grass 枯れ草 | 0.43 |
| acacia アカシア | 5.7 | spring_grass 春草と花 | 0.42 |
| poplar ポプラ | 14 | wheat 小麦 | 0.96 |
| tamarisk タマリスク | 3.7 | | |

- `--height` は静止時の地表から先端までの高さ。根は地中に入る。草類は 1 株または小群落が一単位。
- `--age` はオリーブ用で、年単位の形状指定。1–1500 の範囲で受け取り、1000 で造形上の最大値に達する。
- `--season` は spring、summer、autumn、winter。既定は spring。落葉樹の冬枝、オリーブの春の花と秋の実、草の穂色などが変わる。常緑種など季節差を設定していない種もある。
- `--lod` は near、medium、far。近景は葉の折れ、湾曲、葉脈や小葉を持つ。遠景は葉を束にし、枝の断面と面数を減らす。多数配置する場合は medium か far から始める。

## 風を渡す

GLB の名前付きアニメーション `Wind 4s` を 0 秒から再生する。4 秒で継ぎ目なく反復し、24 fps ならコマ 0–95 を使う。96 は 0 と同じ閉じキー。全個体で再生時計を合わせる。

| 引数 | 意味 |
|---|---|
| `--wind 3` | 公称風速 3 m/s。0–12 を受け付け、0 は静止 GLB。振幅を 3 m/s に対する比で変える。 |
| `--origin 4 0` | 植える位置の東・北方向の距離 m。風の位相だけに使用。GLB 自体の原点は移さない。 |
| `--direction 18` | 風が進む向き。東を 0° とし、北へ正に回す。GLB 座標は東が +X、北が −Z、上が +Y。 |

幹の基本振動、枝のしなり、葉先に 0.25 / 0.75 / 2.25 Hz を使う。各点の変位を正弦・余弦の 6 成分に分けてモーフターゲットに格納し、基部の移動はノードで共有する。草はさらに根元を軸に傾ける。風向への投影距離 1 m あたり約 0.91 rad の位相差が付く。これは見かけの風のモデルで、流体シミュレーションではない。

素材には頂点色、法線、粗さを格納する。葉の透過に `KHR_materials_diffuse_transmission` を指定。オリーブの銀色の裏面は逆向きの片面ポリゴンで独立させた。表裏のカリングを有効にする。影を受ける地面と光源は利用先のシーンに置く。下の CPU 描画例は生成器と同じ形状・風の係数を使い、透過、樹皮の細部、天空光と落ち影を自前で計算する。

## 描画と距離の切り替え

```sh
python render.py olive --mode plate --lod medium scale.jpg
python render.py olive --mode grove --lod auto --light day --width 1920 --height 1080 --ss 2 --atlas 4096 grove.jpg
python render.py olive --mode grove --lod auto --light moon moon.jpg
python render.py palm --mode landscape --light dusk palm.jpg
python render.py wheat --mode wave --frames 96 --width 960 --height 540 --ss 4 --direction 18 wind.mp4
python distance.py olive --distance 13 --time0 0.375 view.png
```

`render.py` の `--height` は出力縦画素、植物高は `--size`。詳細の視点は `--mode detail --camera X Y Z SPAN DIST YAW PITCH`。内部座標は東・北・上、注視点と画面の縦幅・撮影距離は m、方位と仰角は rad。`--ss 2` は画素内の 2 × 2 サンプル、`--atlas` は影の解像度。`--mode cutting` は樹木の枝組を単独で示す。静止画と動画の全設定は [gallery.py](gallery.py) にある。

移動撮影には [distance.py](distance.py) の `compose` をフレームごとに使う。同一の種値、時刻、カメラで 2 段階を独立に描画し、線形光量で合成する。画面上の高さ 68–170 px で遠・中、310–610 px で中・近を補間し、両端で変化率をゼロにする。区間外では 1 段階だけ描く。GLB を直接使う場合は同じ種値で 3 段階を出し、ホスト側で `distance.weights(画面上の高さ)` を使う。単一の GLB にカメラ依存の切替処理は入らない。

## 検証と再作成

```sh
python tests/models.py
python tests/area.py
python tests/silhouette.py
python tests/transitions.py
npm install --no-save --no-package-lock gltf-validator@2.0.0-dev.3.10
node tests/validate.cjs
python gallery.py
python tests/video.py
python bundle.py
```

`gallery.py` は動画を含むため CPU で数分以上かかる。動画だけを既存の ZIP から検査する場合は展開先で `python /path/to/tests/video.py wind/*.mp4`。高さと時間、検査方法は [CHECKS.md](CHECKS.md)、植物資料・推定値は [SOURCES.md](SOURCES.md)、利用時の注意は [LIMITS.md](LIMITS.md) にまとめた。
