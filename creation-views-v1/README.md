# 六つの自然景観

CPU で風景の動画と静止画を描く。人の有無、時間、画角を変えられる。座標は m、東が +X、北が +Y、高さが +Z。星空以外は架空の地形。使用する外部の数値は [星表](SOURCES.md) にまとめた。描画時の通信は不要。

| 引数 | 標準の長さ | 動き |
|---|---:|---|
| `strait` | 16 秒 | 月明かりから朝へ。雲の影と光が山肌を横切る。`--mode moon`、`--mode morning` で片方だけを各8秒取り出せる |
| `stars` | 8 秒 | 紀元30年春のエルサレムから見る南東の空。地上のカメラは固定し、星と天の川が3分間に動く角度を8秒で描く |
| `sprout` | 10 秒 | 石の間で芽が伸び、双葉が開く。3日を10秒に短縮した想定 |
| `steppe` | 8 秒 | 雨が上がった草地で花が遠くから順に開く |
| `oasis` | 16 秒 | 木漏れ日と滝から、風の吹く砂丘まで連続移動 |
| `ascent` | 12 秒 | 草の高さから、谷と雲を見下ろす高さまで上がる |

## 準備

Linux、Python 3.12、g++ 14、Embree 4.3、GNU Make、FFmpeg 7（libx264 入り）で確認した。Embree 4 のヘッダーと共有ライブラリをあらかじめ用意する。Debian 13 なら `libembree-dev` と `build-essential`、動画用に `ffmpeg` が必要。Embree 3 には非対応。

```sh
git clone --depth 1 --branch delivery-creation-views-v1 https://github.com/proofgauge/terramesh.git landscapes
cd landscapes/creation-views-v1
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
mkdir -p work
python render.py strait work/dawn.jpg --mode morning --at 0.65 --width 1280 --person
python render.py stars work/stars.mp4
```

出力は未使用の名前を指定する。同じシェルで続けて実行できる。

```sh
python render.py sprout work/growth.mp4 --person
python render.py strait work/night.mp4 --mode moon
python render.py oasis work/falls.png --at 0.14 --width 1920
python render.py series work/set
python screen.py work/set --out work/decoded.csv
```

`--at` は静止画の進み具合で、始めが0、終わりが1。`--width` は32の倍数で64〜4096、標準768。横縦比は16対9。`--samples 1` で1画素1本の下見、標準は決まった位置の4本で細い枝や星を見やすくする。`--person` は身長1.7 m の人形を出す。省略時は景観だけ。`--mode day` は同じ地形で昼の光にする時間計測用。

`series` は比較用の固定設定で、24 fps の動画6本、静止画12枚、時間の記録を作る。数字だけの動画は無音で、人形なし。対応する a の絵は人形あり、b は人形なし。再生前に評価する場合は、名前や対応表を伏せたまま動画だけを先に見る。

## プログラムから呼ぶ

```python
from views import View, camera
from PIL import Image

with View("ascent", person=True) as scene:
    print(scene.ground(*scene.stand))
    lens = camera(scene.idx, 0.25)
    lens[6] = 28
    pixels = scene.draw(0.25, width=960, samples=4, cam=lens)
    Image.fromarray(pixels).save("work/rise.png")
```

`draw` の返り値は高さ、幅、RGB の順の uint8 配列。カメラの7個の値は目の位置3個、見る点3個、幅36 mm の撮像面に対する焦点距離 mm。地面の関数は描いた三角形の上の高さを返す。水面や葉は地面に含めない。人を置く場合は各 `.part.json` の `stand` を使う。`views` は a、b の順。時点は `render.py` の `STILL_TIME` に対応する。`light.sun` は地表から光源へ向かう単位ベクトル。指定のない座席や特定の時代を仮定しない。

## 検査

```sh
python -m unittest -v test_views
python cards.py --report work/stands.csv
python positions.py work/positions.csv
```

時間を比べる時だけ、リポジトリの元の `src` も読み込む。このフォルダを起点に、次の例のように設定する。

```sh
PYTHONPATH="$(git rev-parse --show-toplevel)/src" python budget.py work/budget.csv
```

[判定と限界](検査.md) ・ [数値の直し方と場面の追加](直し方.md) ・ [資料と利用条件](SOURCES.md) ・ [コードの許諾](LICENSE)
