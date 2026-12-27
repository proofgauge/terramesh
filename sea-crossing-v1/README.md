# 浅瀬と戻り波

夜の海面から、砂州の露出、荷を背負った人影、無人の流路に戻る水までを、同じ空間と時計で描く。静止画と無音動画、合成用の水面配列を出せる。見本は `preview/sea-crossing-v1.zip` を展開して `index.html` を開く。ダブルクリックで動作し、送信も保存も行わない。

## 最初の一枚

作業ディレクトリはこの README のあるフォルダ。Linux、C++17、OpenMP、GNU Make、Embree 4 の開発ヘッダと共有ライブラリ、Python 3.10 以降、NumPy、Pillow を用意する。動画とその検査には libx264 を使える FFmpeg と ffprobe も必要。確認した環境は Debian 系 x86-64、GCC 14.2、Embree 4.3.3、Python 3.12.14、NumPy 2.3.5、Pillow 13、FFmpeg 7.1.5。ネット接続、鍵、GPU は不要。Python 依存を手元のホイールから導入する場合は `python3 -m pip install --no-index --find-links /path/to/wheels -r requirements.txt`。

```sh
make
python3 render.py build/crossing.png
python3 render.py build/low.jpg --shot 2 --second 7 --height 7 --width 22 --pixels 1600 --samples 4
python3 render.py build/return.mp4 --shot 4
python3 render.py build/level.npz --shot 3 --second 4
```

動画は既存のファイルを上書きしない。1 本 8 秒、24 fps、192 枚。横画素は 128〜3840 の 32 の倍数、縦は 9/16。ピクセル内の光線数は 1〜16、スレッド数は 1〜64。初回は地形と交差計算用の木を組み立てる。時刻の順に呼ぶ必要はない。スレッドごとの独立コマを並列にする時はプロセスを分ける。

| --shot | 全体の秒数 | 画面 | 手元で試す --second |
|---|---|---|---|
| 1 | 0〜8 | 東からの風、沖から押し寄せる波と雲の柱 | 1.5、7.625 |
| 2 | 8〜16 | 水の引き際、濡れた砂と浅い溜まり | 2.75、7.375 |
| 3 | 16〜24 | 乾く道、背を向け歩く列と両側の水 | 1.125、5.25 |
| 4 | 24〜32 | 夜明け前、無人の俯瞰から水面が閉じる | 2.25、6.75 |

`--second` は各カットの先頭からの秒数。静止画と配列で 0〜8、省略時は 4。動画は常に先頭から。カット間にカメラの切り替えがある。幅と高さは公称値。造形の調整、失敗例、追加手順は [直し方](直し方.md) にまとめた。

## 組み込む

```python
from crossing import image, field, survey
report = {}
rgb = image(shot=3, second=4.0, height_m=10.5, width_m=17.0, report=report)
camera = survey(shot=3, second=4.0)
d = field(x=[-62., 0., 62.], y=3., second=20.)
print(rgb.shape, camera['eye'], d['z'], report)
```

- 単位は m、秒。右手系で +X は南、+Y は東、+Z は上。東風は −Y に押す。画像は上から下へ RGB の uint8。カメラの焦点距離は横 36 mm 換算。札の 4 視点はそれぞれ 4 秒、光源は既定の 3 番の見かけの方向。太陽暦の値ではない。時変の動作部品なので、固定の立ち位置・椅子は定義していない。
- `field` のみ 0〜32 秒の通し時刻を取る。x と y は NumPy のブロードキャストが可能。NPZ は `time_s, seed, height_m, width_m` と 1 次元の `x,y`、下表の float32 配列。各面は [y の行, x の列]。描画の三角形と書き出し格子は別の密度で同じ連続場をサンプルする。

| 配列 | 意味 |
|---|---|
| z、u、v | 高さ、水平 2 成分の移動速度 m/s。内部の速度は移流用の近似 |
| foam、weight | 描画前の泡の量、変形を加える割合。ともに 0〜1 |
| ground | 実際の砂面の三角形から補間した高さ。石や海草は含めない。範囲外は NaN。z が ground 以下なら砂が露出。濡れた光沢は別途計算 |
| sea_z、sea_u、sea_v、sea_foam | 同じ時刻・座標の外海。sea_z には既に +1.34 m を加えてある |

**既存の水とつなぐ**　同じリポジトリの `delivery-water-v1` で `Water(kind="sea", seed=37, wind=7, shake=0)` を用い、同じ時刻と座標で標高に 1.34 m を加える。北・南は中心線から道の半幅 +37 m 以上、西は y ≤ −59 m、東は y ≥ 196 m で weight が 0。そこに共通の頂点列を置き、高さと速度を一度だけ読んで両側で共有する。二重に面を張らない。泡は Field.eval の直接値。既存の Water.field が別に付ける浅瀬の白波や色は接続範囲に共通の材質を使う。別々に撮った画像の色同士を接続する仕様はない。

## 確かめる

```sh
make test measure
python3 audit.py
OPENBLAS_NUM_THREADS=1 python3 patterns.py
python3 pack.py
```

`make test` が札を読み、記載の関数を実行して画像と視線を確認する。`make measure` は 4 カット分のカメラと靴を追う。`python3 compare.py /path/to/water-checkout` で既存の水の `water.py` とも比較できる。指定するのは固定版の信頼できるローカルフォルダ。作業用の写しでビルドし、比較先は変更しない。通常の描画・試験に別のリポジトリは要らない。

`audit.py` は 1 本ずつ約 299 MB の一時 RGB を使用し、結果を build/show と checks に書く。一部だけ再計測する例は `python3 audit.py 2 stills`。測定方法と数値は [検査](CHECKS.md)、出どころと形の根拠は [資料](SOURCES.md)、残る課題は [弱点](LIMITS.md) を参照。
