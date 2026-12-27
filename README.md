# 火、煙、窓の光

[見本 ZIP](preview/fire.zip) に近景、石室、炎と煙の接写、4秒の動画6本、コマごとの光の表を収録した。火と照明を別々に計算する。姿が風になびいても、部屋はゆっくり明るさを変える。

## 最初の一枚と動画

Linux x86-64 の CPU で動く。Debian 13、Python 3.12、g++ 14、OpenMP、Embree 4.3、FFmpeg 7.1 と libx264 で確認。開発ヘッダー embree4/rtcore.h と libembree4.so.4 が必要。Debian のパッケージは g++、libembree-dev、ffmpeg、python3-venv。別の場所に入れたヘッダーは親の include を CPLUS_INCLUDE_PATH に加える。最初の実行時に work/ に共有ライブラリを作る。

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python fire.py oil-lamp --height 0.025 --wind 0.2 --seed 3 --seconds 6 out/lamp
python fire.py torch --view close out/torch
python fire.py campfire --view room out/hearth
python fire.py incense --layer-stride 1 --width 448 out/layers
~~~

各ディレクトリに静止画 still.jpg、種別名の MP4、光と検査の light.csv、光源とカメラの source.json、集計 check.json を書く。同じ出力先では同名ファイルを更新する。連番を作るときは空のディレクトリを使う。手早く試すなら `--aa 1 --width 640`。既定は幅960、16対9、縦横2標本、24 fps、4秒。幅は160～2560の32の倍数。風は -1～1 m/s の横風。正の値が +X。高さは m。乱数の種と時刻を固定すれば同じ状態を再計算できる。

| 種別 | 見どころ | 高さの指定 |
|---|---|---|
| oil-lamp | 土の油灯、赤い芯、青い根、黄白の炎と一筋の煙 | 0.010～0.030 |
| stand-lamp | 長い金属台、油皿、高い光源 | 0.010～0.051 |
| candle | 垂れたろう、透ける上端、台座 | 0.010～0.051 |
| torch | 束ねた木、巻いた繊維、歩調による揺れ、少量の火の粉 | 0.18～0.52 |
| coals | 角のある炭、灰、ゆっくり移る赤熱。炎なし | 0 |
| campfire | 重ねた薪、炭、分かれて上がる炎と煙 | 0.18～0.61 |
| incense | 香炉、赤い先端と巻き上がる煙 | 煙の長さ0.13～0.52 |
| dust | 光の帯を横切る小粒と窓枠の影 | 0 |

`--view room` は全種同じ室内と視点。比較用にたいまつを台に固定する。`close` は近景で、たいまつの歩行ではカメラが移動に追従する。手元の左右24 mm、上下12 mmの振りと相対風を残す。`detail` は炎と香の接写。炭とほこりには close を使う。

## 別の描画系に渡す

`--layer-stride 1` は全コマ、12なら12コマおきの frame_00000.npz を作る。未指定では連番を書かない。圧縮前の1コマは幅960で約17.6 MB。data は［高さ,幅,17］、左上原点、float16。合成計算は float32 に戻す。画面の右は +X に近く、世界は Z が上。視点と注視点は source.json の camera に入る。

| 0から始まる列 | 内容 |
|---|---|
| 0～2 | 部屋と固体、照明、落ちる影 |
| 3～5 | 炭、薪の赤熱と芯 |
| 6～8 | 炎の発光。黒い部分の加算値は0 |
| 9～11 | 透明度を掛けた煙または窓の光の散乱 |
| 12～14 | 火の粉、窓のほこり |
| 15 | 煙と散乱の不透明度、0～1 |
| 16 | 手前の固体への距離、m |

RGB は線形の相対放射量で、1を超す値を含む。合成は `(部屋 + 赤熱 + 炎) × (1 − 不透明度) + 散乱 + 粒子`。同じトーン変換は [test_layers.py](test_layers.py) の compose にある。別の部屋に重ねる場合、元の器や薪の遮蔽は焼き込まれている。位置と奥行きを合わせて使う。

~~~python
import numpy as np
from PIL import Image
from test_layers import compose

with np.load("out/layers/frame_00000.npz") as data:
    Image.fromarray(compose(data["data"])).save("recomposed.png")
~~~

別の時刻の計算は `Fire(kind="torch", view="close").image(0.5, layers=True)`。戻り値は RGB8、測定値、float32 の層。光源の座標と色は [light.csv](light.csv) で同じ種別・視点・コマを選ぶ。cd は設計上の光度、R G B は赤を1とした比、radius_m は面光源の半径。光度に比色を掛けて照明を設定し、影を面光源から計算する。gain は画面内の発光層の補正専用。部屋の光度には掛けない。

## 再生成

~~~sh
python test_layers.py
python build.py
~~~

build.py は8種類の全コマ検査、静止画20枚、動画6本、復号検査、25 MB の上限確認を行う。個別に作り直すには `python build.py torch`。全種の結果が work/ にあれば `python build.py pack` で再検査と梱包ができる。

[検査・秒数と限界](CHECKS.md) ・ [直し方](直し方.md) ・ [出どころ](SOURCES.md) ・ [実測値](checks.json)
