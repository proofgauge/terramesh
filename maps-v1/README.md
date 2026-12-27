# 旅の地図

同じ経路を粘土の起伏図、羊皮紙、上空からの景観で描く。出発地から伸びる線に沿って都市の灯がともり、海路では小さな船が進む。上端の矢印、地名と年代は最初から最後まで表示する。

[完成見本の ZIP](preview/maps-v1.zip) を展開すると、JPEG 21 枚と無音の MP4 4 本、照合表、出典を開ける。five-seconds.html は地図を無作為な順で 5 秒ずつ提示する。出発地と行き先を答えてから正答を表示できる。通信や回答の記録はしない。

## 動かす

Python 3.12、FFmpeg と ffprobe、Noto Serif の Regular、Bold、Italic を使う。Debian 系では ffmpeg、fonts-noto-core、python3-venv が必要。別の場所に書体がある場合は環境変数 ATLAS_FONTS に NotoSerif-Regular.ttf などがあるディレクトリを指定する。動作確認は Python 3.12.14 と FFmpeg 7.1.5。地形データは同梱した。

このフォルダで実行する。

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python atlas.py --box 34.2 31.0 36.2 33.5 --year 30 --route route.json --style relief --seconds 6 out/
```

出力は out/atlas.png、out/atlas.mp4、再現用の out/spec.json。動画は 24 fps の H.264。静止画だけなら --still を付ける。同じ出力先への再実行では同名ファイルを更新する。--width は枠を含まない地図の横幅で 720～1920 の偶数。既定は 1440。経緯度の範囲で縦横比が決まる。

```sh
python atlas.py --route routes/06-black-sea.json --style parchment --width 1152 sea/
python atlas.py --route routes/03-egypt.json --style aerial --still desert/
python examples.py
python pack.py
```

examples.py は review/ に見本一式を生成する。番号を並べると該当する図のみ更新できる。pack.py はその一式を検査し、検査.md と preview/maps-v1.zip を作り直す。検査だけなら python audit.py を使う。既存 ZIP だけを検査する場合は先に `python -m zipfile -e preview/maps-v1.zip review` で展開する。検査の実行には通常の Python を使う。

|図|範囲|経路|年|見本動画|
|---|---|---|---:|---|
|01|エルサレム周辺|Jericho → Jerusalem|30| |
|02|ガリラヤ|Nazareth → Capernaum|30|relief|
|03|エジプトからカナン|Memphis → Megiddo|−600|aerial|
|04|バビロニアとペルシャ|Babylon → Persepolis|−480| |
|05|地中海|Carthage → Rhodes|120|aerial|
|06|東ローマと黒海|Constantinople → Cherson|650|parchment|
|07|イタリアからガリア|Rome → Lugdunum（現在の Lyon）|170| |

## 経路の指定

- box は西端、南端、東端、北端を度で指定する。西経は負。データの範囲は西経 12°～東経 60°、北緯 17°～50°。標準緯線を枠の中央に置く正距円筒図法で、縮尺はその緯度での値。--box は接近開始時の範囲で、最終表示は中央へ 1.097 倍寄る。
- year は紀元前なら負、西暦は正、0 を除く −2000～900。--box と --year は経路ファイルより優先される。登録年に合う都市のみ選べる。
- mode は foot または ship。stops は出発順。city は history.py の英語表記。day は出発を 0 とする累計日数で、小数も可。via は前の都市からその都市に至るまでの追加の折れ点を経度、緯度の順に並べる。日数に合わせた単調補間で区間ごとの進み方が変わる。
- 2 都市以上を選び、経路の周囲に地名を置く余白を設ける。海陸を自動探索する機能はない。細い破線は当時の主要な交通路の例。地域の色は勢力の広がりを示す。

## 地形の再取得

通常の描画はオフラインで動く。外部データから切り直す場合だけ、curl と GDAL の gdal_rasterize、約 1.3 GB の作業容量を用意し、`python prepare.py raw` を実行する。約 660 MB の元データを raw/ にキャッシュし、data/ の切り出しを更新する。URL の組み立ては prepare.py、元ファイルの SHA-256 は data/SHA256SUMS にある。

[出典と推定の範囲](出典.md) ・ [位置と動画の検査](検査.md) ・ [調整手順](直し方.md)

## 残る弱点

1. 水位、古い河口、道筋、都市の存続期間、地域色は概略。年ごとの考古学的な復元には追加の根拠が必要。
2. 初見の人が 5 秒で両端を言えるかは未計測。小画面では副次的な地名が細かくなる。
3. 狭い海峡や湖岸の変化には標高格子の限界がある。出発港と市中心の間は短い陸上区間を含む。粘土図は真上からの陰影表現で、斜めから見る立体模型は含まない。
