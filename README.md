# Terramesh Water

濁った川、沿岸、湖面、器の中の水、石畳に降る雨、腰まで水に入った人を描く。連番はメートル系の高さ、流速、色、泡を別のレンダラーへ渡せる。[動画・近景・昼夕の見本](preview/water.zip) は展開して index.html を開く。

## 動かす

検証した環境は Linux x86-64、Python 3.12、C++17、OpenMP、Embree 4.3、FFmpeg と libx264。CPU で動作する。Debian 13 の場合は g++、libembree-dev（4系）、ffmpeg、python3-venv が必要。ヘッダーの embree4/rtcore.h と共有ライブラリ libembree4.so.4 を使う。開発用ヘッダーが別の場所ならその親の include ディレクトリを CPLUS_INCLUDE_PATH に指定する。

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python water.py river --width 30 --speed 0.6 --silt 0.7 --wind 2 --seed 4 --seconds 6 out/
~~~

初回に work/ に共有ライブラリを作る。出力は先頭の PNG、毎秒24コマの MP4、maps/ の連番、water.json。6秒なら144コマ、連番は5枚ずつ計720枚。同名の出力は上書きするため、比較には異なる出力先を使う。

~~~sh
python water.py sea --wind 0.35 --still out/calm
python water.py sea --wind 7 --light dusk --seconds 4 out/beach
python water.py lake --sky 0.85 --pixels 1920 --still out/lake
python water.py vessel --style bowl --shake 1.0 --seconds 4 out/bowl
python water.py vessel --style jar --close --still out/jar
python water.py vessel --style cup --shake 0.6 --mode maps out/cup
python water.py rain --close --map-size 512 --seconds 4 out/rain
python water.py wade --start 0 --seconds 4 --mode movie out/rise
~~~

| 指定 | 単位と意味 |
|---|---|
| --width | 川の幅 m。6–80、既定30。両岸の凹凸で局所的に変わる。 |
| --speed / --silt | 水の進む速さ0–4 m/s、にごり0–1。既定0.6と0.7。河川と人の場面に使う。 |
| --wind | 風の強さ0–15。m/s 相当の造形パラメータ。海では0.35が穏やか、7が風のある日。 |
| --sky / --light | 明るさの線形倍率0–12（通常1）、day または dusk。湖の day は低い朝日。 |
| --style / --shake | 器は bowl、jar、cup。水面半径はそれぞれ0.186、0.083、0.049 m。揺れ0–2、0で静止。 |
| --seed / --start | 乱数種0–999999、先頭の秒数。既定4と0。 |
| --pixels / --aa / --threads | 横幅は32の倍数、縦横9対16、既定960。1画素の空間サンプル数（既定1）とスレッド数（既定4）。 |
| --map-size / --mode | 格子の辺の画素数、既定256。all は全出力、movie は見本映像と先頭の絵、maps は格子のみ。 |
| --seconds / --still | 既定4秒。秒数×24を最も近い整数に丸める。--still で先頭だけを書き出す。 |

人物は水との接触を確かめる簡易人形。0.42秒から約2.07秒で立ち上がり、肩と肘から落ちるしずく、腕の後方と胴の周りの波、服の濃い濡れ跡が残る。水面の上げ下げは波高に、流れの曲がりは平面速度に入る。

## 別の描画系で使う

examples/ には6種類について24コマずつの128角の連番がある。各 ZIP の grid.json に格子範囲を記録した。CLI 出力では water.json の xy_origin_extent_m を使う。どちらも値の順番は x0、y0、幅、高さ。右手系で Z が上。行0が Y の小さい端、列0が X の小さい端。N 角の列 j、行 i の位置は (x0 + j×幅/(N−1), y0 + i×高さ/(N−1), h)。画像の上下反転を自動で行うソフトでは行の向きに注意する。

| ファイル | 復号 |
|---|---|
| height-0000.png | グレー16ビット。h = (画素値 − 32768) / 40000 m |
| u-0000.png、v-0000.png | グレー16ビット。(画素値 − 32768) / 2048 m/s が X、Y 各方向の速度 |
| color-0000.png | RGBA 8ビット。RGB を255で割って2乗すると照明を含まない線形色。A は水のある格子点が255、乾いた所は0。 |
| foam-0000.png | グレー8ビット。255で割ると水面の泡の被覆率。色マップにも泡の白さが入るので合成は一度だけ行う。 |

平面グリッドの頂点を h だけ上げ、隣の2方向の差分の外積を正規化して法線を作る。水のない点をアルファで抜き、色に空の反射や屈折を加える。速度で模様を動かす際は1コマで (u,v)/24 m 移す。海と湖の流速は波に伴う局所的な移動の近似値。人物や地面などの立体は映像にのみ含まれる。画像連番の高さは人物の内部にも連続している。

~~~python
from zipfile import ZipFile
from check_fields import decode
with ZipFile('examples/river.zip') as archive:
    a = decode(archive.read, 0)
h, u, v, wet = [a[:, :, i] for i in range(4)]
linear_rgb, foam = a[:, :, 4:7], a[:, :, 7]
~~~

精度の必要な場合は Python で water.Water('sea', wind=7).field(0.5, 512) とすると同じ8チャンネルを浮動小数で取得できる。格子は描画用の視点に依存しない。

## 作り方と検査

src/field.hpp に異なる波長・向き・分散関係を持つ19本の波、岸による減速、渦、浅瀬の遡上、雨粒の波紋、器の反射波を実装した。src/site.hpp が地形、植物、器と動く形を組み、src/water.cpp で水面に当てた光線を反射・屈折させる。水中の光は通った距離と濁りで弱くなる。フレームの合成や時間方向のぼかしは使わない。

~~~sh
python check_fields.py
python probe.py
python measure.py sample
python measure.py videos
python measure.py bench
python measure.py stills
python pack.py
~~~

check_fields.py は examples/ を再生成して復号精度を検査する。測定の条件と結果は [CHECKS.md](CHECKS.md)、再利用範囲は [SOURCES.md](SOURCES.md)、モデルの制約は [LIMITS.md](LIMITS.md) に記した。通常の描画に別リポジトリは不要。川岸の植物データの更新時のみ、指定版の植物生成器を置いたディレクトリを python src/foliage.py の引数に渡す。
