# 空と窓の光

緯度・経度、日付、時刻と天気を与えると、同じ空から背景画像、全天の間接光、太陽と月の直射光、石室の比較画像を作ります。Linux の CPU で動きます。星を含む光源は数値から計算し、空、雲、遠景、窓、石、土器の形と色はコードで生成します。

[画像・動画・8組の照明をまとめた ZIP](preview/sky-v1.zip)　[直し方](直し方.md)　[検査結果](CHECKS.ja.md)　[出典・利用条件](SOURCES.ja.md)　[制約](LIMITS.ja.md)

## まず1枚

Python 3.11 以降、C++17 と OpenMP を使える g++、make を用意してください。動画と検査には libx264 を含む FFmpeg と ffprobe が必要です。初回のパッケージ導入後はオフラインで動きます。

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
make
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1
python3 sky.py --lat 31.8 --lon 35.2 --date 0030-04-07 --hour 17.3 \
  --cloud 0.2 --dust 0.3 --seed 5 out/
```

出力先は専用のディレクトリを指定します。同名の生成物は更新されます。次の例は静止画に加えて6秒、144コマの動画を出します。試写を急ぐ場合は `--width 640 --dome 512 --movie-width 384 --samples 14` を加えます。

```sh
python3 sky.py --lat 31.8 --lon 35.2 --date 0030-04-07 --hour 17.3 \
  --cloud 0.2 --dust 0.3 --seed 5 --seconds 6 movie/
```

| 出力 | 中身 |
|---|---|
| sky.png | 既定 1920×1080 の見た目。太陽・月・星と手続き生成した遠景を含む |
| sky.hdr | 既定 2048×1024 の正距円筒図。線形 sRGB 原色、輝度 Y の単位は cd/m²。星を含む。直射光の円盤は別。下半球は地面の反射の近似 |
| light.json | 天体位置、色、照度、影の幅、露出、室内での測定値、描画時間 |
| stars.csv | 地平線より上の星を視等級の明るい順に記録。方向、視等級、B−V、HYG ID。再配布の際は同時出力される SOURCES.ja.md の星表の条件を参照 |
| room.png | 既定 1920×1248。方位146°の窓1つ。直射と全天の両方を使用 |
| sky.mp4・frames.jsonl | 秒数を指定した場合の24 fps 映像と、毎コマの太陽・月・天気の数値。全天 HDR と室内画像は先頭時刻のもの |

## 入力の規約

- 経度は東が正。北緯が正。標高は 0 m。`--hour` は地方平均太陽時の十進時間で、17.3 は17時18分。既定の UT 差は経度÷15時間。標準時を使う場合は `--utc-offset 2` のように与えます。夏時間は自動加算しません。
- 西暦1年からの正の年を扱います。既定で1582年10月4日までユリウス暦、同15日からグレゴリオ暦です。間の10日間は暦の明示が必要です。`--calendar julian` または `--calendar gregorian` で固定できます。
- `--weather` は mixed、cirrus、cumulus、overcast、rain。混合、薄い筋雲、積雲、層雲、遠くの降雨を表します。`--cloud` と `--dust` は0〜1。雲の値は密度に使うため、空を覆う面積とは一致しません。0で快晴です。
- `--seed` は0以上2³²未満の整数。`--wind` は東南東へ向かう流れの速さで既定11 m/s。流れの向きは固定です。`--elapsed` で雲だけを何秒進めた状態から始めるか決めます。連続した静止画では同じ種を使い、経過秒と天体時刻を一緒に進めます。
- `--view 225 25 85` は空のカメラの方位・仰角・水平画角を度で指定します。未指定なら開始時に昼は太陽、夜は月の方角を選び、動画中は固定します。`--no-hills` は空の試写から遠景を外します。`--window` は石室全体を回して窓が向く方位を指定します。
- `--seconds` は動画の長さ、`--movie-width` は横幅で32の倍数、既定960。`--time-scale` は映像1秒当たりの天体時刻の進み方を秒単位で指定します。風の時計は映像の秒数に連動します。
- `--event-start 10.5` で10時半から3時間、太陽由来の光を波長によらず最小約0.592%まで下げ、元に戻します。係数は区間内で 2 の −7.4 sin²(πt/3) 乗、t は開始からの時間です。太陽の輪郭と天体位置を保ちます。映像での見え方は露出により緩和されます。8秒版の再生成は下の `motion.py` を使います。

## 描画側への接続

1. 世界座標は X が東、Y が上、Z が北です。方位は北0°から東回り、仰角は地平線0°。正距円筒図の原点は左上で、u=0.5 が北、0.75 が東、0.25 が西、上下端が天頂と天底です。HDR を線形の環境光として読み込みます。
2. `sun` と `moon` の `toward` は観測点から光源を指す単位ベクトルです。光線の進行方向には符号を反転します。`beam_normal_lux` は光線に垂直な面の直射照度で、雲による減衰を含みます。0の光源は消します。`beam_rgb` の最大成分は1です。線形 RGB の照度ベクトルは色をその輝度で割り、照度を掛けて求めます。輝度重みは (0.2126, 0.7152, 0.0722) です。放射単位だけを受けるソフトでは別途校正してください。
3. 平行光源の全角に `diameter_deg` を使います。`penumbra_mm_at_1m` は垂直な受け面で遮蔽物から1 m離れたときの半影の全幅の目安です。`diffuse_horizontal_lux` は全天画像の上半分を余弦重みで積分した値です。`total_horizontal_lux` には正の高度の直射の水平成分も加わります。環境光を使う際、この2つの値を追加光源にすると光が重複します。
4. `outdoor_EV100` と `indoor_EV100` は照度から計算した露出値の目安です。`sky_exposure` と `interior_exposure` は線形 RGB に掛ける試写用の倍率です。室内では `room.window_gain` を開口の外に適用してから、暗所の明部圧縮と青への視覚補正を行います。HDR にはこの補正を焼き込んでいません。
5. `lit_fraction` は月の照らされた面積の割合、`phase_deg` は新月0°、上弦90°、満月180°、下弦270°の位相、`phase_angle_deg` は月から見た太陽と地球のなす角です。

## 検査と見本の再生成

```sh
python3 -m unittest -v
python3 compare.py
python3 stills.py
python3 motion.py build/preview/motion
python3 check_motion.py
python3 pack.py
```

検査だけなら最初の2行で動きます。動画の再検査だけを行う場合は `mkdir -p build/preview` で出力先を作り、ZIP を `build/preview/` に展開して `python3 check_motion.py` を実行します。個別の天文計算は `orbit.py`、大気と雲は `air.hpp` と `clouds.hpp`、画像出力は `radiance.py`、石室は `room.hpp` と `room.py` にあります。
