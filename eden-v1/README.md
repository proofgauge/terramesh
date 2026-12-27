# 四筋の流れと乾いた畝

`assets/valley.glb`、`crowns.glb`、`distance.glb` を同じ原点・等倍で重ねると、水辺、近くの葉と実、遠い木が揃う。別の地形は `assets/furrows.glb` 単体で開く。単位は m。glTF の上は Y、Python と C++ は Z が上で、変換は (x,z,−y)。頂点色を有効にする。GLB は静止形状。空、風、水の反射、地表の細かい模様と影は専用描画で加わる。

## 使う

Linux、C++17、GNU Make、OpenMP、Embree 4 の開発用ヘッダと共有ライブラリ、Python 3.12 と requirements.txt のパッケージを用意する。動画のみ FFmpeg（libx264 対応）と ffprobe も使う。用意した後はネット接続も認証も不要。このディレクトリ内で実行する。

```sh
export OMP_NUM_THREADS=4
make -j2
make models
python place.py
python verify.py
python render.py --draft four branch
python render.py
python render.py --motion
python motion.py
```

環境により `make EMBREE=-lembree4` でリンクする。`make models` は assets 内の4ファイルと寸法表を再生成する。`work/` は中間出力先。静止画は `work/stills`、下描きは `work/proof`、動画は `work` に出る。各描画コマンドの末尾に構図名を並べて限定できる。

|構図|見所|動画の既定|
|---|---|---|
|first|朝の川面に落ちる二本の影|有|
|four|昼の分岐を空から見る|無|
|fruit|昼の葉裏と対になった実|有|
|branch|枝の陰から出た小さな頭|無|
|cool|上流から見る夕方の水と木陰|有|
|field|夜明けの畑、足跡、棘、あざみ|有|

Python では `from place import place` の後に `a=place('inner')` または `a=place('outer')`。`a['files']` の全形状を開く。`height = a['ground']` で得る `height(x,y)` は実際の三角形上の土の標高で、水の高さではない。`stand` の角度は +X から +Y 方向に度で測る。2枚の札の `views` は主題に中心を合わせた配置用、`views.py` は空も画面に残した描画用。レンズは横36 mmの画面を基準にする。光は園内の昼と外の朝の代表方向。その他の向きは `sun.hpp`。

## 検査結果

- `verify.py` が札の関数を実行し、身長1.70 m の立位6点の足裏四隅を GLB の面と照合した。最大差9.45 mm未満。視線6本の初回衝突は順に水、水、実、蛇、水、土。上流3断面に1本ずつ、下流4断面に4本ずつの水路を確認した。
- `trees.csv` は6種52本。木と草株（内5,481、外525）の種値と位置の重複を各群で検査。樹種ごとの遠景の平均樹冠頂点数は近景の約7〜32％。`models.csv` は各ファイルの面数とバイト数。別途 glTF Validator で4点ともエラー・警告0、Blender で9オブジェクトを読み込んだ。
- `performance.csv` は CPU 4スレッド、1536×864、4標本。準備0.30〜1.02秒、描画1枚1.30〜2.03秒、描画プロセスの最大常駐量282.19 MiB未満。保存と動画符号化は含めない。
- `video.csv` は640×360、24 fps、5秒×4本の復号検査。末尾から先頭を含め静止、突出する1コマ、24角の輝度反転（52超）、8角の輝度反転（36以上）を検査し全て0。しきい値より小さなちらつきは判定外。

## 残る弱点（影響の大きい順）

1. 俯瞰では分岐の輪郭が整って見える。初見の人が受ける印象は未調査。
2. 近接で葉縁と実に面の角が残る。遠い木は枝の段数も減らしており接写には向かない。
3. 風は5秒周期。蛇は静止し、水は反射の変動で表現する。川の水量や流速の計算は行わない。

寸法の根拠と条件は [資料表](SOURCES.md)、調整手順は [直し方](直し方.md)、利用条件は [MIT](LICENSE) を参照。
