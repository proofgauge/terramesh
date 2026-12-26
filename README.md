# ユダの荒野 ｜ 奥行き約7.65 km、最奥の幅約30.68 km、単位 m
- [Judea.glb](Judea.glb)（49.39 MB）は Blender 4.3.2 の「ファイル → インポート → glTF 2.0」で開けます。手前、近い丘、遠い丘、石、草に分かれ、同形の石は形を共有します。撮影範囲の外側では地表の模様が伸びます。
- 朝の絵を描くにはこのフォルダで次のコマンドを実行します。右が X、前が Y、高さが Z で、太陽は光源に向かう方向を指定します。
- `blender -b --factory-startup --python-exit-code 1 -P code/render.py -- --camera 0 0 1.7 --sun -0.88 -0.285 0.427 --energy 10.4 --output test.png`
- 20 m は `--camera 0 0 20`、昼は `--sun` と `--energy` の指定を外して `--noon`。出力には新しいファイル名を使います。
- [静止画4枚](stills) と [朝の横移動](traverse.mp4) は元の高精細な地形から描画。1280×720、28 mm。地上1.7 mの朝はCPU 4スレッドで実測約95秒。動画と並行したGLBの読込・描画は約364秒。動画は24 fps、4秒、移動1.5 mです。
- [maps](maps) は岩が白で土が黒の rock-mask、色の albedo、相対的な凹凸の height、接空間法線の normal。GLBには色と法線を内蔵しています。
- 再生成は Python 3.12 で `python -m pip install -r code/requirements.txt` → `python code/generate.py cache`。高精細な静止画は上のコマンドに `--full cache` を追加します。
- 動画の再生成と全コマの検査は FFmpeg と Blender を用意し `bash code/movie.sh cache take`。新しい作業フォルダに約4 GB必要です。
- ユダの荒野を想定した架空の谷です。外部の写真や標高データは未使用です。Terramesh 由来のコードと全生成物は [MIT](LICENSE) で、再配布時は著作権表示と許諾文を同梱してください。
