# 根拠と利用条件

| 根拠 | 用途・条件 |
|---|---|
| [Flora of New Zealand](https://www.nzflora.info/factsheet/Taxon/Olea-europaea.html) | 5〜11cm × 0.8〜2cmの葉身という寸法の事実。近景用の対生葉をこの範囲に置く。本文や図版は転載していない |
| [植物データベース](https://plants.ces.ncsu.edu/plants/olea-europaea/) | 対生、細い楕円〜披針形、裏面の銀白色、ねじれた幹という特徴のみを参照。外部の画像や形状は含まない |
| [昼の園 386159](https://www.publicdomainpictures.net/en/view-image.php?image=386159&picture=olive-grove)、[木の列 348524](https://www.publicdomainpictures.net/en/view-image.php?image=348524&picture=olive-trees) | 公開元でどちらも人がカメラで撮影し [CC0](https://creativecommons.org/publicdomain/zero/1.0/) と明示されたことを確認。晴れた昼の葉間、路面への投影と列の重なりを比較。時分・太陽高度の一致は不明。前者を比較用の別添にだけ収録。樹皮や地面への貼り込みはない |
| [同リポジトリの旧版](https://github.com/proofgauge/terramesh/tree/01edd6a3bd10cac3997184e6f59290eb0e6cbaa9/plants-v3) | mesh.hpp のプリミティブ、視点と光の計算、motion.py の全画面と24画素の検査は旧版のコードが基。樹形、枝への取り付け、配置、石造物、透過と風、GLB生成・再検査をここで実装。リポジトリの [MIT](LICENSE) を継承 |
| 独自の選択 | 年齢は造形を指定する目安。穴の大きさ、石組み、地形、風、月の明るさは実測復元ではない。遠景の葉は幅と長さを大きくした代理形状 |

## 道具

実行ファイルやパッケージは同梱していない。手元にある道具を使い、処理中の外部通信と認証を必要としない。

| 使用箇所 | 道具と条件 |
|---|---|
| 生成・読み戻し | [Python](https://docs.python.org/3/license.html) は PSF、[NumPy](https://numpy.org/doc/stable/license.html) と [SciPy](https://github.com/scipy/scipy/blob/main/LICENSE.txt) は修正BSD系、[Pillow](https://github.com/python-pillow/Pillow/blob/main/LICENSE) は HPND |
| コンパイル | [GCC](https://gcc.gnu.org/onlinedocs/libstdc++/manual/license.html) は GPLv3 系、標準ライブラリにはランタイム例外。[GNU Make](https://www.gnu.org/software/make/) は GPLv3 以降 |
| 動画 | [FFmpeg と ffprobe](https://ffmpeg.org/legal.html) は構成に応じて LGPL または GPL。ここでは GPL 構成で [x264](https://www.videolan.org/developers/x264.html) を利用。H.264 の利用条件は配布先で確認する |
| 別系統の検査 | [glTF Validator](https://github.com/KhronosGroup/glTF-Validator) は Apache-2.0、[Node.js](https://github.com/nodejs/node/blob/main/LICENSE) は MIT と同梱物の各条件、[Blender](https://www.blender.org/about/license/) は GPL。いずれも検査時のみ |
