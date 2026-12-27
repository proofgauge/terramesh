# 浅瀬の選び方と利用範囲

## 地形と表現

| 調べたもの | 読み取れること | 造形で選んだこと |
|---|---|---|
| 出エジプト記 14 章 19–28 節（節の参照のみ） | 雲と光、夜を通した東風、露出した地面、両側の水、朝の見張りと水の戻りの順序 | 一夜を連続する 32 秒に縮めた。光は雲に隠れ、砂の表面が乾く。人が遠ざかった後で水だけを俯瞰する。本文や翻訳の転載はない |
| [Dynamics of Wind Setdown at Suez and the Eastern Nile Delta](https://doi.org/10.1371/journal.pone.0012481)（PLOS ONE, 2010, e12481） | ナイル川東部の旧支流がタニス湖に注ぐ付近を復元し、東風で浅瀬の水位が下がる計算例。28 m/s の東風を 12 時間与えた条件で長さ 3〜4 km、幅 5 km 程度の泥干潟が 4 時間露出した | 風を受ける浅い潟と低い砂州を採った。対岸の稜線、蛇行、石、漂着物の場所は創作。原文・図版・数値地図は取り込んでいない |

渡った場所には複数の説があり、ここでは特定しない。計算例から切り立つ壁の高さや正確な経路、出来事の年代は決められない。左右の盛り上がり、雲の柱、風下に流れる泡、光と時刻の対応は画面上の判断。風の速度、足場、通行時間を現地の予測には使えない。

## 目で比較した絵

美術館の各項目の公開領域表示と [Open Access](https://www.metmuseum.org/about-the-met/policies-and-documents/open-access) を確認した。[CC0](https://creativecommons.org/publicdomain/zero/1.0/) の作品のみ。見比べたのは次の関係で、画像そのものや画素の抽出値は配布物に含めていない。

| 項目 | 観察した関係 |
|---|---|
| [11138](https://www.metmuseum.org/art/collection/search/11138) | 波頭の白と下の濃い水、手前の濡れた石 |
| [10497](https://www.metmuseum.org/art/collection/search/10497) | 雲の裏側と奥の明るい切れ目 |
| [436005](https://www.metmuseum.org/art/collection/search/436005) | 水が静まった時の水平線と細い反射 |
| [811690](https://www.metmuseum.org/art/collection/search/811690) | 荒れる空に対する小さな人影と明暗の配分 |

## コードと道具

| 対象 | 使用箇所と条件 |
|---|---|
| [delivery-water-v1 固定版](https://github.com/proofgauge/terramesh/tree/90fef5a8304703b39137860d7d391c2490ce84f4) | 同じリポジトリの src/field.hpp と src/shape.hpp をそのまま利用。岸の植生ファイルは同梱していない |
| [delivery-weather-events-v1 固定版](https://github.com/proofgauge/terramesh/tree/408251071a911ef27997719b5ee0667f00a14c5f) | 同じリポジトリの src/rays.hpp、src/analyse.cpp、audit.py。交差計算を利用し、検査を 192 枚の無音動画に合わせた。継承したコードは元の権利関係を維持する |
| 今回の追加分 | LICENSE の MIT 条件。水の隆起・戻り、砂と石、海草、人影と荷、雲、飛沫はすべて数式と手続き生成。学習済み画像、撮影素材、外部モデル、音源なし |
| [WCAG 2.2 2.3.1](https://www.w3.org/WAI/WCAG22/Understanding/three-flashes-or-below-threshold.html) | 輝度、赤、面積の考え方を参照。自前のスクリーニング。認証や個人の安全を保証するものではない |
| [GCC・GOMP](https://gcc.gnu.org/onlinedocs/libgomp/Copying.html)、[GNU Make](https://www.gnu.org/software/make/)、[Embree](https://github.com/RenderKit/embree/blob/master/LICENSE.txt) | C++17 と OpenMP のビルド・並列処理（GPL 系、該当ランタイムの例外あり）、三角形の交差（Apache-2.0） |
| [Python](https://docs.python.org/3/license.html)、[NumPy](https://numpy.org/doc/stable/license.html)、[Pillow](https://pillow.readthedocs.io/en/stable/about.html#license) | PSF、BSD-3-Clause、HPND 系。入出力・配列処理・JPEG 保存 |
| [FFmpeg・ffprobe](https://ffmpeg.org/legal.html)、[x264](https://www.videolan.org/developers/x264.html) | 外部コマンドとして映像の符号化、復号、時刻の確認。使用した libx264 有効版は GPL。フォント、実行ファイル、ライブラリやヘッダは同梱しない |
