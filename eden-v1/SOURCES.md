# 資料と利用条件

外部の絵、形状、文章の取り込みはない。下表の文献からは特徴と寸法の事実だけを参照した。すべての形状と色は計算で作った。地形は実在地の復元ではない。

|根拠|反映した点・仮定|
|---|---|
|[創世記 2章8〜14節](https://ebible.org/engwebp/GEN02.htm)（WEB、パブリックドメイン）|食べられる実を結ぶ木、中心の二本、一本から四つに分かれる水。**善悪を知る木が何の木か、本文に樹種の記載はない**。二本を表現する仮の樹形にいちじくとプラタナスを使い、どちらが何の木かは割り当てていない|
|[同 3章1、8、17〜19節](https://ebible.org/engwebp/GEN03.htm)|蛇、涼しい時刻、茨、あざみ、土を耕す労働。蛇の位置、夕方と解した光、畝の形や足跡は造形の選択|
|[いちじく](https://www.nzflora.info/factsheet/Taxon/Ficus-carica.html)、[プラタナス](https://www.treesandshrubsonline.org/articles/platanus/platanus-orientalis/)|葉長100〜250 mmと100〜250 mm、後者の幅80〜200 mmを目安にし、切れ込みを変えた。前者の幅は外形の推定値|
|[アーモンド](https://www.treesandshrubsonline.org/articles/prunus/prunus-dulcis/)、[ざくろ](https://www.treesandshrubsonline.org/articles/punica/punica-granatum/)|順に約76〜127×19〜38 mm、約25〜76×8.5〜25 mm。インチから換算|
|[オリーブ](https://www.nzflora.info/factsheet/Taxon/Olea-europaea.html)、[なつめやし](https://www.fao.org/4/y4360e/y4360e05.htm)|葉身50〜110×8〜20 mm。やしは葉全体3〜6 m、細い小葉150〜1000×10〜63 mmを別集計|
|[イネ科の草](https://www.nzflora.info/factsheet/Taxon/Lolium-perenne.html)、[あざみ](https://www.nzflora.info/factsheet/Taxon/Silybum-marianum.html)|草の葉身60〜200×1.5〜5 mm、あざみの大葉200〜600×100〜300 mmを形の目安にした。個々の植生・年代は推定|
|[美術館の収蔵品 10497](https://www.metmuseum.org/art/collection/search/10497)（[Open Access、CC0](https://www.metmuseum.org/about-the-met/policies-and-documents/open-access)）|遠くの空の明るさと手前の枝の対比を見比べた。画像は同梱していない|
|[水辺と樹木の基礎コード](https://github.com/proofgauge/terramesh/tree/e41f8863e3778bf11b9788e8c8617ffaf5c170ab/olive-grove-v4)（[MIT](LICENSE)）|core.hpp の形状関数、motion.py の検査を継承。地形、樹種、配置、描画、札、書き出しを本形状に合わせた|

`inner-leaves.csv` と `outer-leaves.csv` は生成時の葉の設計長と最大幅の範囲を mm で記録する。葉の曲げや輪郭の切り込みの後の投影寸法とは異なる。frond の幅0は葉全体の幅を集計しない印。小葉は pinna を見る。

## 外部の道具

[Embree 4](https://github.com/RenderKit/embree/blob/master/LICENSE.txt) は Apache-2.0。描画時の光線と面の交差計算に使う。

| 使用箇所 | 道具と条件 |
|---|---|
| 生成・読み戻し | [Python](https://docs.python.org/3/license.html) は PSF、[NumPy](https://numpy.org/doc/stable/license.html) は修正BSD系、[Pillow](https://github.com/python-pillow/Pillow/blob/main/LICENSE) は HPND |
| コンパイル | [GCC](https://gcc.gnu.org/onlinedocs/libstdc++/manual/license.html) は GPLv3 系、標準ライブラリにはランタイム例外。[GNU Make](https://www.gnu.org/software/make/) は GPLv3 以降 |
| 動画 | [FFmpeg と ffprobe](https://ffmpeg.org/legal.html) は構成に応じて LGPL または GPL。ここでは GPL 構成で [x264](https://www.videolan.org/developers/x264.html) を利用。H.264 の利用条件は配布先で確認する |
| 別系統の検査 | [glTF Validator](https://github.com/KhronosGroup/glTF-Validator) は Apache-2.0、[Node.js](https://github.com/nodejs/node/blob/main/LICENSE) は MIT と同梱物の各条件、[Blender](https://www.blender.org/about/license/) は GPL。いずれも検査時のみ |
