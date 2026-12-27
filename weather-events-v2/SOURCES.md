# 出どころと利用範囲

| 対象 | 固定版または資料 | この中で使った範囲 |
|---|---|---|
| 元にした生成器 | [delivery-weather-events-v1](https://github.com/proofgauge/terramesh/tree/408251071a911ef27997719b5ee0667f00a14c5f/weather-events-v1) | 同じリポジトリの MIT License を参照。静止地形、水、空、暗闇、火、降水、点滅の検査を引き継いだ。海の着色、岸、地層、砂の壁、人物、比較検査をコードで実装。比較用の旧画像も同生成器の出力。新しい外部素材なし |
| 空 | [delivery-sky-v1](https://github.com/proofgauge/terramesh/tree/d1c468f5a6f81ccda2272af3501394eb0fc01294) | 同じリポジトリの生成コード。noise.hpp の浮動小数の雑音と clouds.hpp の雲の密度場を src/deck.hpp に写して座標を変換。星表・暦・出力画像は含まない |
| 水 | [delivery-water-v1](https://github.com/proofgauge/terramesh/tree/90fef5a8304703b39137860d7d391c2490ce84f4) | 同じリポジトリの生成コード。src/shape.hpp、src/field.hpp と water.cpp 冒頭の交差計算を利用。沖のうねり、水位と舟の姿勢を追加。植生のデータは使っていない |
| 火 | [delivery-fire-v1](https://github.com/proofgauge/terramesh/tree/85d0f469af5fb705f99b4821a58d37d2aa21a564) | 同じリポジトリの生成コード。src/volume.hpp の炎の移流、環状断面、発光の積分を src/effects.hpp の lights に写して高さ、風と光量を変更 |
| 山、石造りの街、人物、木、帆船、箱舟、崖と割れ目、砂丘、雨雪、霧、虹、稲妻 | src/land.hpp、action.hpp、effects.hpp、events.cpp | 数式と固定した種で生成。素材ファイル、録画、写真、既製モデル、音声なし。上記のコードに新たな利用許諾を付けていない |
| 目で比較した絵 | 美術館の [11138](https://www.metmuseum.org/art/collection/search/11138)、[436005](https://www.metmuseum.org/art/collection/search/436005)、[10497](https://www.metmuseum.org/art/collection/search/10497)、[436839](https://www.metmuseum.org/art/collection/search/436839) | [公開条件](https://www.metmuseum.org/about-the-met/policies-and-documents/open-access) と収蔵品 API で公開領域の表示を確認した [CC0](https://creativecommons.org/publicdomain/zero/1.0/) の画像。波頭、静かな水平線、雲の腹、光の広がりを目で比較した。画素の取り込み、複製、同梱なし |
| 点滅の尺度 | [W3C WCAG 2.2, 2.3.1](https://www.w3.org/WAI/WCAG22/Understanding/three-flashes-or-below-threshold.html) | 相対輝度、飽和赤、視野面積を参考に独自実装。本文、図版、試験映像を転載していない。検査の範囲は CHECKS.md を参照 |
| 実行に使うソフトウェア | [Embree 4](https://github.com/RenderKit/embree/blob/master/LICENSE.txt)、[NumPy](https://numpy.org/doc/stable/license.html)、[Pillow](https://pillow.readthedocs.io/en/stable/about.html#license)、[FFmpeg](https://ffmpeg.org/legal.html) | 交差判定、配列処理、JPEG 出力、動画の符号化と復号。各配布元の条件で別途導入。バイナリ、ヘッダ、フォントは配布しない |
