# 出どころと使用条件

| 対象 | 生成方法・出どころ | 利用範囲 |
|---|---|---|
| 石室、油皿、ろうそく、台、香炉、炭、薪とたいまつ | src/objects.hpp。断面の回転、管、面分割、多面体を数式で生成 | 全てコード。外部の形状・テクスチャを使用していない |
| メッシュ計算と光線の交差 | src/shape.hpp。自作の[水面部品の共通計算](https://github.com/proofgauge/terramesh/tree/90fef5a8304703b39137860d7d391c2490ce84f4)と箱形の面構築を用い、距離指定の遮蔽へ変更 | 生成コードだけを共用。上流の画像やモデルは不要 |
| 光・炎・煙・粒子 | src/lens.hpp、src/volume.hpp、fire.py。光度、色、風速と寸法は見本の設計値 | 手続き生成。実測データ、記録映像、写真、音楽や音声を使用していない |
| 土の灯の比較 | [資料 246270](https://www.metmuseum.org/art/collection/search/246270) と [資料 241684](https://www.metmuseum.org/art/collection/search/241684) | 下記の CC0。くぼみと口、環状の取っ手の参考に閲覧のみ |
| 暗い部屋とたき火の比較 | [資料 436839](https://www.metmuseum.org/art/collection/search/436839) と [資料 381320](https://www.metmuseum.org/art/collection/search/381320) | 同じく CC0。光が当たる範囲、背後の明暗と煙を見比べた。ファイルの利用・同梱なし |
| 計算に使うソフトウェア | Embree 4、NumPy、Pillow、FFmpeg | 実行環境で使用。ライブラリや実行ファイルは配布物に含まない |

比較した収蔵資料は、[公開条件](https://www.metmuseum.org/about-the-met/policies-and-documents/open-access) と公開 API の isPublicDomain が真であることを確認したもの。[CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) の画像を比較のために閲覧した。
