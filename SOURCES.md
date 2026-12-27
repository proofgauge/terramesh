# データと利用範囲

| 対象 | 出どころ・条件・用途 |
|---|---|
| 水、地形、空、土器、人物、木片、雨滴 | この部品の数式、手続き型メッシュと固定乱数で生成。写真、動画、音声、スキャンやモーションデータの取り込みはない。 |
| ポプラ、タマリスク、アシ | [Terramesh Plants の固定版](https://github.com/proofgauge/terramesh/tree/e491e54fab278620f55173e950a4b9caf7148074) によるコード生成。連携利用の対象となる3種の出力を src/bank.npz に保存した。元のリポジトリの変更や、第三者の素材の再配布はない。 |
| 造形と比較した絵画 | 美術館の [436005](https://www.metmuseum.org/art/collection/search/436005)、[37298](https://www.metmuseum.org/art/collection/search/37298)、[11138](https://www.metmuseum.org/art/collection/search/11138) の public domain 表示と [Open Access](https://www.metmuseum.org/about-the-met/policies-and-documents/open-access) の条件を確認。[CC0](https://creativecommons.org/publicdomain/zero/1.0/) で利用できる。凪の水平線、浅瀬と波頭の明暗を目で比較した。画像の複製、組み込み、色抽出は行っていない。 |
| 計算用ライブラリ | [Embree 4](https://www.embree.org/) のレイ交差判定、NumPy と Pillow の配列・画像処理、FFmpeg の動画符号化をローカルで使用。各ツールのバイナリは同梱していない。 |

水色や速さは見た目を調節する設計値。下流域の濁水と湖面を想定した例で、現地の特定の断面や採水測定値の再現ではない。
