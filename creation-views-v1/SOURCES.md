# 由来と利用条件

| 使ったもの | 入手先と条件 | このフォルダでの扱い |
|---|---|---|
| 立体、光源、空、波、植生、流れ、砂、人物、動き | 本フォルダの自作コード。MIT | すべて数式、三角形、光線、星の観測量から生成。天の川の帯は銀河座標に沿って作った発光と暗い筋。外部の画像や映像は収録していない |
| 星の観測量 | [Hipparcos Star Astronomy Catalog](https://www.kaggle.com/datasets/konivat/hipparcos-star-catalog)、公開データセット番号 972430、第1版。配布元表示 [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)。カタログの識別番号 [I/239](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/239) | `hip.csv` はこの CC0 版の数値7列、V 等級6.6以下、座標・固有運動のないものを省いた9,927件。並びは元順。B−V がない場合だけ読み込み時に0.62を使用。元の全データや説明は収録せず、数値部分は CC0、コードは MIT |
| 明暗の比較 | The Met [10497](https://www.metmuseum.org/art/collection/search/10497)、[10496](https://www.metmuseum.org/art/collection/search/10496)。[Open Access](https://www.metmuseum.org/about-the-met/policies-and-documents/open-access)、CC0 | 雲間の光、大きな地形と小さな人影、手前の木と遠景を見比べた。画素の流用なし |
| 地球の向きと時刻 | [ERFA](https://github.com/liberfa/erfa)、[PyERFA](https://pypi.org/project/pyerfa/2.0.1.5/) は BSD 3-Clause、[Astronomy Engine](https://pypi.org/project/astronomy-engine/2.1.19/) は MIT。[ΔT 多項式](https://eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html) は古代の近似式を参照 | ライブラリは実行環境に導入。`pnm06a` と `gst06a` で歳差・章動と恒星時、別計算は `Rotation_EQJ_HOR`。係数の適用範囲は西暦−500年から500年。銀河座標は ICRS からの標準回転 |
| 計算と出力 | [Embree 4](https://github.com/RenderKit/embree) は Apache 2.0、[NumPy](https://numpy.org/doc/stable/license.html) は BSD、[Pillow](https://pillow.readthedocs.io/en/stable/about.html#license) は HPND、[FFmpeg](https://ffmpeg.org/legal.html) は構成により LGPL または GPL、libx264 使用時は GPL 構成 | いずれも依存関係。実行ファイルを同梱しない。再配布時は各配布元の条件と表示義務を確認する |
| 時間比較のみ | [terramesh](https://github.com/proofgauge/terramesh/tree/c0e879f37d8937841f1b0e59966233c259d43248) は MIT | 元の `fjord-coast` 昼景を別に描く。景観の生成時には読み込まない |

## 星表の再作成

通常の描画はオフラインで完結する。元の配布物を別途入手した場合に限り、`python vault.py archive hip-new.csv` と `cmp hip.csv hip-new.csv` で確認できる。`archive` に配布ファイルを指定する。展開した原表の SHA-256 は `5b105808a2ab1ddaa0e2f1397030f60d77f12af26fa4fc95451091fc55a70b35`。列は HIP 番号、ICRS の赤経・赤緯（度、J1991.25）、赤経・赤緯方向の固有運動（年あたりミリ秒角、赤経は赤緯の余弦を含む）、V 等級、B−V。元の数値の文字列を保存した。
