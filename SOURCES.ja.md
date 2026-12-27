# 計算と利用条件

| 参照先 | 採用した内容 | 条件とこの配布での扱い |
|---|---|---|
| [Precomputed Atmospheric Scattering, 2008](https://doi.org/10.1111/j.1467-8659.2008.01245.x) と [A Qualitative and Quantitative Evaluation of 8 Clear Sky Models, 2016](https://arxiv.org/abs/1612.04336) | 球殻、光学的厚さ、単一散乱、経路積分の表引き。多重散乱の近似や係数はこの実装独自 | 論文は閲覧・書誌参照。図・文章・配布プログラムの転載権は含めていない。[原理や事実とその表現の区別](https://www.copyright.gov/help/faq/faq-protect.html)に従い、数理だけから独自実装 |
| [NASA GSFC ΔT](https://eclipse.gsfc.nasa.gov/SEcat5/deltatpoly.html) と [Astronomy Engine 2.1.19](https://pypi.org/project/astronomy-engine/2.1.19/) | 古い日付の地球の自転と力学時、太陽、地平座標、月の明るさ | 多項式の背景を参照。MIT のライブラリを利用者の環境へ導入。再配布する場合は配布元の著作権表示と許諾文を保持 |
| [PyERFA 2.0.1.5](https://pypi.org/project/pyerfa/2.0.1.5/) と [ERFA moon98](https://github.com/liberfa/erfa/blob/master/src/moon98.c) | 月の地心位置。観測点の位置を差し引いて視差を反映 | BSD 3-Clause。外部依存。再配布では原文の表示と免責を保持、推奨を示唆しない |
| [NASA/JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) ・ [SSD API 利用条件](https://ssd-api.jpl.nasa.gov/doc/) | DE441 の数値記録から日時・太陽・月の角度のみを抽出した `data/horizons.csv` | 事実値の比較用。API は一度に1件、重複要求は避け保存結果を再利用。実行時はオフライン。画像や原文なし。精度の保証や配布元の推奨はない |
| [HYG Database v4.0 / Astronexus](https://github.com/astronexus/HYG-Database/tree/main/hyg/CURRENT) ・ [許諾表示](https://github.com/astronexus/HYG-Database/blob/main/hyg/CURRENT/LICENSE) | `hygdata_v40.csv.gz` から太陽を除いた6.5等までの ID、位置、固有運動、等級、色指数。7列に絞り、明るい順に整列、色指数の空欄は 0.64、他の空欄は 0 とした | **HYG Database, Astronexus. Adapted.** 元データと改変した `data/stars.csv` は [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) 。再利用時は出典・変更・許諾を表示し、翻案物は同一条件で共有。星表の派生出力にもこの表示を添える |
| [The Met, 10497](https://www.metmuseum.org/art/collection/search/10497) と [公開条件](https://www.metmuseum.org/about-the-met/policies-and-documents/open-access) | 雨雲の下面と遠景の明暗差を目で比較 | Open Access、CC0。見比べるだけで画像・画素・色表は使用せず |
| [NumPy](https://numpy.org/doc/stable/license.html)、[Pillow](https://pillow.readthedocs.io/en/stable/about.html#license)、[FFmpeg](https://ffmpeg.org/legal.html) | 数値処理、静止画出力、検査動画の符号化 | BSD、HPND、LGPL または構成により GPL。各環境に別途導入。実行形式の同梱なし |

## 比較値の再取得手順

Horizons API の観測表を天体 10 と 301 について順に取得。時刻は UT、観測地は東経・北緯・標高 km。以下はパラメータ名と値。TLIST は CSV の jd_ut 列を空白区切りにする。再計算時はサーバーの暦表版も確認する。

```text
format=text  COMMAND='10' or '301'  OBJ_DATA='NO'  MAKE_EPHEM='YES'
EPHEM_TYPE='OBSERVER'  CENTER='coord@399'  COORD_TYPE='GEODETIC'
SITE_COORD='35.2,31.8,0'  QUANTITIES='4'  CAL_TYPE='MIXED'
ANG_FORMAT='DEG'  APPARENT='AIRLESS'  CSV_FORMAT='YES'  EXTRA_PREC='YES'
CAL_FORMAT='BOTH'  TLIST='...'
```

手元の原典から数値ファイルを作り直す場合のみ、次を実行する。

```sh
python3 data/reduce.py hygdata_v40.csv.gz sun.txt moon.txt
```
