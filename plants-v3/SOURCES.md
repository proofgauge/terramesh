# 植物の形と参考資料 v3

|対象|出どころと利用条件|
|---|---|
|形状とプログラムの土台|[delivery-plants-v2](https://github.com/proofgauge/terramesh/tree/d4d0eec3cedfca96a0a1b6f4753752426c43dd4e/plants-v2) を複製し再改訂。骨格と参考値の起点は [delivery-plants-v1](https://github.com/proofgauge/terramesh/tree/e491e54fab278620f55173e950a4b9caf7148074) 。既存の利用条件を引き継ぐ|
|画像・動画・GLB|すべてコードから生成。外部の画像や立体、動きの収録データ、フォントを組み込んでいない|
|植物誌と学術資料|下表は旧版が参照した記載と数値を引き継いだもの。数値と形態上の事実を利用し、資料の画像、本文、データファイルを転載していない|
|オリーブ園|[葉面積指数の測定例](https://doi.org/10.1071/FP06306) の1.25～2.5を参照。片面の葉身面積を株間6.4×6.48mで割った値と比較した|
|描画・検査|Python、C++17、NumPy、Pillow、FFmpeg、glTF Validatorをローカル実行。ライブラリと実行ファイルは同梱しない|

## 目視比較

クリーブランド美術館の公開APIで各作品の `share_license_status` が `CC0` のものを選んでから比較した。[CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) で公開されている作品。下記は印象と形の確認に限り、トレースや画像の抽出には使用していない。

|資料番号|見た点|
|---|---|
|[2020.165](https://www.clevelandart.org/art/2020.165)|いちじくの柄の近くが細く、下方にふくらむ実|
|[2015.464](https://www.clevelandart.org/art/2015.464)、[2015.509](https://www.clevelandart.org/art/2015.509)、[1915.631](https://www.clevelandart.org/art/1915.631)|水ぎわの穂のしなりと風の向き|
|[1919.994](https://www.clevelandart.org/art/1919.994)、[2004.207](https://www.clevelandart.org/art/2004.207)|オリーブのうねる幹と葉の空隙|
|[1969.299](https://www.clevelandart.org/art/1969.299)、[1978.74](https://www.clevelandart.org/art/1978.74)|麦畑の面の連続性、乾いた地面の色幅|
|[1966.204](https://www.clevelandart.org/art/1966.204)、[1952.209](https://www.clevelandart.org/art/1952.209)|糸杉の樹形、木立の密度。樹種同定は下の植物誌を用いた|

## 設計の範囲

NZ は Flora of New Zealand、NC は NC State Extension、NSW は New South Wales Flora Online を表す。右欄は原寸設計の代表値で、最終的な寸法は高さ合わせと枝ごとのばらつきを受ける。

| 指定名・分類 | 資料の数値と形 | モデルでの扱い |
|---|---|---|
| olive ・ Olea europaea | [NZ](https://www.nzflora.info/factsheet/Taxon/Olea-europaea.html) 葉 50–110 × 8–20 mm。[NC](https://plants.ces.ncsu.edu/plants/olea-europaea/) 対生、銀白の裏面。[樹木誌](https://www.treesandshrubsonline.org/articles/olea/olea-europaea/) では巨木の太い部分で径 4.35 m の例がある。 | 葉身は実寸に合わせる。対生の10～13対を9本の枝先に配置した。幹の中心半径は年齢に連動する。 |
| fig ・ Ficus carica | [NZ](https://www.nzflora.info/factsheet/Taxon/Ficus-carica.html) 葉 10–25 cm、3–7 裂。[樹木誌](https://www.treesandshrubsonline.org/articles/ficus/ficus-carica/) 成木の幹径 2–3 ft。 | 3裂と5裂。葉柄に続けて切れ込みの浅い丸い縁を設け、主脈の近くで面を波打たせた。主な短枝2本に各7枚、夏は内側の11本に各11枚を追加。芽のわきに若い実や熟した実を配置。 |
| cypress ・ Cupressus sempervirens | [NC](https://plants.ces.ncsu.edu/plants/cupressus-sempervirens/) 樹高 40–70 ft、幅 3–6 ft。[Gymnosperm Database](https://www.conifers.org/cu/Cupressus_sempervirens.php) 樹高 20–25 m に胸高直径 50 cm、枝先径約 1 mm。[形態](https://en.wikipedia.org/wiki/Cupressus_sempervirens#Description) 鱗片葉 2–5 mm。 | 幹の直径を設計高の 2.5% に置き、先細りにする。上向きの枝に細い葉群を重ね、末端で約 3 mm の鱗片を 11 枚ずつ分ける。 |
| palm ・ Phoenix dactylifera | [FAO 第1章 §3.1](https://www.fao.org/4/y4360e/y4360e05.htm) 幹周 1–1.10 m、成木の葉 100–125 枚、長さ 3–6 m、1 葉 120–240 小葉。小葉幅 1–6.3 cm。 | 幹径 32.4–37.2 cm に古い葉柄の跡を重ねる。103–117 枚の葉、各 148–222 小葉。外側の古い葉ほど短く、弧長 3.17–4.51 m、幅 2.7–4.9 cm。 |
| acacia ・ Vachellia tortilis | [World Agroforestry 種別資料](https://www.worldagroforestry.org/treedb/AFTPDFS/Acacia_tortilis.PDF) 高さ最大 21 m。葉 1.25–3.75 cm、羽片 2–10 対、小葉 4–22 対。刺 1.2–8 cm、花序直径 0.5–1.1 cm。 | 扁平な傘状の樹冠。末端の複葉に羽片 4 対、各小葉 5 対。葉長 24–37 mm、刺 38 mm、花序径 10 mm。内部は羽片のまとまりで近似。 |
| poplar ・ Populus nigra | [NZ](https://www.nzflora.info/factsheet/Taxon/Populus-nigra.html) 葉 2.5–9 × 2–11 cm、葉柄 1.5–6 cm。[樹木誌](https://www.treesandshrubsonline.org/articles/populus/populus-nigra/) 大木で高さ 100 ft 以上、幹径 5–6 ft。 | 川岸の直立型。幹径の基準は設計高の 3.8%。6–8.8 cm の菱形葉を 17 枚ずつ細枝に付ける。 |
| tamarisk ・ Tamarix ramosissima | [NC](https://plants.ces.ncsu.edu/plants/tamarix-ramosissima/) 高さ 5–25 ft、赤い枝。[NSW](https://plantnet.rbgsyd.nsw.gov.au/cgi-bin/NSWfl.pl?page=nswfl&lvl=sp&name=Tamarix~ramosissima) 鱗片葉 1.5–4 mm、総状花序 1.5–7 cm。 | 多幹に枝垂れる側枝。末端の 3 mm 級の鱗片を 11 枚ずつ作り、約 6 cm の花序に小花を重ねる。 |
| grape ・ Vitis vinifera | [NZ](https://www.nzflora.info/factsheet/Taxon/Vitis-vinifera.html) 葉は 17 × 18 cm 程度まで、3–5 裂、液果径最大例 23 mm。[NC](https://plants.ces.ncsu.edu/plants/vitis-vinifera/) 掌状、鋸歯、節の巻きひげ。 | 9.4–15.8 cm の葉を 10 枚つける短梢と巻きひげ。房には直径約 21 mm の粒を 49 個。 |
| reed ・ Phragmites australis | [NZ](https://www.nzflora.info/factsheet/Taxon/Phragmites-australis.html) 高さ 1.5–3 m、葉 40–60 × 1–3 cm、花序 20–30 cm。 | 20本の茎、若い穂12、開いた穂6、折れた茎2、弓なりの軸に分枝した房。銀色から淡い褐色を想定。 |
| thorn ・ Rubus ulmifolius | [NZ](https://www.nzflora.info/factsheet/Taxon/Rubus-ulmifolius.html) 5 小葉、頂小葉 30–80 × 20–60 mm。弓状の茎に鉤状の刺。 | 茎 16 本、小葉は 5 枚組で 49–71 mm。淡色の花と反り返る刺をつける。 |
| dry_grass ・ Hordeum murinum | [NZ](https://www.nzflora.info/factsheet/Taxon/Hordeum-murinum.html) 高さ 10–70 cm、穂 4–10 cm。[形態](https://en.wikipedia.org/wiki/Hordeum_murinum) 葉幅 8 mm 程度まで。 | 48本の大小の茎と219か所の低い草、倒れた茎を重ねた。 |
| spring_grass ・ Lolium perenne と草花 | [NZ](https://www.nzflora.info/factsheet/Taxon/Lolium-perenne.html) 葉 6–20 cm、幅 1.5–5 mm。[NC](https://plants.ces.ncsu.edu/plants/papaver-rhoeas/) 赤い花は 4 弁で径約 2 in。 | 67 本の草、各 7 枚の葉を 9–20 cm、幅 2–5 mm で設計。径 52 mm の赤い花と、径 26 mm の白い小花を混植。白い小花は特定種の同定を意図しない。 |
| wheat ・ Triticum aestivum | [NZ](https://www.nzflora.info/factsheet/Taxon/Triticum-aestivum.html) 葉 4–30 cm × 2–12 mm、穂 4–9 cm。[FAO](https://www.fao.org/4/y4011e/y4011e05.htm) 栄養単位 6–16 以上、伸長した節間 4–7、穂に約 20 小穂。 | 1区画35本。小穂の並びと芒を別々に作り、直立する節間と穂首で傾きを分ける。 |
