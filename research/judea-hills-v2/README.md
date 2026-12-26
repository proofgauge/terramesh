# ユダの荒野 ｜ 地上1.70 m・28 mm・朝・1280×720
| [04 石灰岩の崖](04-morning.png) | [05 一続きの岩盤](05-morning.png) | [06 砂利と中央の丘](06-morning.png) |
| --- | --- | --- |
| ![第4稿](04-morning.png) | ![第5稿](05-morning.png) | ![第6稿](06-morning.png) |

[初稿](01-morning.png)・[第2稿](02-morning.png)・[第3稿](03-morning.png)・[第4稿の昼](04-noon.png)と同じ視点。奥行き約7.6 km。外部素材を使わずに生成した架空の谷。コードと画像は MIT。
リポジトリ直下で Python 3.12、Blender 4.3.2 を使用。新規フォルダに第3〜6稿を出力します。
```bash
python -m pip install -e . numpy==2.5.5 scipy==1.18.1 && bash research/judea-hills-v2/render.sh
```
