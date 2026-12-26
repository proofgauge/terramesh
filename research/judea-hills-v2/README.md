# ユダの荒野 ｜ 地上1.70 m・28 mm・1280×720
| [03 朝・斜面の露岩と砂利](03-morning.png) | [04 朝・石灰岩の崖](04-morning.png) | [04 昼・同じ地形](04-noon.png) |
| --- | --- | --- |
| ![第3稿の朝](03-morning.png) | ![第4稿の朝](04-morning.png) | ![第4稿の昼](04-noon.png) |

[初稿](01-morning.png)・[第2稿](02-morning.png)と同じ視点。奥行き約7.6 km。外部素材を使わずに生成した架空の谷。コードと画像は MIT。
リポジトリ直下で Python 3.12、Blender 4.3.2 を使用。新規フォルダに3枚を出力します。
```bash
python -m pip install -e . numpy==2.5.5 scipy==1.18.1 && bash research/judea-hills-v2/render.sh
```
