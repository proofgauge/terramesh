# ユダの荒野 ｜ 朝・地上1.70 m・28 mm・1280×720
| [01 初稿](01-morning.png) | [02 岩棚と右斜面の割れ石](02-morning.png) |
| --- | --- |
| ![初稿](01-morning.png) | ![第2稿](02-morning.png) |

足元を原点に奥行き約7.6 km。外部素材を使わずに生成した架空の谷。コードと画像は MIT。リポジトリ直下で Python 3.12 と Blender 4.3.2 を使用。
```bash
python -m pip install -e . numpy==2.5.5 scipy==1.18.1 && p=research/judea-hills-v2 && out=$(mktemp -d)
python "$p/land.py" "$out/01" && python "$p/study2.py" "$out/01" "$out/02" && blender -b --factory-startup -t 4 --python-exit-code 1 --python "$p/morning.py" -- "$out/02" "$out/02-morning.png"
```
