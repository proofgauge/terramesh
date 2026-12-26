# ユダの荒野 ｜ 地上1.70 m・28 mm・1280×720
| [01 朝](01-morning.png) | [02 朝](02-morning.png) | [03 朝・右斜面の薄い岩と砂利](03-morning.png) |
| --- | --- | --- |
| ![初稿](01-morning.png) | ![第2稿](02-morning.png) | ![第3稿](03-morning.png) |

足元を原点に奥行き約7.6 km。外部素材を使わずに生成した架空の谷。コードと画像は MIT。リポジトリ直下で Python 3.12 と Blender 4.3.2 を使用。
```bash
python -m pip install -e . numpy==2.5.5 scipy==1.18.1 && p=research/judea-hills-v2 && out=$(mktemp -d)
python "$p/land.py" "$out/01" && python "$p/study2.py" "$out/01" "$out/02" && python "$p/bank.py" "$out/02" "$out/details" && blender -b --factory-startup -t 4 --python-exit-code 1 --python "$p/morning.py" -- "$out/02" "$out/03-morning.png" "$out/details"
```
