# ユダの荒野 01 / 朝、地上1.70 m
[全景 1280×720](01-morning.png) ・ 手続き生成した架空の谷。地形、石、草、空はすべて自作。外部画像・標高データ不使用。コードと画像はリポジトリの MIT ライセンスに従います。
形の目安は、低く重なる尾根、枝分かれする涸れ谷、途切れた岩棚、崖下の大小のがれ、足元の薄く割れた石の5点。実写との比較は未実施です。
単位は m。原点が足元、+Y が奥、+Z が上。視野に合わせて約7.6 km先まで刻み幅を広げています。
リポジトリ直下で Python 3.12、NumPy 2.5.5、SciPy 1.18.1、Blender 4.3.2 を使用。再生成例は次の通りです。
```bash
python -m pip install -e . numpy==2.5.5 scipy==1.18.1
p=research/judea-hills-v2; out=$(mktemp -d)
python "$p/land.py" "$out" && python "$p/debris.py" "$out" && blender -b --factory-startup -t 4 --python-exit-code 1 --python "$p/morning.py" -- "$out" "$out/01-morning.png"
```
