2026-12-27T09:07:11Z
57b0eb84
6場面の調整、札と足元、画角などの単体検査が完了。海の反転と暗い赤を抑えて全コマ比較を進めている。
Debian 13 で g++、make、libembree-dev 4、FFmpeg、Python 3、NumPy、Pillow を用意する。
cd weather-events-v1
make build/events.so build/analyse
make checks
python3 render.py
python3 audit.py
python3 pack.py
手順と数字は README.md と直し方.md に記載。次は判定表と動画、静止画の原寸と拡大、ZIP の内容を確認する。
