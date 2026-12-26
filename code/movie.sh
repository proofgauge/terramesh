#!/usr/bin/env bash
# Use the source cache created by generate.py. Keep the 96 individual Z passes.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
src=${1:?full geometry folder}
out=${2:?new working folder}
mkdir "$out"
blender -b --factory-startup -t 4 --python-exit-code 1 -P "$here/track.py" -- \
  "$src/base" "$src/detail" "$src/face" "$out/raw"
python "$here/temporal.py" "$out/raw" "$out/linear"
blender -b --factory-startup -t 4 --python-exit-code 1 -P "$here/film.py" -- "$out/linear" "$out/film"
ffmpeg -n -v error -framerate 24 -start_number 1 -i "$out/film/%04d.png" -frames:v 96 \
  -an -c:v libx264 -threads 4 -preset slow -crf 15 -tune grain -pix_fmt yuv420p \
  -vf scale=out_color_matrix=bt709:out_range=tv -colorspace bt709 -color_primaries bt709 \
  -color_trc bt709 -movflags +faststart "$out/traverse.mp4"
python "$here/audit.py" "$out/traverse.mp4" "$out/raw"
