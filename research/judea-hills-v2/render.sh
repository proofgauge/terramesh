#!/usr/bin/env bash
set -euo pipefail
here=$(dirname "$0")
out=$(mktemp -d)
echo "Output directory: $out"

# Keep the large, reproducible intermediates out of the checkout.
python "$here/land.py" "$out/01"
python "$here/study2.py" "$out/01" "$out/02"
python "$here/bank.py" "$out/02" "$out/details"

render_still() {
    local filename=$1
    shift
    blender -b --factory-startup -t 4 --python-exit-code 1 --python "$here/morning.py" \
        -- "$out/02" "$out/$filename.png" "$out/details" "$@"
}

render_still 03-morning
python "$here/cliffs.py" "$out/02" "$out/details"
render_still 04-morning --cliffs
render_still 04-noon --cliffs --noon
python "$here/bedrock.py" "$out/02" "$out/details" "$out/05"
render_still 05-morning --bedrock "$out/05"
python "$here/country.py" "$out/02" "$out/06"
python "$here/scree.py" "$out/06" "$out/06"
blender -b --factory-startup -t 4 --python-exit-code 1 --python "$here/morning.py" \
    -- "$out/02" "$out/06-morning.png" "$out/06" --bedrock "$out/05" --country "$out/06"
