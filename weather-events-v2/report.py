"""Cross-check the individual reports and print one row per scene and encoding."""

import csv
import json
import hashlib
from pathlib import Path
import numpy as np

base = Path(__file__).resolve().parent
checks = base / "checks"


def generate():
    rows = []
    for scene in range(1, 7):
        result = json.loads((checks / f"{scene}.json").read_text())
        assert result["frames"] == 240 and result["scene"] == scene
        path = base / "build" / "show" / f"{scene}.mp4"
        if path.is_file():
            assert hashlib.sha256(path.read_bytes()).hexdigest() == result["sha256"]
        with (checks / f"{scene}-repeat.csv").open() as f:
            (repeat,) = csv.DictReader(f)
        assert repeat["matched_frames"] == "0 91 219"
        for k, tag in (("raw", "raw"), ("movie", "decoded")):
            q = result[k]
            window = np.genfromtxt(
                checks / f"{scene}-{k}-windows.csv", delimiter=",", names=True
            )
            frames = np.genfromtxt(
                checks / f"{scene}-{k}.csv", delimiter=",", names=True
            )
            assert len(window) == 217 and len(frames) == 240
            assert np.array_equal(window["from"], np.arange(217))
            assert np.array_equal(window["to"], np.arange(217) + 23)
            assert not q["frame_jumps"] and not q["failed_windows"]
            assert not window["fail"].any()
            peak = float(repeat[f"{tag}_peak_fraction"])
            assert peak < 1 and int(repeat[f"{tag}_duplicate"]) == 0
            assert q["peak_bolts"] == int(scene == 6)
            assert q["peak_general"] <= 3 and q["peak_red"] <= 3
            rows.append(
                [
                    scene,
                    k,
                    240,
                    217,
                    q["peak_general"],
                    q["peak_red"],
                    q["peak_bolts"],
                    q["failed_windows"],
                    len(q["frame_jumps"]),
                    int(repeat[f"{tag}_duplicate"]),
                    round(peak * 100, 4),
                ]
            )
    return rows


if __name__ == "__main__":
    rows = generate()
    with (checks / "summary.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "scene pass frames windows max_general max_red max_bolts failed_windows jumps duplicates same_direction_pct".split()
        )
        writer.writerows(rows)
    for row in rows:
        print(*row)
