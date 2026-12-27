"""Optional comparison against an existing local checkout of the companion water code."""

import json
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from crossing import ROOT, field


def compare(folder):
    # The other module builds a library under its module root. Use a private
    # disposable copy so the supplied checkout remains unmodified.
    with TemporaryDirectory(dir=ROOT / "build") as td:
        folder = Path(folder)
        shutil.copyfile(folder / "water.py", Path(td) / "water.py")
        shutil.copytree(folder / "src", Path(td) / "src")
        sys.path.insert(0, td)
        try:
            from water import Water

            other = Water(kind="sea", seed=37, wind=7, shake=0)
            errors = np.zeros(3)
            points = 0
            for base in [(-96, 0), (64, 0), (-16, -96), (-16, 208)]:
                other.box = [*base, 32, 32]
                x, y = [np.arange(129, dtype="f") * 0.25 + b for b in base]
                for t in (0, 3.25, 8, 13, 18.125, 23.25, 27.625, 31, 32):
                    ref = other.field(t, 129)[..., :3].copy()
                    ref[:, :, 0] += np.float32(1.34)
                    d = field(x[None, :], y[:, None], second=t)
                    assert (d["weight"] == 0).all()
                    part = np.stack([d[k] for k in ("z", "u", "v")], axis=-1)
                    errors = np.maximum(errors, np.max(abs(part - ref), axis=(0, 1)))
                    points += ref.size // 3
            assert errors.max() < 1e-5, errors
        finally:
            sys.path.pop(0)
    return {"outside_points": points, "maximum_abs_dz_du_dv": errors.tolist()}


if __name__ == "__main__":
    out = json.dumps(compare(sys.argv[1]), indent=2)
    print(out)
    (ROOT / "checks").mkdir(exist_ok=True)
    (ROOT / "checks" / "companion.json").write_text(out + "\n")
