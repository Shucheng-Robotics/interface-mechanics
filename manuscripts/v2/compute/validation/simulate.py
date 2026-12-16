"""Repeat the collocation and Gaussian experiments with the saved weights."""

import csv
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
FIG = HERE.parents[1] / "figures"


def compare(source, replica):
    def read(path):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

    expected, actual = read(source), read(replica)
    assert expected and len(expected) == len(actual)
    peak = 0.0
    for p, q in zip(expected, actual):
        assert p.keys() == q.keys()
        for key in p:
            if key in ("name", "truth", "sigma", "repeats_per_profile"):
                assert p[key] == q[key]
            else:
                x, y = float(p[key]), float(q[key])
                assert math.isclose(x, y, abs_tol=2e-12, rel_tol=1e-9)
                peak = max(peak, abs(x - y))
    print(source.name, len(actual), "rows, maximum absolute difference", peak)


if __name__ == "__main__":
    # Isolate every file produced by the original BVP calculation.
    with TemporaryDirectory(dir=HERE) as temp:
        folder = Path(temp)
        for item in ("validate.py", "design.py"):
            shutil.copyfile(HERE.parent / "design" / item, folder / item)
        for item in ("designs.csv", "dual.csv", "weights.csv"):
            shutil.copyfile(FIG / item, folder / item)
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-X",
                "utf8",
                "-c",
                "from validate import simulations; simulations()",
            ],
            check=True,
            cwd=folder,
            stdout=subprocess.DEVNULL,
        )
        for item in ("simulation.csv", "by_profile.csv"):
            compare(FIG / item, folder / item)
