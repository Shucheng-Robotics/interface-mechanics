"""Run the seven validation scripts with Python 3.12, without rewriting source data."""

from pathlib import Path
import subprocess
import sys


def main():
    here = Path(__file__).resolve().parent
    reports = []
    for name in ("power", "simulate", "risk", "piecewise", "bounds", "reversal", "filter"):
        script = here / (name + ".py")
        label = "=== " + script.name + " ===\n"
        print(label, end="", flush=True)
        result = subprocess.run(
            [sys.executable, "-B", "-X", "utf8", str(script)],
            cwd=here,
            check=True,
            stdout=subprocess.PIPE,
            encoding="utf-8",
        )
        print(result.stdout, end="", flush=True)
        reports.append(label + result.stdout)
    (here / "results.txt").write_text("\n".join(reports), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
