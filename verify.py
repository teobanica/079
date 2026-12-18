"""Run all exact checks from any directory. No third-party dependencies."""
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO and unset PYTHONOPTIMIZE.")
    root = Path(__file__).resolve().parent
    for name in ("moments", "squares", "height", "cap", "lattice", "backwards",
                 "scale", "third"):
        print("\n== %s.py ==" % name, flush=True)
        subprocess.run([sys.executable, "-B", name+".py"], cwd=root, check=True)
    print("\nAll exact checks passed.")


if __name__ == "__main__":
    main()
