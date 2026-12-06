"""Run scenarios with one executable and keep their output files.

    python3 tests/fixtures/freeze.py --exe <TPHONON> --out <dir> [--stdout] [scenario ...]

tests/fixtures/expected/ was written this way (see its PROVENANCE.md). Two executables are compared
by freezing both, with --stdout, into separate directories and diffing them.
"""
import argparse
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import scenarios  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--exe", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stdout", action="store_true", help="also keep the program's stdout")
    ap.add_argument("names", nargs="*", help="scenarios (default: all)")
    args = ap.parse_args()
    exe, out = Path(args.exe).resolve(), Path(args.out)
    with tempfile.TemporaryDirectory() as tmp:
        for name in args.names or list(scenarios.SCENARIOS):
            run_dir = scenarios.run(exe, name, Path(tmp) / name)
            dest = out / name
            dest.mkdir(parents=True, exist_ok=True)
            files = scenarios.SCENARIOS[name][3] + (["stdout.txt"] if args.stdout else [])
            for f in files:
                shutil.copy(run_dir / f, dest / f)
            print(name)


if __name__ == "__main__":
    main()
