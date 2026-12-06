"""Run the full TPHONON test suite.

    python3 tests/run_tests.py [--exe build/TPHONON]      (or: make test)

Imports every tests/<category>/test_*.py and calls each test_* function with the executable path.
A test returns a short string of achieved values, raises Skip to skip, or raises to fail.
The exit status is non-zero when any test fails.
"""
import argparse
import importlib.util
import sys
import time
import traceback
from pathlib import Path

TESTS = Path(__file__).resolve().parent
CATEGORIES = ["architecture", "smoke", "invariants", "cross_check", "regression"]
sys.path.insert(0, str(TESTS))

import scenarios  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--exe", default=str(TESTS.parent / "build" / "TPHONON"))
    exe = Path(ap.parse_args().exe).resolve()
    if not exe.is_file():
        sys.exit(f"{exe} not found: run `make` first")
    print(f"TPHONON tests with {exe}")
    results = {"PASS": 0, "FAIL": 0, "SKIP": 0}
    notes = []
    for category in CATEGORIES:
        for path in sorted((TESTS / category).glob("test_*.py")):
            spec = importlib.util.spec_from_file_location(f"{category}.{path.stem}", path)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            for name in sorted(n for n in dir(module) if n.startswith("test_")):
                label = f"{category}/{path.stem}::{name}"
                t0 = time.time()
                try:
                    status, message = "PASS", getattr(module, name)(exe) or ""
                except scenarios.Skip as e:
                    status, message = "SKIP", str(e)
                except Exception:
                    status, message = "FAIL", traceback.format_exc(limit=2).strip()
                results[status] += 1
                print(f"{status} {label} ({time.time() - t0:.1f} s) {message}")
                if status != "PASS":
                    notes.append(f"{status} {label}: {message.splitlines()[-1]}")
    print(f"\n{results['PASS']} passed, {results['FAIL']} failed, {results['SKIP']} skipped")
    for note in notes:
        print("  " + note)
    sys.exit(1 if results["FAIL"] else 0)


if __name__ == "__main__":
    main()
