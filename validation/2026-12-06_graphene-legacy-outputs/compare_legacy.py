"""Rerun the 2019-2020 monolayer-graphene calculations and compare with their stored outputs.

    python3 compare_legacy.py <TPHONON executable> [label]

Inputs and stored outputs are read (never written) in LEGACY. Each run happens in runs/<label>/
(ignored by Git); the comparison table is installed as results/<label>.txt through a staging
directory, so results/ never holds a half-written file.
"""
import os
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

import numpy as np

LEGACY = Path("/Volumes/T9/work/dft/xphonon/graphene/graphite/slab/1c/xphonon")
HERE = Path(__file__).resolve().parent
INPUTS = ["POSCAR", "SPOSCAR", "FORCE_CONSTANTS", "KPATH3D", "KPATH2D", "SURFACE", "surf.in"]
CASES = [  # (name, legacy directory, stdin, output)
    ("bulk_bands", LEGACY, "1\n", "bands.dat"),
    ("edge_100_dos", LEGACY / "100", "8\n1\n", "surf.dat"),
    ("edge_010_dos", LEGACY / "010", "8\n1\n", "surf.dat"),
    ("edge_110_dos", LEGACY / "110", "8\n1\n", "surf.dat"),
]


def main():
    exe = Path(sys.argv[1]).resolve()
    label = sys.argv[2] if len(sys.argv) > 2 else exe.name
    lines = [f"executable: {exe}", "case  output  rows  max|new - stored|  NaN mismatches"]
    for name, src, stdin, output in CASES:
        run = HERE / "runs" / label / name
        shutil.rmtree(run, ignore_errors=True)
        run.mkdir(parents=True)
        for f in INPUTS:
            if (src / f).exists():
                shutil.copy(src / f, run / f)
        subprocess.run([str(exe)], input=stdin, cwd=run, text=True, capture_output=True,
                       check=True)
        new, old = np.loadtxt(run / output), np.loadtxt(src / output)
        finite = np.isfinite(new) & np.isfinite(old)
        lines.append(f"{name}  {output}  {len(new)}  {np.abs(new - old)[finite].max():.2e}  "
                     f"{int((np.isfinite(new) != np.isfinite(old)).sum())}")
    staging = HERE / f"results.staging-{uuid.uuid4().hex[:8]}"
    staging.mkdir()
    (staging / f"{label}.txt").write_text("\n".join(lines) + "\n")
    results = HERE / "results"
    results.mkdir(exist_ok=True)
    os.replace(staging / f"{label}.txt", results / f"{label}.txt")
    staging.rmdir()
    print("\n".join(lines))


if __name__ == "__main__":
    main()
