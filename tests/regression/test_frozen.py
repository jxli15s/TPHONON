"""Outputs against the frozen fixtures in tests/fixtures/expected/ (see PROVENANCE.md there).

Tolerances are absolute, per output file. They allow for another compiler or LAPACK; on the
machine that froze the fixtures the outputs are expected to be identical.
"""
import tempfile
from pathlib import Path

import numpy as np

import scenarios

EXPECTED = scenarios.FIXTURES / "expected"
TOLERANCE = {
    "bands.dat": 1e-6,  # THz
    "dos.dat": 1e-6,    # states/THz
    "xpt.dat": 1e-5,    # THz and reduced q
    "surf.dat": 1e-4,   # ln of surface/bulk DOS
    "surfe.dat": 1e-4,  # ln of surface/bulk DOS
    "wc.dat": 1e-5,     # Wannier charge centres
    "surfband.dat": 1e-6,  # THz
}


def test_frozen_outputs(exe):
    report = []
    with tempfile.TemporaryDirectory() as tmp:
        for case in sorted(p.name for p in EXPECTED.iterdir() if p.is_dir()):
            run_dir = scenarios.run(exe, case, Path(tmp) / case)
            for ref in sorted((EXPECTED / case).iterdir()):
                new, old = scenarios.load(run_dir / ref.name), scenarios.load(ref)
                assert new.shape == old.shape, f"{case}/{ref.name}: shape {new.shape} != {old.shape}"
                assert (np.isnan(new) == np.isnan(old)).all(), f"{case}/{ref.name}: NaN pattern"
                finite = np.isfinite(old)
                err = np.abs(new - old)[finite].max() if finite.any() else 0.0
                assert err <= TOLERANCE[ref.name], f"{case}/{ref.name}: max |Δ| = {err}"
                report.append(f"{case}/{ref.name} {err:.1e}")
    return "max |Δ|: " + ", ".join(report)
