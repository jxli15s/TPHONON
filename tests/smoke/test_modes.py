"""Every implemented mode not covered by a stronger test runs and writes finite output."""
import tempfile
from pathlib import Path

import numpy as np

import scenarios

SMOKE = ["graphene_m3", "graphene_m5", "graphene_m6", "graphene_m7", "graphene_m10",
         "graphene_m11", "graphene_m13", "graphene_m14", "graphene_m15", "graphene_m16"]


def test_modes_run(exe):
    with tempfile.TemporaryDirectory() as tmp:
        for name in SMOKE:
            run_dir = scenarios.run(exe, name, Path(tmp) / name)
            for f in scenarios.SCENARIOS[name][3]:
                data = scenarios.load(run_dir / f)
                assert data.size and np.isfinite(data).all(), f"{name}: bad {f}"
    return f"{len(SMOKE)} scenarios ran (modes 3, 5, 6, 7, 10, 11, 13, 14, 15, 16)"
