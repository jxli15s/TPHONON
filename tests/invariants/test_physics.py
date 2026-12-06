"""Physical invariants on monolayer graphene."""
import tempfile
from pathlib import Path

import numpy as np

import scenarios


def test_graphene_acoustic_sum_rule(exe):
    """The three acoustic branches vanish at Γ (first point of Γ–K–M–Γ) to within 0.05 THz."""
    with tempfile.TemporaryDirectory() as tmp:
        data = scenarios.load(scenarios.run(exe, "graphene_m1", Path(tmp) / "r") / "bands.dat")
    nk = 3 * 301
    gamma = data[::nk, 1]
    acoustic = np.sort(np.abs(gamma))[:3]
    assert acoustic.max() < 0.05, f"acoustic frequencies at Γ: {acoustic}"
    return f"max |ω_acoustic(Γ)| = {acoustic.max():.4f} THz (bound 0.05)"


def test_graphene_dirac_point_berry_phase(exe):
    """A loop around the Dirac point at K (bands 4/5) carries Berry phase π: WCC = ±1/2."""
    with tempfile.TemporaryDirectory() as tmp:
        wc = scenarios.load(scenarios.run(exe, "graphene_m17", Path(tmp) / "r") / "wc.dat")
    dev = np.abs(np.abs(wc[:, 1:]) - 0.5).max()
    assert dev < 1e-3, f"WCC deviate from ±1/2 by {dev}"
    return f"max ||WCC| − 1/2| = {dev:.1e} over {len(wc)} k3 samples (bound 1e-3)"
