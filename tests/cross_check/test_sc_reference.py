"""TPHONON against an independent construction of the simple-cubic spring model.

The reference builds D(q) directly from the springs in scenarios.SC, with none of TPHONON's
supercell, image or multiplicity machinery. The comparison is on eigenvalues λ = ω|ω| (THz²),
sorted at each k point: unlike ω it is not amplified by the square root where λ is zero up to
rounding (the acoustic branches at Γ). Tolerance 2e-6 THz², i.e. 3e-9 relative at 27 THz.
"""
import tempfile
from pathlib import Path

import numpy as np

import scenarios
from scenarios import SC, SC_NEIGHBOURS, sc_spring

VASP_TO_THZ = 15.633302
ATOL = 2e-6  # THz^2


def frequencies(h):
    w = np.linalg.eigvalsh(h)
    return np.sign(w) * np.sqrt(np.abs(w)) * VASP_TO_THZ


def path(segments, nk):
    return [np.array(a) + i / (nk - 1) * (np.array(b) - np.array(a))
            for a, b in segments for i in range(nk)]


def bulk_reference(q):
    onsite = -sum(sc_spring(d) for d in SC_NEIGHBOURS)
    h = onsite.astype(complex)
    for d in SC_NEIGHBOURS:
        h += sc_spring(d) * np.exp(2j * np.pi * np.dot(q, d))
    return frequencies(h / SC["mass"])


def slab_reference(q, layers=6):
    """Open slab stacked along a3, bulk on-site blocks, q in surface reduced coordinates."""
    onsite = -sum(sc_spring(d) for d in SC_NEIGHBOURS)
    h = np.zeros((3 * layers, 3 * layers), complex)
    for i in range(layers):
        h[3 * i:3 * i + 3, 3 * i:3 * i + 3] += onsite
        for d in SC_NEIGHBOURS:
            j = i + d[2]
            if 0 <= j < layers:
                phase = np.exp(2j * np.pi * (q[0] * d[0] + q[1] * d[1]))
                h[3 * i:3 * i + 3, 3 * j:3 * j + 3] += sc_spring(d) * phase
    return frequencies(h / SC["mass"])


def compare(computed, reference):
    """Max |Δλ| (λ = ω|ω|) over entries where TPHONON printed a number (exact zeros give NaN)."""
    mask = np.isfinite(computed)
    lam_c, lam_r = computed * np.abs(computed), reference * np.abs(reference)
    return np.abs(lam_c - lam_r)[mask].max(), int((~mask).sum())


def test_sc_bulk_bands(exe):
    with tempfile.TemporaryDirectory() as tmp:
        data = scenarios.load(scenarios.run(exe, "sc_m1", Path(tmp) / "r") / "bands.dat")
    ks = path([((0, 0, 0), (0.5, 0, 0)), ((0.5, 0, 0), (0.5, 0.5, 0))], 51)
    reference = np.array([bulk_reference(q) for q in ks]).T
    err, nan = compare(data[:, 1].reshape(3, -1), reference)
    assert err < ATOL, f"max |Δλ| = {err} THz^2"
    return f"max |Δλ| = {err:.1e} THz² over {reference.size - nan} values (NaN at exact zeros: {nan})"


def test_sc_slab(exe):
    """Mode 9, 6 layers: reproducer for the out-of-bounds slab matrix (changes/2026-12-06_slab-...)."""
    with tempfile.TemporaryDirectory() as tmp:
        data = scenarios.load(scenarios.run(exe, "sc_m9", Path(tmp) / "r") / "surfband.dat")
    ks = path([((0, 0), (0.5, 0)), ((0.5, 0), (0.5, 0.5))], 51)
    reference = np.array([slab_reference(q) for q in ks]).T
    err, nan = compare(data[:, 1].reshape(18, -1), reference)
    assert err < ATOL, f"max |Δλ| = {err} THz^2"
    return f"max |Δλ| = {err:.1e} THz² over {reference.size - nan} values (NaN at exact zeros: {nan})"
