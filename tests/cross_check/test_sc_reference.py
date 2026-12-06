"""TPHONON against an independent construction of the simple-cubic spring model.

The reference builds D(q) directly from the springs in scenarios.SC, with none of TPHONON's
supercell, image or multiplicity machinery. Frequencies are compared sorted at each k point.
Tolerance: 1e-6 THz (the model is exactly representable; output is printed to 1e-10).
"""
import tempfile
from pathlib import Path

import numpy as np

import scenarios
from scenarios import SC, SC_NEIGHBOURS, sc_spring

VASP_TO_THZ = 15.633302
ATOL = 1e-6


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


def compare(computed, reference):
    """Max |difference| over entries where TPHONON printed a number (exact zeros give NaN)."""
    mask = np.isfinite(computed)
    return np.abs(computed - reference)[mask].max(), int((~mask).sum())


def test_sc_bulk_bands(exe):
    with tempfile.TemporaryDirectory() as tmp:
        data = scenarios.load(scenarios.run(exe, "sc_m1", Path(tmp) / "r") / "bands.dat")
    ks = path([((0, 0, 0), (0.5, 0, 0)), ((0.5, 0, 0), (0.5, 0.5, 0))], 51)
    reference = np.array([bulk_reference(q) for q in ks]).T
    err, nan = compare(data[:, 1].reshape(3, -1), reference)
    assert err < ATOL, f"max |Δω| = {err} THz"
    return f"max |Δω| = {err:.1e} THz over {reference.size - nan} values (NaN at exact zeros: {nan})"
