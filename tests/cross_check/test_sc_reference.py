"""TPHONON against independent constructions of the simple-cubic spring models.

The references build D(q) directly from the springs in scenarios.SPRING_MODELS, with none of
TPHONON's supercell, image or multiplicity machinery. Bands are compared as eigenvalues
λ = ω|ω| (THz²), sorted at each k point: unlike ω, λ is not amplified by the square root where it
is zero up to rounding (the acoustic branches at Γ). Tolerance 2e-6 THz², i.e. 3e-9 relative at
27 THz.
"""
import tempfile
from pathlib import Path

import numpy as np

import scenarios
from scenarios import MASS_C, neighbours, spring

VASP_TO_THZ = 15.633302
ATOL = 2e-6  # THz^2


def frequencies(h):
    w = np.linalg.eigvalsh(h)
    return np.sign(w) * np.sqrt(np.abs(w)) * VASP_TO_THZ


def path(segments, nk):
    return [np.array(a) + i / (nk - 1) * (np.array(b) - np.array(a))
            for a, b in segments for i in range(nk)]


def onsite(model):
    return -sum(spring(d, model) for d in neighbours(model))


def bulk_matrix(q, model):
    """D(q) in eV/Å²/amu for reduced q (3 components)."""
    h = onsite(model).astype(complex)
    for d in neighbours(model):
        h += spring(d, model) * np.exp(2j * np.pi * np.dot(q, d))
    return h / MASS_C


def slab_reference(q, layers, model):
    """Open slab stacked along a3, bulk on-site blocks, q in surface reduced coordinates."""
    h = np.zeros((3 * layers, 3 * layers), complex)
    for i in range(layers):
        h[3 * i:3 * i + 3, 3 * i:3 * i + 3] += onsite(model)
        for d in neighbours(model):
            j = i + d[2]
            if 0 <= j < layers:
                phase = np.exp(2j * np.pi * (q[0] * d[0] + q[1] * d[1]))
                h[3 * i:3 * i + 3, 3 * j:3 * j + 3] += spring(d, model) * phase
    return frequencies(h / MASS_C)


def compare(computed, reference):
    """Max |Δλ| (λ = ω|ω|) over entries where TPHONON printed a number (exact zeros give NaN)."""
    mask = np.isfinite(computed)
    lam_c, lam_r = computed * np.abs(computed), reference * np.abs(reference)
    return np.abs(lam_c - lam_r)[mask].max(), int((~mask).sum())


def run_output(exe, scenario, output):
    with tempfile.TemporaryDirectory() as tmp:
        return scenarios.load(scenarios.run(exe, scenario, Path(tmp) / "r") / output)


def report(err, reference, nan):
    assert err < ATOL, f"max |Δλ| = {err} THz^2"
    return f"max |Δλ| = {err:.1e} THz² over {reference.size - nan} values (NaN at exact zeros: {nan})"


SURFACE_PATH = [((0, 0), (0.5, 0)), ((0.5, 0), (0.5, 0.5))]


def test_sc_bulk_bands(exe):
    data = run_output(exe, "sc_m1", "bands.dat")
    ks = path([((0, 0, 0), (0.5, 0, 0)), ((0.5, 0, 0), (0.5, 0.5, 0))], 51)
    reference = np.array([frequencies(bulk_matrix(q, "sc")) for q in ks]).T
    err, nan = compare(data[:, 1].reshape(3, -1), reference)
    return report(err, reference, nan)


def test_sc_slab(exe):
    """Mode 9, 6 layers: reproducer for the out-of-bounds slab matrix (changes/2026-12-06_slab-...)."""
    data = run_output(exe, "sc_m9", "surfband.dat")
    reference = np.array([slab_reference(q, 6, "sc") for q in path(SURFACE_PATH, 51)]).T
    err, nan = compare(data[:, 1].reshape(18, -1), reference)
    return report(err, reference, nan)


def test_sc_thick_slab(exe):
    """Mode 9, 60 layers (180 bands): reproducer for the LAPACK workspace overflow
    (changes/2026-12-06_lapack-workspace.md)."""
    data = run_output(exe, "sc_m9_thick", "surfband.dat")
    reference = np.array([slab_reference(q, 60, "sc") for q in path(SURFACE_PATH, 51)]).T
    err, nan = compare(data[:, 1].reshape(180, -1), reference)
    return report(err, reference, nan)

def test_sc2_slab(exe):
    """Mode 9, 6 layers, couplings two layers apart (changes/2026-12-06_principal-layers.md)."""
    data = run_output(exe, "sc2_m9", "surfband.dat")
    reference = np.array([slab_reference(q, 6, "sc2") for q in path(SURFACE_PATH, 51)]).T
    err, nan = compare(data[:, 1].reshape(18, -1), reference)
    return report(err, reference, nan)


def test_sc2_bulk_dos(exe):
    """Mode 8 bulk DOS per unit layer against the k_z-integrated bulk Green's function.

    Column 4 of surf.dat is ln(ρ_bulk · 2ω/Y) with ρ_bulk = −Im Tr G / π and z = (ω/Y + iη)².
    Compared at every 5th surface k point, frequencies 2–26 THz, η = 0.01; atol 1e-5.
    """
    data = run_output(exe, "sc2_m8", "surf.dat")
    eta, nfreq = 0.01, 5
    ks = path(SURFACE_PATH, 51)
    kz = (np.arange(20000) + 0.5) / 20000
    worst, count = 0.0, 0
    for ik in range(0, len(ks), 5):
        q = ks[ik]
        d = np.broadcast_to(onsite("sc2") / MASS_C, (len(kz), 3, 3)).astype(complex)
        for b in neighbours("sc2"):
            phase = np.exp(2j * np.pi * (q[0] * b[0] + q[1] * b[1] + kz * b[2]))
            d = d + phase[:, None, None] * (spring(b, "sc2") / MASS_C)
        for ie in range(nfreq):
            row = data[ik * nfreq + ie]
            w = row[1]
            g = np.linalg.inv((w / VASP_TO_THZ + 1j * eta) ** 2 * np.eye(3) - d)
            rho = -np.trace(g, axis1=1, axis2=2).mean().imag / np.pi
            worst = max(worst, abs(row[3] - np.log(rho * 2 * w / VASP_TO_THZ)))
            count += 1
    assert worst < 1e-5, f"max |Δ ln ρ_bulk| = {worst}"
    return f"max |Δ ln ρ_bulk| = {worst:.1e} over {count} points (bound 1e-5)"
