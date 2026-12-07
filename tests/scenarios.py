"""Scripted TPHONON runs, shared by the tests and by fixtures/freeze.py.

A scenario is a fixture (input directory), the text piped to the program's prompts, extra small
input files, and the output files worth checking. `run` executes one in a fresh directory.
"""
import itertools
import shutil
import subprocess
from pathlib import Path

import numpy as np

TESTS = Path(__file__).resolve().parent
FIXTURES = TESTS / "fixtures"


class Skip(Exception):
    """Raised by a test whose prerequisites are missing; the reason is reported."""


# Graphene point K (bands 4/5, the Dirac point found by mode 4 on the Γ–K–M–Γ path).
GRAPHENE_XPT = ("0.271044 37.053669 0.333330 0.333330 0.000000 "
                "4 37.035046 5 37.072291 0.372447E-01\n")
GRAPHENE_QPT = "0.01 0.0 0.0\n"

SCENARIOS = {
    # Monolayer graphene: bands, DOS, crossings, edge DOS, iso-frequency map, Wilson loops.
    "graphene_m1": ("graphene", "1\n", {}, ["bands.dat"]),
    "graphene_m2": ("graphene", "2\n", {"dos.in": "12 12 1\n0.2\n401\n"}, ["dos.dat"]),
    "graphene_m3": ("graphene", "3\n", {"dos.in": "12 12 1\n0.2\n401\n"},
                    ["bands.dat", "dos.dat"]),
    "graphene_m4": ("graphene", "4\n0.05\n", {}, ["xpt.dat"]),
    "graphene_m5": ("graphene", "5\n1\n0.01\n", {"xpt.dat": GRAPHENE_XPT},
                    ["bandxy.dat", "bandline.dat", "gap.dat"]),
    "graphene_m6": ("graphene", "6\n1\n0\n0.01\n",
                    {"xpt.dat": GRAPHENE_XPT, "qpt.dat": GRAPHENE_QPT}, ["bandxy.dat"]),
    "graphene_m7": ("graphene", "7\n1\n0\n",
                    {"xpt.dat": GRAPHENE_XPT, "qpt.dat": GRAPHENE_QPT}, ["bandij.dat"]),
    "graphene_m8": ("graphene", "8\n1\n", {"surf.in": "1e-4 1e-12\n41 0.1 48.5\n"},
                    ["surf.dat"]),
    "graphene_m9": ("graphene", "9\n1\n10\n", {}, ["surfband.dat"]),
    "graphene_m10": ("graphene", "10\n1\n", {"xpt.dat": GRAPHENE_XPT}, ["wp.dat"]),
    "graphene_m11": ("graphene", "11\n1\n0\n",
                     {"xpt.dat": GRAPHENE_XPT, "qpt.dat": GRAPHENE_QPT}, ["wp.dat"]),
    "graphene_m12": ("graphene", "12\n1\n1\n",
                     {"xpt.dat": GRAPHENE_XPT, "surfe.in": "1e-4 1e-12\n41 41\n"},
                     ["surfe.dat"]),
    "graphene_m13": ("graphene", "13\n1\n1\n1.0\n",
                     {"xpt.dat": GRAPHENE_XPT, "surfe.in": "1e-4 1e-12\n21 21\n"},
                     ["surfe.dat"]),
    "graphene_m14": ("graphene", "14\n1\n0.01\n11 11\n", {"xpt.dat": GRAPHENE_XPT},
                     ["berryxy.dat"]),
    "graphene_m15": ("graphene", "15\n1\n0.01\n30 11\n", {"xpt.dat": GRAPHENE_XPT},
                     ["wc.dat"]),
    "graphene_m16": ("graphene", "16\n1\n0\n0.01\n30 11\n",
                     {"xpt.dat": GRAPHENE_XPT, "qpt.dat": GRAPHENE_QPT}, ["wc.dat"]),
    "graphene_m17": ("graphene", "17\n1\n0.01\n60 5\n", {"xpt.dat": GRAPHENE_XPT}, ["wc.dat"]),
    # Simple-cubic spring model "sc" (see SPRING_MODELS): bands, DOS, surface DOS, slab.
    "sc_m1": ("sc", "1\n", {}, ["bands.dat"]),
    "sc_m2": ("sc", "2\n", {"dos.in": "8 8 8\n0.2\n201\n"}, ["dos.dat"]),
    "sc_m8": ("sc", "8\n1\n", {"surf.in": "1e-4 1e-12\n51 0.1 30\n"}, ["surf.dat"]),
    "sc_m9": ("sc", "9\n1\n6\n", {}, ["surfband.dat"]),
    "sc_m9_thick": ("sc", "9\n1\n60\n", {}, ["surfband.dat"]),  # 180 bands
    # Spring model "sc2", whose couplings reach two layers along a3: surface DOS, slab.
    "sc2_m8": ("sc2", "8\n1\n", {"surf.in": "0.01 1e-12\n5 2 26\n"}, ["surf.dat"]),
    "sc2_m9": ("sc2", "9\n1\n6\n", {}, ["surfband.dat"]),
}

# Simple-cubic spring models: one carbon atom, a = 3 Å, central springs k (eV/Å²) between
# neighbours at |d|² (d in units of a), force constants from an n×n×n supercell.
# "sc": nearest and next-nearest neighbours; couplings reach one layer.
# "sc2": also the axial second shell, d = (2,0,0) etc.; couplings reach two layers.
A_SC, MASS_C = 3.0, 12.011
SPRING_MODELS = {
    "sc": {"n": 3, "springs": {1: 5.0, 2: 2.0}},
    "sc2": {"n": 5, "springs": {1: 5.0, 2: 2.0, 4: 1.0}},
}


def neighbours(model):
    springs = SPRING_MODELS[model]["springs"]
    return [d for d in itertools.product(range(-2, 3), repeat=3)
            if sum(x * x for x in d) in springs]


def spring(d, model):
    """Force-constant block -k e e^T for the bond along lattice vector d (in units of a)."""
    r = np.array(d, float)
    n2 = r @ r
    e = r / np.sqrt(n2)
    return -SPRING_MODELS[model]["springs"][int(round(n2))] * np.outer(e, e)


def write_spring_model(d, model):
    """Write POSCAR, SPOSCAR, FORCE_CONSTANTS, KPATH3D, KPATH2D, SURFACE for a spring model."""
    a, n = A_SC, SPRING_MODELS[model]["n"]
    bonds = set(neighbours(model))

    def cell(name, scale, positions, element_line):
        lines = ["simple cubic spring model", "1.0"]
        lines += [" ".join(f"{x:.10f}" for x in row) for row in scale * a * np.eye(3)]
        lines += (["C"] if element_line else []) + [str(len(positions)), "Direct"]
        lines += [" ".join(f"{x:.10f}" for x in p) for p in positions]
        (d / name).write_text("\n".join(lines) + "\n")

    sites = [np.array(c) / n for c in itertools.product(range(n), repeat=3)]
    cell("POSCAR", 1, [np.zeros(3)], True)
    cell("SPOSCAR", n, sites, False)
    ns = len(sites)
    fc = np.zeros((ns, ns, 3, 3))
    for i, j in itertools.product(range(ns), repeat=2):
        if i != j:
            r = sites[j] - sites[i]
            r = np.rint((r - np.rint(r)) * n).astype(int)
            if tuple(r) in bonds:
                fc[i, j] = spring(r, model)
    for i in range(ns):
        fc[i, i] = -fc[i].sum(axis=0)
    out = [f"{ns} {ns}"]
    for i, j in itertools.product(range(ns), repeat=2):
        out.append(f"{i + 1} {j + 1}")
        out += [" ".join(f"{x:.15f}" for x in row) for row in fc[i, j]]
    (d / "FORCE_CONSTANTS").write_text("\n".join(out) + "\n")
    (d / "KPATH3D").write_text("k-path\n51\nG 0 0 0\nX 0.5 0 0\nX 0.5 0 0\nM 0.5 0.5 0\n")
    (d / "KPATH2D").write_text("k-path\n51\nG 0 0\nX 0.5 0\nX 0.5 0\nM 0.5 0.5\n")
    (d / "SURFACE").write_text("1 0 0\n0 1 0\n0 0 1\n")


def run(exe, name, workdir):
    """Run scenario `name` with executable `exe` in the new directory `workdir`; return it."""
    fixture, stdin, extra, _ = SCENARIOS[name]
    workdir = Path(workdir)
    workdir.mkdir(parents=True)
    if fixture in SPRING_MODELS:
        write_spring_model(workdir, fixture)
    else:
        for f in (FIXTURES / fixture).iterdir():
            if f.name != "SOURCE.md":
                shutil.copy(f, workdir / f.name)
    for fname, text in extra.items():
        (workdir / fname).write_text(text)
    proc = subprocess.run([str(exe)], input=stdin, cwd=workdir, capture_output=True,
                          text=True, timeout=600)
    (workdir / "stdout.txt").write_text(proc.stdout + proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"{name}: exit {proc.returncode}\n{(proc.stdout + proc.stderr)[-800:]}")
    return workdir


def load(path):
    """Numeric columns of a TPHONON data file (blank-line separated blocks are concatenated)."""
    return np.loadtxt(path, ndmin=2)
