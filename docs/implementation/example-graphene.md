# Example: monolayer graphene

Complete calculations on monolayer graphene: the bulk phonon bands and density of states, and the
phonons of ribbons together with the states on their edges, for a zigzag and an armchair edge. Every number and figure on this page
is produced by the scripts in
[`examples/graphene/`](https://github.com/jxli15s/TPHONON/tree/main/examples/graphene) each time
the site is built.

## Inputs

The force constants come from a phonopy calculation of graphene (2 atoms per cell,
a = 2.46 Å, 12 Å of vacuum) in a 5×5×1 supercell. The files are in
[`tests/fixtures/graphene/`](https://github.com/jxli15s/TPHONON/tree/main/tests/fixtures/graphene):

| File | Content |
|---|---|
| `POSCAR` | primitive cell, with the element line |
| `SPOSCAR` | 5×5×1 supercell (50 atoms), as phonopy writes it |
| `FORCE_CONSTANTS` | full format, first line `50 50` |
| `KPATH3D` | Γ–K–M–Γ, 301 points per segment |
| `KPATH2D`, `SURFACE` | path and orientation for the edge, used in part 2 |

To reproduce everything on this page:

```bash
make
examples/graphene/run.sh /tmp/graphene                       # runs parts 1-3 (a few minutes)
python3 examples/graphene/plot.py /tmp/graphene /tmp/graphene/figures
```

## 1. Phonon bands and density of states

Mode 3 computes the bands along `KPATH3D` and the density of states on a k mesh in one run. The
mesh, the Lorentzian width (THz) and the number of frequency points go in `dos.in`:

```text title="dos.in"
48 48 1
0.25
1201
```

```bash
printf '3\n' | TPHONON      # writes bands.dat, dos.dat and gnuplot scripts
```

![Phonon bands and DOS of monolayer graphene](../assets/graphene/graphene_bands_dos.png)

The six branches are the three acoustic branches, which start at zero frequency at Γ, and the three
optical branches, at 26.1 THz and twice 39.6 THz at Γ. The highest frequency is 49.0 THz. At K the
fourth and fifth branches meet at 37.05 THz: a Dirac point. (The path passes K at
(0.33333, 0.33333), which leaves them 0.04 THz apart.) A loop around this point carries a Berry
phase of π; mode 17 computes it, and the test suite checks it. The DOS is per primitive cell, so
it integrates to the six modes of the cell.

## 2. A ribbon and its edge states

`SURFACE` turns the crystal so that the edge runs along a2, the stacking direction is a1, and c
(vacuum) completes the frame. This is a zigzag edge: the K points of the bulk project onto the edge
at one third of its reciprocal vector, marked K̄ below. `KPATH2D` runs along the edge, Γ̄–M̄–Γ̄,
with 101 points per segment:

```text title="SURFACE"
0 1 0
0 0 1
1 0 0
```

The force constants of this cell reach four unit layers along a1; TPHONON finds this itself and
prints it ("Couplings reach 4 unit layer(s)").

**Ribbon (mode 9).** The slab bands of a ribbon 20 unit layers wide, with the left edge as
reference:

```bash
printf '9\n1\n20\n' | TPHONON      # left edge, 20 unit layers -> surfband.dat (120 bands)
```

**Semi-infinite edge (mode 8).** The surface Green's function gives the spectral density of the
outermost unit layer of a semi-infinite sheet. The broadening η, the convergence threshold and the
frequency grid go in `surf.in`:

```text title="surf.in"
1e-4 1e-12
401 0.1 50
```

```bash
printf '8\n1\n' | TPHONON          # left edge -> surf.dat
```

![Phonon bands of a graphene ribbon and spectral density of the edge](../assets/graphene/graphene_slab_edge.png)

On the right, the bulk continuum appears in orange; black areas have almost no states on the
edge. The bright lines are states localized at the edge. One leaves the projected Dirac points K̄
near 37 THz and runs towards Γ̄ at about 32 THz. Another runs across the zone near 16–17 THz. The
ribbon on the left shows the same states as bands inside the gaps of the bulk continuum, with
finite-size splittings.

## 3. The other direction: an armchair edge

The two ends of the zigzag ribbon are equivalent: graphene's inversion symmetry maps one onto the
other, and TPHONON gives identical spectra for the left and the right edge (option 1 or 2 at the
prompt). To find edge states in other gaps, turn the edge instead. Along a1 − a2 the edge is
armchair; with a2 as the stacking vector, `SURFACE` stays unimodular (|det U| = 1), as TPHONON
requires:

```text title="SURFACE"
1 -1 0
0 0 1
0 1 0
```

`KPATH2D` runs Γ̄–X̄–Γ̄ with 101 points per segment. Both bulk K points project onto Γ̄ for this
edge. Because the stacking vector is oblique to the edge, each unit layer is thinner, and the force
constants reach 6 unit layers. The commands are those of part 2, with 301 frequencies in `surf.in`:

```bash
printf '9\n1\n20\n' | TPHONON      # armchair ribbon, 20 unit layers -> surfband.dat
printf '8\n1\n' | TPHONON          # semi-infinite armchair edge -> surf.dat
```

![Phonon bands of an armchair graphene ribbon and spectral density of the armchair edge](../assets/graphene/graphene_armchair.png)

The armchair edge opens a narrow gap in the projected bulk spectrum, the black arc between about
37.5 and 41 THz around X̄, and an edge state runs inside it near 40 THz. A second bright edge band
follows below it near 35–36 THz, and a flat edge band crosses the whole zone near 16 THz.

To draw the same data with gnuplot instead, run the `plotband.gnu`, `plotsurfband.gnu` and
`plotsurf.gnu` scripts that TPHONON writes beside each output.
