# Example: monolayer graphene

Complete calculations on monolayer graphene: the bulk phonon bands and density of states, and the
phonons of ribbons together with the states on their edges, for the two ways of cutting the edge
(zigzag and bearded). Every number and figure on this page is produced by the scripts in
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
examples/graphene/run.sh /tmp/graphene                       # runs parts 1 and 2 (about 5 minutes)
python3 examples/graphene/plot.py /tmp/graphene /tmp/graphene/figures
```

## 1. Phonon bands and density of states

Mode 3 computes the bands along `KPATH3D` and the density of states on a k mesh in one run. The
mesh, the Lorentzian width (THz) and the number of frequency points go in `dos.in`. The mesh has to
be fine enough that neighbouring k points differ by less than the width in frequency; otherwise the
individual k points show up as ripples:

```text title="dos.in"
240 240 1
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

## 2. Ribbons and their edge states

`SURFACE` turns the crystal so that the edge runs along a2, the stacking direction is a1, and c
(vacuum) completes the frame. Along this direction the K points of the bulk project onto the edge
at one third of its reciprocal vector, marked K̄ below. `KPATH2D` runs along the edge, Γ̄–M̄–Γ̄;
the example uses 201 points per segment:

```text title="SURFACE"
0 1 0
0 0 1
1 0 0
```

### How the edge is cut

TPHONON builds ribbons and semi-infinite sheets from whole unit cells, exactly as `POSCAR` writes
them, so the choice of which atoms share a cell decides how the edge is terminated. Choosing the
left or the right end (option 1 or 2 at the prompt) does not change it: graphene's inversion
symmetry maps one end onto the other, and both give identical spectra.

- With atom B at (2/3, 1/3), as in the fixture's `POSCAR`, every edge atom keeps one bond: a
  **bearded** (Klein) edge, on both ends.
- With the same atom written one cell over, at (−1/3, 1/3), every edge atom keeps two bonds: a
  **zigzag** edge, on both ends. The bulk does not change; the bulk bands agree to 1e-10 THz.

```text title="POSCAR for the zigzag edge (last line changed)"
graphene
1.0
        2.4595999718         0.0000000000         0.0000000000
       -1.2297999859         2.1300760587         0.0000000000
        0.0000000000         0.0000000000        12.0000000000
    C
    2
Direct
     0.000000000         0.000000000         0.500000000
    -0.333329976         0.333330005         0.500000000
```

The force constants reach 3 unit layers along a1 for the zigzag cut and 4 for the bearded cut;
TPHONON finds this itself and prints it ("Couplings reach 3 unit layer(s)").

**Ribbon (mode 9).** The slab bands of a ribbon 20 unit layers wide:

```bash
printf '9\n1\n20\n' | TPHONON      # left end, 20 unit layers -> surfband.dat (120 bands)
```

**Semi-infinite edge (mode 8).** The surface Green's function gives the spectral density of the
outermost unit layer of a semi-infinite sheet. The broadening η, the convergence threshold and the
frequency grid go in `surf.in`. η is in VASP frequency units (2e-3 ≈ 0.03 THz); keep it comparable
to the spacing of the frequency grid (here 0.06 THz), or sharp edge states appear as dotted lines:

```text title="surf.in"
2e-3 1e-12
801 0.1 50
```

```bash
printf '8\n1\n' | TPHONON          # left end -> surf.dat
```

### Zigzag edge

![Phonon bands of a zigzag graphene ribbon and spectral density of the zigzag edge](../assets/graphene/graphene_zigzag_edge.png)

On the right, the bulk continuum appears in orange; black areas have almost no states on the
edge, and bright lines are states localized at the edge. The zigzag edge puts its edge states
inside the gaps of the projected bulk spectrum: near 16.5 THz in the gap between K̄ and M̄ around
14–18 THz, near 30.5 THz in the gap around M̄ at 26–33 THz, and near 37–40 THz in the gaps between
Γ̄ and K̄. The ribbon on the left shows them as flat bands inside the gaps.

### Bearded edge

![Phonon bands of a bearded graphene ribbon and spectral density of the bearded edge](../assets/graphene/graphene_bearded_edge.png)

The bearded edge puts its edge states on the other side of K̄. One leaves K̄ near 37 THz and runs
towards Γ̄ at about 32 THz, outside the gap; another runs from Γ̄ to K̄ near 16–17 THz. The gaps
between K̄ and M̄ stay empty. The two cuts are complementary, like the electronic edge states of
zigzag and bearded graphene edges.

To draw the same data with gnuplot instead, run the `plotband.gnu`, `plotsurfband.gnu` and
`plotsurf.gnu` scripts that TPHONON writes beside each output.
