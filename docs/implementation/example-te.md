# Example: tellurium

Trigonal tellurium is a chiral crystal: helical chains of Te atoms run along c, and the space group
P3₂21 (No. 154) has a threefold screw axis but no mirror and no inversion. Its phonons carry Weyl
points at K and H. This page computes the bulk bands, the chirality of the Weyl points from
Wilson loops, and the (0001) surface spectrum along a closed loop and at one frequency. The
scripts are in
[`examples/te/`](https://github.com/jxli15s/TPHONON/tree/main/examples/te).

!!! note "Inputs are not distributed"
    The Te force constants are not part of the repository, so the figures on this page are stored
    images rather than rebuilt with the site. To redo them with your own phonopy files, give
    `run.sh` the directory that holds them (all runs take about 2 minutes):

    ```bash
    make
    examples/te/run.sh /path/to/te build/example-te
    python3 examples/te/plot.py build/example-te docs/assets/te
    ```

## Inputs

| File | Content |
|---|---|
| `POSCAR` | 3 atoms; a = 4.509 Å, c = 5.960 Å, a1 and a2 at 120°; Te on 3a with x = 0.2695 |
| `SPOSCAR` | 4×4×4 supercell (192 atoms), as phonopy writes it |
| `FORCE_CONSTANTS` | full format, first line `192 192` |

`run.sh` writes every other input file itself (k paths, `xpt.dat`, `SURFACE`, `surf.in`,
`surfe.in`).

## 1. Bulk phonon bands

Mode 1 computes the bands along Γ–M–K–Γ–A–L–H–A (101 points per segment, `KPATH3D`):

```bash
printf '1\n' | TPHONON      # writes bands.dat and plotband.gnu
```

![Phonon bands of tellurium with the Weyl points at K and H](../assets/te/te_bands.png)

The nine branches reach 4.28 THz. At K and at H, pairs of branches meet in twofold
degeneracies: at 1.191, 2.371 and 3.570 THz at K, and at 1.483, 2.462 and 3.800 THz at H. Without
inversion symmetry these are Weyl points. The markers show their chirality, computed in the next
section. Γ and A have twofold degeneracies as well (2.431 and 3.868 THz at Γ; 1.451, 2.499 and
3.970 THz at A). They are left out: a third band lies close to each, and the two-band Wilson loop
of mode 15 does not resolve them.

## 2. Chirality from Wilson loops

Mode 15 puts a small sphere around a point and follows the Wannier charge centre of the lower band
from the north pole (θ = 0) to the south pole (θ = π). Its net winding is the Chern number on the
sphere, which is the chirality of the Weyl point inside. The points go in `xpt.dat`, one per line:
0, the frequency, q in reciprocal-lattice units, the lower band and its frequency, the upper band
and its frequency, 0.

```text title="xpt.dat (the two points shown below)"
0.0 2.371 0.333333333 0.333333333 0.0 5 2.371 6 2.371 0.0
0.0 3.800 0.333333333 0.333333333 0.5 8 3.800 9 3.800 0.0
```

```bash
printf '15\n1\n0.005\n80 41\n' | TPHONON   # point 1, radius 0.005 1/Å, 80 k per loop, 41 loops -> wc.dat
```

![Wannier charge centres on spheres around the Weyl points at K (2.371 THz) and H (3.800 THz)](../assets/te/te_wilson.png)

At K, 2.371 THz, the centre of band 5 winds once downwards: chirality −1. At H, 3.800 THz, the
centre of band 8 winds once upwards: chirality +1. All six points give

| Point | Frequency (THz) | Bands | Chirality |
|---|---|---|---|
| K | 1.191 | 1/2 | +1 |
| K | 2.371 | 5/6 | −1 |
| K | 3.570 | 7/8 | −1 |
| H | 1.483 | 1/2 | +1 |
| H | 2.462 | 5/6 | −1 |
| H | 3.800 | 8/9 | +1 |

The same windings come out with radii of 0.002 and 0.02 1/Å. K′ and H′ carry the same chirality
as K and H, because time reversal maps one onto the other.

## 3. (0001) surface along a closed loop

Mode 8 accepts any path in `KPATH2D`, including a closed one. A closed loop around Γ̄ in the
surface Brillouin zone, together with k<sub>z</sub>, spans a cylinder in the bulk zone, and the
surface modes that cross a bulk gap along the loop reflect the chirality of the Weyl points that
the loop encloses. `run.sh` writes such a loop and computes the left end:

```text title="SURFACE"
1 0 0
0 1 0
0 0 1
```

```text title="surf.in"
5e-4 1e-12
401 3.4 4.2
```

```bash
printf '8\n1\n' | TPHONON        # left end -> surf.dat
```

Mode 1 on the same loop at a set of k<sub>z</sub> values gives the bulk bands projected onto it
(dashed lines below).

![The (0001) surface spectral density of tellurium along a closed loop](../assets/te/te_0001_loop.png)

## 4. Surface states at one frequency

Mode 12 maps the spectral density of the outermost layer at one frequency over the surface zone:

```text title="surfe.in"
5e-4 1e-12
401 401
```

```bash
printf '12\n1\n3.95\n' | TPHONON   # left end, frequency in THz -> surfe.dat
```

![Spectral density of the (0001) surface of tellurium at one frequency](../assets/te/te_0001_3.95THz.png)

Bright lines are states localized at the surface; the broad areas are the bulk continuum. The
threefold axis of tellurium is a screw axis, which a flat (0001) surface does not keep, so the map
is not threefold symmetric.
