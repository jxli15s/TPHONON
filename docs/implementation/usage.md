# Using TPHONON

How to prepare inputs, what each calculation mode does and writes, the conventions the code uses,
and its known limitations.

## Input files

| File | Used by | Format |
|---|---|---|
| `POSCAR` | all | VASP5 primitive cell: comment, scale, 3 lattice vectors, **element line**, counts line, `Direct` coordinates. The element line must carry no comment. |
| `SPOSCAR` | all | phonopy supercell. The counts line follows the lattice vectors directly, with **no element line** (phonopy writes it this way). Atom order must match `FORCE_CONSTANTS`. |
| `FORCE_CONSTANTS` | all | phonopy full format, eV/Å². The first integer on line 1 must be the number of supercell atoms ns (e.g. `100 100`), followed by ns×ns blocks of one index line and a 3×3 matrix. The compact format (`np ns` on line 1) is misread: write the full one with `FULL_FORCE_CONSTANTS = .TRUE.`. |
| `MASS` | optional | Line 1 element names (skipped), line 2 masses (amu) in POSCAR order. Without it the built-in table in `src/chemical.f90` is used. |
| `KPATH3D` | modes 1, 3, 4 | Line 1 comment, line 2 points per segment, then two lines `label k1 k2 k3` per segment (reduced coordinates of the primitive reciprocal lattice). Blank lines are allowed. |
| `KPATH2D` | modes 8, 9 | As above with `label k1 k2` (reduced coordinates of the surface reciprocal lattice). |
| `dos.in` | modes 2, 3 | `n1 n2 n3` (k mesh) / `eta` (Lorentzian width, THz) / `NEDOS`. The energy window is chosen automatically. |
| `SURFACE` | modes 8–13 | 3 integer rows, each a new lattice vector in units of a1 a2 a3. Rows 1–2 span the surface, row 3 is the stacking direction (WannierTools convention). \|det U\| must be 1. |
| `surf.in` | mode 8 | `eta tol` / `NEDOS emin emax` (emin, emax in THz). `tol` is the convergence threshold of the Green's-function iteration. |
| `surfe.in` | modes 12, 13 | `eta tol` / `nq1 nq2` (surface k mesh). |
| `xpt.dat` | modes 5–7, 10–17 | Written by mode 4, or by hand. One point per line: `x  ω  q1 q2 q3  iband  ω_i  iband+1  ω_{i+1}  gap`. Columns 3–5 (q, reduced) and 6 (iband) are read; modes 12 and 13 also read column 2 (frequency). Points are chosen by number, starting at 1. Without the file, every mode except 13 asks for q and iband instead. |
| `qpt.dat` | modes 6, 7, 11, 16 | One Cartesian offset Qi per line (1/Å, no 2π), chosen by number starting at 0. |

## Calculation modes

| mode | What it computes | Extra input | Main output |
|---|---|---|---|
| 1 | bulk bands | `KPATH3D` | `bands.dat`, `plotband.gnu` |
| 2 | bulk DOS (Lorentzian) | `dos.in` | `dos.dat`, `plotdos.gnu` |
| 3 | bands + DOS | `KPATH3D`, `dos.in` | the above and `plotbanddos.gnu` |
| 4 | points on the path where two adjacent bands are closer than tol | `KPATH3D`; tol (THz) at the prompt | `xpt.dat`, `plotxpt.gnu` |
| 5 | local bands around a crossing: xy/yz/zx planes (31×31), three lines (1001 points), a 3D grid (20³); window ±r/2 | `xpt.dat`; radius r | `Ref{xy,yz,zx}.dat`, `band{xy,yz,zx}.dat`, `plotbandplane.gnu`, `plotcontour.gnu`, `bandline.dat`, `plotbandline.gnu`, `band1.dat`, `band2.dat`, `gap.dat` |
| 6 | as 5, centred at crossing + Qi (planes 41×41, lines 100 points, no 3D grid) | `xpt.dat`, `qpt.dat`; r | as 5 without the 3D files |
| 7 | 1D bands from Q0−Qi to Q0+2Qi (201 points), bands iband and iband+1 only | `xpt.dat`, `qpt.dat` | `bandij.dat`, `plotbandij.gnu` |
| 8 | surface and bulk DOS along a surface path (Lopez Sancho surface Green's function, principal layers; see Conventions) | `SURFACE`, `KPATH2D`, `surf.in`; left/right surface | `surf.dat` (x, ω, ln ρ_surf, ln ρ_bulk, ρ_surf−ρ_bulk), `plotsurf.gnu`, `lmode.dat`, `plotpath.gnu` |
| 9 | slab bands of `nlayer` unit layers (see Known limitations for versions before v4.1.0) | `SURFACE`, `KPATH2D`; left/right surface; number of unit layers | `surfband.dat`, `plotsurfband.gnu` |
| 10 | projection of a crossing onto the surface BZ | `SURFACE`, `xpt.dat` | screen, `wp.dat` |
| 11 | projections of a crossing and of crossing + Qi | `SURFACE`, `xpt.dat`, `qpt.dat` | `wp.dat` |
| 12 | iso-frequency surface DOS over the whole surface BZ | `xpt.dat` (frequency from column 2) or a frequency at the prompt; `SURFACE`, `surfe.in`; left/right surface | `surfe.dat`, `plotsurfe.gnu` (overlays `wp.dat` when present) |
| 13 | as 12, window centred on the projected crossing, BZ scale at the prompt | `xpt.dat` (required), `SURFACE`, `surfe.in` | as 12 |
| 14 | Berry curvature of bands iband and iband+1 on the xy/yz/zx planes | `xpt.dat`; r; qmesh at the prompt | `berry{xy,yz,zx}.dat`, `plotberry{xy,yz,zx}.gnu` |
| 15 | Wilson loop on a sphere: Wannier charge centres versus θ; their winding is the Weyl chirality (Chern number) | `xpt.dat`; r; Nk, Nsample | `wc.dat` (θ/π, WCC(iband), WCC(iband+1)), `plotwc.gnu` |
| 16 | as 15, centred at crossing + Qi | also `qpt.dat` | as 15 |
| 17 | Wilson loop on a cylinder: a circle of radius r in the xy plane, swept in k3 from 0 to 1 (nodal lines or Weyl points along kz) | `xpt.dat`; r; Nk, Nsample | as 15, first column k3 |
| 18 | menu entry "Search a nodal line": **not implemented** | | |
| 19 | menu entry "surface DOS along frequency": **not implemented** (prints "This is a test") | | |

Prompts come in this order: the mode number; for modes 8, 9, 12 and 13 the surface (1 left,
2 right); then the mode's own prompts (point number in `xpt.dat`, radius, meshes, layers).

### A typical Weyl-phonon workflow

1. Mode 1 for the bulk bands.
2. Mode 4 to write `xpt.dat`. It only scans the path for small gaps; choose tol with the k-point
   density in mind.
3. Confirm each candidate: local dispersion with mode 5, chirality from the WCC winding with
   mode 15 (mode 17 for a nodal line), Berry curvature with mode 14.
4. Mode 10 to project the crossings onto the surface BZ (`wp.dat`).
5. Surface states: mode 8 along a path, modes 12 and 13 for the arcs on an iso-frequency surface.

## Conventions

- k points are reduced coordinates. Reciprocal vectors carry no 2π (`reciprocal_scale = 1`), so
  Cartesian k (the radius r, `qpt.dat`) is in 1/Å without 2π.
- The dynamical-matrix phase uses integer lattice vectors only, not the positions inside the cell,
  so D(q+G) = D(q). This does not affect Wilson loops on small spheres and circles or Weyl charges,
  but local Berry-curvature values differ from the atomic-position convention.
- Frequency = sign(λ)·√|λ| × 15.633302 THz for eigenvalues λ in eV/Å²/amu; imaginary frequencies are
  printed as negative numbers. The unit is fixed to THz.
- Equidistant periodic images at the supercell boundary are averaged with their multiplicity, as in
  phonopy.
- D(q) is checked for Hermiticity (tolerance 1e-2) and then symmetrized.
- Surface modes (8, 9, 12, 13): N is the largest |z'| among the image vectors in the surface basis,
  i.e. how many unit layers the force constants reach along the stacking direction; it is printed
  at run time. The slab couples each unit layer to the next N. The surface Green's function uses
  principal layers of N unit layers (matrices of size 3·np·N, so the cost grows as N³); the
  surface DOS is the local DOS of the outermost unit layer and the bulk DOS is per unit layer.
- Surface DOS uses z = sign(ω)(ω/15.633 + iη)², multiplies by 2ω/15.633 (the ω²→ω Jacobian) and
  writes logarithms.
- Wilson-loop signs follow the k·σ model (the code negates the WCC).

## Known limitations

1. **Mode 9 before v4.0.0 is wrong.** Up to `v3.2.0` the slab matrix was written out of bounds,
   which coupled the first and last layers; slab bands computed with those versions are wrong
   whenever H01 is not diagonal (on monolayer graphene by up to 15 THz). Fixed in v4.0.0; see
   `changes/2026-12-06_slab-out-of-bounds.md`. Mode 8 and modes 12/13 use the surface Green's
   function and were not affected by this.
   **Surface results before v4.1.0 drop long-range couplings.** Up to v4.0.1 modes 8, 9, 12 and 13
   kept only the couplings to the neighbouring unit layer and dropped the rest silently. Results
   are affected whenever the force constants reach further along the stacking direction (graphene
   and graphite stacked along a1 from a 5×5×1 supercell reach 4 layers; their slabs showed
   imaginary modes of −2.6 and −3.4 THz). Fixed in v4.1.0; see
   `changes/2026-12-06_principal-layers.md`.
   **Large eigenproblems before v4.1.2 overflow LAPACK's workspace.** Up to v4.1.1 every
   diagonalization of more than 151 bands (slabs thicker than about 25 graphene unit layers, bulk
   cells of more than 50 atoms) wrote past its workspace and usually crashed; the Wilson-loop modes
   15–17 overflowed on every run. Fixed in v4.1.2; see `changes/2026-12-06_lapack-workspace.md`.
2. The compact `FORCE_CONSTANTS` format is misread (see Input files).
3. The \|det U\| check on `SURFACE` is commented out, so a non-unimodular U gives wrong lattice
   vectors in the surface basis.
4. η has inconsistent units: THz in `dos.in`, VASP frequency units in `surf.in` and `surfe.in`
   (1 unit = 15.633 THz).
5. An eigenvalue exactly zero prints a NaN frequency (the `|e|/e` factor).
6. Mode 4 is a threshold scan along the path; confirm its points with mode 5 or 15.
7. Modes 18 and 19 are not implemented.
8. `surf.dat` and `surfe.dat` print each column as `f12.6`: a value of 1000 or more in magnitude
   with a minus sign (seen in column 5, ρ_surf − ρ_bulk, at sharp peaks) fills the field and runs
   into the previous column, so whitespace-separated readers (gnuplot included) misread that row.
   Read those files as fixed-width 12-character columns.
