# 2026-12-06 Surface calculations: principal layers spanning the force-constant range

- Type: fix
- Found by: the graphite slab rerun of 2026-12-06 (imaginary modes down to −3.4 THz at Γ̄; see
  the note at the end of `changes/2026-12-06_slab-out-of-bounds.md`)
- Baseline: v4.0.1 (89ee1be) plus documentation commit 45b9682
- Status: complete (commit 493c7c4; fixtures 904b36b)

## Goal

`Surface_DynamicalMatrix_at_Q` keeps only the image vectors with z' = 0 (H00) and z' = ±1 (H01) in
the surface basis and drops the rest without warning (known limitation 3). When the force constants
reach further along the stacking direction, as for graphene and graphite stacked along an in-plane
a1 from a 5×5×1 supercell (|z'| up to 2), the slab (mode 9) and the surface Green's function
(modes 8, 12, 13) lose couplings and the acoustic sum rule: bulk D(Γ) restricted to |z'| ≤ 1 has
acoustic modes at −3.6 THz for graphite.

Fix: compute N = max |z'| over all image vectors and build

- unit-layer blocks hm(m), m = 0..N (couplings m unit layers into the bulk; the opposite
  direction is their Hermitian conjugate);
- the slab of `nlayer` unit layers with every coupling up to N layers apart (`nlayer` keeps its
  meaning, so slab size and output layout do not change);
- for the Green's function, principal layers of N unit layers (H00 and H01 of size 3·np·N). The
  surface DOS remains the local DOS of the outermost unit layer and the bulk DOS remains per unit
  layer, so the printed quantities keep their meaning.

`Green1985`'s local matrices move from the stack to the heap, because they grow by N² in memory.
The program prints N for the surface modes.

## Acceptance declared before running (2026-12-06)

1. **Reproducers** (committed before the fix, must fail on the baseline and pass with it), on a new
   simple-cubic spring model with springs to the first (|d|² = 1), second (|d|² = 2) and axial
   second-shell (|d|² = 4, e.g. (2,0,0)) neighbours, force constants from a 5×5×5 supercell, so
   that N = 2 along a3:
   - `test_sc2_slab`: mode 9 (6 layers) against the Python open slab, λ = ω|ω| metric, atol
     2e-6 THz²;
   - `test_sc2_bulk_dos`: mode 8 bulk DOS (column 4, ln ρ_bulk) against the bulk Green's function
     integrated over k_z in Python (20000 points), η = 0.01 (VASP units), ω ≥ 2 THz,
     atol 1e-5.
2. **N = 1 unchanged.** Every scenario of the simple-cubic model of the suite (3×3×3, N = 1) and
   every non-surface scenario gives byte-identical output data files with the baseline executable
   (`freeze.py`); only stdout gains the line reporting N.
3. **Full suite** passes after the graphene surface fixtures (`graphene_m8`, `graphene_m9`,
   `graphene_m12`; N = 2 for the (100) edge) are regenerated in a commit of their own; their
   changes are reported, without a bound.
4. **Reported** (no bound): minimum slab frequency at Γ̄ before and after for monolayer graphene
   ((100) edge, 10 layers) and for the graphite slab of `DFPT/551/xphonon`.

## Results

Machine: Apple M1; Homebrew GCC 15.2.0 gfortran; `-O2`; Accelerate. Baseline executable: `v4.0.1`
built from `git archive`.

1. **Reproducers: met.** On the baseline (commit 5610483, `src/` of v4.0.1): `test_sc2_slab`
   max |Δλ| = 28.1 THz², `test_sc2_bulk_dos` max |Δ ln ρ_bulk| = 2.74, both FAIL. With the fix
   (493c7c4): 2.7e-7 THz² and 5.0e-7 (105 points), both PASS.
2. **N = 1 unchanged: met.** Over the 23 scenarios, all 20 output files of the N = 1 scenarios
   (`sc_m1`, `sc_m2`, `sc_m8`, `sc_m9`) and of every non-surface graphene scenario are
   byte-identical to the baseline. Changed, as expected: `graphene_m8`, `graphene_m9`,
   `graphene_m12`, `graphene_m13` (N = 4) and `sc2_m8`, `sc2_m9` (N = 2).
3. **Full suite: met** after the fixture regeneration (904b36b): 12 passed, 0 failed, 0 skipped.
   Fixture changes: `graphene_m9/surfband.dat` max 4.42 THz (median 0.24); `graphene_m8/surf.dat`
   max 9.6 / 9.9 / 220 in ln ρ_surf / ln ρ_bulk / ρ_surf − ρ_bulk (median ln ρ_surf change 0.099);
   `graphene_m12/surfe.dat` max 7.1 / 2.3 / 166 (median 0.057).
4. **Reported.** Couplings reach N = 4 unit layers for monolayer graphene and for graphite stacked
   along a1 from a 5×5×1 supercell: an independent count of the image vectors gives offsets along
   a1 from −4 to 4, the outer ones being equidistant images on the boundary of the hexagonal
   supercell. Minimum slab frequency (10 layers):

   | Slab | Γ̄, v4.0.1 → fix | Anywhere, fix | Change, max / median |
   | --- | --- | --- | --- |
   | monolayer graphene, (100) edge | −2.59 → +0.19 THz | +0.19 THz | 4.42 / 0.24 THz |
   | graphite `DFPT/551/xphonon` | −3.40 → +0.47 THz | +0.47 THz | 5.48 / 0.14 THz |

   The small positive values at Γ̄ are expected for a slab cut from bulk force constants without
   surface relaxation: the missing bonds stiffen the uniform translation of the surface layers.

Not done: moving `Green1985`'s matrices to the heap. With `-O2`, gfortran already allocates
runtime-sized local arrays on the heap (a 128 MB automatic array runs under the 8 MB stack limit;
it crashes only with `-fstack-arrays`, which `-Ofast` implies), so no change is needed. Do not
build with `-Ofast` for large cells.

## Affected downstream

Every surface result (modes 8, 9, 12, 13) of a system whose force constants reach beyond one unit
layer along the stacking direction changes. For N = 1 nothing changes.

**Note, 2026-12-06 (follow-up):** the graphite slab of `DFPT/551/xphonon` (and its two copies) was
rerun with `v4.1.0` built from `git archive`; `surfband.dat` in the three directories listed in
`changes/2026-12-06_slab-out-of-bounds.md` is now the `v4.1.0` result (the `v3.2.0` file stays
beside it), minimum frequency +0.47 THz. The June 2026 mode 8 `surf.dat` in `DFPT/551/xphonon/100`
and `slab/fig/surfacestates/bulk` (byte-identical; `v3.2.0` with the left surface reproduces it
exactly) was recomputed with `v4.1.0` but not installed: ln ρ_surf changes by up to 10.1 (median
0.064), ln ρ_bulk by up to 11.3 (median 0.095); the acoustic edge now reaches 0 at Γ̄. The mode 12
`surfe.dat` in `DFPT/551/xphonon` is also from the old code.

**Note, 2026-12-06 (later, at the user's request):** the `v4.1.0` mode 8 `surf.dat` is now installed
in `DFPT/551/xphonon/100` and `slab/fig/surfacestates/bulk`; the June file is kept beside it as
`surf_v3.2.0_truncated.dat`, and each directory's `surfband_rerun_2026-12-06.txt` describes the run.
The mode 12 `surfe.dat` in `DFPT/551/xphonon` remains old-code output (see the next note).

**Note, 2026-12-06 (later, at the user's request):** the mode 12 `surfe.dat` in `DFPT/551/xphonon`
(left surface, 42.558977 THz from its `xpt.dat`, 101 × 101 k grid; `v3.2.0` reproduces the old file
byte for byte) was replaced by the `v4.1.0` result; the old file is kept as
`surfe_v3.2.0_truncated.dat`. ln ρ_surf changes by up to 3.1 (median 0.075), ln ρ_bulk by up to 2.5
(median 0.11); its range widens from 1.65–2.79 to −0.8–3.3, so the `cbrange [1:4]` of that
directory's `plotsurfe.gnu` clips the new map.

