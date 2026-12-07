# Changelog

Versions are annotated Git tags `vMAJOR.MINOR.PATCH`. Each entry points to the change records in
`changes/` that hold the evidence.

## Unreleased

### Added

- A tellurium example (`examples/te/`, docs page "Example: tellurium"): bulk bands, Weyl-point
  chirality from Wilson loops, and the (0001) surface spectrum along a closed loop around Γ̄ and at
  one frequency. The Te force constants are not
  distributed, so its figures are stored in `docs/assets/te/` instead of being rebuilt by
  `make docs`.

### Changed

- The graphene example shows both terminations of the same edge direction: zigzag (atom B written
  one cell over) and bearded (the fixture's `POSCAR`), whose edge states lie in complementary parts
  of the edge Brillouin zone. The edge previously described as zigzag was the bearded one. The
  usage page no longer has a "Known limitations" section, and the WannierTools entry is removed
  from the references.

## v4.1.2 — 2026-12-06

PATCH. Verified: `make test` 13 passed, 0 failed, 0 skipped (Apple M1, gfortran 15.2.0,
Accelerate); also with OpenBLAS. Outputs of all earlier scenarios byte-identical to `v4.1.1`.

### Fixed

- The eigensolver wrappers passed LAPACK a larger workspace than they had allocated: every
  diagonalization of more than 151 bands crashed or corrupted memory (thick slabs, cells of more
  than 50 atoms), and the Wilson-loop modes 15–17 overflowed on every run (crashing about one run in
  three with OpenBLAS). Affected: every version up to `v4.1.1`. See
  `changes/2026-12-06_lapack-workspace.md`.

### Added

- Documentation website, https://jxli15s.github.io/TPHONON/, built by `make docs` and deployed by
  `.github/workflows/docs.yml`.
- `examples/graphene/` now runs the phonon bands and DOS (mode 3), a 20-layer ribbon (mode 9) and
  the edge spectral density (mode 8), and `plot.py` draws their figures.

## v4.1.1 — 2026-12-06

First public release. PATCH: no change to the computation (the executable differs from `v4.1.0`
only in the version printed by the startup banner). Verified: `make test` 12 passed, 0 failed,
0 skipped (Apple M1, gfortran 15.2.0, Accelerate).

### Changed

- Released under the MIT license (`LICENSE`).
- The author line of every source header reads "Jiangxu Li & Qing Xie".

## v4.1.0 — 2026-12-06

MINOR: surface results change for every system whose force constants reach beyond one unit layer
along the stacking direction. Verified: `make test` 12 passed, 0 failed, 0 skipped (Apple M1,
gfortran 15.2.0, Accelerate); outputs for N = 1 and of all non-surface modes byte-identical to
`v4.0.1`.

### Fixed

- Surface calculations (modes 8, 9, 12, 13) dropped every coupling beyond the neighbouring unit
  layer. The couplings now span the full range N = max |z'| (printed at run time): the slab couples
  each unit layer to the next N, the surface Green's function uses principal layers of N unit
  layers. Monolayer graphene and graphite stacked along a1 from a 5×5×1 supercell have N = 4; their
  slab minimum at Γ̄ goes from −2.59 to +0.19 THz and from −3.40 to +0.47 THz. The cost of modes 8,
  12 and 13 grows as N³. See `changes/2026-12-06_principal-layers.md`.

## v4.0.1 — 2026-12-06

PATCH. Verified: `make test` 10 passed, 0 failed, 0 skipped (Apple M1, gfortran 15.2.0, Accelerate).

### Fixed

- `pi`, the THz and cm⁻¹ conversion factors and the built-in atomic masses were single-precision
  literals stored in `real*8`. Frequencies move by at most 3.3e-8 relative (the errors of the
  conversion factor and of the masses partly cancelled). The frozen test fixtures were regenerated.
  See `changes/2026-12-06_double-precision-constants.md`.

### Performance

- Surface Green's function (modes 8, 12, 13): `Green1985` reuses its products (6 instead of 10 per
  iteration) and complex matrix products call BLAS `zgemm`. Mode 8 on MgH2 (36 bands, 405 k points
  × 301 frequencies): 407 s → 144 s on an Apple M1; outputs change at most in the last printed digit.
  See `changes/2026-12-06_green-function-speed.md`.

## v4.0.0 — 2026-12-06

MAJOR: the executable is renamed and the repository layout changed. Verified: `make test` 10 passed,
0 failed, 0 skipped (macOS arm64, gfortran 15.2.0, Accelerate); every output except mode 9 is
byte-identical to `v3.2.0`.

### Fixed

- Mode 9 (slab bands): the slab matrix was written out of bounds at the last layer, coupling the
  first and last layers. Triggered whenever H01 is not diagonal, i.e. for essentially every real
  material (monolayer graphene: up to 15 THz). Affected: every version up to `v3.2.0`. See
  `changes/2026-12-06_slab-out-of-bounds.md`, which also lists the historical mode 9 outputs found
  on disk.

### Changed

- Renamed Xphonon to TPHONON: the executable is `TPHONON` (was `xphonon3.2`), and the startup banner
  says so.
- Library layout: sources in `src/`, out-of-source build in `build/`, explicit module dependencies,
  `SDKROOT` set automatically on macOS. `make` no longer copies the executable to `~/bin`; use
  `make install`. See `changes/2026-12-06_library-layout.md`.

### Removed

Uncompiled legacy files, all still readable with `git show v3.2.0:<file>`:

- older versions: `band0.f90`, `berry_old.f90`, `chirality_old.f90`, `mainN.f90`, `main10.f90`;
- byte-identical duplicates: `BerryCurvature.f90` (= `berry.f90`), `density-bac.f90`
  (= `density.f90`);
- unfinished drafts never linked into the executable: `BerryPhase.f90` (Berry phase on a closed
  loop), `chern.f90` (Chern number from rotation eigenvalues), `wanniercenter.f90` (2D Wannier
  centres versus ky), `nodal.f90` (nodal-line tracing), `rotation.f90` (rotation-eigenvalue main
  program);
- `README` (its one line, "to do ... mode 18", is covered in `docs/implementation/usage.md`).

### Transitional compatibility

None. No code calls a path inside this repository; `~/bin/xphonon3.2` is left untouched.

## v3.2.0 — 2026-12-06

Legacy Xphonon 3.2, imported as found (byte-identical to `/Volumes/T9/work/code/dai/tphonon`).
Baseline for all later comparisons. Known defect: the mode 9 slab matrix is written out of bounds.
