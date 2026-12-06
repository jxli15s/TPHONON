# Changelog

Versions are annotated Git tags `vMAJOR.MINOR.PATCH`. Each entry points to the change records in
`changes/` that hold the evidence.

## Unreleased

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
