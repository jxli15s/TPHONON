# 2026-12-06 Mode 9: slab matrix written out of bounds

- Type: fix
- Found by: code reading of `slab_DynamicalMatrix_at_Q` in this repository, 2026-12-06
- Baseline: merge commit 0438b9d (library layout; `src/` identical to v3.2.0 apart from the banner)
- Status: complete (commit 5f30959)

## Goal

`slab_DynamicalMatrix_at_Q` (`src/band.f90`) loops `i = 1, nlayer` and writes the H01 block at
columns `i*nband+1 : (i+1)*nband` and the H01† block at the same rows, also for `i = nlayer`, which
lies outside `hslab(nslab, nslab)`. In column-major storage the H01† rows wrap into rows
`1:nband` of the next column, inside the upper triangle that `zheev` (`uplo = 'u'`) reads: a
spurious coupling between the first and last layers, i.e. exactly where surface states live. The
rest lands past the end of the array. Fix: couple layer i to i+1 only for i < nlayer (open slab).

## Acceptance declared before running (2026-12-06)

1. **Reproducer.** `tests/cross_check/test_sc_reference.py::test_sc_slab` compares mode 9 on the
   simple-cubic model (nearest and next-nearest springs, 6 layers, Γ–X–M) with an open slab built
   directly from the springs in Python, sorted frequencies at each k point. Tolerance 1e-6 THz. It
   must fail on the baseline and pass with the fix.
2. **Full suite.** `make test` passes; the frozen fixtures, which contain no mode 9 output, are
   unchanged (differences exactly 0).
3. **Exposure.** Report, not pass/fail: mode 9 on monolayer graphene ((100) edge, 10 layers),
   baseline versus fix, maximum and median |Δω|.
4. **Affected versions.** Every version containing this routine: Xphonon up to and including
   `v3.2.0`, and this repository up to the baseline commit.

## Results

Machine: macOS arm64; Homebrew GCC 15.2.0 gfortran; `-O2`; Accelerate LAPACK.

1. **Reproducer: met.** `test_sc_slab` on the baseline with the test added (618d9fe):
   max |Δω| = 1.33 THz, FAIL. With the fix (5f30959): max |Δω| = 3.2e-7 THz over 1836 values, PASS.
   The remaining 3e-7 is the single-precision `pi` noted in `changes/2026-12-06_library-layout.md`.
2. **Full suite: met.** `make test`: 10 passed, 0 failed, 0 skipped; every frozen fixture differs by
   exactly 0. The same suite on a `-O0 -g -fcheck=bounds` build: 9 passed, 1 skipped (the Git check,
   because the build ran from a `git archive` export), no bounds violation.
3. **Exposure.** Monolayer graphene, (100) edge, 10 layers (scenario `graphene_m9`), baseline
   versus fix: 12120 values, max |Δω| = 15.0 THz, median 0.19 THz, 78 % of the values differ by more
   than 0.05 THz.
4. **Affected versions:** all versions up to and including `v3.2.0`, and this repository before
   5f30959.

## Affected downstream

Historical mode 9 outputs found on disk (`surfband.dat`, searched in `/Volumes/T9/work` and
`~/work`), all produced by the defective code. Not edited here; each project decides whether to
rerun.

| Output | Date | Note |
| --- | --- | --- |
| `/Volumes/T9/work/dft/xphonon/graphene/graphite/DFPT/551/xphonon/surfband.dat` | 2025-09 (copy date) | graphite, 10 layers |
| `/Volumes/T9/work/dft/xphonon/graphene/graphite/DFPT/551/xphonon/100/surfband.dat` | 2026-06-23 | graphite |
| `/Volumes/T9/work/dft/xphonon/graphene/graphite/slab/fig/surfacestates/bulk/surfband.dat` | 2026-06-24 | graphite, figure data |

On 2026-12-06 the `v3.2.0` executable reproduced the first file to 1e-9 THz (so it was written by
this code); the fixed code differs from it by up to 14.2 THz (median 0.17 THz, 77 % of the values
by more than 0.05 THz).

**Note, 2026-12-06 (follow-up at the user's request):** the slab was rerun with `v4.0.1` (built from
`git archive v4.0.1`): mode 9, left surface, 10 layers, the original 5-segment path of
`DFPT/551/xphonon`. `v3.2.0` with the same settings reproduces the old file to 1e-9 THz. The corrected
`surfband.dat` is installed in all three directories listed above (the two later ones held byte
copies of the first); each old file is kept beside it as `surfband_v3.2.0_slabbug.dat`, with a note
`surfband_rerun_2026-12-06.txt`. New versus old: max 14.2 THz, median 0.17 THz; left and right
surfaces now agree to 1e-9 THz. The spurious bands down to −16.6 THz are gone. Imaginary modes down
to −3.4 THz remain around Γ̄; they come from the dropped |z'| ≥ 2 force constants (known limitation 3
in `docs/implementation/usage.md`): the bulk D(Γ) restricted to |z'| ≤ 1 has acoustic modes −3.59,
−3.40, −1.81 THz, against −0.002, 0.002, 0.005 THz with all force constants.

**Note, 2026-12-06 (later):** the `v4.0.1` `surfband.dat` installed above was replaced by the
`v4.1.0` result; see `changes/2026-12-06_principal-layers.md`.
