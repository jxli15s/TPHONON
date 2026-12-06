# 2026-12-06 Mode 9: slab matrix written out of bounds

- Type: fix
- Found by: code reading of `slab_DynamicalMatrix_at_Q` in this repository, 2026-12-06
- Baseline: merge commit 0438b9d (library layout; `src/` identical to v3.2.0 apart from the banner)
- Status: in progress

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

(filled in after the checks)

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
