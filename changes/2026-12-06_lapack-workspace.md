# 2026-12-06 LAPACK workspace overflow in the eigensolver wrappers

- Type: fix
- Found by: running the test suite against OpenBLAS while preparing the Linux documentation build,
  2026-12-06 (mode 17 crashed intermittently)
- Baseline: v4.1.1 (d1e843e)
- Status: complete (commit ae1952b)

## Goal

Both wrappers in `src/solver.f90` ask LAPACK for its recommended workspace and pass that size on,
but their `work` arrays are fixed:

- `zheev_solver` has `work(5000)`. Accelerate and reference LAPACK (OpenBLAS) both recommend 33·n,
  which exceeds 5000 for n ≥ 152, so LAPACK writes past the array: every eigenproblem with more
  than 151 bands (slabs thicker than about 25 graphene unit layers, bulk cells of more than 50
  atoms) corrupts memory. Measured: the simple-cubic slab with 60 layers (180 bands) crashes with
  Accelerate and stops without output with OpenBLAS; 100 layers crash with both.
- `zgeev_solver` has `work(2*n)` and queries with `jobvr = 'n'` but computes with `jobvr = 'v'`.
  For the n = 1 problems of the Wilson loops (modes 15–17) the recommendation is 33 (Accelerate) or
  130 (OpenBLAS) elements, against an array of 2. With OpenBLAS mode 17 crashes in about one run in
  three.

Fix: query with the same arguments as the computation and allocate `work` to the recommended size
(at least LAPACK's minimum).

## Acceptance declared before running (2026-12-06)

1. **Reproducer.** `tests/cross_check/test_sc_reference.py::test_sc_thick_slab`: mode 9 on the
   simple-cubic model with 60 layers (180 bands) against the Python open slab, λ metric, atol
   2e-6 THz². It must fail (crash or wrong values) on the baseline and pass with the fix.
2. **No change where nothing overflowed.** All 23 scenarios give byte-identical output files with
   the baseline executable (Accelerate).
3. **Other LAPACK.** With an OpenBLAS build: `make test` passes, mode 17 (`graphene_m17`) runs
   20 times without a crash, and the 60- and 100-layer slabs match the Python reference.

## Results

1. **Reproducer: met.** On the baseline with the test added (858aa2c) TPHONON stops with
   "BLAS error: Parameter lda passed to cblas_zgemv was 0" (a corrupted neighbouring variable), FAIL.
   With the fix (ae1952b): max |Δλ| = 2.7e-7 THz² over 18360 values, PASS.
2. **No change where nothing overflowed: met.** 23 scenarios (all except the new thick slab), 26
   output files, byte-identical between `v4.1.1` and ae1952b (Accelerate, Apple M1, gfortran 15.2.0).
3. **Other LAPACK: met.** OpenBLAS build of ae1952b: `make test` 12 passed, 1 skipped (the Git
   check, run from a `git archive` export); mode 17 20 runs, 0 crashes; 60 and 100 layers
   2.7e-7 THz². Accelerate, 100 layers (300 bands): 2.7e-7 THz².

## Affected downstream

Results from any version up to v4.1.1 that diagonalized more than 151 bands may be corrupted; such
runs mostly crashed rather than finishing. The Wilson-loop modes (15–17) wrote past their workspace
in every run, without visible damage on Accelerate.
