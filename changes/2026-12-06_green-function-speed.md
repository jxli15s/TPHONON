# 2026-12-06 Faster surface Green's function

- Type: performance
- Baseline: main at 4f18d2f (v4.0.0 plus the double-precision constants fix)
- Status: in progress

## Goal

The surface Green's-function modes dominate run time: mode 8 on MgH2 (12 atoms, 36 bands, 405
k points × 301 frequencies) took 405 s on an Apple M1 with v4.0.0. Each `Green1985` iteration
inverts one matrix and evaluates 10 dense products, through `MM_C`, a hand-written triple loop
whose inner index runs across rows. Two steps, committed and verified separately:

- **(a)** In `Green1985`, form `a1·ws` and `b1·ws` once and reuse them: 6 products per iteration
  instead of 10, with every product evaluated in the same order as before.
- **(b)** `MM_C` calls BLAS `zgemm` instead of its triple loop. Callers: `Green1985`,
  `Green1993` (unused), and the Wilson loop in `chirality.f90` (1×1 products for one band).

Goal, not an acceptance criterion: mode 8 on MgH2 at least 2× faster.

## Acceptance declared before running (2026-12-06)

1. **Step (a): output identity.** `tests/fixtures/freeze.py --stdout` over all 21 scenarios with
   the baseline and the step (a) executables: every output data file byte-identical; stdout
   identical apart from the banner, date and time lines.
2. **Step (b): rounding-level agreement.** Same scenarios plus mode 8 on MgH2 with 31 frequencies
   (inputs from `/Volumes/T9/work/dft/xphonon/MgH2`, read only): every printed value within
   2e-6 absolute of the baseline for columns printed with 6 decimals (`surf.dat`, `surfe.dat`,
   `xpt.dat`, `wc.dat`, `dos.dat`), and within 1e-9 relative for `bands.dat`/`surfband.dat`.
   `make test` passes.
3. **Speed** reported, same machine, one process: mode 8 on MgH2 with the full 301 frequencies,
   wall time for baseline, step (a), step (b).

## Results

(filled in after the checks)

## Affected downstream

None: no interface or input changes; results change at most at the rounding level.
