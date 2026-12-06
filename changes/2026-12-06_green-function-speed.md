# 2026-12-06 Faster surface Green's function

- Type: performance
- Baseline: main at 4f18d2f (v4.0.0 plus the double-precision constants fix)
- Status: complete (commits 8e64d2a, 9b8814a)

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

Machine: Apple M1 (8 cores), macOS 26 (Darwin 25.2.0); Homebrew GCC 15.2.0 gfortran; `-O2`;
Accelerate LAPACK/BLAS. Each executable built from `git archive` of its commit.

1. **Step (a), 8e64d2a: met.** 24 of 24 scenario output files byte-identical to 4f18d2f; 21 of 21
   stdout files identical apart from banner and time lines. MgH2 mode 8 with 31 and with 301
   frequencies: `surf.dat` byte-identical.
2. **Step (b), 9b8814a: met.** 24 scenario files: max |Δ| = 0 in every file. MgH2 mode 8 with 31
   frequencies: max |Δ| = 1.0e-6 (bound 2e-6); with 301 frequencies (extra check): 1.0e-6.
   `make test`: 10 passed, 0 failed, 0 skipped.
3. **Speed**, MgH2 mode 8, 405 k points × 301 frequencies, one process, run one after another:

   | Code | Wall time | Speed-up |
   | --- | --- | --- |
   | baseline 4f18d2f | 407 s | 1.0× |
   | step (a) 8e64d2a | 270 s | 1.5× |
   | step (b) 9b8814a | 144 s | 2.8× |

Found while checking (not changed here): in all three versions 4 rows of the MgH2 `surf.dat` have
a column-5 value below −1000, which overflows `f12.6` and runs into column 4
(`7.008121-1068.216533`); whitespace-separated readers, gnuplot included, misread those rows.
Recorded in `docs/implementation/usage.md`, Known limitations.

## Affected downstream

None: no interface or input changes; results change at most at the rounding level.
