# 2026-12-06 Physical constants in double precision

- Type: fix
- Found by: `tests/cross_check/test_sc_reference.py`, 2026-12-06 (TPHONON 4.1e-7 THz from the
  analytic simple-cubic bands, far above the printed precision)
- Baseline: v4.0.0 (40592b1)
- Status: complete (commit 3bbf467; fixtures 1606234)

## Goal

Three `real*8` parameters are initialized with default-real (single-precision) literals, so the
stored values carry single-precision rounding: `pi` in `src/const.f90` (relative error 2.8e-8) and
`VaspToTHz = 15.633302`, `VaspToCm = 521.47083` in `src/setup.f90` (relative error 1.7e-8 for the
THz factor). Every frequency is scaled by the wrong factor and every phase uses a rounded π. Give
the three literals a `d0` exponent. The tolerance `eps = 1e-12` is left as it is: it is a threshold,
not a value that enters a result.

## Acceptance declared before running (2026-12-06)

1. **Cross-check.** `test_sc_bulk_bands` and `test_sc_slab` errors drop from about 4e-7 THz to below
   1e-8 THz (the print precision of `bands.dat`/`surfband.dat` near 20 THz is about 1e-9 THz).
2. **Regression.** `make test` passes: every frozen fixture stays within its declared tolerance
   (bands, DOS, slab 1e-6; crossings, WCC 1e-5; ln surface DOS 1e-4). Expected change: about 3e-7
   THz on frequencies; achieved values reported. The fixtures are not regenerated.
3. **Invariants** unchanged in outcome (acoustic sum rule, Berry phase π at the graphene K point).

## Attempt 1 (2026-12-06): acceptance not met

With `d0` on `pi`, `VaspToTHz` and `VaspToCm` only:

- Cross-check: bulk 4.1e-7 THz (unchanged), slab 3.6e-7 THz. Criterion 1 not met.
- Regression: `graphene_m1/bands.dat` max |Δ| = 1.24e-6 THz against a 1e-6 tolerance. Criterion 2
  not met.

Diagnosis: the remaining deviation from the analytic bands is a constant relative +1.334e-8 at
every k point, which equals √(12.011 / float32(12.011)) − 1: the built-in mass table
(`data Atom_mass` in `src/chemical.f90`) is also written with single-precision literals. In
`v3.2.0` its error (+1.3e-8 on frequencies) and that of `VaspToTHz` (−1.7e-8) largely cancel, so
fixing one alone moved graphene's 48 THz modes by 1.24e-6 THz.

## Acceptance, revised before attempt 2 (2026-12-06)

Scope extended to the 110 decimal literals of `data Atom_mass`, which get a `d0` exponent too.
Criteria 1–3 above stay as declared, unchanged.

## Attempt 2 (2026-12-06): acceptance not met

With `d0` on the three parameters and the 110 masses:

- Cross-check: slab 5.0e-9 THz (met); bulk 3.6e-7 THz (not met). The bulk maximum sits at Γ only,
  on the three acoustic branches, whose eigenvalues are zero up to rounding (about 1e-16): the
  square root turns that noise into about 1e-7 THz in TPHONON and in the reference alike. Away from
  Γ the bulk error is at most 3.6e-9 THz. The 4.1e-7 THz that started this change was the same Γ
  artefact; the constants' own effect is about 1e-7 THz at 27 THz, because the errors of
  `VaspToTHz` (−1.7e-8) and of the mass (+1.3e-8) largely cancel.
- Regression: `graphene_m12/surfe.dat` max |Δ| = 1.74e-4 in ln DOS against a 1e-4 tolerance. This
  map is taken at the Dirac-point frequency with η = 1e-4 (about 1.6e-3 THz), where ln DOS is steep:
  the fix's frequency shift of order 1e-6 THz is amplified.

Conclusion: the frequency comparison was ill-conditioned at ω = 0 (a defect of the test), and the
frozen fixtures inherit the single-precision constants, so a deliberate correction of them cannot
stay inside portability tolerances everywhere.

## Acceptance, protocol 3, declared before attempt 3 (2026-12-06)

1. **Cross-check metric.** `test_sc_bulk_bands` and `test_sc_slab` compare eigenvalues
   λ = ω|ω| (THz²), sorted per k point, with atol 2e-6 THz²; this metric has no square-root
   amplification at ω = 0. The revised tests must fail on v4.0.0 (constants single precision;
   expected λ error ≈ 0.7e-8 relative, about 5e-6 THz² at 27 THz) and pass with the fix.
2. **Fixtures.** The frozen fixtures are regenerated from the fixed code in a commit of their own;
   the change file records, per file, max |new − old|. Declared bounds on that change: frequencies
   (`bands.dat`, `xpt.dat` columns in THz, `surfband.dat`) at most 5e-8 relative to the largest
   frequency; WCC at most 1e-5. DOS and ln-DOS changes are reported without a bound.
3. **Full suite** passes after the regeneration; invariants unchanged in outcome.

## Results (protocol 3)

Machine: macOS arm64; Homebrew GCC 15.2.0 gfortran; `-O2`; Accelerate LAPACK.

1. **Cross-check: met.** Revised metric on v4.0.0 code (commit 1638b25 with `src/` of v4.0.0):
   bulk 1.5e-5 THz², slab 1.4e-5 THz², both FAIL. With the fix (3bbf467): bulk 2.6e-7 THz²,
   slab 2.7e-7 THz², PASS (tolerance 2e-6).
2. **Fixtures: met.** Regenerated in 1606234. max |new − old| per file:

   | File | max \|new − old\| | Bound |
   | --- | --- | --- |
   | `graphene_m1/bands.dat` | 6.9e-7 THz (1.4e-8 relative) | 5e-8 relative |
   | `graphene_m4/xpt.dat` | 1.0e-6 THz (2.4e-8 relative); 40 rows before and after | 5e-8 relative |
   | `graphene_m9/surfband.dat` | 1.6e-6 THz (3.3e-8 relative) | 5e-8 relative |
   | `sc_m1/bands.dat` | 3.5e-7 THz (1.3e-8 relative) | 5e-8 relative |
   | `graphene_m17/wc.dat` | 0 | 1e-5 |
   | `graphene_m2/dos.dat`, `sc_m2/dos.dat` | 1.0e-6 (last printed digit) | reported |
   | `graphene_m8/surf.dat` | 1.15e-2, in column 5 (ρ_surf − ρ_bulk, peak 182), i.e. 1e-4 relative at a sharp peak; ln-DOS columns: no entry changed by more than 1e-3 | reported |
   | `sc_m8/surf.dat` | 1.7e-3, column 5 (peak 104) | reported |
   | `graphene_m12/surfe.dat` | 1.7e-4, column 5 | reported |

3. **Full suite: met.** `make test` after the regeneration: 10 passed, 0 failed, 0 skipped;
   acoustic sum rule 0.0076 THz, Berry phase deviation 0.

Noted for a later change: `tests/regression/test_frozen.py` applies one absolute tolerance to all
columns of `surf.dat`/`surfe.dat`, including the linear column ρ_surf − ρ_bulk whose values reach
about 200; a relative tolerance would suit that column better.

## Affected downstream

Every frequency printed by every mode shifts by a relative 1.7e-8 (about 3e-7 THz at 20 THz),
below the precision anyone quotes. No caller needs to act.
