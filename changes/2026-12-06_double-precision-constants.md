# 2026-12-06 Physical constants in double precision

- Type: fix
- Found by: `tests/cross_check/test_sc_reference.py`, 2026-12-06 (TPHONON 4.1e-7 THz from the
  analytic simple-cubic bands, far above the printed precision)
- Baseline: v4.0.0 (40592b1)
- Status: in progress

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

## Results

(filled in after the checks)

## Affected downstream

Every frequency printed by every mode shifts by a relative 1.7e-8 (about 3e-7 THz at 20 THz),
below the precision anyone quotes. No caller needs to act.
