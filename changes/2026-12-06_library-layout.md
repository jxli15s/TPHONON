# 2026-12-06 Rename to TPHONON and move to the library layout

- Type: structural
- Baseline: v3.2.0 (3d06d16)
- Status: complete (commit 6cd64d7)

## Goal

Rename the program from Xphonon to TPHONON and reorganize the flat legacy folder into the
standard library layout (`src/`, `tests/`, `validation/`, `changes/`, `examples/`, `docs/`), with
an out-of-source build, one test command, and the uncompiled legacy files retired to the `v3.2.0`
tag. No numerical change: the mode 9 slab defect found on 2026-12-06 is fixed in its own change.

## Acceptance declared before running (2026-12-06)

1. **Source identity.** Every Fortran file compiled by `v3.2.0` exists under `src/` and is
   byte-identical to its `v3.2.0` counterpart (`git diff -M v3.2.0`), except `src/utilities.f90`,
   whose only change is the banner line `Welcome to Xphonon-3.2` → `Welcome to TPHONON v3.2`.
2. **Output identity.** The executable built from `git archive v3.2.0` (its own Makefile, link line
   unchanged) and the executable built from the migrated tree (new Makefile, same `-O2`) run the same
   inputs in separate directories on the same machine (macOS arm64, Homebrew gfortran 15.2.0,
   `-llapack -lblas` → Accelerate). Scenarios: graphene (`tests/fixtures/graphene`) modes 1, 2, 4,
   8, 9, 12, 17; simple-cubic toy with nearest- and next-nearest-neighbour springs
   (`tests/fixtures/sc_nnn`) modes 1, 2, 8, 9. Criterion: every output data file byte-identical
   (`cmp`); stdout identical except the banner, date/time and elapsed-time lines. Mode 9 is included
   because both versions still contain the defect.
3. **Retired files.** Each file removed from the tree is readable at `v3.2.0`
   (`git cat-file -e v3.2.0:<file>`) and listed in `CHANGELOG.md` with its recovery command.
4. **Build.** `make`, `make test`, `make install PREFIX=<tmp>` and `make clean` work from a clean
   checkout; module dependencies are explicit, so touching one module rebuilds its dependents.
5. **Callers.** Every caller in the inventory below runs as before.

## Results

Machine: macOS arm64 (Darwin 25.2.0); Homebrew GCC 15.2.0 gfortran; `-O2`; `-llapack -lblas`
resolved to Accelerate. Old executable: `git archive v3.2.0`, built with its own Makefile. New
executable: commit 6cd64d7, built with the new Makefile.

1. **Source identity: met.** 19 of the 20 files in `src/` are byte-identical to `v3.2.0`;
   `src/utilities.f90` differs in the banner line only.
2. **Output identity: met.** `tests/fixtures/freeze.py --stdout` run with both executables over all
   21 scenarios (graphene modes 1–17 except 9's absence from the frozen set, mode 9 included here;
   simple-cubic modes 1, 2, 8, 9): 24 of 24 output data files byte-identical (`cmp`); 21 of 21
   stdout files identical after removing the banner and time lines.
3. **Retired files: met.** All 13 removed files pass `git cat-file -e v3.2.0:<file>` and are listed
   in `CHANGELOG.md`.
4. **Build: met.** From a fresh clone: `make` (without `SDKROOT` in the environment), `make test`
   (9 passed, 0 failed, 0 skipped), `make install PREFIX=<tmp>`, `make clean`; the clone stays
   clean. Touching `src/poscar.f90` rebuilds exactly its 8 dependents and itself.
5. **Callers: met.** No code caller exists; `~/bin/xphonon3.2` is untouched.

Additional evidence: `validation/2026-12-06_graphene-legacy-outputs` shows that `v3.2.0` and the
migrated build give identical comparisons against the stored 2019–2020 graphene outputs
(bands 4.8e-11 THz; edge DOS 0 to 2.9e-5).

Found while writing the cross-check (not changed here): `src/const.f90` defines `pi` with a
single-precision literal, so phases carry a relative error near 1e-7; the simple-cubic bands differ
from the analytic reference by 4.1e-7 THz.

## Affected downstream

Inventory (2026-12-06): searched `/Volumes/T9/work`, `~/work`, `~/.claude/skills`, `~/.codex`,
`~/bin` and the assistant memory for `xphonon3`, `TPHONON` and `fortran/xphonon` in `*.sh`,
`*.slurm`, `*.pbs`, `*.py`, `*.m`, `*.jl`, `*.toml`, `*.yaml`, `*.json`, `*.md`, `*.txt`, `*.gnu`
and Makefiles.

| Caller | Path used | Status |
| --- | --- | --- |
| Example directories (`/Volumes/T9/work/dft/xphonon/*`, `dft/CoS2`, `dft/NbIrTe4`, `dft/TaIrTe4`, `matlab-ph/data/BiI3`) | run the executable interactively from `~/bin`; no scripts | unaffected: `~/bin/xphonon3.2` is not touched; the new executable installs as `~/bin/TPHONON` |
| `/Volumes/T9/work/code/dai/tphonon`, `dft/xphonon/graphene/graphite/slab/2c/xphonon_v3.2` | independent copies of the v3.2 source | unaffected (copies, not callers) |
| HTPHONON READMEs, CV and application texts | the name only | unaffected |
| Assistant memory `tphonon-fortran-code.md` | folder path | updated in the same session |

No code names a path inside this folder, so no compatibility alias is needed. The folder itself was
renamed `xphonon` → `TPHONON` on 2026-12-06 before the Git import.
