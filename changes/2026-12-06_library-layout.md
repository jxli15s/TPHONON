# 2026-12-06 Rename to TPHONON and move to the library layout

- Type: structural
- Baseline: v3.2.0 (3d06d16)
- Status: in progress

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

(filled in after the checks)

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
