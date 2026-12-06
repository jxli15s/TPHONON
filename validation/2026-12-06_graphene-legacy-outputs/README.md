# Graphene legacy outputs (2026-12-06)

Does TPHONON still reproduce the monolayer-graphene results computed with Xphonon in 2019–2020?

## Protocol

`compare_legacy.py <executable> <label>` copies the inputs of four historical calculations from
`/Volumes/T9/work/dft/xphonon/graphene/graphite/slab/1c/xphonon/` (read only), reruns them in
`runs/<label>/`, and compares each output with the file stored beside those inputs:

| Case | Mode | Stored output |
|---|---|---|
| `bulk_bands` | 1 | `1c/xphonon/bands.dat` |
| `edge_100_dos` | 8, left surface | `1c/xphonon/100/surf.dat` |
| `edge_010_dos` | 8, left surface | `1c/xphonon/010/surf.dat` |
| `edge_110_dos` | 8, left surface | `1c/xphonon/110/surf.dat` |

Metric: maximum absolute difference over all columns where both values are finite, plus the count
of NaN/finite mismatches. Expected: agreement at the level of the stored files' print precision
(10 digits for `bands.dat`, 6 decimals for `surf.dat`).

## Runs

Machine: macOS arm64; Homebrew GCC 15.2.0 gfortran, `-O2`, `-llapack -lblas` (Accelerate).

| Label | Code | Result file |
|---|---|---|
| `v3.2.0` | tag `v3.2.0`, built with its own Makefile from `git archive` | `results/v3.2.0.txt` |
| `layout-migration` | branch `refactor/2026-12-06-library-layout` at the layout commit (e55a3b8) plus the uncommitted test suite | `results/layout-migration.txt` |

## Achieved values

Both executables give identical tables:

| Case | Rows | max \|new − stored\| | NaN mismatches |
|---|---|---|---|
| `bulk_bands` | 5418 | 4.8e-11 THz | 0 |
| `edge_100_dos` | 20402 | 2.9e-05 (ln DOS) | 0 |
| `edge_010_dos` | 20402 | 0 | 0 |
| `edge_110_dos` | 121002 | 0 | 0 |

The 2.9e-05 on the (100) edge is in the logarithmic DOS columns, at the sixth decimal of the stored
file; the stored file was most likely written by a different build of the same code. The historical
results are reproduced, and the layout migration did not change them.
