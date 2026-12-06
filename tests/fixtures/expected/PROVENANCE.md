# Frozen outputs

Written on 2026-12-06 by

```bash
python3 tests/fixtures/freeze.py --exe <v3.2.0 executable> --out tests/fixtures/expected \
    graphene_m1 graphene_m2 graphene_m4 graphene_m8 graphene_m12 graphene_m17 sc_m1 sc_m2 sc_m8
```

- Code: tag `v3.2.0` (commit 3d06d16), exported with `git archive` and built with its own Makefile.
- Build: Homebrew GCC 15.2.0 gfortran, `-O2`, `-llapack -lblas` (Apple Accelerate), macOS arm64.
- Mode 9 was deliberately not frozen from `v3.2.0`, which writes its slab matrix out of bounds.
  `graphene_m9/surfband.dat` was added afterwards from the fixed code (commit 5f30959, same build
  settings) with `freeze.py ... graphene_m9`; the fix itself is checked against an independent
  reference in `tests/cross_check/`.

Regenerate only in a commit of its own, recording the old and new values in the change file.
