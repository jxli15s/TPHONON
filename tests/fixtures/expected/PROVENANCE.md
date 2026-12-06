# Frozen outputs

Written on 2026-12-06 by

```bash
python3 tests/fixtures/freeze.py --exe <v3.2.0 executable> --out tests/fixtures/expected \
    graphene_m1 graphene_m2 graphene_m4 graphene_m8 graphene_m12 graphene_m17 sc_m1 sc_m2 sc_m8
```

- Code: tag `v3.2.0` (commit 3d06d16), exported with `git archive` and built with its own Makefile.
- Build: Homebrew GCC 15.2.0 gfortran, `-O2`, `-llapack -lblas` (Apple Accelerate), macOS arm64.
- Mode 9 is deliberately absent: `v3.2.0` writes its slab matrix out of bounds, and freezing that
  output would make the defect the expected value. Mode 9 is checked against an independent
  reference in `tests/cross_check/`.

Regenerate only in a commit of its own, recording the old and new values in the change file.
