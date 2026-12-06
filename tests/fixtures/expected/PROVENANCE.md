# Frozen outputs

Regenerated on 2026-12-06 from commit 3bbf467 (physical constants and masses in double precision) by

```bash
python3 tests/fixtures/freeze.py --exe build/TPHONON --out tests/fixtures/expected \
    graphene_m1 graphene_m2 graphene_m4 graphene_m8 graphene_m9 graphene_m12 graphene_m17 \
    sc_m1 sc_m2 sc_m8
```

- Build: Homebrew GCC 15.2.0 gfortran, `-O2`, `-llapack -lblas` (Apple Accelerate), macOS arm64.
- History: first frozen from `v3.2.0` (mode 9 added from the slab fix, commit 5f30959); regenerated
  here because the precision fix moves the outputs by up to 3.3e-8 relative in frequency. Old versus
  new differences per file: `changes/2026-12-06_double-precision-constants.md`.

Regenerate only in a commit of its own, recording the old and new values in the change file.
