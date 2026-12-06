# Monolayer graphene example

Bulk phonon bands along Γ–K–M–Γ (mode 1) and the surface DOS of the (100) edge along Γ–M–Γ
(mode 8), from the monolayer-graphene inputs in `tests/fixtures/graphene/` (provenance in their
`SOURCE.md`).

```bash
make
examples/graphene/run.sh /tmp/graphene_example
cd /tmp/graphene_example && gnuplot plotband.gnu plotsurf.gnu
```

The Dirac point between bands 4 and 5 at K (about 37.05 THz) and the edge states that leave it are
the subject of Phys. Rev. B 101, 081403(R) (2020); see `docs/refs/references.md`.
