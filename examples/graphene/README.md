# Monolayer graphene example

Phonon bands and DOS (mode 3), the bands of a ribbon with zigzag edges (mode 9) and the spectral
density of its semi-infinite edge (mode 8), from the inputs in `tests/fixtures/graphene/`
(provenance in their `SOURCE.md`).

```bash
make
examples/graphene/run.sh /tmp/graphene
python3 examples/graphene/plot.py /tmp/graphene /tmp/graphene/figures
```

`run.sh` writes `bands_dos/`, `slab/` and `edge/` under the output directory; `plot.py` draws
`graphene_bands_dos.png` and `graphene_slab_edge.png`. The walk-through with the figures and their
interpretation is `docs/implementation/example-graphene.md`, published at
https://jxli15s.github.io/TPHONON/implementation/example-graphene/.
