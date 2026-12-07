# Monolayer graphene example

Phonon bands and DOS (mode 3), and for one edge direction cut in two ways (zigzag and bearded) the
bands of a ribbon (mode 9) and the spectral density of the semi-infinite edge (mode 8), from the
inputs in `tests/fixtures/graphene/` (provenance in their `SOURCE.md`).

```bash
make
examples/graphene/run.sh /tmp/graphene
python3 examples/graphene/plot.py /tmp/graphene /tmp/graphene/figures
```

`run.sh` writes `bands_dos/`, `zigzag_slab/`, `zigzag_edge/`, `bearded_slab/` and `bearded_edge/`
under the output directory; `plot.py` draws `graphene_bands_dos.png`, `graphene_zigzag_edge.png`
and `graphene_bearded_edge.png`. The walk-through with the figures and their
interpretation is `docs/implementation/example-graphene.md`, published at
https://jxli15s.github.io/TPHONON/implementation/example-graphene/.
