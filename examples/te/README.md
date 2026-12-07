# Trigonal tellurium example

Weyl phonons of a chiral crystal (P3₂21): bulk bands (mode 1), the chirality of the twofold
degeneracies at K and H from Wilson loops (mode 15), the (0001) surface spectrum along a closed
loop around Γ̄ (mode 8, with the bulk bands projected onto the loop by mode 1), and the (0001)
surface states at one frequency (mode 12).

The Te force constants are not distributed with TPHONON. Pass the directory that holds `POSCAR`
(3 atoms, a1 and a2 at 120°), `SPOSCAR` and `FORCE_CONSTANTS` (phonopy, full format):

```bash
make
examples/te/run.sh /path/to/te build/example-te
python3 examples/te/plot.py build/example-te docs/assets/te
```

`run.sh` writes `bands/`, `wilson/`, `loop/`, `loop_bulk/` and `iso/` under the output directory;
`plot.py` draws `te_bands.png`, `te_wilson.png`, `te_0001_loop.png` and `te_0001_3.95THz.png`
and prints the chiralities. The figures in `docs/assets/te/` are
stored, not rebuilt by `make docs`. The walk-through is `docs/implementation/example-te.md`,
published at https://jxli15s.github.io/TPHONON/implementation/example-te/.
