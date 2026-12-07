# TPHONON

TPHONON analyses the topology of phonons from first-principles force constants. It reads the
force constants that phonopy writes, builds the dynamical matrix, and finds and characterizes band
crossings: Weyl points, nodal lines and Dirac points, their Berry curvature and chirality, and the
surface and edge states that they produce. It is written in Fortran 90 with LAPACK and was
developed by Jiangxu Li and Qing Xie (formerly Xphonon, 2017–2019).

![Monolayer graphene: phonon bands of a zigzag ribbon and the edge spectral density](assets/graphene/graphene_zigzag_edge.png)

*Monolayer graphene: the phonon bands of a zigzag ribbon (left) and the spectral density of the
semi-infinite zigzag edge (right), where edge states appear as bright lines inside the gaps. See
the [graphene example](implementation/example-graphene.md).*

## What it computes

| Task | Modes |
|---|---|
| Bulk phonon bands and density of states | 1, 2, 3 |
| Search for band crossings along a path | 4 |
| Local bands around a crossing, in planes, along lines and on a 3D grid | 5, 6, 7 |
| Berry curvature around a crossing | 14 |
| Chirality from Wilson loops (Wannier charge centres) on a sphere or a cylinder | 15, 16, 17 |
| Surface or edge density of states along a path, from the surface Green's function | 8 |
| Iso-frequency maps of the surface spectral density (surface arcs) | 12, 13 |
| Bands of a slab or ribbon | 9 |
| Projection of crossings onto the surface Brillouin zone | 10, 11 |

Every mode, its input files and its outputs are described in [Usage](implementation/usage.md).

## Install

You need gfortran and LAPACK/BLAS; the tests also need Python 3 with NumPy.

```bash
git clone https://github.com/jxli15s/TPHONON.git
cd TPHONON
make            # builds build/TPHONON (on macOS the SDK path is set automatically)
make test       # runs the test suite
make install    # copies the executable to ~/bin/TPHONON (PREFIX=... to change)
```

## Quick start

1. Compute force constants with phonopy for your crystal and keep `POSCAR` (primitive cell),
   `SPOSCAR` (supercell) and `FORCE_CONSTANTS` (full format, `FULL_FORCE_CONSTANTS = .TRUE.`).
2. Write a k path in `KPATH3D`.
3. Run TPHONON in that directory and choose a mode. Every prompt reads standard input, so runs can
   be scripted:

    ```bash
    printf '1\n' | TPHONON      # mode 1: bulk bands -> bands.dat, plotband.gnu
    ```

The [graphene example](implementation/example-graphene.md) goes through complete runs, from the
inputs to the figures. The [tellurium example](implementation/example-te.md) follows the Weyl
points of a chiral crystal from the bulk bands and their Wilson loops to the (0001) surface.

## Citing TPHONON

If you use TPHONON in published work, please cite the papers listed under
[How to cite](refs/references.md#how-to-cite).

## License

MIT License, © 2017–2026 Jiangxu Li and Qing Xie. Source code:
[github.com/jxli15s/TPHONON](https://github.com/jxli15s/TPHONON).
