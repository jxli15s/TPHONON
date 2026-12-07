# TPHONON source map

Project-specific structure of `src/`. The generic repository layout is not restated here.

## Modules and layers

Dependencies point downward only (from the `use` statements; the same graph is written out as
explicit prerequisites in the `Makefile`).

| Layer | File | Content |
|---|---|---|
| numerics | `const.f90` | constants (π, i, Pauli matrices, `reciprocal_scale`) |
| | `vector.f90` | vector and matrix helpers, complex products (`zgemm`), inversion (`zgetrf`/`zgetri`), Hermiticity check |
| | `algebra.f90` | sorting and swapping |
| | `solver.f90` | `zheev` / `zgeev` wrappers (external subroutines) |
| | `utilities.f90` | banner, timing, prompts, Lorentzian and Gaussian δ |
| | `green.f90` | surface Green's-function iteration: Lopez Sancho 1985 (used), Henk–Schattke 1993 (unused) |
| models | `chemical.f90` | element labels and masses |
| | `poscar.f90` | POSCAR/SPOSCAR, primitive↔supercell maps, shortest images and multiplicities (`SRV`, `SIV`, `degenercy`), masses |
| | `fc.f90` | `FORCE_CONSTANTS` reader and writer |
| | `kpt.f90` | k paths, reduced↔Cartesian conversion, `xpt.dat`/`qpt.dat` readers, surface k planes |
| | `bz.f90` | 2D Brillouin-zone boundary; also writes `plotbz.gnu`/`plotpath.gnu` |
| | `surf.f90` | `SURFACE` matrix, surface frame, lattice vectors in the new basis |
| | `dynmat.f90` | bulk D(q); surface principal-layer blocks H00, H01 |
| solvers | `band.f90` | bands, slab, crossing scan, local bands (with their gnuplot writers) |
| | `density.f90` | bulk DOS, surface DOS along a path and on a k plane (with their gnuplot writers) |
| | `berry.f90` | Berry curvature: Kubo formula, ∂D/∂q by finite differences (step 0.5 % of \|b_i\|) |
| | `chirality.f90` | Wilson loops / Wannier charge centres on a sphere, cylinder or line |
| io / entry | `setup.f90` | mode menu, frequency unit, left/right surface |
| | `pal.f90` | gnuplot palettes |
| | `main.f90` | program: reads the inputs and dispatches the 19 modes |

The legacy code mixes computation and output inside the solver modules: each `get_*` routine has
`write_*` and `plot_*` siblings that write fixed file names in the working directory. Separating
them is a candidate for a later interface change; it is not part of the layout migration.

## Build notes

- `make` compiles into `build/` (objects, `.mod` files via `-J`, the executable). Nothing is written
  into `src/`.
- On macOS the Makefile exports `SDKROOT=$(xcrun --show-sdk-path)`, without which Homebrew
  gfortran cannot link `-lSystem` or `-llapack`. `-llapack -lblas` then resolve to Accelerate;
  OpenBLAS works too: `make LIBS="-L/opt/homebrew/opt/openblas/lib -lopenblas"`.
- Bounds checking for debugging: `make clean && make FFLAGS="-O0 -g -fcheck=bounds"`.

## Documentation site

The site at https://jxli15s.github.io/TPHONON/ is built with MkDocs (Material theme) from the pages
in `docs/`, configured by `mkdocs.yml`. `make docs` runs the graphene examples
(`examples/graphene/run.sh`), draws their figures into `docs/assets/graphene/` with
`examples/graphene/plot.py`, and builds the site into `site/`; both outputs are ignored by Git, so
the figures always come from the current code. The GitHub Actions workflow
`.github/workflows/docs.yml` does the same on Linux (gfortran, reference LAPACK) on every push to
`main`, runs `make test` first, and deploys the result to GitHub Pages. `docs/index.md` (the landing
page) and `docs/assets/` sit at the top of `docs/` because MkDocs requires them there.

