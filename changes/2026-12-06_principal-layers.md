# 2026-12-06 Surface calculations: principal layers spanning the force-constant range

- Type: fix
- Found by: the graphite slab rerun of 2026-12-06 (imaginary modes down to −3.4 THz at Γ̄; see
  the note at the end of `changes/2026-12-06_slab-out-of-bounds.md`)
- Baseline: v4.0.1 (89ee1be) plus documentation commit 45b9682
- Status: in progress

## Goal

`Surface_DynamicalMatrix_at_Q` keeps only the image vectors with z' = 0 (H00) and z' = ±1 (H01) in
the surface basis and drops the rest without warning (known limitation 3). When the force constants
reach further along the stacking direction, as for graphene and graphite stacked along an in-plane
a1 from a 5×5×1 supercell (|z'| up to 2), the slab (mode 9) and the surface Green's function
(modes 8, 12, 13) lose couplings and the acoustic sum rule: bulk D(Γ) restricted to |z'| ≤ 1 has
acoustic modes at −3.6 THz for graphite.

Fix: compute N = max |z'| over all image vectors and build

- unit-layer blocks hm(m), m = 0..N (couplings m unit layers into the bulk; the opposite
  direction is their Hermitian conjugate);
- the slab of `nlayer` unit layers with every coupling up to N layers apart (`nlayer` keeps its
  meaning, so slab size and output layout do not change);
- for the Green's function, principal layers of N unit layers (H00 and H01 of size 3·np·N). The
  surface DOS remains the local DOS of the outermost unit layer and the bulk DOS remains per unit
  layer, so the printed quantities keep their meaning.

`Green1985`'s local matrices move from the stack to the heap, because they grow by N² in memory.
The program prints N for the surface modes.

## Acceptance declared before running (2026-12-06)

1. **Reproducers** (committed before the fix, must fail on the baseline and pass with it), on a new
   simple-cubic spring model with springs to the first (|d|² = 1), second (|d|² = 2) and axial
   second-shell (|d|² = 4, e.g. (2,0,0)) neighbours, force constants from a 5×5×5 supercell, so
   that N = 2 along a3:
   - `test_sc2_slab`: mode 9 (6 layers) against the Python open slab, λ = ω|ω| metric, atol
     2e-6 THz²;
   - `test_sc2_bulk_dos`: mode 8 bulk DOS (column 4, ln ρ_bulk) against the bulk Green's function
     integrated over k_z in Python (20000 points), η = 0.01 (VASP units), ω ≥ 2 THz,
     atol 1e-5.
2. **N = 1 unchanged.** Every scenario of the simple-cubic model of the suite (3×3×3, N = 1) and
   every non-surface scenario gives byte-identical output data files with the baseline executable
   (`freeze.py`); only stdout gains the line reporting N.
3. **Full suite** passes after the graphene surface fixtures (`graphene_m8`, `graphene_m9`,
   `graphene_m12`; N = 2 for the (100) edge) are regenerated in a commit of their own; their
   changes are reported, without a bound.
4. **Reported** (no bound): minimum slab frequency at Γ̄ before and after for monolayer graphene
   ((100) edge, 10 layers) and for the graphite slab of `DFPT/551/xphonon`.

## Results

(filled in after the checks)

## Affected downstream

Every surface result (modes 8, 9, 12, 13) of a system whose force constants reach beyond one unit
layer along the stacking direction changes. For N = 1 nothing changes.
