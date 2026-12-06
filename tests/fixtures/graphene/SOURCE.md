# Monolayer graphene fixture

Inputs of the 2019–2020 monolayer-graphene runs (2 atoms, 5×5×1 phonopy supercell, 12 Å vacuum),
copied unchanged on 2026-12-06 from
`/Volumes/T9/work/dft/xphonon/graphene/graphite/slab/1c/xphonon/`:

| File | Copied from | sha256 |
|---|---|---|
| `POSCAR` | `1c/xphonon/POSCAR` | `721b9049b7589636bc35cc2e5512f5490718e679ee1faa6af3f7f2174be8309e` |
| `SPOSCAR` | `1c/xphonon/SPOSCAR` | `e6d7fc72f450d3166322078032349c32136d6a5ad89b07110884a780cf65a970` |
| `FORCE_CONSTANTS` | `1c/xphonon/FORCE_CONSTANTS` | `477684a57337d3da71144417719cd0702b2b700399371da6f4b26916913849b6` |
| `KPATH3D` | `1c/xphonon/KPATH3D` (Γ–K–M–Γ, 301 points per segment) | `bed22256bd46cd5dbe450c5243eba03298efce2f6819d01cff9ed3d5bafdd394` |
| `KPATH2D` | `1c/xphonon/100/KPATH2D` (Γ–M–Γ along the (100) edge) | `9f266cc8b0b9454292a382d77798d981e5bfcd411a7a88375b5671868229975a` |
| `SURFACE` | `1c/xphonon/100/SURFACE` ((100) edge) | `d5e7b0c6dc1f89ba3387583ff5ad218795482ffc653ae8c2e3d9435b2f7d582e` |

The run-specific small inputs (`dos.in`, `surf.in`, `surfe.in`, `xpt.dat`, `qpt.dat`) are written
by `tests/scenarios.py`.
