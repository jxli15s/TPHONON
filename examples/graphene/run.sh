#!/bin/sh
# Monolayer graphene examples (walk-through: docs/implementation/example-graphene.md).
#   bands_dos/                    mode 3: phonon bands along Gamma-K-M-Gamma and the phonon DOS
#   zigzag_slab/, zigzag_edge/    mode 9 ribbon (20 unit layers) and mode 8 semi-infinite edge,
#                                 zigzag termination: atom B written at (-1/3, 1/3)
#   bearded_slab/, bearded_edge/  the same edge direction with the POSCAR as given (B at (2/3, 1/3)),
#                                 which terminates both ends as bearded (Klein) edges
# Usage: examples/graphene/run.sh <output directory> [TPHONON executable]
set -e
root=$(cd "$(dirname "$0")/../.." && pwd)
out=$1
exe=${2:-$root/build/TPHONON}
if [ -z "$out" ]; then
    echo "usage: $0 <output directory> [TPHONON executable]" >&2
    exit 1
fi
mkdir -p "$out"
out=$(cd "$out" && pwd)
for case in bands_dos zigzag_slab zigzag_edge bearded_slab bearded_edge; do
    mkdir -p "$out/$case"
    for f in POSCAR SPOSCAR FORCE_CONSTANTS KPATH3D KPATH2D SURFACE; do
        cp "$root/tests/fixtures/graphene/$f" "$out/$case/"
    done
done
# Zigzag termination: the same atom B, one cell over (-a1). The bulk is unchanged; the unit layers,
# and therefore the edges, are cut differently.
for case in zigzag_slab zigzag_edge; do
    awk 'NR == 10 { printf "%16.9f%20.9f%20.9f\n", $1 - 1, $2, $3; next } { print }' \
        "$root/tests/fixtures/graphene/POSCAR" > "$out/$case/POSCAR"
done
# Edge path Gamma-M-Gamma with 201 points per segment
for case in zigzag_slab zigzag_edge bearded_slab bearded_edge; do
    printf 'k-path along the edge\n201\nG 0.0 0.0\nM 0.5 0.0\nM 0.5 0.0\nG 0.0 0.0\n' \
        > "$out/$case/KPATH2D"
done

cd "$out/bands_dos"
printf '240 240 1\n0.25\n1201\n' > dos.in          # k mesh / Lorentzian width (THz) / points
printf '3\n' | "$exe" > run.log 2>&1

for term in zigzag bearded; do
    cd "$out/${term}_slab"
    printf '9\n1\n20\n' | "$exe" > run.log 2>&1   # left end, 20 unit layers
    cd "$out/${term}_edge"
    # eta (VASP units, ~0.03 THz) matched to the 0.06 THz frequency grid, so edge states are lines
    printf '2e-3 1e-12\n801 0.1 50\n' > surf.in
    printf '8\n1\n' | "$exe" > run.log 2>&1       # left end (the right end is identical by symmetry)
done

echo "outputs in $out: bands_dos, zigzag_slab, zigzag_edge, bearded_slab, bearded_edge"
