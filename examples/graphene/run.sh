#!/bin/sh
# Monolayer graphene examples (walk-through: docs/implementation/example-graphene.md).
#   bands_dos/  mode 3: phonon bands along Gamma-K-M-Gamma and the phonon DOS
#   slab/       mode 9: bands of a ribbon of 20 unit layers with (100) edges
#   edge/       mode 8: DOS of the semi-infinite (100) edge from the surface Green's function
# Usage: examples/graphene/run.sh <output directory> [TPHONON executable]
set -e
root=$(cd "$(dirname "$0")/../.." && pwd)
out=$1
exe=${2:-$root/build/TPHONON}
if [ -z "$out" ]; then
    echo "usage: $0 <output directory> [TPHONON executable]" >&2
    exit 1
fi
for case in bands_dos slab edge; do
    mkdir -p "$out/$case"
    for f in POSCAR SPOSCAR FORCE_CONSTANTS KPATH3D KPATH2D SURFACE; do
        cp "$root/tests/fixtures/graphene/$f" "$out/$case/"
    done
done

cd "$out/bands_dos"
printf '48 48 1\n0.25\n1201\n' > dos.in          # k mesh / Lorentzian width (THz) / points
printf '3\n' | "$exe" > run.log

cd ../slab
printf '9\n1\n20\n' | "$exe" > run.log           # left edge, 20 unit layers

cd ../edge
printf '1e-4 1e-12\n401 0.1 50\n' > surf.in       # eta tol / frequencies from 0.1 to 50 THz
printf '8\n1\n' | "$exe" > run.log                # left edge

echo "outputs in $out/bands_dos, $out/slab and $out/edge"
