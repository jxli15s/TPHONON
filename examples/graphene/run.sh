#!/bin/sh
# Monolayer graphene: bulk bands (mode 1) and the (100)-edge surface DOS (mode 8).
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
for f in POSCAR SPOSCAR FORCE_CONSTANTS KPATH3D KPATH2D SURFACE; do
    cp "$root/tests/fixtures/graphene/$f" "$out/"
done
cd "$out"
printf '1e-4 1e-12\n101 0.1 48.5\n' > surf.in
printf '1\n' | "$exe" > mode1.log
printf '8\n1\n' | "$exe" > mode8.log
echo "bands.dat, surf.dat and the gnuplot scripts plotband.gnu, plotsurf.gnu are in $out"
