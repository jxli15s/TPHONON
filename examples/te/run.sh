#!/bin/sh
# Trigonal tellurium (P3_221) example (walk-through: docs/implementation/example-te.md).
# The force constants are not distributed with TPHONON: pass the directory that holds POSCAR
# (3 atoms, a1 and a2 at 120 degrees), SPOSCAR and FORCE_CONSTANTS (phonopy, full format).
#   bands/      mode 1: bulk bands along Gamma-M-K-Gamma-A-L-H-A
#   wilson/     mode 15: Wannier-centre flow on a small sphere around each twofold degeneracy at
#               K and H (points in xpt.dat; results wc_1.dat ... wc_6.dat)
#   loop/       mode 8: (0001) surface along a closed hexagon around Gamma-bar with its corners
#               at 0.75 K-bar, counterclockwise
#   loop_bulk/  mode 1: the same hexagon at 21 values of k_z, i.e. the bulk bands projected
#               onto the loop
#   iso/        mode 12: (0001) surface spectral density at 3.95 THz
# Usage: examples/te/run.sh <input directory> <output directory> [TPHONON executable]
set -e
root=$(cd "$(dirname "$0")/../.." && pwd)
in=$1
out=$2
exe=${3:-$root/build/TPHONON}
if [ -z "$in" ] || [ -z "$out" ]; then
    echo "usage: $0 <input directory> <output directory> [TPHONON executable]" >&2
    exit 1
fi
in=$(cd "$in" && pwd)
mkdir -p "$out"
out=$(cd "$out" && pwd)
for case in bands wilson loop loop_bulk iso; do
    mkdir -p "$out/$case"
    for f in POSCAR SPOSCAR FORCE_CONSTANTS; do
        ln -sf "$in/$f" "$out/$case/$f"
    done
done
for case in loop iso; do
    printf '1 0 0\n0 1 0\n0 0 1\n' > "$out/$case/SURFACE"      # (0001): keep the bulk axes
done

# 1. Bulk bands
cd "$out/bands"
cat > KPATH3D << 'EOF'
Gamma-M-K-Gamma-A-L-H-A
101
G 0.0 0.0 0.0
M 0.5 0.0 0.0
M 0.5 0.0 0.0
K 0.333333 0.333333 0.0
K 0.333333 0.333333 0.0
G 0.0 0.0 0.0
G 0.0 0.0 0.0
A 0.0 0.0 0.5
A 0.0 0.0 0.5
L 0.5 0.0 0.5
L 0.5 0.0 0.5
H 0.333333 0.333333 0.5
H 0.333333 0.333333 0.5
A 0.0 0.0 0.5
EOF
printf '1\n' | "$exe" > run.log 2>&1

# 2. Wilson loops. One line per point: 0, frequency (THz), q (reciprocal-lattice units), lower band
#    and its frequency, upper band and its frequency, 0. The twofold degeneracies at K and H are read
#    off bands/bands.dat; mode 4 can also search them.
cd "$out/wilson"
cat > xpt.dat << 'EOF'
0.0 1.191 0.333333333 0.333333333 0.0 1 1.191 2 1.191 0.0
0.0 2.371 0.333333333 0.333333333 0.0 5 2.371 6 2.371 0.0
0.0 3.570 0.333333333 0.333333333 0.0 7 3.570 8 3.570 0.0
0.0 1.483 0.333333333 0.333333333 0.5 1 1.483 2 1.483 0.0
0.0 2.462 0.333333333 0.333333333 0.5 5 2.462 6 2.462 0.0
0.0 3.800 0.333333333 0.333333333 0.5 8 3.800 9 3.800 0.0
EOF
for n in 1 2 3 4 5 6; do
    # point n, sphere radius 0.005 1/Angstrom, 80 k points per loop, 41 loops from pole to pole
    printf '15\n%s\n0.005\n80 41\n' "$n" | "$exe" > "run_$n.log" 2>&1
    mv wc.dat "wc_$n.dat"
done

# 3. (0001) surface along the hexagon. Its corners, t * K-bar with t = 0.75, in units of b1 and b2.
hexagon='V1 0.25 0.25
V2 -0.25 0.50
V3 -0.50 0.25
V4 -0.25 -0.25
V5 0.25 -0.50
V6 0.50 -0.25
V1 0.25 0.25'
cd "$out/loop"
{ echo "(0001) hexagon around Gamma-bar, corners at 0.75 K-bar"; echo 101
  echo "$hexagon" | awk 'NR == 1 { print; next } { print; print }' | sed '$d'; } > KPATH2D
printf '5e-4 1e-12\n401 3.4 4.2\n' > surf.in    # eta, tolerance / 401 frequencies, 3.4-4.2 THz
printf '8\n1\n' | "$exe" > run.log 2>&1         # left end

cd "$out/loop_bulk"
{ echo "the hexagon at 21 values of k_z"; echo 101
  for kz in -0.50 -0.45 -0.40 -0.35 -0.30 -0.25 -0.20 -0.15 -0.10 -0.05 0.00 \
            0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.50; do
      echo "$hexagon" | awk -v kz="$kz" 'NR == 1 { print $0, kz; next } { print $0, kz; print $0, kz }' \
          | sed '$d'
  done; } > KPATH3D
printf '1\n' | "$exe" > run.log 2>&1

# 4. (0001) surface at one frequency
cd "$out/iso"
printf '5e-4 1e-12\n401 401\n' > surfe.in       # eta, tolerance / k grid
printf '12\n1\n3.95\n' | "$exe" > run.log 2>&1  # left end, 3.95 THz

echo "outputs in $out: bands, wilson, loop, loop_bulk, iso"
