#!/bin/sh
# The program on a tokamak and on two stellarators with current against the ideal MHD code: weak
# external transform slows the vertical instability, strong external transform removes it.
# Usage: check_vertical_stability.sh NESTED STABILITY VERTICAL SURFACES SOURCE
set -e
"$3" "$5/examples/vertical-stability/tcv.nml" > tcv.txt
# Above the rate of the straight plasma, below the measured one, numerical error below 1 %
awk '/^growth rate \[1\/s\]/ {found = 1; if ($4 < 200 || $4 > 470 || $5 > 0.01*$4) exit 1}
  END {if (!found) exit 1}' tcv.txt
# nfp, elongation, helical part, transform, file
equilibrium() {
  printf '&nested_input nfp = %s, mpol = 2, ntor = 1, phiedge = 5.0265,\n' "$1" > "$5.nml"
  printf ' rbc(0,0) = 20.0, rbc(0,1) = 1.0, zbs(0,1) = %s,\n' "$2" >> "$5.nml"
  printf ' rbc(1,1) = %s, zbs(1,1) = -%s, iota = %s,\n' "$3" "$3" "$4" >> "$5.nml"
  printf ' radial_elements = 8, map_mpol = 6, map_ntor = 3, tolerance = 1e-10,\n' >> "$5.nml"
  printf " wout_file = 'wout_%s.nc' /\n" "$5" >> "$5.nml"
  "$nested" --config "$5.nml" > "$5.txt"
}
nested=$1
growth() {
  printf "&stability equilibrium = 'wout_%s.nc', mass_density = 3.34e-7,\n" "$1" > "mhd_$1.nml"
  printf " problem = 'ideal', rows = 0,0,5, 5,-6,6, -5,-6,6,\n" >> "mhd_$1.nml"
  printf ' cells = 16, free = T, nvt = 48, nvz = 48 /\n' >> "mhd_$1.nml"
  "$2" "mhd_$1.nml" > "mhd_$1.txt"
  printf "&vertical equilibrium = 'wout_%s.nc', density = 1e20, ion_mass = 2.0114 /\n" "$1" \
    > "vertical_$1.nml"
  "$3" "vertical_$1.nml" > "vertical_$1.txt"
  mhd=$(awk '/^growth rate/ {print $3; f = 1} /^stable/ {print 0; f = 1} END {if (!f) exit 1}' \
    "mhd_$1.txt")
  model=$(awk '/^growth rate \[1\/s\]/ {print $4; f = 1} END {if (!f) exit 1}' "vertical_$1.txt")
  echo "$1: ideal MHD $mhd 1/s, straight ellipse $model 1/s"
}
equilibrium 5 1.6 0.15 0.3 weak
equilibrium 5 1.6 0.15 0.2 strong
growth weak "$2" "$3"
awk -v a="$mhd" -v b="$model" 'BEGIN {exit !(a > 5e3 && a < 1e4 && b/a > 0.8 && b/a < 1)}'
growth strong "$2" "$3"
awk -v a="$mhd" -v b="$model" 'BEGIN {exit !(a == 0 && b == 0)}'
# Rotating ellipse without net current: transform nfp d^2/(1 + d^2), and a tokamak
equilibrium 2 1.0 0.13 0.03324 vacuum
equilibrium 1 1.6 0.0 0.3 tokamak
"$4" surfaces wout_vacuum.nc wout_tokamak.nc
