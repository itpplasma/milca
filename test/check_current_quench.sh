#!/bin/sh
# The program on a tokamak and on a rotating ellipse, whose 3D surfaces of small elongation keep the
# flux per current of a circular torus. Usage: check_current_quench.sh NESTED QUENCH SOURCE
set -e
"$2" "$3/examples/disruption/iter.nml" > iter.txt
# About 60 % of the current converts (docs/disruption-runaways.md), at a numerical error below 1 %
awk '/^largest runaway current \[A\]/ {found = 1; if ($5 < 7.5e6 || $5 > 10e6 || $6 > 0.01*$5) exit 1}
  END {if (!found) exit 1}' iter.txt
"$1" --config "$3/test/data/rotating_ellipse.nml" > ellipse.txt
folds() {
  printf '&quench %s\n current = 1e6, wall_ratio = 1.2, hydrogen_density = 1e20,\n' "$1" > "$2.nml"
  printf ' hold_temperature = T, duration = 0.05 /\n' >> "$2.nml"
  "$3" "$2.nml" | awk '/^e-folds/ {print $NF}'
}
three=$(folds "equilibrium = 'wout_ellipse.nc'," ellipse "$2")
circle=$(folds "major_radius = 10, minor_radius = 1, field = 1," circle "$2")
echo "e-folds per MA, rotating ellipse and circle: $three $circle"
awk -v a="$three" -v b="$circle" 'BEGIN {exit !(a > 2 && a/b > 0.9 && a/b < 1.0)}'
