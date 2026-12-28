#!/bin/sh
# Equilibrium with 3 % beta on the axis for test_boozer_mc: the rotating ellipse with pressure and more harmonics, so
# that the radial covariant component of B matters. Usage: check_boozer_mc.sh NESTED DECK
set -e
sed -e "s/map_mpol = 3, map_ntor = 1/map_mpol = 6, map_ntor = 3, pressure = 5000, -5000/" \
    -e "s/wout_ellipse/wout_boozer_mc/" "$2" > boozer_mc.nml
"$1" --config boozer_mc.nml > boozer_mc.txt
