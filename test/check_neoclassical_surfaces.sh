#!/bin/sh
# Program from an equilibrium file to current and fluxes in SI units. The expected values are those of 2026-12-27. The
# same program then agreed with SFINCS on three stellarators (benchmarks/neoclassical-surfaces). The field on the axis is
# 0.65 T, so that a wrong unit of the field changes the fluxes. Usage: check_neoclassical_surfaces.sh NESTED SURFACES DECK
set -e
"$1" --config "$3" > equilibrium.txt
cat > surfaces.nml <<'N'
&neoclassical equilibrium = 'wout_bootstrap.nc', s = 0.5
  density = 5e19, -4e19, electron_temperature = 1000, -800, ion_temperature = 1000, -800
  options%ntheta = 15, options%legendre = 30, options%elements = 5, options%logarithms = 17, 17 /
N
"$2" surfaces.nml > surfaces.txt
tail -n 1 surfaces.txt | awk 'function off(x, y) {return x/y < 0.99 || x/y > 1.01}
  {print "current and fluxes", $2, $5, $6, $7, $8
   if (off($2, -4.067e4) || off($5, 3.576e18) || off($6, 3.599e18) || off($7, 1122) || off($8, 1.156e4)) exit 1}'
