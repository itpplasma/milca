#!/bin/sh
# Without loop voltage the current of a tokamak decays to its bootstrap current, which nested_equilibrium
# computes from the same profiles by a radial integral. Usage: check_current_diffusion.sh NESTED DIFFUSION DECK
set -e
"$1" --config "$3" > bootstrap.txt
cat > diffusion.nml <<'N'
&diffusion equilibrium = 'wout_bootstrap.nc', resistivity = 5e-8, duration = 500, outputs = 5
  hold_current = F, loop_voltage = 0
  density = 5e17, electron_temperature = 2900, -2899, ion_temperature = 2900, -2899 /
N
"$2" diffusion.nml > diffusion.txt
expected=$(awk '/^bootstrap: equilibria/ {gsub(",", ""); i = $6} END {print i}' bootstrap.txt)
tail -n 1 diffusion.txt | awk -v e="$expected" '{print "current and reference [A]", $2, e
  if (!(e > 0) || $2/e < 0.997 || $2/e > 1.003) exit 1}'
