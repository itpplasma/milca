#!/bin/sh
# One toroidal number of a tokamak on a third of its period against the whole torus, which a second,
# decoupled n enforces. Usage: check_stability_period.sh NESTED STABILITY SOURCE
set -e
mkdir -p output
"$1" --config "$3/test/edge_kink.nml" > equilibrium.txt
modes() {
  printf "&stability equilibrium = 'wout_kink.nc', mass_density = 3e-7, cells = 8,\n rows = %s,\n" "$1" > modes.nml
  printf ' free = T, nvt = 96, nvz = %s, ntheta = 64 /\n' "$2" >> modes.nml
  "$STABILITY" modes.nml
}
STABILITY=$2
modes '-2,1,10' 8 > third.txt
modes '-2,1,10, -1,40,40' 24 > torus.txt
grep 'unknowns' third.txt torus.txt
cat third.txt torus.txt | awk '/unknowns/ {unknowns[++k] = $NF} /^growth rate/ {rate[k] = $3}
  END {print "growth rates", rate[1], rate[2]
    exit !(rate[2] > 5e4 && (rate[1]/rate[2] - 1)^2 < 1e-6 && 2*unknowns[1] < unknowns[2])}'
