#!/bin/sh
# Program neutron_load on the examples. Usage: check_neutron_load.sh NESTED LOAD SOURCE CASE FACTOR MEAN
# Accepted version of 2026-12-27 of the peaking factor and the mean load [MW/m^2]
set -e
"$1" --config "$3/examples/pellet/$4_equilibrium.nml" > equilibrium.txt
"$2" "$3/examples/neutron-load/$4.nml" | tee load.txt
awk -v factor="$5" -v mean="$6" '
  function off(a, b) {return a/b > 1.01 || a/b < 0.99}
  /^load of the whole wall/ {found++; if ($11^2 > 1e-4) exit 1}
  /^mean load/ && !seen {found++; seen = 1; if (off($4, mean)) exit 1}
  /^peaking factor/ && !again {found++; again = 1; if (off($3, factor)) exit 1}
  END {if (found != 3) exit 1}' load.txt
