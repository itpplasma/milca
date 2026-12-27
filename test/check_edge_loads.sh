#!/bin/sh
# Loads by cause of edge_divertor: every source arrives on the closed wall.
# Usage: check_edge_loads.sh EDGE_DIVERTOR CASE
set -e
"$1" --config "$2"
awk -F, '
  function off(a, b) {return a/b > 1.0001 || a/b < 0.9999}
  NR > 1 {sum[$1] += $3; share[$1] += $4; peak[$1] = $5 > peak[$1] ? $5 : peak[$1]}
  END {
    print sum["neutron"], sum["radiation"], sum["ion"] + sum["electron"], share["alpha"] + share["alpha_confined"], peak["neutron"]
    if (off(sum["neutron"], 0.8*sum["fusion_power"]) || off(sum["fusion_power"], 500e6)) exit 1
    if (off(sum["radiation"], 47e6) || off(sum["ion"] + sum["electron"], 60e6)) exit 1
    # slowing down takes less than a thousandth of the energy in 0.2 ms
    if (share["alpha"] + share["alpha_confined"] > 1.0001 || share["alpha"] + share["alpha_confined"] < 0.995) exit 1
  }' edge-divertor-loads/L01_loads_summary.csv
