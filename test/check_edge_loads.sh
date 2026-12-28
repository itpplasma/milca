#!/bin/sh
# Loads by cause of edge_divertor: every source arrives on the closed wall.
# Every sputtered atom ends once.
# Usage: check_edge_loads.sh EDGE_DIVERTOR CASE DATA
set -e
mkdir -p edge-divertor-loads
sed "s|DATA|$3|" "$2" > edge-divertor-loads/case.nml
"$1" --config edge-divertor-loads/case.nml
awk -F, '
  function off(a, b) {return a/b > 1.0001 || a/b < 0.9999}
  NR > 1 {sum[$1] += $3; share[$1] += $4; peak[$1] = $5 > peak[$1] ? $5 : peak[$1]}
  END {
    print sum["neutron"], sum["radiation"], sum["ion"] + sum["electron"] + sum["impurity"], share["alpha"] + share["alpha_confined"], peak["neutron"]
    if (off(sum["neutron"], 0.8*sum["fusion_power"]) || off(sum["fusion_power"], 500e6)) exit 1
    if (off(sum["radiation"], 47e6) || off(sum["ion"] + sum["electron"] + sum["impurity"], 60e6)) exit 1
    # slowing down takes less than a thousandth of the energy in 0.2 ms
    if (share["alpha"] + share["alpha_confined"] > 1.0001 || share["alpha"] + share["alpha_confined"] < 0.995) exit 1
  }' edge-divertor-loads/L01_loads_summary.csv
awk -F, '
  function off(a, b) {return a/b > 1.000001 || a/b < 0.999999}
  FILENAME ~ /loads_summary/ && FNR > 1 {gross += $7}
  FILENAME ~ /erosion_summary/ {q[$1] = $2}
  FILENAME ~ /erosion.csv/ && FNR > 1 {net += $11*$7}
  END {
    launched = q["sputtered_by_plasma"] + q["sputtered_by_wall_ions"] + q["roulette"]
    ends = q["deposited"] + q["reached_the_core"] + q["end_of_time"] + q["lost"]
    print gross, launched, ends, net
    if (off(gross, q["sputtered_by_plasma"]) || off(launched, ends)) exit 1
    # what the wall loses is what does not come back
    if (off(net + q["deposited"], q["sputtered_by_plasma"] + q["sputtered_by_wall_ions"])) exit 1
    if (!(q["deposited"] > 0.5*launched)) exit 1
  }' edge-divertor-loads/L01_loads_summary.csv edge-divertor-loads/L01_erosion_summary.csv \
    edge-divertor-loads/L01_erosion.csv
# with recycling R in place of a lost atom at each return, all atoms are ionised or pumped
awk -F, '
  function off(a, b) {return a/b > 1.000001 || a/b < 0.999999}
  FILENAME ~ /summary/ {q[$1] = $2}
  FILENAME ~ /neutrals.csv/ && FNR > 1 {ions += $4*$6}
  END {
    print q["atoms_from_the_wall_s"], ions, q["pumped_s"], q["share_ionised_in_the_closed_region"]
    if (off(q["atoms_from_the_wall_s"], 0.99*q["ions_to_the_wall_s"])) exit 1
    if (off(ions + q["pumped_s"] + q["end_of_time_s"], q["atoms_from_the_wall_s"])) exit 1
    if (!(q["pumped_s"] > 0) || q["pumped_s"] > 0.05*ions) exit 1
  }' edge-divertor-loads/L01_neutrals_summary.csv edge-divertor-loads/L01_neutrals.csv
