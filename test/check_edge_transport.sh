#!/bin/sh
# Heat of edge_transport: all of it arrives at the wall, most of it at the targets, and one
# dimension gives the same axis as two.
# Usage: check_edge_transport.sh EDGE_TRANSPORT CASE
set -e
"$1" --config "$2"
awk -F, '
  function off(a, b, tol) {return a/b > 1 + tol || a/b < 1 - tol}
  /^[a-z]/ {v[$1] = $2}
  END {
    wall = v["power_W_side"] + v["power_W_wall"] + v["power_W_target_inner"] + v["power_W_target_outer"]
    targets = v["power_W_target_inner"] + v["power_W_target_outer"]
    print wall, targets/wall, v["te_axis_1d_ev"]/v["te_axis_ev"], v["ti_axis_1d_ev"]/v["ti_axis_ev"]
    if (off(wall, 4e6, 1e-9)) exit 1
    if (targets < 0.9*wall) exit 1
    if (off(v["te_axis_1d_ev"], v["te_axis_ev"], 0.05)) exit 1
    if (off(v["ti_axis_1d_ev"], v["ti_axis_ev"], 0.05)) exit 1
  }' edge-transport/X01_summary.csv
