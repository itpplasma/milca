#!/bin/sh
# A plasma started from the nodes of a finished run on the same grid returns to it in few steps.
# Usage: check_edge_restart.sh EDGE_TRANSPORT CASE   CASE of edge_transport without flow
set -e
dir=edge-restart
mkdir -p $dir
plasma="power_w = 2e5, 2e5, particles_s = 1e23, density_edge_m3 = 2e19, density_axis_m3 = 5e19"
plasma="$plasma, d_core_m2_s = 1, d_edge_m2_s = 1, chi_edge_m2_s = 3, 3"
sed -e "s/power_w = .*/$plasma/; s/grid_nodes = .*/grid_nodes = 30, 50, tolerance = 1e-6/" \
    -e "s/planes = .*/planes = 16/; s/csv_dir = .*/csv_dir = '$dir'/; s/'X01'/'first'/" \
    "$2" > $dir/first.nml
sed -e "s/'first'/'again'/; s#csv_dir = .*#csv_dir = '$dir', start_csv = '$dir/first_nodes.csv'#" \
    $dir/first.nml > $dir/again.nml
"$1" --config $dir/first.nml > $dir/first.log
"$1" --config $dir/again.nml > $dir/again.log
awk -F, '
  /^[a-z]/ && FNR > 5 {if (FILENAME ~ /first_s/) a[$1] = $2; else b[$1] = $2}
  END {
    print "steps", a["newton_steps"], b["newton_steps"]
    if (!(b["newton_steps"] > 0 && b["newton_steps"] < 0.75*a["newton_steps"])) exit 1
    n = split("stored_energy_J te_axis_ev power_W_target_outer", key, " ")
    for (i = 1; i <= n; i++) {
      print key[i], a[key[i]], b[key[i]]
      d = a[key[i]] - b[key[i]]
      if (!(a[key[i]] > 0 && d*d < (1e-5*a[key[i]])^2)) exit 1
    }
  }' $dir/first_summary.csv $dir/again_summary.csv
awk -F, 'FNR > 1 {if (FILENAME ~ /first_n/) {n[FNR] = $9; u[FNR] = $12} else {
    if (($9 - n[FNR])^2 > (1e-4*n[FNR])^2 || ($12 - u[FNR])^2 > 1e-8) bad++; k++}}
  END {print k, "nodes", bad + 0, "differ"; exit !(k > 100 && bad == 0)}' \
    $dir/first_nodes.csv $dir/again_nodes.csv

# With a potential a plasma from a coarser grid is a start as well: the same solution as from a
# plasma at rest, in fewer steps.
for run in coarse:24,40 rest:30,50 finer:30,50; do
  name=${run%%:*}
  sed -e "s/'first'/'$name'/; s/power_w = /potential = .true., drifts = 1, power_w = /" \
      -e "s/grid_nodes = 30, 50/grid_nodes = ${run##*:}/" $dir/first.nml > $dir/$name.nml
done
sed -i.bak "s#csv_dir = .*#csv_dir = '$dir', start_csv = '$dir/coarse_nodes.csv'#" $dir/finer.nml
for name in coarse rest finer; do "$1" --config $dir/$name.nml > $dir/$name.log; done
awk -F, '
  /^[a-z]/ && FNR > 5 {if (FILENAME ~ /rest_s/) a[$1] = $2; else b[$1] = $2}
  END {
    print "steps with a potential", a["newton_steps"], b["newton_steps"]
    if (!(b["newton_steps"] > 0 && b["newton_steps"] < 0.75*a["newton_steps"])) exit 1
    d = a["stored_energy_J"] - b["stored_energy_J"]
    if (!(a["stored_energy_J"] > 0 && d*d < (1e-5*a["stored_energy_J"])^2)) exit 1
  }' $dir/rest_summary.csv $dir/finer_summary.csv
