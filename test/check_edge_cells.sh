#!/bin/sh
# Plasma on cells along the surfaces from a file, with the conditions of check_edge_domain.sh at the
# sides of the cells: density, one temperature per species and the power given at the inner surface, a
# share of n c_s out of the outer one. First with fluid atoms, then with atoms as particles that see
# the plasma of their cell, with synthetic rates. The power and the particles balance, and every
# cell of the inner ring has the state given.
# Usage: check_edge_cells.sh EDGE_TRANSPORT CASE MAKE_EDGE_CELLS
set -e
dir=edge-cells
. "$(dirname "$0")/edge_rates.sh"
"$3" "$2" $dir/cells.txt
files="'$dir/scd.dat', '$dir/acd.dat', '$dir/plt.dat', '$dir/prb.dat', '$dir/ccd.dat'"
plasma="power_w = 2e5, 3e5, potential = .true., drifts = 1, drift_rho = 0, d_current_m2_s = 0.05"
plasma="$plasma, inner_density_m3 = 3e19, side_leak = 1.5e-3, 1.5e-2, density_edge_m3 = 1e19"
plasma="$plasma, d_core_m2_s = 1, d_edge_m2_s = 1, chi_core_m2_s = 2, 1, chi_edge_m2_s = 2, 1"
plasma="$plasma, decay_m = 0, recycling = 1, pump = 0.05, atom_markers = 50000"
plasma="$plasma, atom_files = $files"
sed -e "s#power_w = .*#$plasma#; s#csv_dir = .*#csv_dir = '$dir', cells_file = '$dir/cells.txt'#" \
    -e "s/planes = .*/planes = 16, tolerance = 1e-4/; s/'X01'/'fluid'/" "$2" > $dir/fluid.nml
sed -e "s/'fluid'/'particles'/; s/atom_markers/atom_rounds = 14, atom_markers/" \
    -e "s#cells_file#start_csv = '$dir/fluid_nodes.csv', cells_file#" \
    $dir/fluid.nml > $dir/particles.nml
options="limit_form = 'harmonic', thermal_force_limited = T, coulomb_log_cold = T"
options="$options, low_collisionality = T, T, ion_impact = 'maxwellian', side_release = 'reflected'"
options="$options, reflection_files = '$dir/share.dat', '$dir/energy.dat'"
options="$options, side_files = '$dir/all.dat', '$dir/all-energy.dat'"
sed -i.bak "s#atom_rounds#$options, atom_rounds#" $dir/particles.nml
for name in fluid particles; do "$1" --config $dir/$name.nml > $dir/$name.log; done
awk -F, '
  FNR == 1 {f++}
  f < 3 && /^[a-z]/ {v[f, $1] = $2}
  # The 48 cells of the inner ring hold the density given and one temperature per species.
  f == 3 && /^ / && ($9/3e19 - 1)^2 < 1e-12 {
    n++
    if (n == 1) {held_e = $10; held_i = $11}
    if ($10 != held_e || $11 != held_i || $6 != 0) bad++
  }
  END {
    print "cells with the state of the inner surface", n, bad + 0
    if (n != 48 || bad) exit 1
    for (k = 1; k <= 2; k++) {
      print v[k, "power_balance"], v[k, "particle_balance"], v[k, "ions_inner_s"]
      if (!(v[k, "power_balance"]^2 < 1e-6 && v[k, "particle_balance"]^2 < 1e-6)) exit 1
    }
    # With fluid atoms the ions that enter, here also through the private surface, are those that the
    # wall and the inner surface keep.
    for (k = 1; k <= 2; k++) enter[k] = v[k, "ions_inner_s"] + v[k, "ions_entering_side_s"]
    a = enter[1]/v[1, "atoms_pumped_s"] - 1
    # The particles end at the wall, in the inner ring or as ions, as in check_edge_domain.sh.
    kept = (1 - v[2, "share_ionised_particles"])*(v[2, "ions_to_wall_s"] + v[2, "atoms_from_side_s"])
    q = (v[2, "atoms_pumped_s"] + v[2, "atoms_absorbed_inner_s"])/kept - 1
    b = enter[2]/kept - 1
    c = v[2, "atoms_from_side_s"]/(v[2, "ions_side_s"] + v[2, "ions_entering_side_s"]) - 1
    print "ions in over atoms kept, fluid, particles", a, b, "ends of the particles", q, c
    exit !(a*a < 1e-10 && q*q < 0.02^2 && b*b < 0.1^2 && c*c < 1e-10)
  }' $dir/fluid_summary.csv $dir/particles_summary.csv $dir/particles_nodes.csv
