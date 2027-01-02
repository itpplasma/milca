#!/bin/sh
# Plasma between two magnetic surfaces with the inner boundary of an edge code: density, one
# temperature per species and the power given there, a share of n c_s out of the outer one. First
# with fluid atoms, then with atoms as particles, with synthetic rates. Density and temperatures
# are those asked for, the area of the outer boundary is that of its surface, and the ions that
# enter are the atoms that the inner boundary and the wall keep. The particles have the limits, the
# thermal force and the impact of the ions of an edge code, and its atoms from the outer boundary,
# which reflects every ion with its energy, 2 T_i on average where the heat leaves as
# side_leak(2)/side_leak(1) T_i per ion without drifts. 5000 particles carry it with a scatter of 1 %.
# Usage: check_edge_domain.sh EDGE_TRANSPORT CASE   CASE of edge_transport without flow
set -e
dir=edge-domain
. "$(dirname "$0")/edge_rates.sh"
files="'$dir/scd.dat', '$dir/acd.dat', '$dir/plt.dat', '$dir/prb.dat', '$dir/ccd.dat'"
plasma="power_w = 2e5, 3e5, potential = .true., drifts = 1, drift_rho = 0, d_current_m2_s = 0.05"
plasma="$plasma, inner_at_m = 2.06, 0, outer_at_m = 2.25, 0, private_at_m = 1.46, -1.06"
plasma="$plasma, inner_density_m3 = 3e19, side_leak = 1.5e-3, 1.5e-2, density_edge_m3 = 1e19"
plasma="$plasma, d_core_m2_s = 1, d_edge_m2_s = 1, chi_core_m2_s = 2, 1, chi_edge_m2_s = 2, 1"
plasma="$plasma, decay_m = 0, recycling = 1, pump = 0.05, atom_markers = 50000"
plasma="$plasma, atom_files = $files"
sed -e "s#power_w = .*#$plasma#; s/grid_nodes = .*/grid_nodes = 40, 64, tolerance = 1e-4/" \
    -e "s/planes = .*/planes = 16/; s/csv_dir = .*/csv_dir = '$dir'/; s/'X01'/'fluid'/" \
    "$2" > $dir/fluid.nml
sed -e "s/'fluid'/'particles'/; s/atom_markers/atom_rounds = 14, atom_markers/" \
    -e "s#csv_dir = .*#csv_dir = '$dir', start_csv = '$dir/fluid_nodes.csv'#" \
    $dir/fluid.nml > $dir/particles.nml
# Shares of particles and energy that the wall reflects, R = 1 - (1 - R0) cos(angle).
reflect() {
  printf '# quantity: particle_reflection\n# process: %s\n# source: synthetic\n# x: eV\n# y: 1\n' $1 | \
    sed "s/particle_reflection/$1_reflection/"
  printf '# second: deg\n# second_values: 0 30 60 85\n'
  awk -v r="$2" 'BEGIN {c[1] = 1; c[2] = 0.866; c[3] = 0.5; c[4] = 0.087
    for (e = 1; e <= 10000; e *= 10) {
      printf "%g", e; for (k = 1; k <= 4; k++) printf " %.5f", r < 1 ? 1 - (1 - r/e^0.1)*c[k] : 1
      print ""}}'
}
reflect particle 1 > $dir/all.dat; reflect energy 1 > $dir/all-energy.dat
reflect particle 0.5 > $dir/share.dat; reflect energy 0.3 > $dir/energy.dat
options="limit_form = 'harmonic', thermal_force_limited = T, coulomb_log_cold = T"
options="$options, low_collisionality = T, T, ion_impact = 'maxwellian', side_release = 'reflected'"
options="$options, reflection_files = '$dir/share.dat', '$dir/energy.dat'"
options="$options, side_files = '$dir/all.dat', '$dir/all-energy.dat'"
sed -i "s#atom_rounds#$options, atom_rounds#" $dir/particles.nml
# One round from its end without drifts, which carry ions out with the temperature of their cell.
sed -e "s/'particles'/'still'/; s/drifts = 1/drifts = 0/; s/atom_rounds = [0-9]*/atom_rounds = 1/" \
    -e "s#start_csv = '[^']*'#start_csv = '$dir/particles_nodes.csv'#" \
    $dir/particles.nml > $dir/still.nml
for name in fluid particles still; do "$1" --config $dir/$name.nml > $dir/$name.log; done
# Plasma and particles approach each other slowly: with 800000 particles the ions that enter still
# exceed those kept by 4.7 % after 10 rounds. 50000 particles add a scatter of about 2.5 %.
awk -F, '
  FNR == 1 {f++}
  f < 3 && /^[a-z]/ {v[f, $1] = $2}
  # Plasma at rest behind the strip has one density and one temperature per species.
  f == 3 && /^ / && $5 < v[2, "inner_rho"] && $6 == 0 && $12 == 0 {
    n++
    if (n == 1) {held_n = $9; held_e = $10; held_i = $11}
    if ($9 != held_n || $10 != held_e || $11 != held_i) bad++
  }
  # Straight line through ln n around the inner surface, whose value there is that asked for.
  f == 3 && /^ / && $6 == 0 && ($5 - v[2, "inner_rho"])^2 < 0.03^2 {
    x = $5 - v[2, "inner_rho"]; y = log($9/3e19)
    s0++; sx += x; sxx += x*x; sy += y; sxy += x*y; te += $10; ti += $11
  }
  END {
    te /= s0; ti /= s0
    at = (sxx*sy - sx*sxy)/(s0*sxx - sx*sx)
    print "ln of the density at the inner surface over that asked for", at, s0
    if (!(s0 > 20 && at*at < 0.01^2)) exit 1
    for (k = 1; k <= 2; k++) {
      print v[k, "power_balance"], v[k, "particle_balance"], v[k, "ions_inner_s"]
      if (!(v[k, "power_balance"]^2 < (k == 1 ? 1e-3 : 0.03)^2)) exit 1
      # What enters differs from the powers given by T per particle of E x B
      # (docs/transport-3d.md), and E x B carries no more particles than enter in all.
      ev = 1.602e-19*v[k, "ions_inner_s"]
      e = v[k, "power_W_electrons_inner"] - 2e5; i = v[k, "power_W_ions_inner"] - 3e5
      print "power beside that given", e, i, "bound", ev*te, ev*ti
      if (!(e*e < (k == 1 ? 1e4 : ev*te)^2 && i*i < (k == 1 ? 1e4 : ev*ti)^2)) exit 1
    }
    # The ions balance with those that the particles make, and the particles by themselves.
    if (!(v[2, "particle_balance"]^2 < 1e-3^2)) exit 1
    q = v[2, "atoms_pumped_s"] + v[2, "atoms_absorbed_inner_s"]
    q = q/((1 - v[2, "share_ionised_particles"])*(v[2, "ions_to_wall_s"] + v[2, "ions_side_s"])) - 1
    print "kept by wall and inner boundary", q
    if (!(q*q < 0.02^2)) exit 1
    a = v[1, "ions_inner_s"]/v[1, "atoms_pumped_s"] - 1
    b = v[2, "ions_inner_s"]/((1 - v[2, "share_ionised_particles"])* \
      (v[2, "ions_to_wall_s"] + v[2, "ions_side_s"])) - 1
    c = v[2, "atoms_from_side_s"]/v[2, "ions_side_s"] - 1
    d = v[2, "power_W_atoms_from_side"]/(2*v[2, "power_W_ions_side"]/10) - 1
    print n, bad + 0, te, ti, a, b, v[2, "atoms_absorbed_inner_s"]/v[2, "ions_inner_s"], c, d
    exit !(n > 20 && !bad && a*a < 1e-10 && b*b < 0.1^2 && c*c < 1e-10 && d > -0.04)
  }' $dir/fluid_summary.csv $dir/particles_summary.csv $dir/particles_nodes.csv
awk -F, '{v[$1] = $2} END {
  d = v["power_W_atoms_from_side"]/(2*v["power_W_ions_side"]/10) - 1
  print "energy of the reflected ions over 2 T_i", d
  exit !(v["ions_side_s"] > 0 && d*d < 0.04^2)}' $dir/still_summary.csv
