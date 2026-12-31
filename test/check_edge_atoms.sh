#!/bin/sh
# Plasma with atoms as particles, started from the plasma with fluid atoms and again from its own
# result, with synthetic rates. The power and the particles of both balance and both agree.
# Usage: check_edge_atoms.sh EDGE_TRANSPORT CASE   CASE of edge_transport without flow
set -e
dir=edge-atoms
mkdir -p $dir
# log10 of rates in cm3/s and W cm3 in the layout of ADF11 for the temperatures 1 to 10^4 eV.
rate() {
  awk -v kind="$1" -v named="$2" 'BEGIN {
    print "    1    4    9    1    1     /SYNTHETIC/       /GCR PROJECT/"
    line = sprintf("%80s", ""); gsub(/ /, "-", line); print line
    printf "%10.5f%10.5f%10.5f%10.5f\n", 10, 12, 14, 16
    for (i = 0; i < 9; i++) printf "%10.5f%s", i/2, (i%8 == 7 || i == 8) ? "\n" : ""
    print "------------/ IPRT= 1  / IGRD= 1  /--------/ Z1= 1   / DATE= 01/01/26"
    for (i = 0; i < 9; i++) {
      t = 10^(i/2); l = log(10)
      if (kind == "scd") y = log(3e-8*exp(-13.6/t)*(t/(t + 10)))/l
      if (kind == "acd") y = log(3e-13/sqrt(t))/l
      if (kind == "plt") y = log(3e-26*exp(-10.2/t))/l
      if (kind == "prb") y = log(1e-32*sqrt(t))/l
      if (kind == "ccd") y = log(1e-8*t^0.3)/l
      printf "%12.6f%12.6f%12.6f%12.6f\n", y, y, y, y
    }
    print "C" substr(line, 2)
  }' > $dir/$1.dat
}
for kind in scd acd plt prb ccd; do rate $kind; done
plasma="power_w = 2e5, 2e5, particles_s = 1e22, density_edge_m3 = 2e19, density_axis_m3 = 5e19"
plasma="$plasma, d_core_m2_s = 1, d_edge_m2_s = 1, chi_edge_m2_s = 3, 3, recycling = 0.5"
files="'$dir/scd.dat', '$dir/acd.dat', '$dir/plt.dat', '$dir/prb.dat', '$dir/ccd.dat'"
plasma="$plasma, atom_markers = 50000, atom_files = $files"
sed -e "s#power_w = .*#$plasma#; s/grid_nodes = .*/grid_nodes = 30, 50, tolerance = 1e-4/" \
    -e "s/planes = .*/planes = 16/; s/csv_dir = .*/csv_dir = '$dir'/; s/'X01'/'fluid'/" \
    "$2" > $dir/fluid.nml
start() {
  sed -e "s/'fluid'/'$2'/; s/atom_markers/atom_rounds = 4, atom_markers/" \
      -e "s#csv_dir = .*#csv_dir = '$dir', start_csv = '$dir/$1_nodes.csv'#" \
      $dir/fluid.nml > $dir/$2.nml
}
start fluid particles
start particles again
for name in fluid particles again; do "$1" --config $dir/$name.nml > $dir/$name.log; done
# After four rounds the plasma still changes by 1.3 % in a round, and 50000 particles scatter by
# 0.5 %.
awk -F, '
  /^[a-z]/ && FNR > 5 {v[FILENAME, $1] = $2}
  END {
    a = ARGV[1]; b = ARGV[2]
    for (k = 1; k <= 2; k++) {
      f = ARGV[k]
      print f, v[f, "stored_energy_J"], v[f, "power_balance"], v[f, "particle_balance"]
      if (!(v[f, "power_balance"]^2 < 0.03^2 && v[f, "particle_balance"]^2 < 0.03^2)) exit 1
    }
    d = v[a, "stored_energy_J"]/v[b, "stored_energy_J"] - 1
    exit !(d*d < 0.03^2)
  }' $dir/particles_summary.csv $dir/again_summary.csv
