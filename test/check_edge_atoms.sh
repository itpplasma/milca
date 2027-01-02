#!/bin/sh
# Plasma with atoms as particles, started from the plasma with fluid atoms and again from its own
# result, with synthetic rates. The power and the particles of both balance and both agree. Then
# the same with molecules from the wall: what these and the atoms bring to the wall is the same
# in the balance of the plasma and in that of the particles. Last with carbon from the wall, whose
# atoms and ions all come back to it.
# Usage: check_edge_atoms.sh EDGE_TRANSPORT CASE   CASE of edge_transport without flow
set -e
dir=edge-atoms
. "$(dirname "$0")/edge_rates.sh"
# ln of rates in cm3/s, falling with T below e0 eV, in the layout of AMJUEL.
fit() {
  awk -v name="$1" -v k="$2" -v e0="$3" 'BEGIN {
    printf "\\subsection{\nReaction %s $X$ }\n", name
    for (j = 0; j < 9; j += 3) {
      printf "        E-Index: %d %d %d\n  T-Index:\n", j, j + 1, j + 2
      for (i = 0; i < 9; i++) {
        c = 0
        if (i == 0) c = log(k) - e0/10
        if (i == 1) c = e0/20
        printf "%d %.9E %.9E %.9E\n", i, j ? 0 : c, 0, 0
      }
    }
  }'
}
{
  printf '\\section{H.2 : Fits}\n\\subsection{\nReaction 3.2.3 $X$ }\n  b0 -2.1E+01  b1 5.0E-01  b2 0.0\n'
  printf '\\section{H.3 : Fits}\n'; fit 0.3D 5e-9 0
  printf '\\section{H.4 : Fits}\n'
  fit 2.2.9 3e-8 15; fit 2.2.5g 1e-8 10; fit 2.2.10 3e-9 20; fit 2.2.12 1e-7 5; fit 2.2.11 1e-8 15
  fit 2.2.14 1e-8 0
} > $dir/molecules.tex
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
sed -e "s/'again'/'molecules'/; s#atom_markers#molecule_file = '$dir/molecules.tex', atom_markers#" \
    $dir/again.nml > $dir/molecules.nml
# The power to the wall needs more rounds than the plasma, and 50000 particles scatter it by 3 %.
sed -e "s/'molecules'/'settled'/; s/atom_markers = 50000/atom_markers = 300000/" \
    -e "s#start_csv = .*#start_csv = '$dir/molecules_nodes.csv'#" \
    $dir/molecules.nml > $dir/settled.nml
# Six charges of carbon, ionised above a third of their energy of ionisation.
carbon() {
  awk -v kind="$1" 'BEGIN {
    split("11.3 24.4 47.9 64.5 392 490", level, " ")
    print "    6    4    9    1    6     /SYNTHETIC/       /GCR PROJECT/"
    line = sprintf("%80s", ""); gsub(/ /, "-", line); print line
    printf "%10.5f%10.5f%10.5f%10.5f\n", 10, 12, 14, 16
    for (i = 0; i < 9; i++) printf "%10.5f%s", i/2, (i%8 == 7 || i == 8) ? "\n" : ""
    for (k = 1; k <= 6; k++) {
      print "------------/ IPRT= 1  / IGRD= 1  /--------/ Z1= " k "   / DATE= 01/01/26"
      for (i = 0; i < 9; i++) {
        t = 10^(i/2); l = log(10)
        if (kind == "scd") y = log(1e-7/k^2*exp(-level[k]/t))/l
        if (kind == "acd") y = log(1e-12*k/sqrt(t))/l
        if (kind == "plt") y = log(1e-25/k^2*exp(-level[k]/3/t))/l
        if (kind == "prb") y = log(1e-31*k^2*sqrt(t))/l
        printf "%12.6f%12.6f%12.6f%12.6f\n", y, y, y, y
      }
    }
    print "C" substr(line, 2)
  }' > $dir/$1_c.dat
}
for kind in scd acd plt prb; do carbon $kind; done
files="'$dir/scd_c.dat', '$dir/acd_c.dat', '$dir/plt_c.dat', '$dir/prb_c.dat'"
sed -e "s/'again'/'carbon'/" \
    -e "s#atom_markers#carbon_wall = T, impurity_charge = 6, impurity_files = $files, atom_markers#" \
    $dir/again.nml > $dir/carbon.nml
for name in fluid particles again molecules settled carbon; do "$1" --config $dir/$name.nml > $dir/$name.log; done
# A run that ends after two rounds and goes on does what one without a break does. What one round
# leaves to the next shows in the nodes and in the carbon.
sed -e "s/'carbon'/'broken'/; s/atom_rounds = 4/atom_rounds = 2/" $dir/carbon.nml > $dir/broken.nml
sed -e "s/'carbon'/'broken'/; s/tolerance/continue_rounds = T, tolerance/" $dir/carbon.nml > $dir/rest.nml
rm -f $dir/broken_rounds.dat
"$1" --config $dir/broken.nml > $dir/broken.log
"$1" --config $dir/rest.nml > $dir/rest.log
grep -q 'goes on after round *2' $dir/rest.log
for kind in nodes carbon; do
  awk -F, -v kind=$kind '
    FNR > 1 {for (i = 9; i <= (kind == "nodes" ? 11 : 13); i++)
      if (NR == FNR) a[FNR, i] = $i; else {
        d = $i - a[FNR, i]; s = $i + a[FNR, i]
        if (d < 0) d = -d
        if (s > 0 && $i > 1e10 || kind == "nodes") if (2*d/s > most) most = 2*d/s
        n++}}
    END {print kind, "after a break differ by", most + 0; exit !(n > 1000 && most < 1e-3)}' \
    $dir/carbon_$kind.csv $dir/broken_$kind.csv
done
# From a settled plasma one round with few particles and the last five are left of twenty.
sed -e "s/'again'/'short'/; s/atom_rounds = 4/atom_rounds = 20, rounds_settled = 0.3, early_markers = 20000/" \
    -e "s/atom_markers = 50000/atom_markers = 300000/" $dir/again.nml > $dir/short.nml
"$1" --config $dir/short.nml > $dir/short.log
[ "$(grep -c 'atoms as particles, change' $dir/short.log)" = 6 ]
awk -F, '
  /^[a-z]/ && FNR > 5 {v[FILENAME, $1] = $2}
  END {
    d = v[ARGV[1], "stored_energy_J"]/v[ARGV[2], "stored_energy_J"] - 1
    print "energy after the settled rounds", d
    exit !(d*d < 0.03^2)
  }' $dir/short_summary.csv $dir/again_summary.csv
# A break keeps the round that settled, which leaves three more after the third one. It also keeps the
# last change: below 0.05 the next round solves for the steady plasma at once, with a step of 1e4 s.
sed -e "s/'short'/'part'/; s/atom_rounds = 20/atom_rounds = 3/" $dir/short.nml > $dir/part.nml
sed -e "s/'short'/'part'/; s/tolerance/continue_rounds = T, tolerance/" $dir/short.nml > $dir/left.nml
sed -e "s/'short'/'more'/; s/atom_rounds = 20, rounds_settled = 0.3/atom_rounds = 7/" \
    -e "s/tolerance/continue_rounds = T, tolerance/" $dir/short.nml > $dir/more.nml
rm -f $dir/part_rounds.dat
cp $dir/short_rounds.dat $dir/more_rounds.dat
for name in part left more; do "$1" --config $dir/$name.nml > $dir/$name.log; done
[ "$(grep -c 'atoms as particles, change' $dir/left.log)" = 3 ]
cat $dir/short.log $dir/more.log | awk '
  /goes on after round/ {on = 1}
  /atoms as particles, change/ {change = $6; fresh = 1}
  on && fresh && /^ newton +1 / {print "change before the break and step after it", change, $9
    found = change < 0.05 && $9 > 1e3; fresh = 0}
  END {exit !found}'
# Both balances of carbon hold in every round, that of its charges up to the last change of their
# iteration, 0.1 %. The fuel comes from the last plasma, carbon from the mean of the rounds.
awk -F, '
  /^[a-z]/ && FNR > 5 {v[$1] = $2}
  END {
    from = v["carbon_chemical_s"] + v["carbon_by_ions_s"] + v["carbon_by_carbon_ions_s"] + v["carbon_by_atoms_s"]
    a = from/(v["carbon_atoms_to_wall_s"] + v["carbon_ionised_s"]) - 1
    b = (v["carbon_ions_to_wall_s"] + v["carbon_ions_side_s"])/v["carbon_ionised_s"] - 1
    c = v["carbon_chemical_s"]/v["ions_to_wall_s"]/0.035 - 1
    print "carbon", from, a, b, c, v["power_balance"], v["particle_balance"], v["carbon_radiation_W"]
    exit !(from > 0 && a*a < 1e-3^2 && b*b < 3e-3^2 && c*c < 0.05^2 && v["power_balance"]^2 < 0.03^2 && \
      v["particle_balance"]^2 < 0.03^2 && v["radiation_W_impurity"] > v["carbon_radiation_W"])
  }' $dir/carbon_summary.csv
# After four rounds the plasma still changes by 1.3 % in a round, and 50000 particles scatter by
# 0.5 %.
awk -F, '
  /^[a-z]/ && FNR > 5 {v[FILENAME, $1] = $2}
  END {
    a = ARGV[1]; b = ARGV[2]
    for (k = 1; k <= 3; k++) {
      f = ARGV[k]
      print f, v[f, "stored_energy_J"], v[f, "power_balance"], v[f, "particle_balance"]
      if (!(v[f, "power_balance"]^2 < 0.03^2 && v[f, "particle_balance"]^2 < 0.03^2)) exit 1
    }
    c = v[f, "power_W_atoms_to_wall"]/v[f, "power_W_atoms_to_wall_particles"] - 1
    print v[f, "ions_of_molecules_s"]/v[f, "ionisation_s"], c
    if (!(c*c < 0.03^2 && v[f, "ions_of_molecules_s"] > 0.02*v[f, "ionisation_s"])) exit 1
    d = v[a, "stored_energy_J"]/v[b, "stored_energy_J"] - 1
    exit !(d*d < 0.03^2)
  }' $dir/particles_summary.csv $dir/again_summary.csv $dir/settled_summary.csv
