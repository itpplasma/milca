#!/bin/sh
# Numerical errors printed by dk_ambipolar_profile and dk_energy_table in a field without symmetry: they hold the
# distance to a finer solution, also if one direction alone is coarse, and both programs, which reach the fluxes by the
# system of both species and by a quadrature over the energy, agree within them.
# Usage: check_dk_programs.sh AMBIPOLAR_PROFILE ENERGY_TABLE
set -e
# Boozer file of |B|/B00 = 1 - 0.08 cos(theta) sqrt(s) - 0.05 cos(theta - 3 zeta) sqrt(s), iota = 0.8, G = 15 T m
awk 'BEGIN {
  print "CC synthetic"; print " m0b n0b nsurf nper flux/[Tm^2] a/[m] R/[m]"; print " 1 1 5 3 -2.35 0.5 5.0"
  for (k = 1; k <= 5; k++) {s = k/6; e = sqrt(s)
    print " s iota curr_pol/nper curr_tor pprime sqrt g(0,0)"; print " [A] [A] dp/ds,[Pa] (dV/ds)/nper"
    printf "%.12e 0.8 -2.5e7 0.0 0.0 0.0\n", s
    print " m n r/[m] z/[m] (phib-phi)*nper/twopi bmn/[T]"
    printf "0 -1 0.0 0.0 0.0 0.0\n0 0 5.0 0.0 0.0 3.0\n0 1 0.0 0.0 0.0 0.0\n"
    printf "1 -1 0.0 0.0 0.0 0.0\n1 0 %.12e %.12e 0.0 %.12e\n1 1 0.0 0.0 0.0 %.12e\n", e/2, e/2, -0.24*e, -0.15*e}}' > field.bc
echo '0.7 1e20 -1.2e20 500 -800 600 -1000' > plasma.txt
run() { # NAME THETA ZETA LEGENDRE ELEMENTS ERRORS
  cat > $1.nml <<N
&ambipolar_profile boozer_file = 'field.bc', profile_file = 'plasma.txt', n_theta = $2, n_zeta = $3, n_leg = $4,
  nelem = $5, er_list = -4000, -2500, -1000, -200, tolerance = 0.01, errors = $6 /
N
  "$PROFILE" $1.nml > $1.txt
}
PROFILE=$1
run base 13 11 24 6 T
run angles 7 5 24 6 T
run legendre 13 11 12 6 T
run fine 17 15 34 8 F
# Fluxes of a file at the root: the last line scan
for case in base angles legendre; do
awk -v name=$case 'FNR == 1 {f++} $1 == "scan" {for (i = 1; i <= 5; i++) v[f, i] = $(i < 2 ? 3 : i + 4)}
  $1 == "root" {root[f] = $3; n[f]++} $1 == "error" {for (i = 1; i <= 5; i++) band[i] = $(i + 3)}
  END {v[1, 1] = root[1]; v[2, 1] = root[2]
    for (i = 1; i <= 5; i++) {d = v[1, i] - v[2, i]; if (d < 0) d = -d
      print name, i, v[2, i], "distance", d, "printed error", band[i]
      if (d > band[i] || !(band[i] > 0) || name == "base" && band[i]^2 > 0.04*v[2, i]^2) bad = 1}
    exit bad || n[1] != 1 || n[2] != 1}' $case.txt fine.txt
done
root=$(awk '$1 == "root" {print $3}' base.txt)
table() { # NAME LEGENDRE POINTS
  echo "&energy_table boozer_file = 'field.bc', profile_file = 'plasma.txt', n_theta = 13, n_zeta = 11, n_leg = $2," \
    "panels = 4, points = $3, er = $root /" > $1.nml
  "$TABLE" $1.nml > $1.txt
}
TABLE=$2
table energies 24 4
table few 24 2
awk 'FNR == 1 {f++} f == 1 && $1 == "error" {g[1] = $5 + $6; g[2] = $7 + $8}
  f == 1 && $1 == "scan" {for (i = 1; i <= 4; i++) v[i] = $(i + 5)} f == 1 && $1 == "error" {for (i = 1; i <= 4; i++) band[i] = $(i + 4)}
  $1 == "sums" {k = $2 == "e" ? 1 : 2; u[f, k] = $8 + $9 + $10; u[f, k + 2] = $11 + $12 + $13}
  $1 == "error" && f > 1 {k = $2 == "e" ? 1 : 2; e[f, k] = $8 + $9 + $10; e[f, k + 2] = $11 + $12 + $13}
  END {for (i = 1; i <= 4; i++) for (j = 2; j <= 3; j++) {d = u[j, i] - v[i]; if (d < 0) d = -d
      print (j == 2 ? "table" : "few speeds"), i, u[j, i], "distance to the system", d, "errors", e[j, i], band[i]
      if (d > e[j, i] + band[i] || !(e[j, i] > 0)) bad = 1}
    exit bad}' base.txt energies.txt few.txt
