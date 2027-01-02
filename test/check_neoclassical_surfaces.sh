#!/bin/sh
# Program from an equilibrium file to current and fluxes in SI units. The expected values are those of 2026-12-27. The
# same program then agreed with SFINCS on three stellarators (benchmarks/neoclassical-surfaces). The field on the axis is
# 0.65 T, so that a wrong unit of the field changes the fluxes. Usage: check_neoclassical_surfaces.sh NESTED SURFACES GRADIENT DECK
# GRADIENT: its derivatives in the harmonics of |B|, iota, G, I and the gradients against central differences of solved
# surfaces, whose step of 1e-3 leaves an error of 5e-5.
set -e
"$1" --config "$4" > equilibrium.txt
cat > surfaces.nml <<'N'
&neoclassical equilibrium = 'wout_bootstrap.nc', s = 0.5
  density = 5e19, -4e19, electron_temperature = 1000, -800, ion_temperature = 1000, -800
  options%ntheta = 15, options%legendre = 30, options%elements = 5, options%logarithms = 17, 17 /
N
"$2" surfaces.nml > surfaces.txt
tail -n 1 surfaces.txt | awk 'function off(x, y) {return x/y < 0.99 || x/y > 1.01}
  {print "current and fluxes", $2, $5, $6, $7, $8
   if (off($2, -4.067e4) || off($5, 3.576e18) || off($6, 3.599e18) || off($7, 1122) || off($8, 1.156e4)) exit 1}'
# The printed errors hold the distance to a solution with 1.6 times the resolution and are below 10 %. Nearly all
# of the distance comes from the polynomials when there are 12, 1.9 % of the current, and from the points on the
# surface when there are 5, 1.7 %. An error without that direction is then too small
sed 's/ntheta = 15/ntheta = 25/; s/legendre = 30/legendre = 48/; s/elements = 5/elements = 8/; s/^  density/  errors = F, density/' \
  surfaces.nml > finer.nml
"$2" finer.nml > finer.txt
sed 's/legendre = 30/legendre = 12/' surfaces.nml > polynomials.nml
sed 's/ntheta = 15/ntheta = 5/' surfaces.nml > points.nml
"$2" polynomials.nml > polynomials.txt
"$2" points.nml > points.txt
for case in surfaces polynomials points; do
awk -v name="$case" '$2 == "error" {for (i = 4; i <= 10; i++) band[i - 2] = $i; next} /^#/ || !NF {next}
  !seen[FILENAME]++ {files++; for (i = 2; i <= 8; i++) x[files, i] = $i}
  END {for (i = 2; i <= 8; i++) {if (i == 3 || i == 4) continue
      d = x[1, i] - x[2, i]; if (d < 0) d = -d; size = x[2, i] < 0 ? -x[2, i] : x[2, i]
      print name, "column", i, "distance", d/size, "printed error", band[i]/size; checked++
      if (d > band[i] || name == "surfaces" && band[i] > 0.1*size) bad = 1}
    exit bad || checked != 5 || files != 2}' $case.txt finer.txt
done
cat > gradient.nml <<'N'
&neoclassical equilibrium = 'wout_bootstrap.nc', s = 0.5
  density = 5e19, -4e19, electron_temperature = 1000, -800, ion_temperature = 1000, -800
  options%ntheta = 9, options%nzeta = 1, options%legendre = 16, options%speeds = 6, options%logarithms = 17, 17
  options%potential = 0, 1000 /
&gradient m = 0, 1, n = 0, 0, step = 1e-3 /
N
"$3" gradient.nml > gradient.txt
awk '/difference/ {for (i = 1; i <= 5; i++) {d = $(i + 1); e = (row[i] - d)/d; if (e < 0) e = -e; if (e > worst) worst = e}
    checked++; next}
  NF > 6 {for (i = 1; i <= 5; i++) row[i] = $(NF - 6 + i)}
  END {print "derivatives", checked, "largest deviation from differences", worst; exit !(checked == 9 && worst < 5e-4)}' gradient.txt
# Its printed errors hold the distance to a finer solution, on elements in place of Gauss points in speed
sed 's/ntheta = 9/ntheta = 19/; s/legendre = 16/legendre = 40/; s/speeds = 6/elements = 7/; s/step = 1e-3/errors = F/' \
  gradient.nml > gradient-fine.nml
"$3" gradient-fine.nml > gradient-fine.txt
awk 'FNR == 1 {f++} /difference/ {next} /^# error/ {n++; for (i = 1; i <= 5; i++) band[n, i] = $(NF - 6 + i); next}
  /^#/ || NF < 7 || /Gamma_e/ {next} {m[f]++; for (i = 1; i <= 5; i++) x[f, m[f], i] = $(NF - 6 + i)}
  END {for (k = 1; k <= n; k++) for (i = 1; i <= 5; i++) {d = x[1, k, i] - x[2, k, i]; if (d < 0) d = -d
      if (d > band[k, i]) {outside++; print "row", k, "column", i, x[2, k, i], "distance", d, "printed error", band[k, i]}}
    print "rows with errors", n, "numbers outside of them", outside + 0
    exit n != 10 || m[1] != 10 || m[2] != 10 || outside > 0}' gradient.txt gradient-fine.txt
