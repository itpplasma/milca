#!/bin/sh
# Without loop voltage the current of a tokamak decays to its bootstrap current, which nested_equilibrium
# computes from the same profiles by a radial integral. Usage: check_current_diffusion.sh NESTED DIFFUSION DECK
set -e
"$1" --config "$3" > bootstrap.txt
cat > diffusion.nml <<'N'
&diffusion equilibrium = 'wout_bootstrap.nc', resistivity = 5e-8, duration = 500, outputs = 5
  hold_current = F, loop_voltage = 0
  density = 5e17, electron_temperature = 2900, -2899, ion_temperature = 2900, -2899 /
N
"$2" diffusion.nml > diffusion.txt
expected=$(awk '/^bootstrap: equilibria/ {gsub(",", ""); i = $6} END {print i}' bootstrap.txt)
tail -n 1 diffusion.txt | awk -v e="$expected" '{print "current and reference [A]", $2, e
  if (!(e > 0) || $2/e < 0.997 || $2/e > 1.003) exit 1}'
# The same plasma from no current, with profiles at knots, their resistivity and an inductance outside
cat > start.nml <<'M'
&diffusion equilibrium = 'wout_bootstrap.nc', duration = 500, outputs = 5
  hold_current = F, start_without_current = T, external_inductance = 2e-6
  knots = 0, 0.4, 1, density = 3*5e17, electron_temperature = 2900, 1740.4, 1, ion_temperature = 2900, 1740.4, 1 /
M
"$2" start.nml > start.txt
awk -v e="$expected" 'NR == 2 {first = $2} {last = $2} END {print "from no current [A]", first, last
  if (first*first > 1e-6*e*e || last/e < 0.997 || last/e > 1.003) exit 1}' start.txt
# A uniform driven current density of 1e4 A/m^2 in the circle of radius 1 m. Bound: (a/R)^2 = 1 %
cat > driven.nml <<'M'
&diffusion equilibrium = 'wout_bootstrap.nc', resistivity = 5e-8, duration = 500, outputs = 5, hold_current = F,
  driven_current = 1e4 /
M
"$2" driven.nml | awk '{i = $2} END {if (i < 0) i = -i; print "driven current [A]", i
  if (i < 0.99*31416 || i > 1.01*31416) exit 1}'
# A held current that rises linearly
cat > ramp.nml <<'M'
&diffusion equilibrium = 'wout_bootstrap.nc', resistivity = 5e-8, duration = 2, outputs = 4, start_without_current = T,
  final_current = 2e4 /
M
"$2" ramp.nml | awk 'NR > 1 {d = $2 - 1e4*$1; if (d*d > 1e-4) exit 1} END {print "last current of the ramp [A]", $2}'
# The same current from zero against an inductance outside approaches its end with the rate k^2 eta/(mu0 a^2),
# J_0(k) = l k J_1(k), l = L/(mu0 R), of the cylinder, in the left-handed chart of VMEC. Bound as above
cat > rise.nml <<'M'
&diffusion equilibrium = 'wout_bootstrap.nc', resistivity = 5e-8, duration = 500, outputs = 20, hold_current = F,
  driven_current = 1e4, start_without_current = T, external_inductance = 2e-5 /
M
"$2" rise.nml | awk 'function f(k, x, a, b, p, q, m) {x = k*k/4; a = 1; b = 1; p = 1; q = 1
    for (m = 1; m < 20; m++) {p *= -x/(m*m); q *= -x/(m*(m + 1)); a += p; b += q}
    return a - l*k*k/2*b}
  $1 + 0 == 50 {i = $2} $1 + 0 == 100 {j = $2} {last = $2}
  END {mu0 = 1.2566370614e-6; l = 2e-5/(mu0*10); low = 0; high = 2.4048
    for (n = 0; n < 60; n++) {k = (low + high)/2; if (f(k) > 0) low = k; else high = k}
    rate = k*k*5e-8/mu0; got = log((last - i)/(last - j))/50; print "rate of the rise, cylinder [1/s]", got, rate
    if (!(got/rate > 0.99 && got/rate < 1.01)) exit 1}'
