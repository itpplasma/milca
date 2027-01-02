#!/bin/sh
# Power from heated ions to the electrons of a table of fast_ion_write against 2 W/tau_s with Spitzer's slowing-down time.
# Ions far slower than the electrons give them this power whatever their distribution is, if both start at one
# temperature: d(energy)/dt = -2 (energy - 3 T_e/2)/tau_s of each ion. W is the energy above that temperature.
# tau_s = 6.27e8 A T_e^1.5/(n_e ln Lambda) s, ln Lambda = 24 - ln(n_e^0.5/T_e), eV and cm^-3 (NRL Plasma Formulary).
# Ions of 200 keV reach 0.1 of the thermal speed of the electrons. Usage: check_tail_electrons.sh INPUT TABLE
awk -F '[=,]' 'FNR == NR {if (/^ *density\(1:6, 1\)/) for (k = 0; k < 6; k++) n[k] = $(k + 3)/1e6
    if (/^ *temperature\(1:6, 1\)/) for (k = 0; k < 6; k++) t[k] = $(k + 3); next}
  /^ *[0-9]/ && $1 < 0.35 {x = ($1 + $2)/2*5; k = int(x); x -= k
    density = (1 - x)*n[k] + x*n[k + 1]; te = (1 - x)*t[k] + x*t[k + 1]
    tau = 6.27e8*1.007*te^1.5/(density*(24 - log(sqrt(density)/te)))
    want = 2*($9/2 + $10)/tau; off = $4/want - 1; rows++
    print "rho", ($1 + $2)/2, "W/m^3 to electrons", $4, "2 W/tau_s", want, "off", off
    if (off^2 > 0.05^2) bad = 1}
  END {exit rows != 4 || bad}' "$1" "$2"
