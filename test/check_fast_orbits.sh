#!/bin/sh
# A beam from its births to the account of its fast ions, switched off after 2 ms, during the pulse
# and after it, with charge exchange, and the same source without an end. Arguments: neutral_beam,
# alpha_orbits, directory of the examples. wout_tokamak.nc is in the working directory.
set -e
sed 's/markers = [0-9]*/markers = 64/' "$3/tokamak-beam.nml" > program_beam.nml
"$1" program_beam.nml > program_beam.txt
sed '/times = /s/.*/  source_time = 0, 2e-3, source_factor = 1, 0, profile_times = 1e-3, 1e-2/' \
    "$3/tokamak-orbits.nml" > program_pulse.nml
"$2" program_pulse.nml > program_pulse.txt
sed '/times = /s/.*/  source_time = 0, source_factor = 1, profile_times = 0.9/' \
    "$3/tokamak-orbits.nml" > program_long.nml
sed "s/'fast.csv'/'steady.csv'/; s/'errors.csv'/'steady-errors.csv'/" \
    "$3/tokamak-orbits.nml" > program_steady.nml
# One thread each, because the rounding depends on the markers that are advanced together
OMP_NUM_THREADS=1 "$2" program_long.nml > program_long.txt &
OMP_NUM_THREADS=1 "$2" program_steady.nml > program_steady.txt
wait $!
# external and fast balance of every ledger
for name in pulse:4 long:2 steady:2; do
    test "$(grep -cE '^# (external|fast) .* closed' program_${name%:*}.txt)" = "${name#*:}"
done
# the pulse stores energy and then gives it back, and a long pulse is the steady state
awk '/^dw_fast/ {d[++n] = $2} END {exit !(d[1] > 0 && d[2] < 0)}' program_pulse.txt
for entry in w_fast p_prompt p_exchange p_to_electrons p_to_ions p_thermalised dd_n_beam_target; do
    a=$(awk -v e="$entry" '$1 == e {print $2}' program_long.txt)
    b=$(awk -v e="$entry" '$1 == e {print $2}' program_steady.txt)
    awk -v a="$a" -v b="$b" 'BEGIN {exit !(a > 0 && (a/b - 1)^2 < 1e-16)}'
done
