#!/usr/bin/env bash
# One fixed-boundary n = 1 comparison of DCON and MILCA on one G-EQDSK file:
#   compare.sh DCON MILCA GFILE RUNDIR PSIN [DCON KEY=VALUE ...] -- [MILCA key=value ...]
# DCON: run_dcon.sh with PSIHIGH=PSIN and no vacuum. MILCA:
# test_toroidal_benchmarks eqdsk with the wall on psin = PSIN and DCON's
# harmonic window (mlow..mhigh of its log) unless mlo/mhi are given.
# Prints: file, q0, DCON crossings, DCON window, MILCA count, lowest
# omega^2/omega_A^2 and its dominant m.
set -euo pipefail
here=$(dirname "$(realpath "$0")")
dcon=$1 milca=$2 gfile=$3 run=$4 psin=$5; shift 5
dargs=(); margs=()
while [ $# -gt 0 ] && [ "$1" != "--" ]; do dargs+=("$1"); shift; done
[ $# -gt 0 ] && shift
margs=("$@")
"$here/run_dcon.sh" "$dcon" "$gfile" "$run" PSIHIGH="$psin" VAC=f "${dargs[@]}" || true
log=$run/dcon.log
cross=$(grep -c "Zero crossing" "$log" || true)
mlow=$(sed -n 's/.*mlow = *\(-\?[0-9]*\),.*/\1/p' "$log")
mhigh=$(sed -n 's/.*mhigh = *\(-\?[0-9]*\),.*/\1/p' "$log")
q0=$(sed -n 's/.* q0 = *\([^,]*\),.*/\1/p' "$log")
win=(mlo="$mlow" mhi="$mhigh")
for a in "${margs[@]}"; do case $a in mlo=*|mhi=*) win=();; esac; done
"$milca" eqdsk "$(realpath "$gfile")" psin="$psin" "${win[@]}" "${margs[@]}" > "$run/milca.log" 2>&1 || true
count=$(sed -n 's/^eqdsk: count //p' "$run/milca.log")
low=$(sed -n 's/^eqdsk: lowest by inertia omega^2\/omega_A^2 *//p' "$run/milca.log")
m=$(sed -n 's/.*dominant m \([-0-9]*\).*/\1/p' "$run/milca.log")
echo "$(basename "$gfile") q0=$q0 dcon_crossings=$cross window=$mlow..$mhigh milca_count=${count:-fail} milca_lowest=${low:-none} m=${m:-none}"
