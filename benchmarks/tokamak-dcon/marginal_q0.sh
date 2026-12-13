#!/usr/bin/env bash
# Marginal q(0) of the fixed-boundary n = 1 spectrum of the Solov'ev family
# (solovev_geqdsk.py, kappa = 1.5, a = A, Q = 1/kappa^2, wall psin = 0.8) by
# bisection between a stable and an unstable q(0):
#   marginal_q0.sh dcon|milca EXE A Q0_STABLE Q0_UNSTABLE WORKDIR [KEY=VALUE ...]
# dcon: unstable when DCON reports a zero crossing (KEY=VALUE go to
# run_dcon.sh); milca: unstable when an eigenvalue lies below -delta
# omega_A^2 (key=value go to test_toroidal_benchmarks eqdsk, window -12..17).
# Prints the bracket after 7 halvings.
set -euo pipefail
here=$(dirname "$(realpath "$0")")
code=$1 exe=$2 a=$3 lo=$4 hi=$5 work=$6; shift 6
mkdir -p "$work"
unstable() {
    local g=$work/s$1.geqdsk
    python3 "$here/solovev_geqdsk.py" 1.5 "$a" "$1" 0.4444444444444444 "$g" 257
    if [ "$code" = dcon ]; then
        "$here/run_dcon.sh" "$exe" "$g" "$work/r$1" VAC=f "${@:2}" >/dev/null 2>&1 || true
        [ "$(grep -c 'Zero crossing' "$work/r$1/dcon.log" || true)" -gt 0 ]
    else
        local c
        c=$("$exe" eqdsk "$(realpath "$g")" psin=0.8 mlo=-12 mhi=17 lowest=0 "${@:2}" 2>&1 \
            | sed -n 's/^eqdsk: count //p')
        [ "${c:-0}" -gt 0 ]
    fi
}
for _ in 1 2 3 4 5 6 7; do
    mid=$(python3 -c "print(f'{($lo + $hi)/2:.6f}')")
    if unstable "$mid" "$@"; then hi=$mid; else lo=$mid; fi
done
echo "$code marginal q0 in [$lo, $hi] (stable at $lo)"
