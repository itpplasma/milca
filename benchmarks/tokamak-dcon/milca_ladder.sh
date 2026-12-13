#!/usr/bin/env bash
# MILCA resolution ladder on one G-EQDSK file, wall on psin = PSIN:
#   milca_ladder.sh MILCA GFILE PSIN MLO MHI [key=value ...]
# Radial cells 24, 48, 96 (uniform), 48 packed at q = 1 (width ratio 20),
# the window widened by 6 on both sides at 48 cells, and gamma = 5/3 at 48
# cells. One line per run: variant, count below -1e-4 omega_A^2, lowest
# omega^2/omega_A^2 by inertia, dominant m.
set -euo pipefail
milca=$1 gfile=$(realpath "$2") psin=$3 mlo=$4 mhi=$5; shift 5
run() {
    local tag=$1; shift
    local out
    out=$("$milca" eqdsk "$gfile" psin="$psin" "$@" 2>&1 || true)
    printf '%s %s count=%s lowest=%s m=%s\n' "$(basename "$gfile")" "$tag" \
        "$(sed -n 's/^eqdsk: count //p' <<<"$out")" \
        "$(sed -n 's/^eqdsk: lowest by inertia omega^2\/omega_A^2 *//p' <<<"$out")" \
        "$(sed -n 's/.*dominant m \([-0-9]*\).*/\1/p' <<<"$out")"
}
export -f run
export milca gfile psin
printf '%s\n' \
    "cells24 mlo=$mlo mhi=$mhi cells=24" \
    "cells48 mlo=$mlo mhi=$mhi cells=48" \
    "cells96 mlo=$mlo mhi=$mhi cells=96" \
    "packed48 mlo=$mlo mhi=$mhi cells=48 pack=20" \
    "wide48 mlo=$((mlo - 6)) mhi=$((mhi + 6)) cells=48" \
    "gamma53 mlo=$mlo mhi=$mhi cells=48 gam=1.6666666666666667" |
    OMP_NUM_THREADS=1 xargs -P 6 -L 1 bash -c 'run "$@" '"$*" _
