#!/bin/sh
# Traced vacuum surface of the CTH-like mgrid case; every step and check.
# usage: run.sh STEP, in this order: conv base field scan accuracy compare fourier
set -e
cd "$(dirname "$0")"
C=${C:-$HOME/data/milca/configurations/cth-like}
O=${O:-$HOME/data/milca/traced-20261208}
PY=${PY:-"$HOME/.pixi/bin/pixi run --manifest-path $HOME/opt/optbench/native python"}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
M="$C/mgrid_cth_like.nc $C/coils.cth_like 4700 1000"
mkdir -p "$O"
case $1 in
field)    $PY check_field.py $M --json "$O/check_field.json" --points "$O/base/poincare.npz" ;;
conv)     $PY trace.py conv $M --nper 20 --r0 0.80 ;;
scan)     $PY trace.py scan $M --tol 1e-12 --scan 0.0725 0.0750 26 --nscan 1000 ;;
base)     $PY trace.py run $M --tol 1e-12 --scan 0.01 0.10 19 --out "$O/base" ;;
accuracy) # four independent variants, one process each after a 2-point bracket
    for v in 'half --tol 5e-13' 'tight --tol 2.5e-13 --nper 2000 --nroot 600' \
             'mgrid5 --field mgrid5 --tol 1e-12' 'coils --field coils --tol 1e-12'; do
        set -- $v; n=$1; shift
        $PY trace.py run $M --bracket 0.0729 0.0733 --out "$O/$n" "$@" > "$O/$n.log" 2>&1 &
    done
    wait ;;
fourier)  for g in arclength geometric; do OPENBLAS_NUM_THREADS=4 $PY fourier.py "$O/base" --angle $g; done ;;
compare)  $PY surfdist.py --test
    for n in half tight mgrid5 coils; do
        echo "== $n vs base"; $PY surfdist.py "$O/$n/surface_s1.00.txt" "$O/base/surface_s1.00.txt" | tail -1
    done ;;
*) echo "unknown step $1"; exit 1 ;;
esac
