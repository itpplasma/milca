#!/bin/bash
#SBATCH -J fbp-run -c 8 -t 12:00:00
# One run of the fixed-boundary ladder (README.md): task i of the array is
# line i + 1 of $B/tasks-$SET.txt, "case code", written by plan.sh.
# Writes $B/runs/<case>/<code>/{run.log,timing.json,out/} with out/ in the
# label-qa layout (axis.txt, surface_s{0.25,0.50,1.00}.txt, summary.json).
# Environment: B run root (decks in $B/decks/<case>/, MILCA build in $B/build,
# this checkout in $B/src), SET, PYV python with vmecpp, PYD python with DESC,
# PYG python with GVEC, GUARD mem_guard.sh, GUARD_GIB its limit.
set -uo pipefail
: "${B:?}" "${SET:?}" "${PYV:?}" "${PYD:?}" "${PYG:?}" "${GUARD:?}"
GUARD_GIB=${GUARD_GIB:-100}
S=$B/src; X=$B/build; H=$S/benchmarks/fixed-boundary-pareto
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
export JAX_PLATFORMS=cpu XLA_FLAGS="--xla_cpu_multi_thread_eigen=true intra_op_parallelism_threads=8"
read -r c k < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$B/tasks-$SET.txt")
D=$B/decks/$c; W=$B/runs/$c/$k
deck=$(ls "$D"/input.* | head -1)
rm -rf "$W"; mkdir -p "$W/out"; cd "$W"
{ hostname; lscpu | grep -m1 'Model name'; git -C "$S" rev-parse HEAD; } > host.txt
# the guard polls every few seconds, so it stays outside the timed command
timed() { "$GUARD" "$GUARD_GIB" $PYV "$H/timed.py" "$W/timing.json" "$W/run.log" -- "$@" > guard.log 2>&1; }

milca() {  # namelist keys for nested_input
    $X/milca_import --format vmec "$deck" nested.nml > import.log 2>&1 || return 3
    extra=""; [ -f "$D/milca.keys" ] && extra=$(cat "$D/milca.keys")
    sed -i "s|^&nested_input|\&nested_input\n  $1 $extra|" nested.nml
    MILCA_NESTED_EXPORT=$W/out timed $X/nested_equilibrium --config nested.nml
}
sf() {  # elements degree mpol ntor [extra keys]
    milca "discretisation = 'spline_fourier', radial_elements = $1, degree = $2, map_mpol = $3, map_ntor = $4, tolerance = 1e-10, max_iterations = 400, ${5:-}"
}
level() {  # the MILCA/GVEC ladder: elements degree mpol ntor of level $1
    case $1 in
        L1) echo 8 3 6 6 ;; L2) echo 12 3 8 7 ;; L3) echo 16 4 10 8 ;;
        L4) echo 24 4 12 10 ;; L5) echo 32 5 14 12 ;; L6) echo 48 5 16 14 ;;
    esac
}
wout() {  # converged VMEC++ wout of the case (conventions and boundary of DESC, GVEC):
    # V3 and V4 keep every boundary mode of the decks, V2 and V1 may cut them
    for v in V3 V4 V2 V1; do
        [ -f "$B/runs/$c/vmecpp-$v/out/wout.nc" ] && { echo "$B/runs/$c/vmecpp-$v/out/wout.nc"; return; }
    done
    $PYV "$H/conventions_wout.py" "$deck" "$W/conventions_wout.nc" > conventions.log 2>&1 \
        && echo "$W/conventions_wout.nc"
}

case $k in
    sf-L*) sf $(level ${k#sf-}) ;;
    direct-L*) sf $(level ${k#direct-}) "direction = 'direct'," ;;
    sfs-L*) sf $(level ${k#sfs-}) "stationary = .true.," ;;
    tri-24) milca "boundary_nodes = 24, degree = 3, map_ntor = 6," ;;
    tri-fine) milca "boundary_nodes = 32, degree = 4, map_ntor = 8," ;;
    vmecpp-V*)
        case $k in
            vmecpp-V1) r="--ns 51 --mpol 6 --ntor 5" ;; vmecpp-V2) r="--ns 101 --mpol 8 --ntor 6" ;;
            vmecpp-V3) r="--ns 201 --mpol 12 --ntor 8" ;; vmecpp-V4) r="--ns 401 --mpol 14 --ntor 10" ;;
        esac
        timed $PYV $S/benchmarks/flux-map-vs-vmec/run_vmecpp.py "$deck" out $r \
            --ftol 1e-14 --niter 60000 --threads 8 ;;
    desc-D*)
        case $k in
            desc-D1) r=6:6:6 ;; desc-D2) r=8:8:7 ;; desc-D3) r=12:12:8 ;; desc-D4) r=16:16:10 ;;
        esac
        w=$(wout); [ -n "$w" ] || { echo "no VMEC++ wout for conventions" > run.log; exit 4; }
        timed $PYD $S/benchmarks/flux-map-standard/checks/desc_reference.py "$deck" "$w" desc $r
        [ -d desc/L0/reference ] && cp desc/L0/reference/* out/ ;;
    gvec-L*)
        w=$(wout); [ -n "$w" ] || { echo "no VMEC++ wout for conventions" > run.log; exit 4; }
        read -r ne dg mp nt < <(level ${k#gvec-})
        timed $PYG $S/benchmarks/flux-map-standard/checks/gvec_reference.py "$deck" "$w" gvec \
            $mp $nt $ne $dg 1e-10
        [ -d gvec/reference ] && cp gvec/reference/* out/ ;;
    *) echo "unknown code $k" > run.log; exit 2 ;;
esac
