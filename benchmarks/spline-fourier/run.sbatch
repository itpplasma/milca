#!/bin/bash
#SBATCH -J sf-bench -c 8 -t 03:00:00
# One run of the spline-Fourier benchmark (README.md): task i of the array
# is line i + 1 of runs.txt, "case code", written by plan.sh.
# Environment: B run root (decks in $B/decks/<case>/, the MILCA build in
# $B/build, this directory in $B/src/benchmarks/spline-fourier), PY a python
# with vmecpp, GUARD mem_guard.sh, GUARD_GIB its limit.
set -uo pipefail
: "${B:?}" "${PY:?}" "${GUARD:?}"
GUARD_GIB=${GUARD_GIB:-90}
S=$B/src; X=$B/build; H=$S/benchmarks/spline-fourier
export OMP_NUM_THREADS=8
read -r c k < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" $B/runs.txt)
D=$B/decks/$c; W=$B/runs/$c/$k
rm -rf "$W"; mkdir -p "$W/output"; cd "$W"
deck=$(ls $D/input.* $D/parameter.ini 2>/dev/null | head -1)
case $deck in */parameter.ini) format=gvec ;; *) format=vmec ;; esac
milca() {
    $X/milca_import --format $format "$deck" nested.nml > import.log 2>&1 || return 3
    extra=""; [ -f $D/milca.keys ] && extra=$(cat $D/milca.keys)
    sed -i "s|^&nested_input|\&nested_input\n  $1 $extra|" nested.nml
    # an axisymmetric deck keeps no toroidal modes
    grep -qiE "ntor *= *0 *," nested.nml && sed -i -E "s/map_ntor = [0-9]+/map_ntor = 0/" nested.nml
    MILCA_NESTED_EXPORT=$W/out $GUARD $GUARD_GIB $X/nested_equilibrium --config nested.nml > run.log 2>&1
}
sf() {  # elements degree mpol ntor [extra keys]
    milca "discretisation = 'spline_fourier', radial_elements = $1, degree = $2, map_mpol = $3, map_ntor = $4, tolerance = 1e-10, max_iterations = 400, ${5:-}"
}
t0=$(date +%s%N)
case $k in
    sf-L1) sf 8 3 6 6 ;;
    sf-L2) sf 12 3 8 7 ;;
    sf-L3) sf 16 4 10 8 ;;
    sf-L4) sf 24 4 12 10 ;;
    sf-REF) sf 32 5 14 12 ;;
    sfs-L1) sf 8 3 6 6 "stationary = .true.," ;;
    sfs-L2) sf 12 3 8 7 "stationary = .true.," ;;
    sfs-L3) sf 16 4 10 8 "stationary = .true.," ;;
    sfs-L4) sf 24 4 12 10 "stationary = .true.," ;;
    sfs-REF) sf 32 5 14 12 "stationary = .true.," ;;
    direct-L1) sf 8 3 6 6 "direction = 'direct'," ;;
    direct-L2) sf 12 3 8 7 "direction = 'direct'," ;;
    direct-L3) sf 16 4 10 8 "direction = 'direct'," ;;
    direct-L4) sf 24 4 12 10 "direction = 'direct'," ;;
    direct-REF) sf 32 5 14 12 "direction = 'direct'," ;;
    directs-L3) sf 16 4 10 8 "direction = 'direct', direct_chart = 'solved', stationary = .true.," ;;
    directs-L4) sf 24 4 12 10 "direction = 'direct', direct_chart = 'solved', stationary = .true.," ;;
    directs-REF) sf 32 5 14 12 "direction = 'direct', direct_chart = 'solved', stationary = .true.," ;;
    tri-24) milca "discretisation = 'triangle', boundary_nodes = 24, degree = 3, map_ntor = 6," ;;
    tri-fine) milca "discretisation = 'triangle', boundary_nodes = 32, degree = 4, map_ntor = 8," ;;
    tris-24) milca "discretisation = 'triangle', boundary_nodes = 24, degree = 3, map_ntor = 6, stationary = .true.," ;;
    tris-fine) milca "discretisation = 'triangle', boundary_nodes = 32, degree = 4, map_ntor = 8, stationary = .true.," ;;
    vmecpp-101) $GUARD $GUARD_GIB $PY $S/benchmarks/flux-map-vs-vmec/run_vmecpp.py "$deck" out \
        --ns 101 --mpol 8 --ntor 6 --ftol 1e-12 --threads 8 > run.log 2>&1 ;;
    vmecpp-201) $GUARD $GUARD_GIB $PY $S/benchmarks/flux-map-vs-vmec/run_vmecpp.py "$deck" out \
        --ns 201 --mpol 12 --ntor 8 --ftol 1e-13 --niter 60000 --threads 8 > run.log 2>&1 ;;
    *) echo "unknown code $k" > run.log; exit 2 ;;
esac
status=$?
echo "exit $status wall $(( ($(date +%s%N) - t0) / 1000000 )) ms" >> run.log
