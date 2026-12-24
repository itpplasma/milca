#!/bin/bash
#SBATCH -J fb-sf -c 8 -t 04:00:00 -o logs/%x-%j.out
# One free-boundary run (README.md). usage: sbatch -J NAME run.sbatch CASE CODE ARGS
#   CODE sf ELEMENTS DEGREE MPOL NTOR | tri NODES DEGREE | vmecpp NS MPOL NTOR
# Environment: R run root (cases/input.CASE and its mgrid, the MILCA build in
# $R/${BUILD:-build}, this source tree in $R/src), EXTRA extra namelist keys.
set -uo pipefail
: "${R:?}"; c=$1; code=$2; shift 2
source ~/opt/milca-env.sh; export OMP_NUM_THREADS=8
PY=$HOME/venvs/vmecpp-20261112/bin/python
W=$R/runs/$c/$SLURM_JOB_NAME; rm -rf $W; mkdir -p $W; cd $W
deck=$R/cases/input.$c
t0=$(date +%s%N)
case $code in
  sf|tri)
    $R/${BUILD:-build}/milca_import --format vmec $deck nested.nml > import.log 2>&1
    sed -i "s|mgrid_file = '|mgrid_file = '$R/cases/|" nested.nml
    if [ $code = sf ]; then keys="discretisation = 'spline_fourier', radial_elements = $1, degree = $2, map_mpol = $3, map_ntor = $4, tolerance = 1e-10, max_iterations = 400, ${EXTRA:-}"
    else keys="discretisation = 'triangle', boundary_nodes = $1, degree = $2, map_ntor = ${3:-0},"; fi
    sed -i "s|^&nested_input|\&nested_input\n  $keys|" nested.nml
    MILCA_NESTED_EXPORT=$W/out $R/mem_guard.sh 90 $R/${BUILD:-build}/nested_equilibrium --config nested.nml > run.log 2>&1 ;;
  vmecpp)
    $R/mem_guard.sh 90 $PY $R/src/benchmarks/free-boundary-sf/fb_vmecpp.py $deck $W/out $1 $2 $3 > run.log 2>&1 ;;
esac
echo "exit $? wall $(( ($(date +%s%N) - t0) / 1000000 )) ms" >> run.log
