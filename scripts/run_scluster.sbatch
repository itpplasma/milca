#!/bin/bash
#SBATCH -N 1 -t 12:00:00 -o %x-%j.out
# Runs an installed program of build_scluster.sbatch in the directory CASE,
# with its output in CASE/NAME.txt and CASE/NAME.err.
# Slurm schedules cores, not memory: ask for peak_GiB*1.5/11.8 cores. The guard
# ends the program when it exceeds the memory of its cores.
# Usage, in the run root:
#   sbatch -J JOB -c CORES run_scluster.sbatch CASE NAME PROGRAM [ARGUMENT...]
set -euo pipefail
root=$PWD
case=$1 name=$2 program=$3
shift 3
source ~/opt/milca-env.sh
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_STACKSIZE=1G OPENBLAS_NUM_THREADS=1
export GFORTRAN_UNBUFFERED_ALL=1 LD_LIBRARY_PATH=$MILCA_ENV/lib
ulimit -s unlimited
cd "$case"
"$root/mem_guard.sh" $((SLURM_CPUS_PER_TASK * 118 / 10)) "$root/bin/$program" "$@" \
    > "$name.txt" 2> "$name.err"
