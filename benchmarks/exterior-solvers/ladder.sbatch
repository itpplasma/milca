#!/bin/bash
#SBATCH -J ext-ladder --exclusive -N 1 -c 8 -t 12:00:00 -o logs/ladder-%A_%a.out
# One line "case method" of tasks.tsv per array task, alone on its node, on
# 8 OpenMP threads. Writes ladders/<case>-<method>.txt. From the run root:
#   sbatch --array=0-N%M --dependency=afterok:<build> ladder.sbatch
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
R=$PWD
CL=$(scontrol show config | awk '/^ClusterName/ {print $3}')
read -r c method < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$R/tasks.tsv")
source ~/opt/milca-env.sh
export OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close OPENBLAS_NUM_THREADS=1
mkdir -p "$R/ladders"
out=$R/ladders/$c-$method.txt
rm -f "$out"
{ hostname; lscpu | grep -m1 'Model name'; date -Is; } > "$R/ladders/$c-$method.node"
# the node is exclusive: the guard stops a runaway run well below its RAM
"$R/mem_guard.sh" 1000 bash "$R/ladder.sh" "$c" "$method" "$R/bin-$CL" "$R/data" "$out"
echo "exit $?" >> "$R/ladders/$c-$method.node"
