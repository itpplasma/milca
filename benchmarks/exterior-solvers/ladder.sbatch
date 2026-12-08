#!/bin/bash
#SBATCH -J ext-ladder --exclusive -N 1 -c 96 -t 16:00:00 -o logs/ladder-%A_%a.out
# All solver ladders of one surface (line SLURM_ARRAY_TASK_ID of cases.txt)
# at the same time on one exclusive node, each on 8 OpenMP threads pinned to
# 8 cores that share one L3 cache, so every method sees the same node, core
# type and background. Writes ladders/<case>-<method>.txt. From the run root:
#   sbatch --array=0-2 --dependency=afterok:<build> ladder.sbatch
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
R=$PWD
CL=$(scontrol show config | awk '/^ClusterName/ {print $3}')
c=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$R/cases.txt")
source ~/opt/milca-env.sh
export OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close OPENBLAS_NUM_THREADS=1
mkdir -p "$R/ladders"
# one block of 8 physical cores per L3 cache, the first CPU of each core
mapfile -t blocks < <(lscpu -p=CPU,CORE,CACHE | grep -v '^#' | python3 -c "
import sys
l3 = {}
for line in sys.stdin:
    cpu, core, cache = line.strip().split(',')
    l3.setdefault(cache.split(':')[-1], {}).setdefault(core, cpu)
for cores in l3.values():
    cpus = list(cores.values())
    if len(cpus) >= 8:
        print(','.join(cpus[:8]))")
{ hostname; lscpu | grep -E -m3 'Model name|Socket|L3'; date -Is; printf '%s\n' "${blocks[@]:0:5}"; } \
    > "$R/ladders/$c.node"
# the node is exclusive: the guard stops the job well below its RAM
"$R/mem_guard.sh" 1000 bash "$R/node.sh" "$R" "$c" "$R/bin-$CL" "${blocks[@]:0:5}"
echo "exit $? $(date -Is)" >> "$R/ladders/$c.node"
