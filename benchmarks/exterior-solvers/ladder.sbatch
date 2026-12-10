#!/bin/bash
#SBATCH -J ext-ladder --exclusive -N 1 -c 96 -t 16:00:00 -o logs/ladder-%A_%a.out
# All solver ladders of one surface (line SLURM_ARRAY_TASK_ID of cases.txt)
# at the same time on one exclusive node, each on 8 OpenMP threads pinned to
# 8 cores that fill whole L3 caches, so every method sees the same node, core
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
# blocks of 8 physical cores (first CPU of each core) that fill whole L3
# caches: one cache with at least 8 cores, else neighbouring caches together
mapfile -t blocks < <(lscpu -p=CPU,CORE,CACHE | grep -v '^#' | python3 -c "
import sys
l3 = {}
for line in sys.stdin:
    f = line.strip().split(','); cpu, core, cache = f[0], f[1], f[-1]
    l3.setdefault(cache.split(':')[-1], {}).setdefault(core, cpu)
groups = [list(c.values()) for c in l3.values()]
if min(map(len, groups)) >= 8:
    blocks = [g[:8] for g in groups]
else:
    flat = [c for g in groups for c in g]
    blocks = [flat[i:i + 8] for i in range(0, len(flat) - 7, 8)]
for b in blocks:
    print(','.join(b))")
{ hostname; lscpu | grep -E -m3 'Model name|Socket|L3'; date -Is; printf '%s\n' "${blocks[@]:0:6}"; } \
    > "$R/ladders/$c.node"
# the node is exclusive: the guard stops the job well below its RAM
"$R/mem_guard.sh" 1000 bash "$R/node.sh" "$R" "$c" "$R/bin-$CL" "${blocks[@]:0:6}"
echo "exit $? $(date -Is)" >> "$R/ladders/$c.node"
