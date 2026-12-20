#!/bin/bash
# GX on the small deterministic case and its velocity-resolution ladder, one
# run directory per case under $R/runs/gk2small_<job>/<case>.
# usage: sbatch gx_small.sbatch CASE:NM:NL ...  with CASE.in in $R/gk2-cbc-gx
#SBATCH -J gx-gk2small
#SBATCH -p compute
#SBATCH -c 4
#SBATCH --gres=gpu:1
#SBATCH -t 01:00:00
#SBATCH -o /home/ert/gx-20261220/logs/gk2small-%j.out
set -euo pipefail
R=/home/ert/gx-20261220
B=$R/gk2-cbc-gx
export PATH=/home/ert/opt/mamba/envs/gx/bin:$PATH MPLBACKEND=Agg
for c in "$@"; do
    IFS=: read -r IN NM NL <<< "$c"
    D=$R/runs/gk2small_$SLURM_JOB_ID/$IN; mkdir -p "$D"; cd "$D"
    cp "$B/$IN.in" "$B/cbc24.eik.out" .
    python3 "$B/gx_init.py" init.restart.nc 48 16 24 "$NM" "$NL" 1e-3 1
    { git -C $R/gx rev-parse HEAD; git -C $R/gx diff --stat; date -u +%FT%TZ; } > provenance.txt
    $R/mem_guard.sh 40 $R/gx/gx "$IN.in" > "$IN.log" 2>&1 || echo "$IN failed" >&2
done
