#!/bin/bash
#SBATCH -J ion-cyclotron -c 32 -n 1 -N 1 -t 02:00:00 -a 0-11%4
# All cases at 48, 64 and 96 modes per direction with both codes. AORSA=... is the program of
# build-aorsa.sh, TABLE=... the file test/DIIID-whistler/Ztable of its sources, MILCA=... the program
# ion_cyclotron, RESULTS=... a directory. 12 GB at 96 modes
set -e
cases=(minority second he3 three-ion); modes=(48 64 96)
name=${cases[$((SLURM_ARRAY_TASK_ID%4))]}; n=${modes[$((SLURM_ARRAY_TASK_ID/4))]}
here=${SCRIPTS:-$SLURM_SUBMIT_DIR}; out=$RESULTS/$name-$n; work=$(mktemp -d /var/tmp/ion-cyclotron-XXXXXX)
trap 'rm -rf "$work"' EXIT
python3 "$here/cases.py" "$name" "$n" "$work" 4 8
mkdir -p "$out"; cp "$TABLE" "$work/Ztable"; cd "$work"; cp ./*.nml aorsa2d.in "$out"
for input in milca field; do OMP_NUM_THREADS=32 "$MILCA" $input.nml > "$out/$input.log"; done
unset SLURM_JOB_ID SLURM_NTASKS SLURM_PROCID
OMP_NUM_THREADS=1 mpirun --oversubscribe -np 32 "$AORSA" > aorsa.log 2>&1
cp out15 "$out"; zstd -q -f out38 -o "$out/out38.zst"
