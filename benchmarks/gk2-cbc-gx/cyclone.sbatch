#!/bin/bash
#SBATCH --job-name=gk2-cyclone --cpus-per-task=4 --gres=gpu:1 --time=04:00:00 --output=cyclone-%j.txt
# The Cyclone case from three random initial states with both codes on one card, one run after the other.
# usage, in an empty folder: sbatch cyclone.sbatch REPOSITORY GK_TUBE_TURB GX
set -u
S=$1/benchmarks/gk2-cbc-gx; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK; unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
cp $1/test/data/gk-cbc/cbc24.eik.out .
for seed in 1 2 3; do
    for r in "8 4" "8 8" "16 8"; do
        set -- "$1" "$2" "$3" $r; name=m$4l$5_$seed
        sed "s/cbc_1/$name/; s/seed=1/seed=$seed/; s/nv=8/nv=$4/; s/nmu=4/nmu=$5/; s/p_v=4/p_v=$(($4 / 2))/" $S/cyclone.nml > $name.nml
        $2 $name.nml > $name.log
        name=h$4l$5_$seed
        sed "s/nhermite = 8 /nhermite = $4 /; s/nlaguerre = 4 /nlaguerre = $5 /; s/random_seed = 1/random_seed = $seed/" $S/cyclone_gx.in > $name.in
        $3 $name.in > $name.log 2>&1
    done
done
grep -E 'wall|Total' *.log
