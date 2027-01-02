#!/bin/bash
#SBATCH --job-name=gk3-tubes --cpus-per-task=4 --gres=gpu:1 --time=14:00:00 --output=tubes-%j.txt
# The tubes of this folder one after the other. usage: sbatch tubes.sbatch GK_TUBE_TURB
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
for n in *.nml; do echo "== $n"; $1 $n; done
