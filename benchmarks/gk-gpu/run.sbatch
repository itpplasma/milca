#!/bin/bash
#SBATCH --job-name=milca-gk-gpu --cpus-per-task=8 --gres=gpu:1 --time=00:20:00 --output=gk-gpu.txt
# Builds and times both kernels on the card of a node
W=/var/tmp/$USER-gk-gpu-$SLURM_JOB_ID; mkdir -p $W; trap "rm -rf $W" EXIT; cp $SLURM_SUBMIT_DIR/*.cu $SLURM_SUBMIT_DIR/*.cuh $W; cd $W
export OMP_NUM_THREADS=8 PATH=/usr/local/cuda/bin:$PATH; nvcc --version | tail -1
F="-O3 -std=c++17 -arch=native -Xcompiler -fopenmp"
nvcc $F -o bracket bracket.cu -lcufft -lgomp && nvcc $F -o orbit_sweep orbit_sweep.cu -lgomp || exit 1
for t in 16 32 64 128 256 512 1024 2048 6144; do ./bracket 192 64 6144 192 $t 20 | tail -n +2; done
for n in "128 128" "256 64" "288 96" "256 128"; do for t in 32 128 256 512; do ./bracket $n 3072 96 $t 20 | tail -n +2; done; done
for p in 16 32 64 128; do ./orbit_sweep 2793 $p 64 0.3 20 | tail -1; done
./orbit_sweep 2793 24 256 0.3 20
