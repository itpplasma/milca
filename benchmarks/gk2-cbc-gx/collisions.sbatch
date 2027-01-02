#!/bin/bash
#SBATCH --job-name=gk2-nu --cpus-per-task=4 --gres=gpu:1 --time=14:00:00 --output=nu-%j.txt
# Cyclone case with nu = 0.05 at 16 x 8 velocities, where the linear modes of both codes are converged: t = 3000, four initial states
# usage, in an empty folder: sbatch collisions.sbatch REPOSITORY GK_TUBE_TURB GX
S=$1/benchmarks/gk2-cbc-gx; export OMP_NUM_THREADS=4; cp $1/test/data/gk-cbc/cbc24.eik.out .
for seed in 1 2 3 4; do
 sed "s/cbc_1/mnu16l8_$seed/; s/seed=1/seed=$seed/; s/nv=8/nv=16/; s/nmu=4/nmu=8/; s/p_v=4/p_v=8/; s/t_max=1000/t_max=3000/; s/ par_fourier/ nu=0.05, par_fourier/" $S/cyclone.nml > m_$seed.nml
 $2 m_$seed.nml > m_$seed.log; grep -h "wall\|average" m_$seed.log; done
unset $(env | grep -o '^SLURM_[A-Z_]*')
for seed in 1 2 3 4; do
 sed "s/nhermite = 8 /nhermite = 16 /; s/nlaguerre = 4 /nlaguerre = 8 /; s/random_seed = 1/random_seed = $seed/; s/t_max = 1000.0/t_max = 3000.0/; s/vnewk = \[ 0.0, /vnewk = [ 0.05,/; s/nwrite = 20 /nwrite = 100 /" $S/cyclone_gx.in > hnu16l8_$seed.in
 $3 hnu16l8_$seed.in > hnu16l8_$seed.log 2>&1; grep Total hnu16l8_$seed.log; done
