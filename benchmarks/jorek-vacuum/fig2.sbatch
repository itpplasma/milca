#!/bin/bash
#SBATCH -J jorek-vac-fig2
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -c 8
#SBATCH -t 08:00:00
#SBATCH --array=0-2
#SBATCH -o /home/ert/jorek-20261220/vacuum/logs/fig2-%A_%a.out
# Hoelzl et al. 2012, Fig. 2: 2/1 tearing growth against the radius of a
# concentric ideal wall for three plasma resistivities. 2 MPI tasks x 8
# threads; 16 cores reserve 188.8 GiB, enforced by the guard.
ETAS=(1.e-5 1.e-6 1.e-7); TSTEPS=(300. 1000. 3000.)
export ETA=${ETAS[$SLURM_ARRAY_TASK_ID]} TSTEP=${TSTEPS[$SLURM_ARRAY_TASK_ID]} NSTEP=${NSTEP:-120}
export TAG=eta$ETA${EQ:+-${EQ// /-}}
exec /home/ert/jorek-20261220/mem_guard.sh 188.8 bash /home/ert/jorek-20261220/vacuum/milca/benchmarks/jorek-vacuum/run.sh \
  fixed nowall 1.01 1.02 1.05 1.1 1.2 1.5 2 4
