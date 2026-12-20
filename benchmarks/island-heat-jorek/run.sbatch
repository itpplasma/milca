#!/bin/bash
#SBATCH -J island-run
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -c 8
#SBATCH -t 04:00:00
#SBATCH -o /home/ert/jorek-20261220/island/logs/run-%j.out
# 2 MPI tasks x 8 threads; 16 cores reserve 188.8 GiB, enforced by the guard.
# usage: sbatch run.sbatch RATIO [N_TOR]
exec /home/ert/jorek-20261220/mem_guard.sh 188.8 bash /home/ert/jorek-20261220/island/run.sh "$@"
