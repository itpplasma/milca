#!/bin/bash
#SBATCH -J island-p
#SBATCH -N 1
#SBATCH -n 5
#SBATCH -c 3
#SBATCH -t 10:00:00
#SBATCH -o /home/ert/jorek-20261220/island-p/logs/run-%j.out
# 5 MPI tasks (one per pair of toroidal harmonics of n_tor = 9) x 3 threads; 15 cores reserve 177 GiB, enforced by the guard.
# usage: sbatch run.sbatch RATIO [N_TOR]
exec /home/ert/jorek-20261220/mem_guard.sh 177 bash /home/ert/jorek-20261220/island-p/run.sh "$@"
