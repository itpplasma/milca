#!/bin/bash
#SBATCH -J jorek-vac-build
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 02:00:00
#SBATCH -o /home/ert/jorek-20261220/vacuum/logs/build-%j.out
# 16 cores reserve 188.8 GiB, enforced by the guard.
exec /home/ert/jorek-20261220/mem_guard.sh 188.8 bash /home/ert/jorek-20261220/vacuum/build.sh "$@"
