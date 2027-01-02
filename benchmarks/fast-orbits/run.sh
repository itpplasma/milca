#!/bin/sh
# Runs of ascot5.py in its folder WORK: run.sh ALPHA_ORBITS ASCOT5_MAIN, threads in OMP_NUM_THREADS
set -e
for c in along-free against-free wall-gyration-free along against along-diffusion against-diffusion against-wall-gyration; do
    "$1" $c-orbits.nml > $c-milca.txt 2>&1
    "$2" --in=$c > $c-ascot5.txt 2>&1
done
