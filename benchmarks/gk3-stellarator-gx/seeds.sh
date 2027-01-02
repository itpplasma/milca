#!/bin/bash
# Small case of a tube of tubes.py: 32 x 32 x 96 points, equal velocities in both codes, many random initial states.
# usage, in a folder with TUBE.csv and TUBE.nml on a machine with a card: bash seeds.sh REPOSITORY GK_TUBE_TURB GX PYTHON TUBE "SEEDS OF MILCA" "SEEDS OF GX"
# Of the environment: GRID, the velocities ("8 8"), END (400), V2 (.true.: v^2 of the curvature drift as in GX, .false.: its square at the nodes).
# then: python3 -I ../gk2-cbc-gx/heat_flux.py 150 m*.q.dat g*.out.nc
set -eu; export LC_ALL=C    # a point in the numbers of printf
S=$1/benchmarks; milca=$2; gx=$3; python=$4; tube=$5; end=${END:-400} v2=${V2:-.true.}; read -r nv nmu <<< "${GRID:-8 8}"; n=${tube}_${nv}x$nmu
unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
for s in $6; do
    sed "s/out='$tube'/out='m${n}_$s'/; s/nx=64, ny=64/nx=32, ny=32/; s/nv=8/nv=$nv/; s/nmu=4/nmu=$nmu/; s/p_v=4/p_v=$((nv / 2))/; s/seed=1/seed=$s/
        s/t_max=[0-9]*/t_max=$end, v2_hermite=$v2/" $tube.nml > m${n}_$s.nml
    $milca m${n}_$s.nml > m${n}_$s.log
done
[ -z "$7" ] || $python -I $S/gk3-stellarator-gx/eik.py $tube.csv $nv $nmu $S/gk2-cbc-gx/cyclone_gx.in
for s in $7; do
    sed "s/^ nx = .*/ nx = 32/; s/^ ny = .*/ ny = 32/; s/t_max = .*/t_max = $(printf %.1f $end)/; s/random_seed = .*/random_seed = $s/" g${tube}_${nv}_$nmu.in > g${n}_$s.in
    $gx g${n}_$s.in > g${n}_$s.log 2>&1
done
