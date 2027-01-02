#!/bin/bash
# One initial state of finite amplitude in gk_tube_turb and GX on a tube of tubes.py, compared mode by mode.
# DT (0.01), END (4), N, the points in x and in y (64), SEED (1) and V2 (.true.: v^2 of the curvature drift as in GX) of the environment: END beyond the saturation compares the heat flux of the turbulence, see gk2-cbc-gx/same_state.sh.
# usage, in a folder with TUBE.csv and TUBE.nml: bash same_state.sh REPOSITORY GK_TUBE_TURB GX PYTHON TUBE "NV NMU" ...
set -eu; export LC_ALL=C    # a point in the numbers of printf
S=$1/benchmarks; milca=$2; gx=$3; python=$4; tube=$5 dt=${DT:-0.01} end=${END:-4} nx=${N:-64} seed=${SEED:-1} v2=${V2:-.true.}; shift 5
unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
for grid in "$@"; do
    read -r nv nmu <<< "$grid"; n=${tube}_${nv}_$nmu
    $python -I $S/gk3-stellarator-gx/eik.py $tube.csv $nv $nmu $S/gk2-cbc-gx/cyclone_gx.in
    $python -I $S/gk2-cbc-gx/gx_init.py init.nc $nx $nx 96 $nv $nmu 0.1 $seed
    sed -i "s/^ nx = .*/ nx = $nx/; s/^ ny = .*/ ny = $nx/; s/t_max = .*/t_max = $(printf %.1f $end)\n dt = $dt\n fixed_dt = true/; s/scheme = .*/scheme = \"rk4\"/; s/^ restart = false/ restart = true\n restart_from_file = \"init.nc\"/
        s/nwrite = .*/nwrite = 50/; s/nwrite_big = .*/nwrite_big = 50/; s/ fields = .*/ fields = true/" g$n.in
    sed "s/out='$tube'/out='m$n'/; s/nx=64, ny=64/nx=$nx, ny=$nx/; s/seed=1/seed=$seed/; s/nv=8/nv=$nv/; s/nmu=4/nmu=$nmu/; s/p_v=4/p_v=$((nv / 2))/; s/t_max=[0-9]*/t_max=$end, dt_max=$dt, cfl=100, dt_out=$dt, init_amp=0.1, phi_out=.true., v2_hermite=$v2/
        s/t_avg=[0-9]*/t_avg=0/" $tube.nml > m$n.nml
    $milca m$n.nml > m$n.log
    $gx g$n.in > g$n.log 2>&1
    echo "tube $tube, $grid velocities"; $python -I $S/gk2-cbc-gx/compare.py m$n g$n
done
