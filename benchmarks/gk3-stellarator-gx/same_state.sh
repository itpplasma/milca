#!/bin/bash
# One initial state of finite amplitude in gk_tube_turb and GX on a tube of tubes.py, compared mode by mode.
# usage, in a folder with TUBE.csv and TUBE.nml: bash same_state.sh REPOSITORY GK_TUBE_TURB GX PYTHON TUBE "NV NMU" ...
set -eu
S=$1/benchmarks; milca=$2; gx=$3; python=$4; tube=$5; shift 5
unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
for grid in "$@"; do
    read -r nv nmu <<< "$grid"; n=${tube}_${nv}_$nmu
    $python -I $S/gk3-stellarator-gx/eik.py $tube.csv $nv $nmu $S/gk2-cbc-gx/cyclone_gx.in
    $python -I $S/gk2-cbc-gx/gx_init.py init.nc 64 64 96 $nv $nmu 0.1 1
    sed -i "s/t_max = .*/t_max = 4.0\n dt = 0.01\n fixed_dt = true/; s/scheme = .*/scheme = \"rk4\"/; s/^ restart = false/ restart = true\n restart_from_file = \"init.nc\"/
        s/nwrite = .*/nwrite = 50/; s/nwrite_big = .*/nwrite_big = 50/; s/ fields = .*/ fields = true/" g$n.in
    sed "s/out='$tube'/out='m$n'/; s/nv=8/nv=$nv/; s/nmu=4/nmu=$nmu/; s/p_v=4/p_v=$((nv / 2))/; s/t_max=[0-9]*/t_max=4, dt_max=0.01, dt_out=0.01, init_amp=0.1, phi_out=.true./
        s/t_avg=[0-9]*/t_avg=0/" $tube.nml > m$n.nml
    $milca m$n.nml > m$n.log
    $gx g$n.in > g$n.log 2>&1
    echo "tube $tube, $grid velocities"; $python -I $S/gk2-cbc-gx/compare.py m$n g$n 0 0.5 1 2 3 4
done
