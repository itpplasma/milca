#!/bin/bash
# Small Cyclone case with collisions, 20 s in gk_tube_turb and 130 s in GX per initial state on an RTX PRO 6000.
# usage, in an empty folder on a machine with a card: bash seeds.sh REPOSITORY GK_TUBE_TURB GX "SEEDS OF MILCA" "SEEDS OF GX" [TPRIM]
# Of the environment: NU (0.05), GRID, the velocities ("8 8"), ENDS, the step that sets the damping at the ends in gk_tube_turb (0, its own), END (600).
# then: python3 -I heat_flux.py 150 m_*.q.dat h_*.out.nc
set -eu; export LC_ALL=C    # a point in the numbers of printf
S=$1/benchmarks/gk2-cbc-gx; milca=$2; gx=$3; tprim=${6:-2.49} nu=${NU:-0.05} ends=${ENDS:-0} end=${END:-600}; read -r nv nmu <<< "${GRID:-8 8}"
unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
cp $1/test/data/gk-cbc/cbc24.eik.out .
for s in $4; do
    sed "s/cbc_1/m_$s/; s/seed=1/seed=$s/; s/nx=192, ny=64/nx=64, ny=32/; s/nv=8/nv=$nv/; s/nmu=4/nmu=$nmu/; s/p_v=4/p_v=$((nv / 2))/; s/y0=28.2/y0=14.1/; s/jtwist=0/jtwist=7/
        s/tprim=2.49/tprim=$tprim, nu=$nu, ends_step=$ends/; s/t_max=1000/t_max=$end/; s/t_avg=300/t_avg=150/" $S/cyclone.nml > m_$s.nml
    $milca m_$s.nml > m_$s.log
done
for s in $5; do
    sed "s/nhermite = .*/nhermite = $nv/; s/nlaguerre = .*/nlaguerre = $nmu/; s/random_seed = .*/random_seed = $s/; s/ny = 64 .*/ny = 32/; s/nx = 192 .*/nx = 64/; s/y0 = .*/y0 = 14.1\n jtwist = 7/
        s/t_max = .*/t_max = $(printf %.1f $end)/; s/vnewk = .*/vnewk = [ $nu, 0.0 ]/; s/tprim = .*/tprim = [ $tprim, 0.0 ]/; s/nwrite = .*/nwrite = 50/" $S/cyclone_gx.in > h_$s.in
    $gx h_$s.in > h_$s.log 2>&1
done
