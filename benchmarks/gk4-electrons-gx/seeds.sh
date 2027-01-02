#!/bin/bash
# Kinetic electrons of mass 0.01 in a box of 48 x 16 x 24 points, 16 x 8 velocities, from many initial states: 102 s in gk_tube_plasma and
# 290 s in GX per state on an RTX PRO 6000. The means of OUT.q.dat and of Diagnostics/HeatFlux_st are taken over t >= 50.
# usage, in an empty folder on a machine with a card: bash seeds.sh REPOSITORY GK_TUBE_PLASMA GX "SEEDS OF MILCA" "SEEDS OF GX"
set -eu
S=$1/benchmarks/gk4-electrons-gx; milca=$2; gx=$3
unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
cp $1/test/data/gk-cbc/cbc24.eik.out .
for s in $4; do
    cat > m_$s.nml <<N
&plasma
 eik='cbc24.eik.out', out='m_$s', nx=48, ny=16, nv=16, nmu=8, y0=10, jtwist=5, species=2, charge=1,-1, mass=1,0.01, density=1,1, temperature=1,1,
 fprim=0.8,0.8, tprim=2.49,2.49, nu=0.01,0.05, beta=1e-3, d_perp=0.05, nu_v=1, p_v=8, damp_ends=0.1, t_max=150, t_avg=50, dt_out=0.5, seed=$s, device='gpu'
/
N
    $milca m_$s.nml > m_$s.log
done
for s in $5; do
    sed "s/nlaguerre = .*/nlaguerre = 8/; s/random_seed = .*/random_seed = $s/; s/ny = 64 .*/ny = 16/; s/nx = 192 .*/nx = 48/; s/y0 = .*/y0 = 10.0\n jtwist = 5/
        s/t_max = .*/t_max = 150.0/; s/vnewk = .*/vnewk = [ 0.01, 0.05 ]/; s/ mass .*= .*/ mass = [ 1.0, 0.01 ]/; s/nwrite = .*/nwrite = 50/
        s/ei_colls = .*/ei_colls = false\n fbpar = 0.0/" $S/electrons_gx.in > h_$s.in
    $gx h_$s.in > h_$s.log 2>&1
done
