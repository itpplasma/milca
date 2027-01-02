#!/bin/bash
#SBATCH --job-name=gk2-growth --cpus-per-task=8 --gres=gpu:1 --time=02:00:00 --output=growth-%j.txt
# Linear part of the small Cyclone case, gk_tube_turb against GX, both on the card, from one initial state.
# usage, in an empty folder: sbatch growth.sbatch REPOSITORY GK_TUBE_TURB GX PYTHON [NU "NV NMU" ...]      PYTHON: with numpy and netCDF4
# NU: collision frequency of the Dougherty operator, then the velocity grids. Without them the collisionless table
# V2=.true. of the environment: v^2 of the curvature drift in MILCA as in GX
set -u
S=$1/benchmarks/gk2-cbc-gx; milca=$2; gx=$3; python=$4; nu=${5:-0}
if [ $# -gt 5 ]; then grids=("${@:6}"); else grids=("8 4" "8 8" "16 8" "24 12" "24 24"); fi
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_STACKSIZE=512M; unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
cp $1/test/data/gk-cbc/cbc24.eik.out .
echo nv,nmu,ky,gamma_milca,gamma_gx,omega_milca,omega_gx > growth.csv
for r in "${grids[@]}"; do
    set -- $r; n=$1_$2
    sed "s/nhermite = .*/nhermite = $1/; s/nlaguerre = .*/nlaguerre = $2/; s/nonlinear_mode = .*/nonlinear_mode = false/
        s/t_max = .*/t_max = 120.0/; s/^ dt = .*/ dt = 0.01/; s/vnewk = .*/vnewk = [ $nu ]/; s/nwrite = .*/nwrite = 50/; s/nwrite_big = .*/nwrite_big = 50/" $S/small.in > g$n.in
    $python $S/gx_init.py init.restart.nc 48 16 24 $1 $2 1e-3 1
    $gx g$n.in > g$n.log 2>&1
    cat > m$n.nml <<N
&gk2
 eik='cbc24.eik.out', out='m$n', nx=48, ny=16, nv=$1, nmu=$2, y0=10, jtwist=5, fprim=0.8, tprim=2.49, par_fourier=.true.,
 nu=$nu, damp_ends=0.1, nu_v=1, p_v=$(($1 / 2 < 20 ? $1 / 2 : 20)), nu_v_kpar=.true., d_perp=0.05, p_perp=2, t_max=120, dt_max=0.01, cfl=5,
 dt_out=0.5, t_avg=60, nonlinear=.false., phi_out=.true., device='gpu', precision='double', v2_hermite=${V2:-.false.}
/
N
    $milca m$n.nml > m$n.log; $python -I $S/growth.py $1 $2 m$n g$n 60 120 >> growth.csv
done
