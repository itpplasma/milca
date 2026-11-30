#!/bin/bash
#SBATCH -c 64 -t 08:00:00 -o logs/%x-%j.out
# usage: sbatch -J NAME --export=ALL,R=RUNROOT,BUILD=BUILDDIR run.sbatch KIND(vac|eq) MODES SOURCE [U0 U1 PERIODS RINGS ORDER]
kind=$1; modes=$2; src=${3:-0}; u0=${4:-0.3}; u1=${5:-1.0}; np=${6:-300}; nr=${7:-12}; ord=${8:-3}
W=$R/out/$SLURM_JOB_NAME; mkdir -p $W; cd $W
source ~/opt/milca-env.sh; ulimit -s unlimited; export OMP_STACKSIZE=1G
export OMP_NUM_THREADS=64 GFORTRAN_UNBUFFERED_PRECONNECTED=y
cat > case.nml <<NML
&box
 coils_file = "$R/coils.lhd", wall_file = "$R/wall.txt",
 extcur = 1.0, 1.0, 1.0, 1.0, 1.0,
 period = 10, nring = $nr, ncore = 16, nthmax = 384, order = $ord, modes = $modes, map_modes = 8,
 trace_lines = 64, trace_periods = $np, trace_u0 = $u0, trace_u1 = $u1, trace_file = "poincare.txt"
/
&plasma
 axis_rc(0:4) = 3.6732573, 0.041773373, 0.00057400333, -0.00010690666, 1.157575e-05,
 axis_zs(0:4) = 0.0, -0.04380819, -0.00022247881, 4.6674663e-05, -5.2995405e-06,
 source_peak = $src, source_width = 0.2, chi_perp = 1.0, chi_ratio = 1.0e4,
 g_par = 1.0, g_ratio = 1.0e4, decades = 1, source_steps = 2
/
NML
if [ $kind = vac ]; then exe=coil_box_vacuum; else exe=coil_box_equilibrium; fi
/usr/bin/time -f "wall %e s maxrss %M kB" $R/mem_guard.sh 400 $BUILD/$exe case.nml > run.log 2>&1; echo rc=$? >> run.log
