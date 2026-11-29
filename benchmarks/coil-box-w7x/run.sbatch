#!/bin/bash
#SBATCH -c 64 -t 08:00:00 -o logs/%x-%j.out
# One coil-box run (README.md). usage: sbatch -J NAME run.sbatch KIND(vac|eq) MODES
#   [SOURCE U0 U1 PERIODS RINGS ORDER]; R: run root with coils.w7x, wall.txt,
#   build/ and mem_guard.sh
: "${R:?}"; kind=$1; modes=$2; src=${3:-0}; u0=${4:-0.04}; u1=${5:-0.97}; np=${6:-300}; nr=${7:-12}; ord=${8:-3}
W=$R/out/$SLURM_JOB_NAME; mkdir -p $W; cd $W
source ~/opt/milca-env.sh; ulimit -s unlimited; export OMP_STACKSIZE=1G
export OMP_NUM_THREADS=64 GFORTRAN_UNBUFFERED_PRECONNECTED=y
cat > case.nml <<NML
&box
 coils_file = "$R/coils.w7x", wall_file = "$R/wall.txt",
 extcur = -13400.0, -13400.0, -13400.0, -13400.0, -13400.0, 0.0, 0.0,
 period = 5, nring = $nr, ncore = 16, nthmax = 384, order = $ord, modes = $modes, map_modes = 8,
 trace_lines = 64, trace_periods = $np, trace_u0 = $u0, trace_u1 = $u1, trace_file = "poincare.txt"
/
&plasma
 axis_rc(0:8) = 5.560690669556256, 0.3707398309647381, 0.01615269288672755, 0.0011820724983051967, 3.4377386838029156e-06, -4.714237755368811e-05, -6.23133271265022e-05, 2.0662258061659698e-06, -0.00011325667515950072,
 axis_zs(0:8) = 0.0, 0.30815695458622544, 0.018637400241085074, 0.000261743895528833, -5.782075167515754e-05, 0.00012912120531410697, -3.088496300260523e-05, -1.954501727828664e-05, 8.321363927923368e-05,
 source_peak = $src, source_width = 0.25, chi_perp = 1.0, chi_ratio = 1.0e4,
 g_par = 1.0, g_ratio = 1.0e4, decades = 1, source_steps = 2
/
NML
if [ $kind = vac ]; then exe=coil_box_vacuum; else exe=coil_box_equilibrium; fi
/usr/bin/time -f "wall %e s maxrss %M kB" $R/mem_guard.sh 400 $R/build/$exe case.nml > run.log 2>&1; echo rc=$? >> run.log
