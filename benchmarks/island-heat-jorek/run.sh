#!/bin/bash
# One chi_par/chi_perp: model180 imports the grid and field, model183 runs
# implicit Euler to the steady state. usage (in Slurm): run.sh RATIO [N_TOR]
set -uo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || { echo "run.sh: run inside Slurm" >&2; exit 2; }
RATIO=$1; NT=${2:-9}; INPUT=${3:-input}
R=$HOME/jorek-20261220; D=$R/island
source $R/jorek-env.sh
ulimit -s unlimited
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} OMP_STACKSIZE=1G
MPIRUN="mpirun --oversubscribe --bind-to none -x OMP_NUM_THREADS -x OMP_STACKSIZE -x LD_LIBRARY_PATH -n ${SLURM_NTASKS:-2}"
RUN=$D/runs/$SLURM_JOB_ID-r$RATIO-n$NT; mkdir -p $RUN; cd $RUN
cp $D/gvec2jorek.dat $D/input_init .
cp $D/$INPUT input
$MPIRUN $D/bin/jorek_model180_n$NT < input_init > log180 2>&1; echo "MODEL180_EXIT=$?"
ZKPERP=$(grep -oP '^ *ZK_perp *= *\K[0-9.eEdD+-]+' input | tr dD ee)
ZKPAR=$(python3 -c "print('%.6e' % ($RATIO*$ZKPERP))")
$R/JOREK/util/setinput.sh input ZK_par=$ZKPAR
$MPIRUN $D/bin/jorek_model183_n$NT < input > log183 2>&1; echo "MODEL183_EXIT=$?"
tail -n 30 log183
cat > post.cmd <<'P'
namelist input
set linepoints 100
expressions R Z T
mark_coords 1
for step ${NSTEP:-60} do
  pol_line 3.0 0.0 3.99 0.0 0.
  pol_line 3.0 0.0 3.0 0.99 0.
  pol_line 3.0 0.0 2.01 0.0 0.
done
P
$D/bin/jorek2_postproc_n$NT < post.cmd > logpost 2>&1; echo "POSTPROC_EXIT=$?"
ls postproc
ls $RUN
