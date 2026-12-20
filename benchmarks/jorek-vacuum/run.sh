#!/bin/bash
# Gates 1 and 3: the 2/1 tearing mode of JOREK's tear_circ_199 case (model 199,
# circular, R0 = 10, a = 1) with fixed boundary and with MILCA's n = 1 response.
# usage (in Slurm): run.sh CASE..., CASE = fixed | nowall0 (n_w = 0) |
#   nowall | WALL_RADIUS (ideal wall about the boundary centre); n_w = $NW (16)
# otherwise. The n = 0 harmonic keeps the fixed boundary.
set -uo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || { echo "run.sh: run inside Slurm" >&2; exit 2; }
R=$HOME/jorek-20261220; D=$R/vacuum
source $R/jorek-env.sh
ulimit -s unlimited
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} OMP_STACKSIZE=1G
MPIRUN="mpirun --oversubscribe --bind-to none -x OMP_NUM_THREADS -x OMP_STACKSIZE -x LD_LIBRARY_PATH -n ${SLURM_NTASKS:-2}"
J=$D/bin/jorek_model199_n3; SET=$R/JOREK/util/setinput.sh
TC=$R/JOREK/reg_tests/testcases/tear_circ_199
RUN=$D/runs/$SLURM_JOB_ID; mkdir -p $RUN
STEPS="nstep_n=${NSTEP:-60} tstep_n=${TSTEP:-3000.}"
FREE="freeboundary=.t. freeboundary_equil=.f. resistive_wall=.f."
# JOREK writes boundary.txt before it reads the response file.
mkdir -p $RUN/boundary; cd $RUN/boundary; cp $TC/input input
$SET input restart=.f. nstep_n=0 $FREE
$MPIRUN $J < input > log 2>&1
[ -f boundary.txt ] || { echo "no boundary.txt"; tail -20 log; exit 1; }
head -1 boundary.txt
for C in "$@"; do
  mkdir -p $RUN/$C; cd $RUN/$C; cp $TC/input input
  if [ $C = fixed ]; then
    $SET input restart=.f. $STEPS
  else
    case $C in
      nowall0) A="n_w=0" ;;
      nowall) A="n_w=${NW:-16}" ;;
      *) A="n_w=${NW:-16} wall=$C" ;;
    esac
    $D/bin/jorek_vacuum boundary=../boundary/boundary.txt modes=1 $A > log_vacuum 2>&1
    cat log_vacuum
    $SET input restart=.f. $STEPS $FREE
  fi
  $MPIRUN $J < input > log 2>&1; echo "CASE $C EXIT=$?"
  grep -iE "STARWALL|n_w |nd_bez|n_bnd|boundary.*check|ERROR" log | sort | uniq -c | head -20
  bash $R/JOREK/util/extract_live_data.sh growth_rates growth_rates.dat >/dev/null 2>&1
  tail -n 3 growth_rates.dat 2>/dev/null
done
