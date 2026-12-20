#!/bin/bash
# 2/1 tearing mode of JOREK's tear_circ_199 case (model 199, circular, R0 = 10,
# a = 1) with fixed boundary and with MILCA's n = 1 response; the n = 0
# harmonic keeps the fixed boundary.
# usage (in Slurm): run.sh CASE..., CASE = fixed | nowall | WALL_RADIUS (ideal
# wall about the boundary centre). Environment: ETA (plasma resistivity),
# NSTEP, TSTEP, NW (decoupled wall modes, default 64), TAG (run subdirectory),
# EQ (namelist key=value overrides of the equilibrium, e.g. F0=6.2),
# VAC_JOREK (JOREK executable), RESWALL (t or f).
set -uo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || { echo "run.sh: run inside Slurm" >&2; exit 2; }
R=$HOME/jorek-20261220; D=$R/vacuum
source $R/jorek-env.sh
ulimit -s unlimited
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} OMP_STACKSIZE=1G
MPIRUN="mpirun --oversubscribe --bind-to none -x OMP_NUM_THREADS -x OMP_STACKSIZE -x LD_LIBRARY_PATH -n ${SLURM_NTASKS:-2}"
J=${VAC_JOREK:-$D/bin/jorek_model199_n3}
TC=$R/JOREK/reg_tests/testcases/tear_circ_199
RUN=$D/runs/${SLURM_ARRAY_JOB_ID:-$SLURM_JOB_ID}/${TAG:-.}; mkdir -p $RUN
# Sets key = value in the namelist file input, adding keys that are absent.
set_input() {
  local kv k v
  for kv in "$@"; do
    k=${kv%%=*}; v=${kv#*=}
    if grep -qiE "^ *$k *=" input; then
      sed -i -E "s|^( *)$k *=.*|\1$k = $v|I" input
    else
      sed -i -E "0,/^ *\/ *$/s|^( *)/ *$| $k = $v\n/|" input
    fi
  done
}
STEPS="nstep_n=${NSTEP:-60} tstep_n=${TSTEP:-1000.}"
# JOREK's ideal-wall branch (resistive_wall=.f.) zeroes response_m_e and
# response_m_j without allocating them (iterorganization/JOREK at 963d5790a).
# The resistive branch with zero wall resistivity gives the same matrices,
# M_e = M_ee - M_ey M_ye. RESWALL=f selects the ideal-wall branch.
FREE="freeboundary=.t. freeboundary_equil=.f. resistive_wall=.${RESWALL:-t}. wall_resistivity_fact=0.d0"
PHYS="${ETA:+eta=$ETA} ${EQ:-}"
# Amplitude growth rate from the n = 1 magnetic energy in its linear window.
growth() {
  bash $R/JOREK/util/extract_live_data.sh energies energies.dat >/dev/null 2>&1
  awk '!/^%/ && $3 > 1e-18 && $3 < 1e-11 {n++; t[n]=$1; e[n]=$3}
       END {if (n > 1) printf "GAMMA %s %.6e (t %.3e..%.3e, %d points)\n", c, 0.5*log(e[n]/e[1])/(t[n]-t[1]), t[1], t[n], n;
            else print "GAMMA " c " none"}' c=$1 energies.dat
}
# JOREK writes boundary.txt before it reads the response file.
mkdir -p $RUN/boundary; cd $RUN/boundary; cp $TC/input input
set_input restart=.f. nstep_n=0 $FREE ${EQ:-}
$MPIRUN $J < input > log 2>&1
[ -f boundary.txt ] || { echo "no boundary.txt"; tail -20 log; exit 1; }
head -1 boundary.txt
FAILED=0
for C in "$@"; do
  mkdir -p $RUN/$C; cd $RUN/$C; cp $TC/input input
  if [ $C = fixed ]; then
    set_input restart=.f. $STEPS $PHYS
  else
    A="n_w=${NW:-64}"
    [ $C = nowall ] || A="$A wall=$C"
    $D/bin/jorek_vacuum boundary=../boundary/boundary.txt modes=1 $A > log_vacuum 2>&1
    cat log_vacuum
    set_input restart=.f. $STEPS $FREE $PHYS
  fi
  $MPIRUN $J < input > log 2>&1; rc=$?; echo "CASE $C EXIT=$rc"; [ $rc = 0 ] || FAILED=1
  grep -aE "n_w  |nd_bez|n_bnd  " log | head -3
  growth $C
done
exit $FAILED
