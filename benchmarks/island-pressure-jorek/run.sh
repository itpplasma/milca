#!/bin/bash
# One chi_par/chi_perp of the coupled case: model180 imports the grid and
# field of island-heat-jorek, model183 relaxes to the steady state.
# usage (in Slurm): [GRID=NFLUXxNTHT] run.sh RATIO [N_TOR [KEY=VALUE ...]], the pairs
# override input. GRID selects gvec2jorek_NFLUXxNTHT.dat (island-heat-jorek's
# gvec2jorek_island.py NFLUX NTHT) instead of the 41x64 gvec2jorek.dat.
set -uo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || { echo "run.sh: run inside Slurm" >&2; exit 2; }
RATIO=$1; NT=${2:-9}; shift $(( $# < 2 ? $# : 2 ))
TAG=""; [ $# -eq 0 ] || TAG=$(printf -- '-%s' "$@" | tr -c 'A-Za-z0-9.=_-' '_')
R=$HOME/jorek-20261220; D=$R/island-p; BIN=$R/island/bin
source $R/jorek-env.sh
ulimit -s unlimited
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} OMP_STACKSIZE=1G
MPIRUN="mpirun --oversubscribe --bind-to none -x OMP_NUM_THREADS -x OMP_STACKSIZE -x LD_LIBRARY_PATH -n ${SLURM_NTASKS:-2}"
RUN=$D/runs/$SLURM_JOB_ID-r$RATIO-n$NT${GRID:+-g$GRID}$TAG; mkdir -p $RUN; cd $RUN
cp $D/input_init $D/input .
if [ -n "${GRID:-}" ]; then
  cp $D/gvec2jorek_$GRID.dat gvec2jorek.dat
  for f in input_init input; do
    $R/JOREK/util/setinput.sh $f n_flux=${GRID%x*} n_tht=${GRID#*x}
  done
else
  cp $D/gvec2jorek.dat .
fi
$MPIRUN $BIN/jorek_model180_n$NT < input_init > log180 2>&1; echo "MODEL180_EXIT=$?"
ZKPERP=$(grep -oP '^ *ZK_perp *= *\K[0-9.eEdD+-]+' input | tr dD ee)
ZKPAR=$(python3 -c "print('%.6e' % ($RATIO*$ZKPERP))")
$R/JOREK/util/setinput.sh input ZK_par=$ZKPAR
for kv in "$@"; do $R/JOREK/util/setinput.sh input "$kv"; done
$MPIRUN $BIN/jorek_model183_n$NT < input > log183 2>&1; echo "MODEL183_EXIT=$?"
tail -n 20 log183
python3 $D/post_cmd.py > post.cmd
$BIN/jorek2_postproc_n$NT < post.cmd > logpost 2>&1; echo "POSTPROC_EXIT=$?"
ls postproc | wc -l
