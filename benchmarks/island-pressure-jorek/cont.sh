#!/bin/bash
# Continue a finished run from its last restart with NSTEP implicit-Euler
# steps of TSTEP, in a new run directory, then postprocess its last two outputs.
# usage (in Slurm): cont.sh RUN_DIR NSTEP TSTEP [N_TOR]
set -uo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || { echo "cont.sh: run inside Slurm" >&2; exit 2; }
SRC=$1; NS=$2; DT=$3; NT=${4:-9}
R=$HOME/jorek-20261220; D=$R/island-p; BIN=$R/island/bin
source $R/jorek-env.sh
ulimit -s unlimited
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} OMP_STACKSIZE=1G
MPIRUN="mpirun --oversubscribe --bind-to none -x OMP_NUM_THREADS -x OMP_STACKSIZE -x LD_LIBRARY_PATH -n ${SLURM_NTASKS:-2}"
RUN=$D/runs/$SLURM_JOB_ID-cont-$(basename $SRC); mkdir -p $RUN; cd $RUN
cp $SRC/input $SRC/jorek_restart.h5 .
FIRST=$(ls $SRC/jorek0*.h5 | sed 's/.*jorek0*\([0-9]*\)\.h5/\1/' | sort -n | tail -1)
sed -i -e "s/^ *tstep_n.*/ tstep_n(1) = $DT/" -e "s/^ *nstep_n.*/ nstep_n(1) = $NS/" input
$MPIRUN $BIN/jorek_model183_n$NT < input > log183 2>&1; echo "MODEL183_EXIT=$?"
tail -n 5 log183
LAST=$((FIRST + NS)); python3 $D/post_cmd.py $LAST $((LAST - 10)) > post.cmd
$BIN/jorek2_postproc_n$NT < post.cmd > logpost 2>&1; echo "POSTPROC_EXIT=$?"
ls postproc | wc -l
