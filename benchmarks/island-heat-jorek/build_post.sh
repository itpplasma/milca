#!/bin/bash
# Builds jorek2_postproc for model183 with the settings of build.sh. Run inside Slurm.
set -euo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || exit 2
R=$HOME/jorek-20261220; D=$R/island
source $R/jorek-env.sh
cd $D/src
./util/config.sh model=183 n_tor=${N_TOR:-9} n_coord_tor=3 l_pol_domm=0 n_plane=${N_PLANE:-32} \
  n_period=1 n_coord_period=1 with_TiTe=.false. with_vpar=.false. use_domm=.false. use_ext_field=.true.
make -j ${SLURM_CPUS_PER_TASK:-16} jorek2_postproc
mv jorek2_postproc $D/bin/jorek2_postproc_n${N_TOR:-9}
