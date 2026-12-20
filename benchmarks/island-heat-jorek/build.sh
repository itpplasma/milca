#!/bin/bash
# Builds jorek_model180 and jorek_model183 with the vacuum field read from
# gvec2jorek.dat (use_ext_field) into $D/bin. Run inside Slurm.
set -euo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || { echo "build.sh: run inside Slurm" >&2; exit 2; }
R=$HOME/jorek-20261220; D=$R/island
source $R/jorek-env.sh
NJ=${SLURM_CPUS_PER_TASK:-16}
SRC=$D/src
[ -d $SRC/.git ] || git clone -q $R/JOREK $SRC
cd $SRC && git checkout -q 963d5790a && cp $R/Makefile.inc Makefile.inc
mkdir -p $D/bin
for m in 180 183; do
  make cleanall >/dev/null 2>&1 || true
  ./util/config.sh model=$m n_tor=${N_TOR:-9} n_coord_tor=3 l_pol_domm=0 n_plane=${N_PLANE:-32} \
    n_period=1 n_coord_period=1 with_TiTe=.false. with_vpar=.false. use_domm=.false. use_ext_field=.true.
  make -j $NJ jorek_model$m
  mv jorek_model$m $D/bin/jorek_model${m}_n${N_TOR:-9}
done
make -j $NJ jorek2_postproc
mv jorek2_postproc $D/bin/jorek2_postproc_n${N_TOR:-9}
ls -l $D/bin
