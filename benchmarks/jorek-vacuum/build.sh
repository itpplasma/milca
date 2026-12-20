#!/bin/bash
# Builds jorek_model199, unless present, with the settings of JOREK's tear_circ_199 case
# (n_tor = 3, n_plane = 4) and MILCA's generator jorek_vacuum into $D/bin.
# usage (in Slurm): build.sh [MILCA_REV]
set -euo pipefail
[ -n "${SLURM_JOB_ID:-}" ] || { echo "build.sh: run inside Slurm" >&2; exit 2; }
R=$HOME/jorek-20261220; D=$R/vacuum
source $R/jorek-env.sh
NJ=${SLURM_CPUS_PER_TASK:-16}
mkdir -p $D/bin
[ -d $D/milca/.git ] || git clone -q https://github.com/itpplasma/milca.git $D/milca
git -C $D/milca fetch -q origin && git -C $D/milca checkout -q ${1:-origin/main}
bash $D/milca/benchmarks/jorek-vacuum/build_generator.sh $D/milca $D/bin \
  "$JOREK_ENV/bin/gfortran" "-L$JOREK_ENV/lib -Wl,-rpath,$JOREK_ENV/lib -llapack -lblas"
if [ ! -x $D/bin/jorek_model199_n3 ]; then
  SRC=$D/src
  [ -d $SRC/.git ] || git clone -q $R/JOREK $SRC
  cd $SRC && git checkout -q 963d5790a && cp $R/Makefile.inc Makefile.inc
  make cleanall >/dev/null 2>&1 || true
  ./util/config.sh model=199 n_tor=3 n_coord_tor=1 l_pol_domm=0 n_plane=4 n_period=1 n_coord_period=1
  make -j $NJ jorek_model199
  mv jorek_model199 $D/bin/jorek_model199_n3
fi
ls -l $D/bin
