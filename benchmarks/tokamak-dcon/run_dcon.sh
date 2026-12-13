#!/usr/bin/env bash
# DCON (GPEC, MIT) on a G-EQDSK file: run_dcon.sh DCON GFILE RUNDIR [KEY=VALUE ...]
# Keys (defaults): PSIHIGH=0.8 (wall or plasma edge in psin), PSILOW=1e-4
# (start of the integration at the axis), NN=1,
# DMLOW=8 DMHIGH=8 (harmonic window beyond the q range), MPSI=256,
# MTHETA=512, VAC=t (free-boundary energies), WALL=20 (conformal wall at
# WALL times the plasma radius, >= 10 means no wall), JAC=pest, ODE
# tolerances TOLNR=1e-6 TOLR=1e-7 and SINGFAC=1e-4 (the GPEC example values).
set -euo pipefail
dcon=$(realpath "$1"); gfile=$(realpath "$2"); run=$3; shift 3
PSIHIGH=0.8 PSILOW=1e-4 NN=1 DMLOW=8 DMHIGH=8 MPSI=256 MTHETA=512 VAC=t WALL=20 JAC=pest
TOLNR=1e-6 TOLR=1e-7 SINGFAC=1e-4
for kv in "$@"; do eval "$kv"; done
mkdir -p "$run"; cd "$run"
cat > equil.in <<IN
&EQUIL_CONTROL
  eq_type="efit" eq_filename="$gfile" jac_type="$JAC"
  power_bp=0 power_b=0 power_r=0
  grid_type="ldp" psilow=$PSILOW psihigh=$PSIHIGH mpsi=$MPSI mtheta=$MTHETA
  newq0=0 input_only=f profile_source="values"
/
&EQUIL_OUTPUT
  gse_flag=f out_eq_1d=t bin_eq_1d=f out_eq_2d=f bin_eq_2d=f out_2d=f bin_2d=f
  dump_flag=f
/
IN
cat > dcon.in <<IN
&DCON_CONTROL
  bal_flag=f mat_flag=t ode_flag=t vac_flag=$VAC mer_flag=t sas_flag=f
  qlow=0 qhigh=1e3 sing_start=0 nn=$NN delta_mlow=$DMLOW delta_mhigh=$DMHIGH
  delta_mband=0 mthvac=960 thmax0=1 kin_flag=f con_flag=f
  tol_nr=$TOLNR tol_r=$TOLR crossover=1e-2 singfac_min=$SINGFAC ucrit=1e3
  termbycross_flag=f
/
&DCON_OUTPUT
  crit_break=t ahb_flag=f msol_ahb=1 mthsurf0=1 bin_euler=f bin_vac=f
  euler_stride=1 out_bal1=f bin_bal1=f out_bal2=f bin_bal2=f netcdf_out=f
/
IN
cat > vac.in <<IN
&MODES mth=480 xiin(1:9)=0 0 0 0 0 0 0 1 0 lsymz=.TRUE. leqarcw=1 lzio=0
  lgato=0 lrgato=0 /
&DEBUGS checkd=.FALSE. check1=.FALSE. check2=.FALSE. checke=.FALSE.
  checks=.FALSE. wall=.FALSE. lkplt=0 /
&VACDAT ishape=6 aw=0.05 bw=1.5 cw=0 dw=0.5 tw=0.05 nsing=500 epsq=1e-05
  noutv=37 idgt=6 idot=0 idsk=0 delg=15.01 delfac=0.001 cn0=1 /
&SHAPE ipshp=0 xpl=100 apl=1 a=$WALL b=170 bpl=1 dpl=0 r=1 abulg=0.932
  bbulg=17.0 tbulg=0.02 qain=2.5 /
&DIAGNS lkdis=.FALSE. ieig=0 iloop=0 lpsub=1 nloop=128 nloopr=0 nphil=3
  nphse=1 xofsl=0 ntloop=32 aloop=0.01 bloop=1.6 dloop=0.5 rloop=1.0
  deloop=0.001 mx=21 mz=21 nph=0 nxlpin=6 nzlpin=11 epslp=0.02 xlpmin=0.7
  xlpmax=2.7 zlpmin=-1.5 zlpmax=1.5 linterior=2 /
&SPRK nminus=0 nplus=0 mphi=16 lwrt11=0 civ=0.0 sp2sgn1=1 sp2sgn2=1
  sp2sgn3=1 sp2sgn4=1 sp2sgn5=1 sp3sgn1=-1 sp3sgn2=-1 sp3sgn3=-1 sp3sgn4=1
  sp3sgn5=1 lff=0 ff=1.6 /
IN
"$dcon" > dcon.log 2>&1
