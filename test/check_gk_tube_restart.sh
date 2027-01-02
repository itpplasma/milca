#!/bin/sh
# An interrupted run of gk_tube_turb goes on from its checkpoint with the numbers of a run without interruption.
# Usage: check_gk_tube_restart.sh GK_TUBE_TURB CBC24_EIK cpu|gpu [single]
set -e
dir=gk-tube-restart-$3$4
rm -rf $dir; mkdir $dir; cp "$2" $dir/eik; cd $dir
input() { # NAME T_MAX CHECKPOINT TPRIM
  cat > in.nml <<N
&gk2
 eik='eik', out='$1', nx=16, ny=10, nv=8, nmu=4, y0=10, jtwist=5, fprim=0.8, tprim=$4, nu=0.05, par_fourier=.true., nu_v=1, p_v=4,
 nu_v_kpar=.true., d_perp=0.05, damp_ends=0.1, ends_step=0.03, init_amp=1, dt_out=0.1, t_max=$2, t_avg=0.1, phi_out=.true.,
 checkpoint=$3, device='$device'$precision
/
N
}
device=$3; precision=${4:+, precision=\'$4\'}
input whole 1.5 0 2.49; "$1" in.nml > whole.log
# Stops at t = 0.8 with the checkpoint of t = 0.6, and the last row of a file is torn.
input part 0.8 3 2.49; "$1" in.nml > first.log
printf '      0.9' >> part.q.dat
input part 1.5 3 2; if "$1" in.nml > other.log 2>&1; then echo 'another gradient accepted'; exit 1; fi
input part 1.5 3 2.49; "$1" in.nml > part.log
grep 'continued from t *0.6000' part.log
for run in whole part; do
  sed '1,/^# t /d' $run.q.dat > $run.rows
  grep 'Q_i average' $run.log > $run.average
done
[ $(wc -l < whole.rows) = 15 ]
cmp whole.rows part.rows; cmp whole.phi2.dat part.phi2.dat; cmp whole.phi.bin part.phi.bin; cmp whole.average part.average
[ $device = cpu ] || { cmp whole.balance.dat part.balance.dat; cmp whole.qky.dat part.qky.dat; }
cat part.average
