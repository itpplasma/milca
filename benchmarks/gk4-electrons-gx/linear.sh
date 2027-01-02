#!/bin/bash
# Linear part of the small boxes with kinetic electrons, gk_tube_plasma against GX, from one initial state.
# usage, in an empty folder on a machine with a card: bash linear.sh REPOSITORY GK_TUBE_PLASMA GX PYTHON MASS "NU_I NU_E" DT T_MAX "NV NMU" ...
# NX (48) and NY (16) of the environment set the grid across the field, DAMP (0.1) the damping at the ends of the chains.
# linear.csv: growth rate and frequency per k_y over the second half of the run. zonal.csv: potential of k_y = 0 per k_x, columns in growth.py
set -eu; export LC_ALL=C    # a point in the numbers of printf
S=$1/benchmarks; milca=$2; gx=$3; python=$4; mass=$5; read -r nui nue <<< "$6"; dt=$7; end=$8 nx=${NX:-48} ny=${NY:-16} damp=${DAMP:-0.1}; shift 8
unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
cp $S/../test/data/gk-cbc/cbc24.eik.out .
every=$(awk "BEGIN{print int(0.5/$dt + 0.5)}"); half=$(awk "BEGIN{print $end/2}"); short=$(awk "BEGIN{print ($end > 50) ? 10 : $end/5}")
echo nv,nmu,ky,gamma_milca,gamma_gx,omega_milca,omega_gx > linear.csv
for grid in "$@"; do
    read -r nv nmu <<< "$grid"; n=${nv}_$nmu
    $python -I $S/gk2-cbc-gx/gx_init.py init.nc $nx $ny 24 $nv $nmu 1e-3 1 2
    sed "s/nhermite = .*/nhermite = $nv/; s/nlaguerre = .*/nlaguerre = $nmu/; s/^ cfl = .*/ dt = $dt\n fixed_dt = true/; s/scheme = .*/scheme = \"rk4\"/
        s/t_max = .*/t_max = $(printf %.1f $end)/; s/nonlinear_mode = .*/nonlinear_mode = false/; s/^ ny = .*/ ny = $ny/; s/^ nx = .*/ nx = $nx/; s/y0 = .*/y0 = 10.0\n jtwist = 5/; s/^\[Diagnostics\]/[Expert]\n damp_ends_amp = $(printf %.3f $damp)\n\n[Diagnostics]/
        s/vnewk = .*/vnewk = [ $nui, $nue ]/; s/ mass .*= .*/ mass = [ 1.0, $mass ]/; s/ei_colls = .*/ei_colls = false\n fbpar = 0.0/
        s/^ restart = .*/ restart = true\n restart_from_file = \"init.nc\"/; s/nwrite = .*/nwrite = $every/; s/nwrite_big = .*/nwrite_big = $every/; s/ fields = .*/ fields = true/" \
        $S/gk4-electrons-gx/electrons_gx.in > g$n.in
    cat > m$n.nml <<N
&plasma
 eik='cbc24.eik.out', out='m$n', nx=$nx, ny=$ny, nv=$nv, nmu=$nmu, y0=10, jtwist=5, species=2, charge=1,-1, mass=1,$mass, density=1,1, temperature=1,1,
 fprim=0.8,0.8, tprim=2.49,2.49, nu=$nui,$nue, beta=1e-3, d_perp=0.05, nu_v=1, p_v=$((nv / 2)), damp_ends=$damp, t_max=$end, t_avg=$end, dt_out=0.5,
 dt_max=$dt, cfl=100, init_amp=1e-3, seed=1, nonlinear=.false., phi_out=.true., device='gpu', precision='double'
/
N
    sed "s/out='m$n'/out='s$n'/; s/t_max=$end, t_avg=$end, dt_out=0.5/t_max=$short, t_avg=$short, dt_out=$dt/" m$n.nml > s$n.nml
    $milca m$n.nml > m$n.log; $milca s$n.nml > s$n.log; $gx g$n.in > g$n.log 2>&1
    $python -I $S/gk2-cbc-gx/growth.py $nv $nmu m$n g$n $half $end zonal.csv s$n >> linear.csv; rm s$n.phi.bin
done
