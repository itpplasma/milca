#!/bin/bash
# One initial state of finite amplitude in both codes, compared mode by mode while the bracket changes phi by its own size.
# usage, in an empty folder on a machine with a card: bash same_state.sh REPOSITORY BUILD_FOLDER GX PYTHON ions|electrons "NV NMU" ...
# ions: gk_tube_turb with Boltzmann electrons and nu = 0.05, or NU of the environment, as 0.0. electrons: gk_tube_plasma with the second species and beta of benchmarks/gk4-electrons-gx.
# Fixed steps of RK4 in both. The codes damp the ends of the chains at the rate DAMP over the step, which is then the same. Of the environment:
# NX (48), NY (16), DAMP (0), DT, END, SEED (1), for electrons MASS (2.7e-4) and NUS (1.65e-4,0.01). With END beyond the first saturation the codes
# still follow one path, and the heat fluxes are compared without the error of their statistics.
set -eu; export LC_ALL=C    # a point in the numbers of printf
S=$1/benchmarks/gk2-cbc-gx; build=$2; gx=$3; python=$4; case=$5; nu=${NU:-0.05} nx=${NX:-48} ny=${NY:-16} damp=${DAMP:-0} seed=${SEED:-1} mass=${MASS:-2.7e-4} nus=${NUS:-1.65e-4,0.01}; shift 5
unset $(env | grep -o '^SLURM_[A-Z_]*')    # MPI of GX
cp $S/../../test/data/gk-cbc/cbc24.eik.out .
if [ $case = ions ]; then species=1 dt=0.005 end=3 every=100; else species=2 dt=0.0005 end=0.3 every=100; fi; dt=${DT:-$dt} end=${END:-$end}
for grid in "$@"; do
    read -r nv nmu <<< "$grid"; n=${nv}_$nmu
    $python -I $S/gx_init.py init.nc $nx $ny 24 $nv $nmu 0.3 $seed $species
    sed "s/^ ny = .*/ ny = $ny/; s/^ nx = .*/ nx = $nx/; s/nhermite = .*/nhermite = $nv/; s/nlaguerre = .*/nlaguerre = $nmu/; s/t_max = .*/t_max = $(printf %.1f $end)/; s/^ dt = .*/ dt = $dt/
        s/init.restart.nc/init.nc/; s/damp_ends_amp = .*/damp_ends_amp = $(printf %.3f $damp)/; s/nwrite = .*/nwrite = $every/; s/nwrite_big = .*/nwrite_big = $every/
        s/vnewk = .*/vnewk = [ $nu ]/" $S/small.in > g$n.in
    common="eik='cbc24.eik.out', out='m$n', nx=$nx, ny=$ny, nv=$nv, nmu=$nmu, y0=10, jtwist=5, nu_v=1, p_v=$((nv / 2)), damp_ends=$damp, d_perp=0.05,
 init_amp=0.3, seed=$seed, t_max=$end, t_avg=0, dt_out=$dt, dt_max=$dt, cfl=100, phi_out=.true., device='gpu', precision='double'"
    if [ $case = ions ]; then
        printf '&gk2\n %s,\n fprim=0.8, tprim=2.49, nu=%s, par_fourier=.true., nu_v_kpar=.true.\n/\n' "$common" $nu > m$n.nml
        $build/gk_tube_turb m$n.nml > m$n.log
    else
        sed -i "s/nspecies = .*/nspecies = 2/; s/beta = .*/beta = 1e-3/; s/ z .*= .*/ z = [ 1.0, -1.0 ]/; s/ mass .*= .*/ mass = [ 1.0, $mass ]/; s/ dens .*= .*/ dens = [ 1.0, 1.0 ]/
            s/ temp .*= .*/ temp = [ 1.0, 1.0 ]/; s/ tprim .*= .*/ tprim = [ 2.49, 2.49 ]/; s/ fprim .*= .*/ fprim = [ 0.8, 0.8 ]/; s/vnewk = .*/vnewk = [ ${nus/,/, } ]/
            s/ type .*= .*/ type = [ 'ion', 'electron' ]/; s/add_Boltzmann_species = .*/add_Boltzmann_species = false/; s/nonlinear_mode = true/nonlinear_mode = true\n ei_colls = false\n fbpar = 0.0/" g$n.in
        printf '&plasma\n %s,\n species=2, charge=1,-1, mass=1,%s, density=1,1, temperature=1,1, fprim=0.8,0.8, tprim=2.49,2.49, nu=%s, beta=1e-3\n/\n' "$common" $mass $nus > m$n.nml
        $build/gk_tube_plasma m$n.nml > m$n.log
    fi
    $gx g$n.in > g$n.log 2>&1
    echo "$grid velocities"; $python -I $S/compare.py m$n g$n
done
