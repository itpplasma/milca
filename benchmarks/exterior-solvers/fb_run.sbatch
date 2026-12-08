#!/bin/bash
#SBATCH -J fb-run -c 8 -t 06:00:00 -o logs/fb-run-%A_%a.out
# One line "case code variant mpol" of fb_runs.txt per array task:
#   code vmec2000 | vmecpp: variant ns101 or ns201, mpol of the VMEC input
#   code milca: variant flux-nystrom (B.n = 0 closure, vacuum cases only),
#   pressure-nystrom, pressure-sources (pressure balance), mpol = map_mpol
# VMEC2000 runs serial (its build has no OpenMP), the others on 8 threads.
# Writes runs/<case>-<code>-<variant>-m<mpol>/done.txt. From the run root:
#   sbatch --array=0-N%M --export=ALL,PY=<python>,XVMEC=<xvmec> fb_run.sbatch
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
R=$PWD
read -r c code variant mp < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$R/fb_runs.txt")
W=$R/runs/$c-$code-$variant-m$mp
rm -rf "$W"; mkdir -p "$W"; cd "$W"
source ~/opt/milca-env.sh
export OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close OPENBLAS_NUM_THREADS=1
D=$R/cases/$c
if [ $c = solovev ]; then
    truth=$D/reference.json; ln -s "$D/mgrid_solovev_exact.nc" .
    sed -e "s/MPOL = [0-9]*/MPOL = $mp/" "$D/input.solovev_exact" > input.case
else
    truth=$D/surface.npz; ln -s "$D/mgrid.nc" .
    cp "$D/m$mp/input.case" input.case 2>/dev/null || cp "$D/m12/input.case" input.case
fi
[ $variant = ns201 ] && sed -i -E 's/^ *NS_ARRAY *=.*/ NS_ARRAY = 16 51 101 201/; s/^ *FTOL_ARRAY *=.*/ FTOL_ARRAY = 1e-11 1e-11 1e-11 1e-11/; s/^ *NITER_ARRAY *=.*/ NITER_ARRAY = 100000 100000 100000 100000/' input.case
GUARD="$R/mem_guard.sh 110"
t0=$(date +%s.%N)
case $code in
vmec2000)
    OMP_NUM_THREADS=1 $GUARD timeout 20000 "$XVMEC" input.case > run.log 2>&1; rc=$?
    out=wout_case.nc ;;
vmecpp)
    $GUARD timeout 20000 "$PY" -c "import vmecpp; o = vmecpp.run(vmecpp.VmecInput.from_file('input.case'), max_threads=8, verbose=False); o.wout.save('wout_vmecpp.nc')" > run.log 2>&1; rc=$?
    out=wout_vmecpp.nc ;;
milca)
    "$R/build/milca_import" --format vmec input.case nested.nml > import.log 2>&1
    closure=pressure; [ ${variant%%-*} = flux ] && closure=flux_surface
    ntor=$(awk -F= '/^ *NTOR/ {print $2+0}' input.case)
    sed -i "s|^&nested_input|\&nested_input\n  discretisation = 'spline_fourier', radial_elements = 8, degree = 3, map_mpol = $mp, map_ntor = $ntor, tolerance = 1e-10, max_iterations = 400, vacuum_method = '${variant#*-}', free_closure = '$closure',|" nested.nml
    MILCA_NESTED_EXPORT=$W/out $GUARD timeout 20000 "$R/build/nested_equilibrium" --config nested.nml > run.log 2>&1; rc=$?
    out=out/surface_s1.00.txt ;;
esac
t1=$(date +%s.%N)
d=$("$PY" "$R/fb_distance.py" "$truth" "$out" 2>&1 | tail -1)
echo "$c $code $variant m$mp exit $rc wall $(awk -v a=$t0 -v b=$t1 'BEGIN {printf "%.1f", b - a}') s node $(hostname -s) # $d" > done.txt
cat done.txt
