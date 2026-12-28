#!/bin/bash
#SBATCH -J fb-run -c 8 -t 06:00:00 -o logs/fb-run-%A_%a.out
# One line "case code variant mpol" of fb_runs.txt per array task:
#   code vmec2000 | vmecpp: variant ns101 or ns201, mpol of the VMEC input
#   code milca: variant flux-nystrom (B.n = 0 closure, vacuum cases only),
#   pressure-nystrom, pressure-sources (pressure balance by Newton),
#   trust-nystrom (pressure balance by the energy trust region), mpol = map_mpol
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
elif [ $c = cth ]; then
    truth=$D/base/surface_s1.00.txt; ln -s "$D/mgrid.nc" .
    sed -e "s/^MPOL = [0-9]*/MPOL = $mp/" "$D/input.case" > input.case
else
    truth=$D/surface.npz; ln -s "$D/mgrid.nc" .
    cp "$D/m$mp/input.case" input.case 2>/dev/null || cp "$D/m12/input.case" input.case
fi
# the radial ladder of the variant on every case; the Solov'ev deck holds
# NS_ARRAY, FTOL_ARRAY and NITER_ARRAY on one line
if [ $code != milca ]; then
    ns='16 51 101'; [ $variant = ns201 ] && ns='16 51 101 201'
    k=$(wc -w <<< "$ns")
    sed -i -E "/^ *NS_ARRAY *=/I c\\ NS_ARRAY = $ns, FTOL_ARRAY = $(yes 1e-11 | head -$k | xargs), NITER_ARRAY = $(yes 100000 | head -$k | xargs)
/^ *(FTOL|NITER)_ARRAY *=/Id" input.case
fi
# wall time inside the guard, which polls every 5 s
GUARD="$R/mem_guard.sh 110"
TIME="/usr/bin/time -f %e -o $W/time.txt"
case $code in
vmec2000)
    OMP_NUM_THREADS=1 $GUARD $TIME timeout 20000 "$XVMEC" input.case > run.log 2>&1; rc=$?
    out=wout_case.nc ;;
vmecpp)
    $GUARD $TIME timeout 20000 "$PY" -c "import vmecpp; o = vmecpp.run(vmecpp.VmecInput.from_file('input.case'), max_threads=8, verbose=False); o.wout.save('wout_vmecpp.nc')" > run.log 2>&1; rc=$?
    out=wout_vmecpp.nc ;;
milca)
    "$R/build/milca_import" --format vmec input.case nested.nml > import.log 2>&1
    closure=pressure; [ ${variant%%-*} = flux ] && closure=flux_surface
    solver=newton; [ ${variant%%-*} = trust ] && solver=trust
    # the coil field of the Solov'ev case has no flux surface to start from
    start=flux_surface; [ $c = solovev ] && start=deck
    # MILCA evaluates the sources of the external field, VMEC reads their mgrid
    sources=; [ -f "$D/sources.txt" ] && sources=" external_sources = '$D/sources.txt',"
    ntor=$(awk -F= '/^ *NTOR/ {print $2+0}' input.case)
    sed -i "s|^&nested_input|\&nested_input\n  radial_elements = 8, map_mpol = $mp, map_ntor = $ntor, tolerance = 1e-10, max_iterations = 400, error_band = F, vacuum_method = '${variant#*-}', free_closure = '$closure', free_solver = '$solver', free_start = '$start',$sources|" nested.nml
    MILCA_NESTED_EXPORT=$W/out $GUARD $TIME timeout 20000 "$R/build/nested_equilibrium" --config nested.nml > run.log 2>&1; rc=$?
    out=out/surface_s1.00.txt ;;
esac
d=$("$PY" "$R/fb_distance.py" "$truth" "$out" 2>&1 | tail -1)
# the closure's own surface, before the map modes truncate it
[ -f out/flux_surface.txt ] && [ $c != cth ] && d="$d, closure $("$PY" "$R/fb_distance.py" "$truth" out/flux_surface.txt 2>&1 | tail -1)"
# the code's own error when it left no boundary (VMEC2000 exits 0 then)
case $d in max*) ;; *) d="$d, $(grep -E -i 'error|wrong|equal zero|bad|abort|not converge|did not|nested_equilibrium:' run.log | tail -1 | cut -c1-200)" ;; esac
echo "$c $code $variant m$mp exit $rc wall $(tail -1 time.txt 2>/dev/null) s node $(hostname -s) # $d" > done.txt
cat done.txt
