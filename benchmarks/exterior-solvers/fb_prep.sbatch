#!/bin/bash
#SBATCH -J fb-prep -c 16 -t 04:00:00 -o logs/fb-prep-%j.out
# Public free-boundary cases with exact answers, built from public inputs only:
#   qa, hsx   zero-beta, zero-current: the flux surface of the coil field
#             (free-boundary-reference/reference.py), its mgrid and VMEC input
#   solovev   exact axisymmetric finite-beta case (free-boundary-exact)
# and the MILCA build. From the run root:
#   sbatch --export=ALL,MILCA_SHA=<sha>,PY=<python with simsopt, netCDF4> fb_prep.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
R=$PWD
CL=$(scontrol show config | awk '/^ClusterName/ {print $3}')
S=$R/src
source ~/opt/milca-env.sh
milca_toolchain_create
milca_toolchain_report "$R/toolchain-$CL.txt"
rm -rf "$S"; git clone -q https://github.com/itpplasma/milca.git "$S"
git -C "$S" checkout -q "$MILCA_SHA"
cmake -S "$S" -B "$R/build" "${MILCA_CMAKE_ARGS[@]}" > logs/fb-configure.log 2>&1
ninja -C "$R/build" -j "$SLURM_CPUS_PER_TASK" nested_equilibrium milca_import > logs/fb-ninja.log 2>&1 &
build=$!

C=$R/configs REF=$S/benchmarks/free-boundary-reference/reference.py
"$PY" "$S/benchmarks/configurations/fetch.py" --dest "$C" precise-qa hsx > logs/fetch.log 2>&1
(cd "$C/hsx" && unzip -j -o -q 2026_HSX_overview_paper_data_and_codes.zip '*/hsx_coils/hsx.coils')
case_inputs() { # name coils nfp r0 iota box mpol-list ntor
    local d=$R/cases/$1; mkdir -p "$d"; cd "$d"
    "$PY" "$REF" trace "$2" "$3" "$4" line.npz
    "$PY" "$REF" fit line.npz "$3" surface.npz --iota "$5" | tee fit.txt
    local ax; ax=$("$PY" -c "import numpy as np; z=np.load('surface.npz'); import math
th=np.linspace(0,2*math.pi,720); r=np.cos(np.outer(th,z['xm']))@z['rc']; print(0.5*(r.min()+r.max()))")
    "$PY" "$REF" flux "$2" surface.npz "$ax" | tee flux.txt
    local phi; phi=$(awk '{print $3}' flux.txt)
    "$PY" "$REF" mgrid "$2" "$3" mgrid.nc --box $6 --n 201 --planes 36
    for m in $7; do "$PY" "$REF" inputs surface.npz "$3" "$phi" "$m" "$8" "m$m" --mgrid mgrid.nc; done
}
case_inputs qa "$C/precise-qa/biot_savart_opt.json" 2 1.30059 0.4157 "0.55 1.45 -0.45 0.45" "6 8 12 16" 6
case_inputs hsx "$C/hsx/hsx.coils" 4 1.50 1.0635 "0.75 1.65 -0.40 0.40" "6 8 12 16" 8
mkdir -p "$R/cases/solovev"
"$PY" "$S/benchmarks/free-boundary-exact/solovev_exact.py" "$R/cases/solovev" > "$R/cases/solovev/gen.log"
wait $build
cp "$S/benchmarks/exterior-solvers/fb_distance.py" "$R/"
{ echo "milca $(git -C "$S" rev-parse HEAD)"; "$PY" -c "import vmecpp, simsopt; print('vmecpp', vmecpp.__version__ if hasattr(vmecpp, '__version__') else '?', 'simsopt', simsopt.__version__)"
  sha256sum "$R/build/nested_equilibrium" "$R"/cases/*/mgrid*.nc; } > "$R/provenance-$CL.txt"
cat "$R/provenance-$CL.txt"
