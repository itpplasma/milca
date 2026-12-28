#!/bin/bash
#SBATCH -J fb-prep -c 16 -t 04:00:00 -o logs/fb-prep-%j.out
# Public free-boundary cases with exact answers, built from public inputs only:
#   qa, hsx   zero-beta, zero-current: the flux surface of the coil field
#             (free-boundary-reference/reference.py), its mgrid and VMEC input
#   cth       the same for the CTH-like mgrid (traced-vacuum-surface), started
#             from the boundary of its deck, twice as wide as the exact one
#   solovev   exact axisymmetric finite-beta case (free-boundary-exact)
#   hsx-beta  HSX at beta 1 % without net current: the fixed-boundary MILCA
#             solution on the modes m <= 5, |n| <= 4 of the hsx surface, held by
#             its virtual-casing field (free-boundary-exact/virtual_casing.py)
# The decks of qa, hsx and hsx-beta start on the exact boundary, those of
# <case>-far on its modes m <= 2, |n| <= 2, 9 to 20 mm away.
# and the MILCA build at MILCA_SHA. From the run root, which holds these scripts:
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
"$PY" "$S/benchmarks/configurations/fetch.py" --dest "$C" precise-qa hsx cth-like > logs/fetch.log 2>&1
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
    decks "$3" "$phi" "$7" "$8"
}
decks() { # nfp phiedge mpol-list ntor [pressure]: in the case directory and its -far sibling
    local far=$PWD-far m x; mkdir -p "$far"
    for x in surface.npz mgrid.nc sources.txt; do [ ! -f $x ] || ln -sf "$PWD/$x" "$far/$x"; done
    for m in $3; do
        "$PY" "$REF" inputs surface.npz "$1" "$2" "$m" "$4" "m$m" --mgrid mgrid.nc --pressure "${5:-0}"
        "$PY" "$REF" inputs surface.npz "$1" "$2" "$m" "$4" "$far/m$m" --mgrid mgrid.nc --pressure "${5:-0}" --start 2
    done
}
case_inputs qa "$C/precise-qa/biot_savart_opt.json" 2 1.30059 0.4157 "0.55 1.45 -0.45 0.45" "6 8 12 16" 6
case_inputs hsx "$C/hsx/hsx.coils" 4 1.50 1.0635 "0.75 1.65 -0.40 0.40" "6 8 12 16" 8
mkdir -p "$R/cases/cth"
(cd "$S/benchmarks/traced-vacuum-surface" && C=$C/cth-like O=$R/cases/cth PY=$PY ./run.sh base) > logs/cth.log
ln -sf "$C/cth-like/mgrid_cth_like.nc" "$R/cases/cth/mgrid.nc"
sed -E "s/mgrid_cth_like.nc/mgrid.nc/; s/^PRES_SCALE = .*/PRES_SCALE = 0.0/; s/^CURTOR = .*/CURTOR = 0.0/; s/^NTOR = .*/NTOR = 10/
/^ *iter2_to_dump|^ *dump_|^ *!/d" "$C/cth-like/input.cth_like_free_bdy" > "$R/cases/cth/input.case"
mkdir -p "$R/cases/solovev"
"$PY" "$S/benchmarks/free-boundary-exact/solovev_exact.py" "$R/cases/solovev" > "$R/cases/solovev/gen.log"
wait $build
B=$R/cases/hsx-beta; mkdir -p "$B"; cd "$B"
phi=$(awk '{print $3}' "$R/cases/hsx/flux.txt")
"$PY" "$REF" inputs "$R/cases/hsx/surface.npz" 4 "$phi" 6 4 fixed --pressure 1.2e4
sed -i 's/LFREEB = T/LFREEB = F/' fixed/input.case
"$R/build/milca_import" --format vmec fixed/input.case fixed/nested.nml
sed -i 's|^&nested_input|&\n  radial_elements = 12, map_mpol = 14, map_ntor = 10, tolerance = 1e-10, error_band = F,|' fixed/nested.nml
OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MILCA_NESTED_EXPORT=$B/fixed/out "$R/build/nested_equilibrium" --config fixed/nested.nml > fixed/run.log
"$PY" "$S/benchmarks/free-boundary-exact/virtual_casing.py" fixed/out/boundary_field.txt 4 "$B" | tee fit.txt
"$PY" "$REF" mgrid sources.txt 4 mgrid.nc --box 0.75 1.65 -0.40 0.40 --n 201 --planes 36
decks 4 "$phi" "6 8 12 16" 8 1.2e4
cd "$R"
{ echo "milca $(git -C "$S" rev-parse HEAD)"; "$PY" -c "import vmecpp, simsopt; print('vmecpp', vmecpp.__version__ if hasattr(vmecpp, '__version__') else '?', 'simsopt', simsopt.__version__)"
  sha256sum "$R/build/nested_equilibrium" "$R"/cases/*/mgrid*.nc; } > "$R/provenance-$CL.txt"
cat "$R/provenance-$CL.txt"
