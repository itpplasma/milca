#!/bin/bash
# Convergence ladder of the LHD n = 2 family (docs/stability-benchmarks.md, LHD
# benchmark): MILCA radial cells and Fourier sets, TERPSICHORE Fourier sets,
# on the wout files in $RUN/wout. Submit from the run directory RUN:
#   sbatch --chdir=RUN ladder.sbatch
# RUN holds this script, mem_guard.sh and wout/wout_lhd_II_<beta>.nc.
#SBATCH --job-name=milca-lhd-ladder
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=ladder-%j.out
set -euo pipefail
RUN=$PWD
LIMIT=$((16 * 118 / 10))
MILCA_REV=${MILCA_REV:?revision of itpplasma/milca}
TPR_REV=b2ac0941f8234f5bbd0e10eb312de677ed5d4c3a

# Toolchain: conda-forge compilers, LAPACK and netCDF in the run directory.
if [ ! -x "$RUN/env/bin/gfortran" ]; then
    ~/.local/bin/micromamba create -y -q -p "$RUN/env" -c conda-forge \
        "gfortran>=14" "gcc>=14" "gxx>=14" cmake ninja openblas netcdf-fortran hdf5 git \
        python=3.12 numpy netcdf4 h5py
fi
export PATH="$RUN/env/bin:$PATH" FC=gfortran CC=gcc CXX=g++
export CMAKE_PREFIX_PATH="$RUN/env"

if [ ! -x "$RUN/milca/build/test_stellarator_benchmarks" ]; then
    [ -d "$RUN/milca" ] || git clone -q https://github.com/itpplasma/milca "$RUN/milca"
    git -C "$RUN/milca" fetch -q origin || true
    git -C "$RUN/milca" checkout -q "$MILCA_REV"
    cmake -S "$RUN/milca" -B "$RUN/milca/build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
        -DMILCA_BUILD_EXTRAS=OFF -DMILCA_ENABLE_OPENMP=ON
    cmake --build "$RUN/milca/build" --target test_stellarator_benchmarks -j 16
fi
if [ ! -x "$RUN/terpsichore/srcs/tpr_ap.x" ]; then
    [ -d "$RUN/terpsichore" ] || git clone -q https://github.com/krystophny/terpsichore "$RUN/terpsichore"
    git -C "$RUN/terpsichore" checkout -q "$TPR_REV"
    make -C "$RUN/terpsichore/srcs" F90=gfortran \
        FFLAGS="-fdefault-real-8 -O2 -fallow-argument-mismatch -std=legacy -w" \
        LDFLAGS="-fdefault-real-8 -O2" > /dev/null
fi
B=$RUN/milca/build/test_stellarator_benchmarks
S=$RUN/milca/benchmarks/stellarator-stability
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1

# Fourier sets: rows (n, mlo, mhi) for MILCA, TERPSICHORE rows -n.
sets=("2,0,15,-8,0,9,12,2,11" "2,-4,19,-8,-4,13,12,-2,15" "2,-8,23,-8,-8,17,12,-6,19,-18,0,15,22,0,21")
tsets=("-2:0:15,8:0:9,-12:2:11" "-2:0:19,8:0:13,-12:0:15,2:1:4,-8:1:4,12:1:2"
       "-2:0:23,8:0:17,-12:0:19,2:1:8,-8:1:8,12:1:6,18:0:15,-22:0:21")
for wout in "$RUN"/wout/wout_lhd_II_*.nc; do
    beta=$(basename "$wout" .nc); beta=${beta#wout_lhd_II_}
    for k in 0 1 2; do
        for cells in 48 96 192; do
            for aligned in F T; do
                echo "MILCA beta $beta set $k cells $cells aligned $aligned"
                "$RUN/mem_guard.sh" "$LIMIT" "$B" family "$wout" gam=0 cells=$cells \
                    "chart='boozer'" bm=36 bk=8 bnt=120 bnz=40 delta=1.5e-5 \
                    ntheta=128 nzeta=24 aligned=$aligned "rows=${sets[$k]}" \
                    | grep -E "below|lowest|sound" || echo "  failed"
            done
        done
        d=$RUN/tpr/$beta-$k; mkdir -p "$d"
        python "$S/wout_to_terpsichore.py" "$wout" "$d/fort.18"
        for al in -1e-2 -1e-3 -1e-6; do
            WOUT=$wout TPR_MODELK=2 TPR_BOOZER_N=8 \
                python "$S/terpsichore_deck.py" 10 2 22 23 96 48 $al "${tsets[$k]}" > "$d/deck"
            (cd "$d" && "$RUN/mem_guard.sh" "$LIMIT" "$RUN/terpsichore/srcs/tpr_ap.x" \
                < deck > out.txt 2>&1) || true
            echo "TERPSICHORE beta $beta set $k AL0 $al" \
                "$(grep 'NUMBER OF NEGATIVE EIGENVALUES' "$d/fort.16" | awk '{print $NF}')" \
                "$(grep 'EIGENVALUE FROM WP' "$d/fort.16" | awk '{print $NF}')"
            rm -f "$d"/fort.17 "$d"/fort.22 "$d"/fort.23
        done
    done
done
