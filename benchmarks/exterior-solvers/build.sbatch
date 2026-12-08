#!/bin/bash
#SBATCH -J ext-build -c 32 -t 03:00:00 -o logs/build-%j.out
# Fresh clones and builds of the exterior-benchmark drivers into bin-<cluster>,
# with the toolchain of ~/opt/milca-env.sh (conda-forge GCC 16, OpenBLAS) and
# the node's FFTW. From the run root:
#   sbatch --export=ALL,MILCA_SHA=<sha> build.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
R=$PWD
CL=$(scontrol show config | awk '/^ClusterName/ {print $3}')
S=$R/src-$CL-$SLURM_JOB_ID B=$R/bin-$CL
BIEST_SHA=387eb4d643ea5e785eb6d14d0358cb61e5deac27   # dmalhotra/BIEST, Apache-2.0
SCTL_SHA=2a01f72431b92615d66c49e340a8588385a32916    # dmalhotra/SCTL, Apache-2.0
VMECPP_SHA=114bf38cd1651d9a868a81dbca25b41ab76874ec  # proximafusion/vmecpp main, MIT
FADE_SHA=68078b8f83f287215b2e1ce7c7c32fc3cd2c986b   # itpplasma/vmecpp fix/fade-source-point-defects
mkdir -p "$S" "$B" logs
source ~/opt/milca-env.sh
milca_toolchain_create
milca_toolchain_report "$R/toolchain-$CL.txt"
J=$SLURM_CPUS_PER_TASK

git clone -q https://github.com/itpplasma/milca.git "$S/milca"
git -C "$S/milca" checkout -q "$MILCA_SHA"
D=$S/milca/benchmarks/exterior-solvers
cmake -S "$S/milca" -B "$S/milca-build" "${MILCA_CMAKE_ARGS[@]}" > logs/milca-configure-$SLURM_JOB_ID.log 2>&1
ninja -C "$S/milca-build" -j "$J" benchmark_exterior > logs/milca-ninja-$SLURM_JOB_ID.log 2>&1
cp "$S/milca-build/benchmark_exterior" "$B/"

git clone -q https://github.com/dmalhotra/BIEST.git "$S/BIEST"
git -C "$S/BIEST" checkout -q $BIEST_SHA
git clone -q https://github.com/dmalhotra/SCTL.git "$S/SCTL"
git -C "$S/SCTL" checkout -q $SCTL_SHA
mkdir -p "$S/fftw"
cp /usr/include/fftw3.h "$S/fftw/"
"$CXX" -std=c++17 -O3 -march=native -fopenmp -DNDEBUG -DSCTL_GLOBAL_MEM_BUFF=0 \
    -DSCTL_HAVE_BLAS -DSCTL_HAVE_LAPACK -DSCTL_HAVE_FFTW -DSCTL_FFTW_THREADS \
    -I"$S/SCTL/include" -I"$S/BIEST/include" -I"$S/fftw" -I"$D" "$D/biest_bench.cpp" \
    -o "$B/biest_bench" /usr/lib/x86_64-linux-gnu/libfftw3_omp.so.3 \
    /usr/lib/x86_64-linux-gnu/libfftw3.so.3 -L"$MILCA_ENV/lib" -lopenblas \
    -Wl,-rpath,"$MILCA_ENV/lib" > logs/biest-$SLURM_JOB_ID.log 2>&1

# NESTOR: VMEC++ main and the fade branch, each its own build of vmecpp_core.
# The toolchain ships libz.so.1 without headers: a private prefix with the
# node's zlib headers and the toolchain's library, also for VMEC++'s HDF5
# sub-build (it reads CMAKE_PREFIX_PATH from the environment)
mkdir -p "$S/zlib/include" "$S/zlib/lib"
cp /usr/include/zlib.h /usr/include/zconf.h "$S/zlib/include/"
ln -sf "$MILCA_ENV/lib/libz.so.1" "$S/zlib/lib/libz.so"
export CMAKE_PREFIX_PATH=$S/zlib:$MILCA_ENV
nestor() { # name repo sha binary
    local v=$S/$1
    git clone -q "$2" "$v"
    git -C "$v" checkout -q "$3"
    cmake -S "$v" -B "$v-build" -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
        -DCMAKE_C_COMPILER="$CC" -DCMAKE_CXX_COMPILER="$CXX" -DZLIB_ROOT="$S/zlib" \
        > logs/$1-configure-$SLURM_JOB_ID.log 2>&1
    ninja -C "$v-build" -j "$J" vmecpp_core > logs/$1-ninja-$SLURM_JOB_ID.log 2>&1
    "$CXX" -std=c++20 -O2 -fopenmp -DEIGEN_DONT_PARALLELIZE -DEIGEN_MAX_ALIGN_BYTES=32 \
        -DEIGEN_MAX_STATIC_ALIGN_BYTES=32 -DVMECPP_USE_FFTX -DNDEBUG -fno-math-errno \
        -I"$v/src/vmecpp/cpp" -I"$v-build/_deps/eigen-src" -I"$v-build/_deps/abseil-cpp-src" \
        -I"$v-build/_deps/nlohmann_json-src/include" -I"$D" "$D/nestor_bench.cc" -o "$B/$4" \
        -L"$v-build" -lvmecpp_core -Wl,-rpath,"$v-build" -Wl,--start-group \
        $(find "$v-build/_deps/abseil-cpp-build" -name '*.a' | sort) -Wl,--end-group -lpthread \
        > logs/$1-bench-$SLURM_JOB_ID.log 2>&1
}
nestor vmecpp https://github.com/proximafusion/vmecpp.git $VMECPP_SHA nestor_bench
nestor vmecpp-fade https://github.com/itpplasma/vmecpp.git $FADE_SHA nestor_bench_fade || \
    echo "fade build failed" >> logs/build-$SLURM_JOB_ID.out

{ echo "milca $(git -C "$S/milca" rev-parse HEAD)"
  echo "biest $BIEST_SHA sctl $SCTL_SHA"
  echo "vmecpp $(git -C "$S/vmecpp" rev-parse HEAD)"
  [ -d "$S/vmecpp-fade" ] && echo "vmecpp-fade $(git -C "$S/vmecpp-fade" rev-parse HEAD)"
  sha256sum "$B"/*; } > "$R/provenance-$CL.txt"
cat "$R/provenance-$CL.txt"
