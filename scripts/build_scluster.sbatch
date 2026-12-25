#!/bin/bash
#SBATCH -J milca-build -N 1 -c 32 -t 01:00:00 -o %x-%j.out
# Builds MILCA programs once and installs them to bin/, so that a later build
# does not touch the programs of a running job.
# Usage, in a run root holding src/ (the checkout), deps/NAME (the pinned
# dependencies) and mem_guard.sh, called as mem_guard.sh LIMIT_GIB COMMAND:
#   sbatch build_scluster.sbatch PROGRAM...
set -euo pipefail
test $# -gt 0
root=$PWD
source ~/opt/milca-env.sh
more=()
for dir in deps/*/; do
    name=$(basename "$dir")
    more+=("-DFETCHCONTENT_SOURCE_DIR_${name^^}=$root/deps/$name")
done
guard="$root/mem_guard.sh $((SLURM_CPUS_PER_TASK * 118 / 10))"
milca_configure src build deps "${more[@]}" > configure.log 2>&1 ||
    { tail -30 configure.log; exit 1; }
$guard cmake --build build -j "$SLURM_CPUS_PER_TASK" --target "$@" > build.log 2>&1 ||
    { grep -iA10 -m5 error build.log; exit 1; }
mkdir -p bin
for program in "$@"; do
    # A rename leaves the image of a running job untouched.
    cp "build/$program" "bin/$program.new"
    mv "bin/$program.new" "bin/$program"
done
sha256sum bin/*
