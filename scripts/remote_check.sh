#!/usr/bin/env bash
# Builds the working copy on a compute node of the cluster and runs tests there.
# Usage, in a working copy with one configured build folder (for the sources of
# the dependencies, nothing is compiled here):
#   scripts/remote_check.sh [-f] [-c CORES] [-t MINUTES] [-b BUILD_DIR] [TARGET...] [-- CTEST_ARGUMENTS]
#   scripts/remote_check.sh milca_check_mhd -- -L mhd -LE slow
# -f builds with the installed ffc in a folder of its own, otherwise gfortran is used.
# -t sets the time limit (default 30): the queue fits short jobs into its gaps.
# No target builds all. No -- runs no test. The exit status is that of the build
# or of ctest. The build folder stays on the cluster, so the next call compiles
# what changed. Everything runs in one Slurm step, nothing on the login node.
# MILCA_REMOTE names the host (default scluster).
set -euo pipefail
host=${MILCA_REMOTE:-scluster} cores=24 minutes=30 build='' compiler=gfortran targets=() tests=()
while [ $# -gt 0 ]; do
    case $1 in
    -f) compiler=ffc; shift ;;
    -c) cores=$2; shift 2 ;;
    -t) minutes=$2; shift 2 ;;
    -b) build=$2; shift 2 ;;
    --) shift; tests=("$@"); [ $# -gt 0 ] || tests=(-LE slow); break ;;
    *) targets+=("$1"); shift ;;
    esac
done
cd "$(git rev-parse --show-toplevel)"
if [ -z "$build" ]; then
    for file in build*/build.ninja; do [ -f "$file" ] && build=${file%/*} && break; done
fi
[ -f "$build/build.ninja" ] || { echo 'no configured build folder, run cmake -S . -B build -G Ninja once' >&2; exit 2; }

# Sources of the dependencies: in the build folder or in the shared cache.
work=$(mktemp -d /var/tmp/milca-remote-XXXXXX)
trap 'rm -rf "$work"' EXIT
mkdir -p "$work/deps"
for dir in "$build"/_deps/*-src; do
    [ -d "$dir" ] || continue
    name=${dir##*/}
    ln -s "$(readlink -f "$dir")" "$work/deps/${name%-src}"
done
cache=$HOME/.cache/milca/deps
while read -r dir; do
    name=${dir##*/}
    [ -e "$work/deps/${name%-*}" ] || ln -s "$dir" "$work/deps/${name%-*}"
done < <(grep -oE "$cache/[A-Za-z0-9_]+-[0-9a-f]+" "$build/build.ninja" | sort -u)

git ls-files -coz --exclude-standard | while IFS= read -r -d '' file; do
    [ ! -e "$file" ] || printf '%s\0' "$file"
done > "$work/files"
# printf %q keeps the arguments intact through ssh and srun. Without arguments
# it would print an empty one.
quote() { [ $# -eq 0 ] || printf '%q ' "$@"; }
cat > "$work/job.sh" <<EOF
set -euo pipefail
compiler=$compiler targets=($(quote "${targets[@]}")) tests=($(quote "${tests[@]}"))
root=\$HOME/builds/milca/$(basename "$PWD")-$(printf %s "$PWD" | cksum | cut -d' ' -f1)
EOF
cat >> "$work/job.sh" <<'EOF'
mkdir -p "$root"
exec 9> "$root/lock"
flock -n 9 || { echo 'another build of this working copy is running' >&2; exit 3; }
# By content, and a changed file gets the time of the cluster: with the time of
# the sender ninja misses a change when the clocks differ.
rsync -rlp --checksum --delete "$1/src/" "$root/src/"
rsync -rlp --checksum --delete "$1/deps/" "$root/deps/"
more=()
for dir in "$root"/deps/*/; do
    name=$(basename "$dir")
    more+=("-DFETCHCONTENT_SOURCE_DIR_${name^^}=${dir%/}")
done
cd "$root"
fortran=gfortran build=build
extra=(-DCMAKE_Fortran_FLAGS=-ffree-line-length-none)
if [ "$compiler" = ffc ]; then
    # Objects of another compiler version do not fit, and ninja does not see it.
    [ -z "$(rsync -rlpi --checksum --delete "$1/ffc/" "$root/ffc/")" ] || rm -rf "$root/build-ffc"
    fortran=$root/ffc/bin/gfortran build=build-ffc extra=(-DMILCA_BUILD_EXTRAS=ON)
fi
cmake -S src -B $build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER="$fortran" \
    "${extra[@]}" -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
    "${more[@]}" > configure.log 2>&1 || { tail -40 configure.log; exit 1; }
SECONDS=0
ninja -C $build -j "$SLURM_CPUS_PER_TASK" "${targets[@]}" > build.log 2>&1 ||
    { grep -E -A12 -m5 '^FAILED|[Ee]rror:' build.log; exit 1; } # not the sources *_error.f90
echo "build on $(hostname): $SECONDS s, $(grep -c '^\[' build.log || true) steps"
[ ${#tests[@]} -gt 0 ] || exit 0
cd $build
ctest -j "$SLURM_CPUS_PER_TASK" --output-on-failure "${tests[@]}"
EOF
{
    tar -C "$work" -cf - job.sh
    tar --null -T "$work/files" --transform 's,^,src/,S' -cf -
    for dir in "$work"/deps/*; do
        tar -C "$(readlink -f "$dir")" --exclude=.git --transform "s,^\.,deps/${dir##*/},S" -cf - .
    done
    # Its programs are links that find the parts beside their target.
    [ $compiler = gfortran ] || tar -C "$(readlink -f ~/.local/lib/ffc)/.." --transform 's,^\.,ffc,S' -cf - .
} | zstd -q -T4 | ssh -o BatchMode=yes "$host" "srun -Q -J milca-check -c $cores -t $minutes bash -c '
    dir=\$(mktemp -d /var/tmp/milca-check-XXXXXX); trap \"rm -rf \$dir\" EXIT
    zstd -dq | tar -xif - -C \$dir && bash \$dir/job.sh \$dir < /dev/null'"
