#!/bin/sh
# Builds the browser version and the native program from the same sources and compares them:
#   check.sh OUTDIR
set -eu
here=$(cd "$(dirname "$0")" && pwd)
top=$(cd "$here/../.." && pwd)
mkdir -p "$1/native"
out=$(cd "$1" && pwd)
"$here/build.sh" "$out"
cd "$out/native"
# shellcheck disable=SC2046
${FC:-gfortran} -O2 $(sed "s|.*|$top/src/&.f90|" "$here/sources") "$here/native.f90" -o native
node "$here/check.mjs" "$out/milca_tokamak.mjs" ./native
