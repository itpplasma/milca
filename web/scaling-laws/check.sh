#!/bin/sh
# Builds the page and the native program from the same sources and compares them:
#   check.sh OUTDIR [SCALING_LAW]
# SCALING_LAW: the program built from app/scaling_law.f90, compared as well.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1/native"
out=$(cd "$1" && pwd)
"$here/build.sh" "$out"
cd "$out/native"
# shellcheck disable=SC2046
${FC:-gfortran} -O2 $(cat "$out/list") "$here/native.f90" -o native
if [ $# -gt 1 ]; then
    node "$here/check.mjs" "$out" ./native "$2" "$here/page.nml"
else
    node "$here/check.mjs" "$out" ./native
fi
rm -rf "$out/obj" "$out/native" "$out/list" "$out/rows.txt" "$out/rows.csv"
