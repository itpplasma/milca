#!/bin/sh
# Builds the operating map for the browser and a native program with the same interface and
# compares them:
#   check.sh OUTDIR
# The native program uses the LAPACK of the system (LAPACK, default -llapack -lblas).
set -eu
here=$(cd "$(dirname "$0")" && pwd)
top=$(cd "$here/../.." && pwd)
mkdir -p "$1/native"
out=$(cd "$1" && pwd)
work=$out/native
[ -n "${FORTNUM:-}" ] || { rm -rf "$work/fortnum"; FORTNUM=$("$here/fortnum.sh" "$work/fortnum"); }
export FORTNUM
"$here/build.sh" "$out"
rm -f "$work/knowledge"
ln -s "$top/knowledge" "$work/knowledge"
cd "$work"
# shellcheck disable=SC2046,SC2086
${FC:-gfortran} -O2 $(sed "s|^fortnum:|$FORTNUM/src/|; t; s|^|$top/src/|" "$here/sources" | sed 's/$/.f90/') \
    "$here/browser.f90" "$here/native.f90" ${LAPACK:--llapack -lblas} -o native
node "$here/check.mjs" "$out" "$work"
