#!/bin/sh
# Builds the teaching discharge model (milca_tokamak_discharge with the
# cylindrical stability and s-alpha ballooning leaves) for the browser:
#   build.sh OUTDIR
# Writes the page for students, OUTDIR/index.html, and OUTDIR/milca_tokamak.mjs, an ES module with the WebAssembly embedded
# (emscripten SINGLE_FILE), exporting the factory of the emscripten module with
# _milca_td_sizes, _milca_td_limits and _milca_td_run.
# Needs LFortran built with WITH_TARGET_WASM (LFORTRAN, default lfortran) and emscripten
# (EMCC, or an SDK in EMSDK_PATH, default emcc). .github/ci/web-tools installs tested versions.
# With LFortran 0.71.0 the last source stops with "unsupported library call operation".
set -eu
here=$(cd "$(dirname "$0")" && pwd)
top=$(cd "$here/../.." && pwd)
out=$(mkdir -p "${1:-$top/build/web-tokamak}" && cd "${1:-$top/build/web-tokamak}" && pwd)
emcc=${EMCC:-${EMSDK_PATH:+$EMSDK_PATH/upstream/emscripten/}emcc}
lf=${LFORTRAN:-lfortran}
prefix=$(dirname "$(command -v "$lf")")/..
runtime=$prefix/lib/lfortran_runtime_wasm_emcc.o
[ -f "$runtime" ] || runtime=$prefix/share/lfortran/lib/lfortran_runtime_wasm_emcc.o
flags="--target=wasm32-unknown-emscripten --separate-compilation --realloc-lhs-arrays -O3"
rm -rf "$out/obj"
mkdir -p "$out/obj"
cd "$out/obj"
while read -r f; do
    "$lf" -c $flags --no-style-suggestions "$top/src/$f.f90" -o "$(basename "$f").o" < /dev/null
done < "$here/sources"
"$emcc" --target=wasm32-unknown-emscripten -O2 -sALLOW_MEMORY_GROWTH \
    -sSTACK_SIZE=8mb -sMODULARIZE -sEXPORT_ES6 -sSINGLE_FILE -sENVIRONMENT=web,worker,node \
    -sEXPORT_NAME=createMilcaTokamak \
    -sEXPORTED_FUNCTIONS=_malloc,_free,_milca_td_sizes,_milca_td_limits,_milca_td_run \
    -sEXPORTED_RUNTIME_METHODS=HEAPF64,HEAP32 \
    -o "$out/milca_tokamak.mjs" ./*.o "$runtime"
rm -rf "$out/obj"
cp "$here"/page/* "$here/model.mjs" "$out/"
echo "$out/index.html"
