#!/bin/sh
# Builds the page about scaling laws:
#   build.sh OUTDIR
# Writes the page, OUTDIR/index.html, with the WebAssembly in OUTDIR/milca_scaling.mjs and the measurements
# in OUTDIR/measurements.mjs. Needs LFortran (LFORTRAN) with WITH_TARGET_WASM, emscripten (EMCC), node, and the network for
# FortNum, FortOpt (pinned in CMakeLists.txt, or FORTNUM and FORTOPT) and the data (or STD5, a local STD5.csv).
set -eu
here=$(cd "$(dirname "$0")" && pwd)
top=$(cd "$here/../.." && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
emcc=${EMCC:-${EMSDK_PATH:+$EMSDK_PATH/upstream/emscripten/}emcc}
lf=${LFORTRAN:-lfortran}
prefix=$(dirname "$(command -v "$lf")")/..
runtime=$prefix/lib/lfortran_runtime_wasm_emcc.o
[ -f "$runtime" ] || runtime=$prefix/share/lfortran/lib/lfortran_runtime_wasm_emcc.o
rm -rf "$out/obj"
mkdir -p "$out/obj"
cd "$out/obj"
"$here/sources.sh" "$out/obj" > "$out/list"
while read -r f; do
    "$lf" -c --target=wasm32-unknown-emscripten --separate-compilation --realloc-lhs-arrays -O3 \
        --no-style-suggestions "$f" -o "$(basename "$f" .f90).o" < /dev/null
done < "$out/list"
names=_malloc,_free
for f in $(sed -n "s/.*bind(C, name='\(.*\)').*/\1/p" "$here/browser.f90"); do names=$names,_$f; done
"$emcc" --target=wasm32-unknown-emscripten -O2 -sALLOW_MEMORY_GROWTH \
    -sSTACK_SIZE=16mb -sMODULARIZE -sEXPORT_ES6 -sSINGLE_FILE -sENVIRONMENT=web,worker,node \
    -sEXPORT_NAME=createMilcaScaling -sEXPORTED_FUNCTIONS="$names" -sEXPORTED_RUNTIME_METHODS=HEAPF64,HEAP32 \
    -o "$out/milca_scaling.mjs" ./*.o "$runtime"
std5=${STD5:-$out/obj/STD5.csv}
[ -f "$std5" ] || curl -fsSL -o "$std5" https://osf.io/download/38htb/
node "$here/data.mjs" "$std5" "$out"
cp "$here/model.mjs" "$here"/page/* "$top/web/tokamak-limits/page/plot.mjs" "$out/"
cp "$top/web/tokamak-limits/page/style.css" "$out/base.css"
echo "$out/index.html"
