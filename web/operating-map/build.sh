#!/bin/sh
# Builds the operating map for the browser:
#   build.sh OUTDIR
# Writes the page, OUTDIR/index.html, with the WebAssembly in OUTDIR/milca_map.mjs and the
# tables in OUTDIR/tables.mjs. Tools as in web/tokamak-limits/build.sh. FORTNUM is a checkout
# of FortNum, by default the pinned commit, fetched into OUTDIR/obj.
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
fortnum=${FORTNUM:-$("$here/fortnum.sh" "$out/obj/fortnum")}
sed "s|^fortnum:|$fortnum/src/|; t; s|^|$top/src/|" "$here/sources" > list
while read -r f; do
    "$lf" -c --target=wasm32-unknown-emscripten --separate-compilation --realloc-lhs-arrays -O3 \
        --no-style-suggestions "$f.f90" -o "$(basename "$f").o" < /dev/null
done <<EOF
$(cat list)
$here/lapack_small
$here/browser
EOF
names=_malloc,_free
for f in $(sed -n "s/.*bind(C, name='\(.*\)').*/\1/p" "$here/browser.f90"); do names=$names,_$f; done
"$emcc" --target=wasm32-unknown-emscripten -O2 -sALLOW_MEMORY_GROWTH -sFORCE_FILESYSTEM \
    -sSTACK_SIZE=16mb -sMODULARIZE -sEXPORT_ES6 -sSINGLE_FILE -sENVIRONMENT=web,worker,node \
    -sEXPORT_NAME=createMilcaMap -sEXPORTED_FUNCTIONS="$names" -sEXPORTED_RUNTIME_METHODS=HEAPF64,HEAP32,HEAPU8,FS \
    -o "$out/milca_map.mjs" ./*.o "$runtime"
cd "$out"
rm -rf "$out/obj"
node "$here/tables.mjs" "$out/tables.mjs"
cp "$here"/page/* "$here/model.mjs" "$top/web/tokamak-limits/page/plot.mjs" "$out/"
cp "$top/web/tokamak-limits/page/style.css" "$out/base.css"
echo "$out/index.html"
