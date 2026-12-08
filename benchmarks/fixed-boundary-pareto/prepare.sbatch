#!/bin/bash
#SBATCH -J fbp-prep -c 16 -t 02:00:00
# Build MILCA at COMMIT into $B/build and write the decks of README.md into
# $B/decks/<case>/: the public inputs at pinned commits through
# benchmarks/devices/prep_vmec.py (and prep_desc.py for DESC examples), the
# exact decks and references through fixed_pareto_exact.
# Environment: B run root, COMMIT, PYV python with vmecpp, PYD python with DESC.
set -euo pipefail
: "${B:?}" "${COMMIT:?}" "${PYV:?}" "${PYD:?}"
source ~/opt/milca-env.sh
cd "$B"
rm -rf src build raw decks
git clone -q https://github.com/itpplasma/milca.git src
git -C src checkout -q "$COMMIT"
cmake -S src -B build "${MILCA_CMAKE_ARGS[@]}" > cfg.log 2>&1
ninja -C build nested_equilibrium milca_import fixed_pareto_exact > build.log 2>&1
milca_toolchain_report toolchain.txt
H=src/benchmarks/fixed-boundary-pareto; P=src/benchmarks/devices
SIMSOPT=https://raw.githubusercontent.com/itpplasma/simsopt/631cbe7361927a4800691645b5cc86a9abeab95c/tests/test_files
DESC=https://raw.githubusercontent.com/PlasmaControl/DESC/f2e006d1cc8e6ccb6055d552b967c49e1ed69129/desc/examples
mkdir -p raw/vmec raw/desc raw/descin decks
fetch() { $PYV -c "import sys, urllib.request; urllib.request.urlretrieve(sys.argv[1], sys.argv[2])" "$1" "$2"; }
declare -A VMEC=([w7x_std]=W7-X_standard_configuration [precise_qa]=LandremanPaul2021_QA
    [precise_qh]=LandremanPaul2021_QH_reactorScale_lowres [li383]=li383_low_res
    [aries_cs_n3are]=n3are_R7.75B5.7_lowres)
for c in "${!VMEC[@]}"; do
    fetch "$SIMSOPT/input.${VMEC[$c]}" "raw/vmec/input.$c"
    $PYV $P/prep_vmec.py "raw/vmec/input.$c" "decks/$c"
done
declare -A DX=([heliotron]=HELIOTRON [ncsx]=NCSX)
for c in "${!DX[@]}"; do
    fetch "$DESC/${DX[$c]}_output.h5" "raw/desc/${DX[$c]}_output.h5"
    $PYD $P/prep_desc.py "raw/desc/${DX[$c]}_output.h5" "raw/descin/$c"
    $PYV $P/prep_vmec.py "raw/descin/$c/input.$c.desc" "decks/$c"
done
for c in landreman_sheared issan_sheared; do
    mkdir -p "decks/$c"
    OMP_NUM_THREADS=16 build/fixed_pareto_exact "$H/${c%_sheared}-sheared.nml" "decks/$c/input.$c" "decks/$c/exact"
done
sha256sum raw/vmec/* raw/desc/* decks/*/input.* > decks/manifest.sha256
ls decks
