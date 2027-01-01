#!/bin/sh
# Tables of docs/confinement-laws.md:
#   run.sh BUILD_DIRECTORY DB5.2.3.csv STD5.csv WORK_DIRECTORY [nt_scaling_shotlist.csv]
# Data: https://osf.io/drwcq (CC-BY 4.0), https://github.com/ColumbiaMCF/nt-scaling (read only, no licence)
set -eu
here=$(cd "$(dirname "$0")" && pwd)
build=$1 work=$4
mkdir -p "$work"
python3 -I "$here/prepare.py" "$2" "$3" "$work" ${5:+"$5"}
for table in volume area spherical spherical-area lmode total ohmic nt; do
    [ -f "$work/$table.csv" ] || continue
    laws=$(awk -F, -v t=$table '$1 == t {print $2}' "$here/laws.csv")
    "$build/confinement_laws" "$work/$table.csv" "$here/../../knowledge" $laws > "$work/$table-values.csv"
    python3 -I "$here/compare.py" "$work/$table.csv" "$work/$table-values.csv" "$here/laws.csv" \
        "$here/printed-scatter.csv" > "$work/$table.md"
done
"$build/confinement_laws" "$here/stellarator.csv" "$here/../../knowledge" tau_iss95 tau_iss95_w7as tau_iss04 \
    tau_iss04_weighted tau_lackner_gottardi tau_symbolic_shearless+tau_symbolic_shearless_part \
    > "$work/stellarator-values.csv"
python3 -I "$here/stellarator.py" "$here/stellarator.csv" "$work/stellarator-values.csv" > "$work/stellarator.md"
