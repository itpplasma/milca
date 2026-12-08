#!/bin/bash
# Writes $B/tasks-<set>.txt (one "case code" per array task) for the cases in
# $B/decks and prints the sbatch array range of each set:
#   vmecpp  VMEC++ ladder (first: DESC and GVEC take conventions from its wout)
#   milca   nested modes of nested_equilibrium
#   third   DESC and GVEC ladders
# Decks with LASYM = T run only on the codes that admit them (tri, VMEC++,
# DESC, GVEC). Usage: B=RUNROOT plan.sh [CASE ...]
set -euo pipefail
: "${B:?}"
cases=("$@")
[ ${#cases[@]} -eq 0 ] && cases=($(ls "$B/decks"))
: > "$B/tasks-vmecpp.txt"; : > "$B/tasks-milca.txt"; : > "$B/tasks-third.txt"
for c in "${cases[@]}"; do
    deck=$(ls "$B"/decks/"$c"/input.* | head -1)
    asym=$(grep -ciE "lasym *= *(t|\.true\.)" "$deck" || true)
    for k in vmecpp-V1 vmecpp-V2 vmecpp-V3 vmecpp-V4; do echo "$c $k" >> "$B/tasks-vmecpp.txt"; done
    for k in tri-24 tri-fine; do echo "$c $k" >> "$B/tasks-milca.txt"; done
    if [ "$asym" = 0 ]; then
        for k in sf-L1 sf-L2 sf-L3 sf-L4 sf-L5 sf-L6 direct-L1 direct-L2 direct-L3 direct-L4 \
                 sfs-L1 sfs-L2 sfs-L3 sfs-L4; do
            echo "$c $k" >> "$B/tasks-milca.txt"
        done
    fi
    for k in desc-D1 desc-D2 desc-D3 desc-D4 gvec-L1 gvec-L2 gvec-L3 gvec-L4; do
        echo "$c $k" >> "$B/tasks-third.txt"
    done
done
for s in vmecpp milca third; do
    echo "$s --array=0-$(($(wc -l < "$B/tasks-$s.txt") - 1))"
done
