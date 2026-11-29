#!/bin/bash
# Writes $B/runs.txt (one "case code" per array task) for the cases in
# $B/decks and the codes given, and prints the sbatch array range.
# VMEC++ runs only on VMEC decks (input.*).
# Usage: B=RUNROOT plan.sh sf-L1 sf-L2 sf-L3 sf-L4 sf-REF tri-24 tri-fine vmecpp-101 vmecpp-201
set -euo pipefail
: "${B:?}"
: > "$B/runs.txt"
for d in "$B"/decks/*/; do
    c=$(basename "$d")
    for k in "$@"; do
        if [[ $k == vmecpp-* ]] && ! ls "$d"/input.* > /dev/null 2>&1; then continue; fi
        echo "$c $k" >> "$B/runs.txt"
    done
done
echo "--array=0-$(($(wc -l < "$B/runs.txt") - 1))"
