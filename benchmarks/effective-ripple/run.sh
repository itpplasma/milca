#!/usr/bin/env bash
# run.sh STELLOPT FOLDER: builds NEO of a STELLOPT source tree and runs it on the surfaces of effective_ripple.csv, whose
# Boozer files NAME.bc are in FOLDER. Prints name, s and eps_eff^(3/2) for R0 = 1 m and B0 = 1 T at two resolutions.
set -euo pipefail
stellopt=$(realpath "$1") folder=$(realpath "$2") here=$(realpath "$(dirname "$0")")
work=$(mktemp -d /var/tmp/neo-XXXXXX)
trap 'rm -rf "$work"' EXIT
cd "$work"
files=("$here/read_booz_in.f90" "$stellopt/LIBSTELL/Sources/Modules/safe_open_mod.f90")
for file in "$stellopt"/NEO/Sources/*.f90; do
    case ${file##*/} in neo_input_mod.f90 | read_booz_in.f90) ;; *) files+=("$file") ;; esac
done
# The modules come first in an order that the compiler finds: what fails is tried again.
while [ ${#files[@]} -gt 0 ]; do
    left=()
    for file in "${files[@]}"; do gfortran -O2 -std=legacy -c "$file" 2> errors || left+=("$file"); done
    [ ${#left[@]} -lt ${#files[@]} ] || { cat errors >&2; exit 1; }
    files=("${left[@]}")
done
gfortran ./*.o -o neo
# angles, levels of B, steps per field period, most field periods
while IFS=, read -r name s _; do
    for set in '200 200 200 2000' '300 400 300 4000'; do
        read -r angles levels steps most <<< "$set"
        python3 -I "$here/surface.py" "$folder/$name.bc" "$s"
        sed "s/ANGLES/$angles/; s/LEVELS/$levels/; s/STEPS/$steps/; s/MOST/$most/" "$here/neo.in" > neo.in
        ./neo > log 2>&1
        # column 2 refers to the field and radius in columns 5 and 6
        awk -v name="$name" -v s="$s" -v set="$set" '{printf "%s %s (%s) %.4e\n", name, s, set, $2/($5*$6)^2}' out.dat
    done
done < <(tail -n +2 "$here/effective_ripple.csv")
