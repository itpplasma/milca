#!/bin/sh
# check_evolution_torax.sh PROFILE_EVOLUTION DECKS: temperatures and density after 4 s against the table
# of TORAX. Bounds: change of both codes on their last refinement, 0.38 % on the axis and 0.1 % elsewhere
set -e
cp "$2"/evolution-*.txt "$2"/evolution-*.nml .
for case in heat density; do
    "$1" "evolution-$case.nml" > "$case.out"
    sed -n '/^# At the end: rho/,/^$/p' "$case.out" | sed 1d | awk -v which="$case" '
        FNR == NR {
            # case, time_s, quantity, rho, milca, torax
            if ($1 == which && $2 == "4.0") torax[substr($3, 1, 3), $4 + 0] = $6
            next
        }
        # The awk of macOS splits the first line of the second file with the separator of the first one
        FNR == 1 { $0 = $0 }
        NF {
            split("T_e T_i n_e", name, " ")
            for (i = 1; i <= 3; i++) {
                if (!((name[i], $1 + 0) in torax)) continue
                n++; d = $(i + 1)/torax[name[i], $1 + 0] - 1; if (d < 0) d = -d
                printf "%s %s rho = %s: difference %.3f %%\n", which, name[i], $1, 100*d
                if (d > ($1 + 0 == 0 ? 0.0038 : 0.001)) bad = 1
            }
        }
        END { if (bad || n != 15) exit 1 }' FS=, "$2/torax_evolution.csv" FS=' ' -
done
