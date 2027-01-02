#!/bin/sh
# check_evolution_current_torax.sh NESTED_EQUILIBRIUM PROFILE_EVOLUTION BENCHMARKS: current, heat and temperatures of
# a ramp against the table of TORAX, with 100 of its 200 cells. Bound 0.7 %: the two codes differ by up to 0.41 %
# with 200 cells, TORAX changes by 0.25 % and MILCA by 0.18 % from 100 to 200 cells
set -e
"$1" --config "$3"/current-diffusion/equilibrium.nml > nested.out
cp "$3"/profile-transport/current/current-aligned.txt .
sed 's/cells = 200/cells = 100/; s/steps = 1600/steps = 800/' "$3"/profile-transport/current/current-aligned.nml > ramp.nml
"$2" ramp.nml > ramp.out
sed -n '2,6p' ramp.out | awk '
    FNR == NR { if ($1 == "aligned" && $4 + 0 == 0) torax[$2 + 0, substr($3, 1, 4)] = $6; next }
    # The awk of macOS splits the first line of the second file with the separator of the first one
    FNR == 1 { $0 = $0 }
    { split("T_e  T_i  curr boot loop ohmi li(3", name, " ")
      split("2 3 10 11 13 14 16", column, " ")
      for (i = 1; i <= 7; i++) {
          key = substr(name[i] "    ", 1, 4); if (i < 3) key = name[i] " "
          if (i == 7) key = "li(3"
          if (!(($1 + 0, key) in torax)) continue
          n++; d = $(column[i])/torax[$1 + 0, key] - 1
          printf "%s s, %s: difference %.3f %%\n", $1, key, 100*d
          if (d*d > 4.9e-5) bad = 1
      } }
    END { if (bad || n != 21) exit 1 }' FS=, "$3/profile-transport/current/torax_current.csv" FS=' ' -
