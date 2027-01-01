#!/bin/sh
# Current after 10 s at a held current and at a held loop voltage against TORAX
# (benchmarks/current-diffusion/README.md). Usage: check_current_torax.sh NESTED DIFFUSION BENCHMARK_DIR
# Tolerance: change of TORAX from 100 to 200 cells 1.1e-4, fit of its resistivity 8e-5.
set -e
"$1" --config "$3/equilibrium.nml" > equilibrium.txt
for case in current voltage; do
  "$2" "$3/held-$case.nml" > "$case.txt"
  awk -F, -v held="held $case" -v tolerance=2e-4 '
    FILENAME ~ /torax.csv$/ {
      if ($1 == held && $2 == 200 && $4 == "current [A]") current[++m] = $7
      if ($1 == held && $2 == 200 && $4 == "iota at the end") iota[++n] = $7
      next
    }
    FILENAME ~ /txt$/ {if ($0 !~ /^#/) {split($0, row, " "); own[++k] = row[2]}; next}
    /iota_values/ {reading = 1; sub(/.*=/, "")}
    /iota_slopes/ {reading = 0}
    reading {for (i = 1; i <= NF; i++) if ($i ~ /[0-9]/) value[j++] = $i}
    function compare(name, a, b) {
      a = a < 0 ? -a : a; d = a/b - 1; if (d < 0) d = -d
      print name, a, b, d; if (!(d < tolerance)) bad = 1
    }
    END {
      if (m != 6 || n != 7 || k != 6 || j != 21) {print "incomplete input", m, n, k, j; exit 1}
      for (i = 1; i <= m; i++) compare(held ", current [A]", own[i], current[i])
      for (i = 1; i <= n; i++) compare(held ", iota at s = " (3*i - 2)/20, value[3*i - 2], iota[i])
      exit bad
    }' "$3/torax.csv" "$case.txt" current_diffusion_profiles.nml
done
