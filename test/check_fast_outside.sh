#!/bin/sh
# A beam against the current from its births to the wall: the account closes, and the ions in the
# table of the hits carry the lost power. Arguments: test_fast_outside, which writes the
# equilibrium, neutral_beam, alpha_orbits, directory of the examples.
set -e
"$1" tokamak.geqdsk > geqdsk.txt
cp "$4/wall.nml" .
sed 's/markers = [0-9]*/markers = 128/' "$4/wall-beam.nml" > small-beam.nml
"$2" small-beam.nml > small-beam.txt
"$3" "$4/wall-orbits.nml" > small-orbits.txt
test "$(grep -cE '^# (external|fast) .* closed' small-orbits.txt)" = 2
awk -F, 'FNR == 1 {file++} file == 1 && FNR > 1 {hit += $5*$10/1e6; n++; if ($1 > 0) wall++}
    file == 2 {split($0, a, " "); if (a[1] == "p_prompt" || a[1] == "p_collisional") lost += a[2]}
    END {print n, wall, hit, lost; exit !(wall > 20 && wall > 0.9*n && lost > 0.3 && (hit/lost - 1)^2 < 1e-10)}' \
    hits.csv small-orbits.txt
