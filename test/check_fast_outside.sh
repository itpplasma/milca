#!/bin/sh
# A beam against the current from its births to the wall: the account closes, and the ions in the
# table of the hits carry the lost power. Without collisions the ring of an ion meets the wall before
# its centre does: with wall_gyration off no ion is lost earlier and many are lost later.
# Arguments: test_fast_outside, which writes the equilibrium, neutral_beam, alpha_orbits, directory
# of the examples.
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
for w in true false; do
    sed "s/hits_file = .*/wall_gyration = .$w., control%collisions = .false., control%t_max = 1e-4,/
        s/^  times = .*/  times = 1e-4, markers_file = 'ends-$w.csv'/" "$4/wall-orbits.nml" > "gyration-$w.nml"
    "$3" "gyration-$w.nml" > "gyration-$w.txt"
done
awk -F, 'FNR == 1 {file++; next} {t = $1 == 3 ? $2 : 1} file == 1 {ring[FNR] = t; lost += t < 1}
    file == 2 {if (t < ring[FNR] - 1e-9) earlier++; if (ring[FNR] < 1 && t > ring[FNR] + 1e-9) later++}
    END {print "lost, later and earlier without gyration: " lost, later + 0, earlier + 0
        exit !(lost > 20 && later > lost/2 && earlier + 0 == 0)}' ends-true.csv ends-false.csv
