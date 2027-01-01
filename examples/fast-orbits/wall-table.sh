#!/bin/sh
# Lost power of docs/fast-ions.md, "Width of the orbits": the beam of wall-beam.nml against the current
# with the wall of wall.nml, 3 cm outside of the plasma, and the same beam along the current with a
# wall 10 cm outside, each also with the last closed surface as the wall.
# Usage: wall-table.sh DIRECTORY_OF_THE_PROGRAMS, writes into the working directory.
set -e
here=$(cd "$(dirname "$0")" && pwd)
"$1"/test_fast_outside tokamak.geqdsk > geqdsk.txt
echo 'beam,wall,prompt_MW,later_MW,ions_on_the_wall'
for beam in against along; do
    cp "$here/wall-beam.nml" beam.nml; cp "$here/wall.nml" wall.nml
    if [ $beam = along ]; then
        sed -i.bak 's/toroidal_angle = 19.2/toroidal_angle = -19.2/' beam.nml
        sed -i.bak 's/wall_r = .*/wall_r = 1.20, 1.55, 1.95, 2.25, 2.30, 2.20, 1.90, 1.50, 1.15, 1.10, 1.20/' wall.nml
    fi
    "$1"/neutral_beam beam.nml > beam.txt
    sed "s/wall_file = 'wall.nml', hits_file = 'hits.csv',//" "$here/wall-orbits.nml" > none.nml
    for wall in none wall; do
        [ $wall = none ] && input=none.nml || input=$here/wall-orbits.nml
        "$1"/alpha_orbits "$input" > $beam-$wall.txt 2> $beam-$wall.err
        hits=$(sed -n 's/^ions on the wall: \([0-9]*\),.*/\1/p' $beam-$wall.err)
        awk -v b=$beam -v w=$wall -v h="$hits" '/^p_prompt/ {p = $2} /^p_collisional/ {c = $2}
            END {printf "%s,%s,%.4f,%.4f,%s\n", b, w, p, c, h}' $beam-$wall.txt
    done
done
