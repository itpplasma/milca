#!/bin/sh
# Peak load of the beam of examples/beam-loads against the number of lines and the size of the
# triangles. Usage, in the folder of bbnbi.py prepare: convergence.sh BUILD EXAMPLES > convergence.csv
set -eu
echo case,triangles_toroidal,lines,cause,power_MW,beside_MW,peak_MW_m2,statistical,input,least_MW_m2,triangle,x_m,y_m,z_m,time_s,time_error_s
for n in 2000 8000 32000 128000; do for cells in 180 360 720; do for name in plasma empty; do
    # square cells at R = 2.2 m
    sed "s|b0_t = 2|&, mesh_nphi = $cells, wall_tag = 11*2, target_ds_m = $(echo "scale=4; 14.4/$cells" | bc)|" \
        "$2/fast-orbits/wall.nml" > "wall-$cells.nml"
    sed -e "s/grid_lines = [0-9]*/grid_lines = $n/" -e "s/wall.nml/wall-$cells.nml/" -e '/births_file/d' \
        "$2/beam-loads/beam.nml" > line.nml
    test $name = plasma || sed -i 's/density = .*/density = 0, 0, 0, 0, 0, 0/' line.nml
    "$1/neutral_beam" line.nml > line.txt
    sed -e "/power_files/s/=.*/= 'shine.csv'/" -e "/causes/s/=.*/= 'shine-through'/" \
        -e "s/wall.nml/wall-$cells.nml/" "$2/beam-loads/heat.nml" > load.nml
    echo "$name,$cells,$n,$("$1/wall_heat" load.nml | tail -1)"
done; done; done
