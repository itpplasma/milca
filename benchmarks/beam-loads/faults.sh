#!/bin/sh
# Shine-through of the beam of examples/beam-loads in faults. Usage, in a folder with tokamak.geqdsk:
# faults.sh BUILD EXAMPLES > faults.csv
set -eu
# the largest load is converged on cells of 4 cm with this number of lines (convergence.csv)
lines=${LINES_OF_BEAM:-128000}
sed "s|b0_t = 2|&, wall_tag = 11*2, target_ds_m = 0.04|" "$2/fast-orbits/wall.nml" > wall-fault.nml
plasma='4.0e19, 3.9e19, 3.7e19, 3.4e19, 3.0e19, 1.0e19' thin='4.0e18, 3.9e18, 3.7e18, 3.4e18, 3.0e18, 1.0e18'
echo fault,power_MW,beside_MW,peak_MW_m2,statistical,input,least_MW_m2,triangle,x_m,y_m,z_m,time_s,time_error_s
beam=$2/beam-loads/beam.nml
run() { # name, density, energy, toroidal and poloidal angle
    sed -e "s/grid_lines = [0-9]*/grid_lines = $lines/" -e "s/wall.nml/wall-fault.nml/" -e '/births_file/d' \
        -e "s/density = .*/density = $2/" -e "s/energy = [0-9.]*/energy = $3/" \
        -e "s/toroidal_angle = [0-9.]*/toroidal_angle = $4, poloidal_angle = $5/" "$beam" > line.nml
    "$build/neutral_beam" line.nml > line.txt
    sed -e "/power_files/s/=.*/= 'shine.csv'/" -e "/causes/s/=.*/= 'shine-through'/" \
        -e "s/wall.nml/wall-fault.nml/" "$examples/beam-loads/heat.nml" > load.nml
    echo "$1,$("$build/wall_heat" load.nml | sed -n 2p | sed 's/shine-through,//')"
}
build=$1 examples=$2
run 'none' "$plasma" 80 8.3 0
run 'a tenth of the density' "$thin" 80 8.3 0
run 'no plasma' '0, 0, 0, 0, 0, 0' 80 8.3 0
run 'axis 1 degree further inside' "$plasma" 80 7.3 0
run 'axis 2 degrees further outside' "$plasma" 80 10.3 0
run 'axis 3 degrees upwards' "$plasma" 80 8.3 3
run 'half of the energy' "$plasma" 40 8.3 0
run '1.5 times the energy' "$plasma" 120 8.3 0
