#!/bin/sh
# Beam from its grid through the plasma to the wall. Arguments: test_fast_outside, which writes the
# equilibrium, neutral_beam, wall_heat, directory of the examples.
#   plasma    the power on the wall is the shine-through of the account
#   denser    1 % more density changes the power of every line as its derivative says: the optical
#             depth is linear in the density but for the Coulomb logarithm of the cross section
#   empty     without plasma the whole power is on the wall
#   aside     a beam of which a part passes the torus, nothing is lost
set -e
"$1" tokamak.geqdsk > geqdsk.txt
cp "$4/fast-orbits/wall.nml" .
run() { # name, density, toroidal angle
    sed -e "s/density = .*/density = $2/" -e "s/toroidal_angle = [0-9.]*/toroidal_angle = $3/" \
        -e "s/shine.csv/$1.csv/" -e '/births_file/d' -e 's/grid_lines = [0-9]*/grid_lines = 2000/' \
        "$4/beam-loads/beam.nml" > "$1.nml"
    "$neutral" "$1.nml" > "$1.txt"
    sed -e "s/'shine.csv', 'hits.csv'/'$1.csv'/" -e "s/, 'lost ions'//" -e "s/loads.csv/$1-loads.csv/" \
        "$4/beam-loads/heat.nml" > "$1-heat.nml"
    "$heat" "$1-heat.nml" > "$1-heat.txt"
    cat "$1-heat.txt"
}
neutral=$2 heat=$3
run plasma '4.0e19, 3.9e19, 3.7e19, 3.4e19, 3.0e19, 1.0e19' 8.3 "$4"
run denser '4.04e19, 3.939e19, 3.737e19, 3.434e19, 3.03e19, 1.01e19' 8.3 "$4"
run empty '0, 0, 0, 0, 0, 0' 8.3 "$4"
run aside '0, 0, 0, 0, 0, 0' 16.0 "$4"
grep -E "^(shine|# .* closed)" plasma.txt
awk -F, '{n = FILENAME} FNR == 2 {p[n] = $2; beside[n] = $3}
    n == "plasma.txt" && /^shine/ && !s {split($0, a, " "); s = a[4]}
    END {print s, p["plasma-heat.txt"], p["empty-heat.txt"], p["aside-heat.txt"]
        exit !(s > 0.01 && (p["plasma-heat.txt"]/2/s - 1)^2 < 1e-6 && (p["empty-heat.txt"] - 2)^2 < 1e-6 \
            && (p["aside-heat.txt"] + beside["aside-heat.txt"] - 2)^2 < 1e-6 \
            && p["aside-heat.txt"] > 0.2 && beside["aside-heat.txt"] > 0.2 && beside["empty-heat.txt"] == 0)}' \
    plasma.txt plasma-heat.txt empty-heat.txt aside-heat.txt
paste -d, plasma.csv denser.csv | awk -F, 'NR > 1 && $5 > 0 {d = log($15/$5); e = 0.01*$6/$5
        if ((d - e)^2 > worst) worst = (d - e)^2; if (d^2 > most) most = d^2}
    END {print sqrt(most), sqrt(worst); exit !(most > 1e-4 && worst < 1e-6*most*4)}'
