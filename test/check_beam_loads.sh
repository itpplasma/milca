#!/bin/sh
# Beam from its grid through the plasma to the wall. Arguments: test_fast_outside, which writes the
# equilibrium, neutral_beam, wall_heat, directory of the examples, alpha_orbits.
#   plasma    the power on the wall is the shine-through of the account
#   denser    1 % more density changes the power of every line as its derivative says: the optical
#             depth is linear in the density but for the Coulomb logarithm of the cross section
#   empty     without plasma the whole power is on the wall
#   aside     a beam of which a part passes the torus, nothing is lost
#   lost      prompt, collisional and charge-exchange losses on the wall are those of the account
set -e
"$1" tokamak.geqdsk > geqdsk.txt
cp "$4/fast-orbits/wall.nml" .
run() { # name, density, toroidal angle
    sed -e "s/density = .*/density = $2/" -e "s/toroidal_angle = [0-9.]*/toroidal_angle = $3/" \
        -e "s/shine.csv/$1.csv/" -e '/births_file/d' -e 's/grid_lines = [0-9]*/grid_lines = 1000/' \
        "$4/beam-loads/beam.nml" > "$1.nml"
    "$neutral" "$1.nml" > "$1.txt"
    sed -e "/power_files/s/=.*/= '$1.csv'/" -e "/causes/s/=.*/= 'shine-through'/" -e "s/loads.csv/$1-loads.csv/" \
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
sed -e 's/markers = [0-9]*/markers = 300/' -e 's/grid_lines = [0-9]*/grid_lines = 300/' "$4/beam-loads/beam.nml" > births.nml
"$neutral" births.nml > births.txt
sed "s/times = .*/atoms = 1e16, 1e16, 1e16, 1e16, 1e17, 1e18/" "$4/fast-orbits/wall-orbits.nml" > orbits.nml
"$5" orbits.nml > orbits.txt
"$heat" "$4/beam-loads/heat.nml" > lost-heat.txt
cat lost-heat.txt
grep '^p_' orbits.txt
awk '/^p_(prompt|collisional|exchange)/ {print $1, $2}' orbits.txt > lost.txt
awk 'FNR == NR {p[$1] = $2; next} {split($0, a, ","); q[a[1]] = a[2] + a[3]; if (a[1] != "shine-through") beside += a[3]}
    function near(a, b) {return a > 0 && (a/b - 1)^2 < 1e-6}
    END {print beside; exit !(near(q["prompt losses"], p["p_prompt"]) && near(q["later losses"], p["p_collisional"]) \
        && near(q["atoms"], p["p_exchange"]) && beside < 0.05)}' lost.txt lost-heat.txt
# Frame and gas in front of the plasma: what they take is on no wall, and the ions of the gas carry its power
sed -e 's/grid_lines = [0-9]*/grid_lines = 300/' -e 's/wall-births.csv/gas-plasma.csv/' -e 's/shine.csv/duct.csv/' \
    -e "s/markers = [0-9]*/markers = 400, frame_at = 4, frame_size = 0.2, 0.3, gas_at = 1, 5, gas_density = 2e18, 2e18, gas_births_file = 'gas.csv'/" \
    "$4/beam-loads/beam.nml" > duct.nml
"$neutral" duct.nml > duct.txt
grep '^# ' duct.txt
awk '/ionised by the gas/ {g = $3} /stops/ {s = $8} /leave it/ {l = $3} /^p_missed/ {m = $2} /^# external/ {c = ($3^2 < 1e-20)}
    END {print g, s, l, m; exit !(c && g > 0.1 && s > 0.1 && (g + s + l - 2)^2 < 1e-6 && (m - g - s)^2 < 1e-6)}' duct.txt
awk -F, '/^#/ {if ($1 == "# source_W") w = $2; next} $1 == "x_m" {next} {e += $7*($4^2 + $5^2 + $6^2)*2.014*1.66053907e-27/2}
    END {print e, w; exit !(e > 0 && e <= w*(1 + 1e-9) && e > 0.5*w)}' gas.csv
