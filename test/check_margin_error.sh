#!/bin/sh
# Error of the temperature margin of a superconductor: an error of 10 % of the sizes of the winding pack changes the
# current density by 20 %, which adds the change of the margin with that density. Usage: check_margin_error.sh PROGRAM
set -e
margin() { # NAME DENSITY SIZE_ERROR, prints margin and error
  echo "&magnet title='margin', given_field=6, given_density=$2, conductor='NbTi', temperature=4, share=0.06, size_error=$3 /" > $1.nml
  "$PROGRAM" $1.nml | awk '/temperature margin/ {print $(NF - 2), $NF}'
}
PROGRAM=$1
{ margin exact 6e7 0; margin sizes 6e7 0.1; margin less 4.8e7 0; margin more 7.2e7 0; } | awk '
  {m[NR] = $1; e[NR] = $2}
  END {part = (m[3] - m[4])/2; want = sqrt(e[1]^2 + part^2)
    print "margin", m[1], "errors", e[1], e[2], "expected", want
    exit NR != 4 || !(part > 0.05) || (e[2] - want)^2 > 0.02^2}'
