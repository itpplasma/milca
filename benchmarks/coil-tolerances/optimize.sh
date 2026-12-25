#!/bin/bash
# Steps of `coil_tolerances.py towards` from the coils coils.0 to the growth rate RATE (1/s).
# usage: [SYMMETRY=LIMIT] [DISTANCE=LIMIT] optimize.sh STEPS RATE, in a directory with coils.0, equilibrium.nml and growth.nml, with
# nested_equilibrium in PATH. A step lowers the linear rate by up to 25 %, less if the coils would move
# by more than 25 mm (root mean square), where the linear rate no longer holds. If the limits alone ask for
# more, the step goes 25 mm in their direction. Results already in the directory are kept and used.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
tool() { python3 "$here/coil_tolerances.py" "$@"; }
[ -e coils.qa ] || cp coils.0 coils.qa
earlier=
for ((i = 0; i <= $1; i++)); do
  if [ ! -e result.$i.nc ]; then
    cp coils.qa coils.$i
    nested_equilibrium --config equilibrium.nml > log.$i 2>&1
    mv wout_coils.nc wout.$i.nc
    mv output/*.nc result.$i.nc
  fi
  if [ -e result.$((i + 1)).nc ]; then
    earlier="result.$i.nc $earlier"
    continue
  fi
  rate=$(tool spread result.$i.nc 0.001 1 | awk '/^growth rate/ {print $3}')
  echo "step $i, growth rate $rate 1/s"
  for f in 0.75 0.85 0.9 0.94 0.97 0.985 0.995; do
    goal=$(awk "BEGIN {g = $f*$rate; print (g > $2 ? g : $2)}")
    STEP=0.025 tool towards result.$i.nc $goal 1.0 coils.0 coils.$i coils.qa $earlier > step.$i
    awk '/^displacement/ {exit !($5 + 0 < 0.02499)}' step.$i && break
  done
  cat step.$i
  earlier="result.$i.nc $earlier"
done
