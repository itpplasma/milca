#!/bin/sh
# Time and memory of one surface of compare.py on the GPU or the CPU: fluxes alone, then with all derivatives.
# sh gpu.sh BITS CASE POTENTIAL NTHETA NZETA LEGENDRE ['options of the namelist &neoclassical']
# BITS 32 or 64 on the GPU, 0 on the CPU. The programs of MILCA are in the path, the wout files in the directory above.
set -eu
bits=$1 potential=$3 extra=${7:-}
[ "$potential" = ambipolar ] && potential=0 extra="options%ambipolar = T, $extra"
directory=$bits-$2-$3-$4x$5x$6
python3 "$(dirname "$0")/compare.py" write "$2" "$potential" "$4" "$5" "$6" "$directory"
cd "$directory"
sed -i "s|^  options%ntheta|  options%gpu%bits = $bits, $extra\n&|" milca.nml
for program in neoclassical_surfaces neoclassical_gradient; do
    # The error estimate of the fluxes solves three more surfaces, neoclassical_gradient does not know it
    [ $program = neoclassical_surfaces ] && sed 's/^&neoclassical$/&\n  errors = F/' milca.nml > input.nml || cp milca.nml input.nml
    echo "== $* $program"
    if [ "$bits" != 0 ]; then
        nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -lms 200 > card.txt &
        watch=$!
    fi
    /usr/bin/time -f "# whole program %e s, memory of the host %M KB" "$program" input.nml 2>&1
    if [ "$bits" != 0 ]; then
        kill $watch
        echo "# memory of the card $(sort -n card.txt | tail -1) MiB"
    fi
done
