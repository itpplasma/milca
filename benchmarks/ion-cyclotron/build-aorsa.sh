#!/bin/bash
# AORSA without plots and NetCDF. Usage: build-aorsa.sh SOURCE DIRECTORY [LIBRARIES]
# SOURCE is a clone of https://github.com/ORNL-Fusion/aorsa at commit 8cd6e41e, LIBRARIES those of
# ScaLAPACK and LAPACK
set -e
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$2/mod"
cp -r "$1/src" "$1/makefile" "$1/compileropts.gnu" "$2"
cd "$2"
gfortran -O2 -c "$here/no-plots.f"
gfortran -O2 -fdefault-real-8 -fdefault-double-8 -J mod -c "$here/no-netcdf.f90"
cat > makeopts.local <<EOF
include compileropts.gnu
COMMON_OPTION  = -std=legacy -fno-automatic -fdefault-real-8 -fdefault-double-8
COMMON_OPTION2 = -std=legacy -fdefault-real-8 -fdefault-double-8
COMMON_OPTION3 = -std=legacy
COMMON_OPTION4 = -std=legacy -fdefault-real-8 -fdefault-double-8
FC = mpif90 -O2 -w -fallow-argument-mismatch
INCLUDE_DIRS += -I mod
LIBS += no-plots.o no-netcdf.o ${3:--lscalapack -llapack -lblas}
WARNING_FLAGS =
ORBIT_F_WARNING_FLAGS =
EOF
# These options take the place of the list of known machines
python3 - <<'EOF'
text = open("makefile").read()
first, last = text.index("# Determine machine"), text.index("F90          =")
open("makefile", "w").write(text[:first] + "include makeopts.local\n\n" + text[last:])
EOF
# Collisions of a run with iprofile = 3: their arrays are only filled for iprofile = 5
python3 - <<'EOF'
text = open("src/aorsa2dMain.F").read()
line = "      psiorb = psilim * 10.0 !magic number JCW\n"
assert text.count(line) == 1
open("src/aorsa2dMain.F", "w").write(text.replace(line, line + "      xnuomea = xnuome\n      xnuomia = xnuomi\n"))
EOF
make > build.log 2>&1 || { grep -B6 -i "error" build.log | head -60; exit 1; }
ls -l xaorsa2d
