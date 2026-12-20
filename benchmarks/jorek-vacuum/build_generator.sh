#!/bin/bash
# Builds the generator jorek_vacuum from the MILCA checkout $1 and FortFEM and
# FortNum at the revisions pinned in its CMakeLists.txt, into $2.
# usage: build_generator.sh MILCA_DIR OUT_DIR [FC] [LAPACK_FLAGS]
set -euo pipefail
M=$(cd "$1" && pwd); OUT=$2; FC=${3:-gfortran}; LAPACK=${4:--llapack -lblas}
mkdir -p "$OUT/gen"; cd "$OUT/gen"
pin() { sed -nE "s/^set\(MILCA_$1_REVISION \"([0-9a-f]{40})\"\)/\1/p" "$M/CMakeLists.txt"; }
FEM_REV=$(pin FORTFEM)
NUM_REV=$(pin FORTNUM)
fetch() {
  [ -d "$1/.git" ] && [ "$(git -C "$1" rev-parse HEAD)" = "$3" ] && return
  rm -rf "$1"; git init -q "$1"; git -C "$1" fetch -q --depth 1 "$2" "$3"; git -C "$1" checkout -q FETCH_HEAD
}
fetch fortnum https://github.com/lazy-fortran/fortnum.git "$NUM_REV"
fetch fortfem https://github.com/lazy-fortran/fortfem.git "$FEM_REV"
SRC="fortnum/src/fortnum_kinds.f90 fortnum/src/special/fortnum_special_lgamma.f90
 fortnum/src/special/fortnum_special_elliptic.f90 fortnum/src/generated/fortnum_hypergeom_2f1_term_kernel.f90
 fortnum/src/generated/fortnum_legendre_recurrence_kernel.f90 fortnum/src/generated/fortnum_toroidal_order_kernel.f90
 fortnum/src/special/fortnum_special_toroidal.f90 fortnum/src/quadrature/fortnum_quadrature.f90
 fortfem/src/utils/kinds.f90 fortfem/src/bem/axisymmetric_gs_kernel.f90
 fortfem/src/bem/axisymmetric_gs_boundary_operators_2d.f90 fortfem/src/bem/toroidal_mode_kernel.f90
 fortfem/src/bem/toroidal_mode_boundary_operators_2d.f90
 $M/src/mhd/jorek_vacuum_response.f90 $M/app/jorek_vacuum.f90"
CC=${CC:-cc}
$CC -O2 -c fortnum/src/special/fortnum_special_lgamma.c -o fortnum_lgamma_c.o
OBJ="fortnum_lgamma_c.o"
for f in $SRC; do
  $FC -O2 -fopenmp -cpp -c "$f" -o "$(basename "${f%.f90}").o"
  OBJ="$OBJ $(basename "${f%.f90}").o"
done
$FC -fopenmp -o "$OUT/jorek_vacuum" $OBJ $LAPACK -lm
echo "jorek_vacuum: MILCA $(git -C "$M" rev-parse --short HEAD), FortFEM ${FEM_REV:0:9}, FortNum ${NUM_REV:0:9}"
