#!/bin/sh
# Prints the Fortran files of the page in their order and fetches the pinned libraries into DIRECTORY:
#   sources.sh DIRECTORY
set -eu
here=$(cd "$(dirname "$0")" && pwd)
top=$(cd "$here/../.." && pwd)
library() {
    commit=$(sed -n "s/^set(MILCA_$1_REVISION \"\(.*\)\")/\1/p" "$top/CMakeLists.txt")
    [ -d "$3" ] || { git init -q "$3"; git -C "$3" fetch -q --depth 1 "https://github.com/lazy-fortran/$2.git" "$commit"; git -C "$3" checkout -q FETCH_HEAD; }
    echo "$3"
}
fortnum=${FORTNUM:-$(library FORTNUM fortnum "$1/fortnum")}
fortopt=${FORTOPT:-$(library FORTOPT fortopt "$1/fortopt")}
sed "s|^fortnum:|$fortnum/src/|; t end; s|^fortopt:|$fortopt/src/|; t end; s|^here:|$here/|; t end; s|^|$top/src/|; :end s|\$|.f90|" "$here/sources"
