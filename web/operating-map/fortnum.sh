#!/bin/sh
# Fetches FortNum at the commit that CMakeLists.txt pins and prints the directory:
#   fortnum.sh DIRECTORY
set -eu
top=$(cd "$(dirname "$0")/../.." && pwd)
commit=$(sed -n 's/^set(MILCA_FORTNUM_REVISION "\(.*\)")/\1/p' "$top/CMakeLists.txt")
git init -q "$1"
git -C "$1" fetch -q --depth 1 https://github.com/lazy-fortran/fortnum.git "$commit"
git -C "$1" checkout -q FETCH_HEAD
echo "$1"
