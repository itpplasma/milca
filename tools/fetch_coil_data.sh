#!/usr/bin/env bash
# Fetch the open coil files of the divertor cases (docs/edge-divertor.md)
# into MILCA_COIL_DATA_DIR, by default $HOME/.cache/milca/coil-data. Files
# come from pinned commits, are checked against SHA-256 sums and never
# enter the repository; each directory gets a PROVENANCE.tsv (file, sha256,
# source URL, licence). With --or-skip a failed download exits 77, the
# CTest skip code, so that tests skip when offline.
set -euo pipefail

root="${MILCA_COIL_DATA_DIR:-$HOME/.cache/milca/coil-data}"
skip=0
[[ "${1:-}" == "--or-skip" ]] && skip=1

simsopt_commit="05258a65d5673ae66475fa7eef951bca0e6d123b"
simsopt_raw="https://raw.githubusercontent.com/hiddenSymmetries/simsopt/$simsopt_commit"
w7x_sha="7c17c0c589026915414676fe47c10cd0aefa581c23dccbb390b08f8b73580de6"

sha256() {
    if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
    else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

fail() {
    echo "fetch_coil_data: $1" >&2
    if (( skip )); then exit 77; fi
    exit 1
}

fetch() { # url target expected-sha256
    if [[ -f "$2" && "$(sha256 "$2")" == "$3" ]]; then return; fi
    local part="$2.part.$$"
    curl -fsL --retry 3 -o "$part" "$1" || { rm -f "$part"; fail "cannot download $1"; }
    local got
    got="$(sha256 "$part")"
    if [[ "$got" != "$3" ]]; then
        rm -f "$part"
        fail "$1 has SHA-256 $got, expected $3; the source changed, update the pin"
    fi
    mv -f "$part" "$2"
}

mkdir -p "$root/simsopt"
fetch "$simsopt_raw/src/simsopt/configs/W7-X.dat" "$root/simsopt/W7-X.dat" "$w7x_sha"
printf '%s\t%s\t%s\t%s\n' W7-X.dat "$w7x_sha" \
    "$simsopt_raw/src/simsopt/configs/W7-X.dat" MIT > "$root/simsopt/PROVENANCE.tsv"
echo "fetch_coil_data: coil files in $root"
