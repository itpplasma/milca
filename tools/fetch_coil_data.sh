#!/usr/bin/env bash
# Fetch the open coil and vessel files of the divertor cases
# (docs/edge-divertor.md) into MILCA_COIL_DATA_DIR, by default
# $HOME/.cache/milca/coil-data. Files come from pinned commits or records,
# are checked against SHA-256 sums and never enter the repository; each
# directory gets a PROVENANCE.tsv (file, sha256, source URL, licence).
# The STAR_Lite vessel is a member of a 12 GB Zenodo archive and is read
# from it by HTTP range requests (tools/zip_member.py); the simsopt JSON
# coil sets are converted by tools/simsopt_json_coils.py. With --or-skip a failed
# download exits 77, the CTest skip code, so that tests skip when offline.
set -euo pipefail

root="${MILCA_COIL_DATA_DIR:-$HOME/.cache/milca/coil-data}"
skip=0
[[ "${1:-}" == "--or-skip" ]] && skip=1

simsopt_commit="05258a65d5673ae66475fa7eef951bca0e6d123b"
simsopt_raw="https://raw.githubusercontent.com/hiddenSymmetries/simsopt/$simsopt_commit"
w7x_sha="7c17c0c589026915414676fe47c10cd0aefa581c23dccbb390b08f8b73580de6"
star_zip="https://zenodo.org/records/19056414/files/star_lite_to_zip.zip?download=1"
star_json_sha="e554e076b25a7b30cd78fae90fa6b266ed2c0aefe24ee6e63c9885d4fa35b435"
star_obj_sha="72ec5bd7d90dcc484d84d081923c3091bbd5198c99c5db2356a72b4407c7dd2f"
tools="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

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

member() { # zip-url member target expected-sha256
    if [[ -f "$3" && "$(sha256 "$3")" == "$4" ]]; then return; fi
    local part="$3.part.$$"
    python3 -I "$tools/zip_member.py" "$1" "$2" "$part" || { rm -f "$part"; fail "cannot read $2 from $1"; }
    local got
    got="$(sha256 "$part")"
    if [[ "$got" != "$4" ]]; then
        rm -f "$part"
        fail "$2 has SHA-256 $got, expected $4; the source changed, update the pin"
    fi
    mv -f "$part" "$3"
}

mkdir -p "$root/simsopt"
fetch "$simsopt_raw/src/simsopt/configs/W7-X.dat" "$root/simsopt/W7-X.dat" "$w7x_sha"
printf '%s\t%s\t%s\t%s\n' W7-X.dat "$w7x_sha" \
    "$simsopt_raw/src/simsopt/configs/W7-X.dat" MIT > "$root/simsopt/PROVENANCE.tsv"

# STAR_Lite design A (Harrer et al. 2026): coil sets 1, 2, 3 of the JSON
# file are the medium-, low- and high-iota currents; the vessel is the
# origami vessel of the paper.
star="$root/star-lite"
mkdir -p "$star"
fetch "$simsopt_raw/src/simsopt/configs/STAR_Lite-A.json" "$star/STAR_Lite-A.json" \
    "$star_json_sha"
member "$star_zip" star_lite_to_zip/designs/sheetmetal_chamber.obj \
    "$star/sheetmetal_chamber.obj" "$star_obj_sha"
for set in 1:medium 2:low 3:high; do
    python3 -I "$tools/simsopt_json_coils.py" "$star/STAR_Lite-A.json" "${set%%:*}" \
        "$star/designA_${set##*:}.dat" > "$star/designA_${set##*:}.currents"
done
printf '%s\t%s\t%s\t%s\n' STAR_Lite-A.json "$star_json_sha" \
    "$simsopt_raw/src/simsopt/configs/STAR_Lite-A.json" MIT \
    sheetmetal_chamber.obj "$star_obj_sha" "$star_zip" CC-BY-4.0 > "$star/PROVENANCE.tsv"
echo "fetch_coil_data: coil files in $root"
