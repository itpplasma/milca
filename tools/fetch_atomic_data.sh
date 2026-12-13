#!/usr/bin/env bash
# Fetch MILCA's open default atomic data set (docs/edge-physics.md,
# "Atomic-data fidelity") into MILCA_ATOMIC_DATA_DIR, by default
# $HOME/.cache/milca/atomic-data. Every source allows commercial use and
# redistribution (CC BY 4.0); files are checked against pinned SHA-256 sums
# and never enter the repository. Each subdirectory gets a PROVENANCE.tsv
# (file, sha256, dataset, version, source URL, licence) that the readers
# copy into the provenance record of every dataset they load.
set -euo pipefail

root="${MILCA_ATOMIC_DATA_DIR:-$HOME/.cache/milca/atomic-data}"
cdb_url="https://db-amdis.org/collisiondb/data/releases/CollisionDB-2024.1.zip"
cdb_sha="a485306d28edac0f11d0977cd558dfd4d2a0e8851abe508c66ed3f121afea895"
# CollisionDB records the tests and kernels use: e + H ionization, Janev et
# al. 1987 rate (D110652) and cross section (D110592), the Bell et al. 1983 fit
# (D111017), CCC theory (D109777), the Janev-Smith 1993 evaluation (D108105)
# and the carbon ionization of Phaneuf, Janev and Pindzola 1987 (D110737-D110742).
cdb_records=(110652 110592 111017 109777 108105 110737 110738 110739 110740 110741 110742)
pwi_url="https://db-amdis.org/pwidb/psi/?&format=json"
pwi_sha="b36ba76430ecf5dd316ba3b3ee9e838525e4f9c67116e8f5b166f25b89ecb1a5"
licence="CC-BY-4.0"

sha256() {
    if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1
    else shasum -a 256 "$1" | cut -d' ' -f1; fi
}

fetch() { # url target expected-sha256
    if [[ -f "$2" && "$(sha256 "$2")" == "$3" ]]; then return; fi
    curl -fL --retry 3 -o "$2.part" "$1"
    local got
    got="$(sha256 "$2.part")"
    if [[ "$got" != "$3" ]]; then
        rm -f "$2.part"
        echo "fetch_atomic_data: $1 has SHA-256 $got, expected $3;" \
            "the source changed, update the pin after checking its licence" >&2
        exit 1
    fi
    mv "$2.part" "$2"
}

row() { # file dataset version url
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(basename "$1")" "$(sha256 "$1")" "$2" "$3" "$4" "$licence"
}

mkdir -p "$root/collisiondb" "$root/pwidb"
zip="$root/collisiondb/CollisionDB-2024.1.zip"
fetch "$cdb_url" "$zip" "$cdb_sha"
manifest="$root/collisiondb/PROVENANCE.tsv"
row "$zip" "IAEA CollisionDB" "2024.1" "$cdb_url" > "$manifest"
for record in "${cdb_records[@]}"; do
    unzip -o -q "$zip" "$record.txt" -d "$root/collisiondb"
    row "$root/collisiondb/$record.txt" "IAEA CollisionDB" "2024.1 (zip $cdb_sha)" "$cdb_url" \
        >> "$manifest"
done

fetch "$pwi_url" "$root/pwidb/psi_all.json" "$pwi_sha"
row "$root/pwidb/psi_all.json" "IAEA pwiDB psi" "export of 2026-12-13" "$pwi_url" \
    > "$root/pwidb/PROVENANCE.tsv"
echo "fetch_atomic_data: default atomic data in $root"
