#!/bin/sh
# Downloads the manuscripts of Knolker et al. 2021 (OSTI) and Schneider et al. 2012 (Max Planck
# repository). Frassinetti et al. 2021 is open at doi.org/10.1088/1741-4326/abb79e.
set -e
target=${1:?usage: fetch.sh DIRECTORY}
curl -sSfL -o "$target/knolker.pdf" https://www.osti.gov/servlets/purl/1779299
curl -sSfL -o "$target/schneider.pdf" \
  https://pure.mpg.de/rest/items/item_2145888/component/file_2145887/content
