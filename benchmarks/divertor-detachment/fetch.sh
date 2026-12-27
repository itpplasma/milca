#!/bin/sh
# Downloads Henderson et al., Nucl. Mater. Energy 28 (2021) 101000, CC BY-NC-ND, from OSTI.
set -e
target=${1:?usage: fetch.sh FILE.pdf}
curl -sSfL -o "$target" https://www.osti.gov/servlets/purl/1844870
