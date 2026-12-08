# Spline-Fourier benchmark

Accuracy against cost of the spline-Fourier map
([docs/spline-fourier-map.md](../../docs/spline-fourier-map.md)) on public
fixed-boundary decks with prescribed iota, compared with the triangle-Fourier mode of
`nested_equilibrium`, VMEC++ and GVEC at matched resolution.

| run | discretisation |
|---|---|
| `sf-L1` ... `sf-L4`, `sf-REF` | (elements, degree, m, n) = (8, 3, 6, 6), (12, 3, 8, 7), (16, 4, 10, 8), (24, 4, 12, 10), (32, 5, 14, 12), harmonic lambda |
| `direct-L1` ... `direct-REF` | the same ladder of the direct flux map (`direction = 'direct'`, chart = the start map) |
| `tri-24`, `tri-fine` | 24 boundary nodes, degree 3, map_ntor 6, and 32 nodes, degree 4, map_ntor 8 |
| `vmecpp-101`, `vmecpp-201` | ns 101 (mpol 8, ntor 6), ns 201 (mpol 12, ntor 8) |

GVEC runs the same ladder (L1 ... L4, REF) outside this directory, and
`compare.py --gvec` reads its exports.

## Run root

The run root `$B` holds `decks/<case>/` with `input.<case>` (VMEC) or
`parameter.ini` (GVEC) and an optional `milca.keys` with extra namelist keys
(for example a start axis `raxis_cc(n)`, `zaxis_cs(n)`), `src/` with the MILCA
source and `build/` with `nested_equilibrium` and `milca_import`.

## Commands

```bash
B=RUN_ROOT plan.sh sf-L1 sf-L2 sf-L3 sf-L4 sf-REF tri-24 tri-fine vmecpp-101 vmecpp-201
sbatch --array=0-N%16 -o $B/logs/%A_%a.out --export=ALL,B=$B,PY=PYTHON,GUARD=$B/mem_guard.sh run.sbatch
python compare.py $B --gvec GVECROOT
```
