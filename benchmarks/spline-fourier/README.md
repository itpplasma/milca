# Spline-Fourier benchmark

Accuracy against cost of the spline-Fourier map
([docs/spline-fourier-map.md](../../docs/spline-fourier-map.md)) on public
fixed-boundary decks with prescribed iota, against the triangle mode of
`nested_equilibrium`, VMEC++ and GVEC at matched resolution.

| code | runs |
|---|---|
| `sf-L1` ... `sf-L4`, `sf-REF` | (elements, degree, m, n) = (8, 3, 6, 6), (12, 3, 8, 7), (16, 4, 10, 8), (24, 4, 12, 10), (32, 5, 14, 12), harmonic lambda |
| `cemv-L1` ... `cemv-REF` | the same ladder in the CEMV direction (`direction = 'cemv'`, chart = the start map) |
| `tri-24`, `tri-fine` | 24 boundary nodes, degree 3, map_ntor 6; 32 nodes, degree 4, map_ntor 8 |
| `vmecpp-101`, `vmecpp-201` | ns 101 (mpol 8, ntor 6), ns 201 (mpol 12, ntor 8) |

GVEC runs the same ladder (L1 ... L4, REF) outside this directory; `compare.py
--gvec` reads its exports.

Run root `$B`: `decks/<case>/` holds `input.<case>` (VMEC) or `parameter.ini`
(GVEC), and optionally `milca.keys` with extra namelist keys (for example a
start axis `raxis_cc(n)`, `zaxis_cs(n)`). `src/` is the MILCA source and
`build/` its build with `nested_equilibrium` and `milca_import`.

```bash
B=$HOME/runs/sf-bench plan.sh sf-L1 sf-L2 sf-L3 sf-L4 sf-REF tri-24 tri-fine vmecpp-101 vmecpp-201
sbatch --array=0-N%16 -o $B/logs/%A_%a.out --export=ALL,B=$B,PY=PYTHON,GUARD=$B/mem_guard.sh run.sbatch
python compare.py $B --gvec GVECROOT
```

Every task has a 3 h limit and runs under the memory guard of the cluster
skill. Results stay in the run root.
