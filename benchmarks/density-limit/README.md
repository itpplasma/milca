# Density limit of a plasma of the size of W7-X

Results and equations: [docs/density-limit.md](../../docs/density-limit.md).

`scan.py` changes one input of [the deck](../../examples/density-limit/w7x-size.nml) at a time and runs `density_limit`. Its head gives the command, `scan.csv` is its output.

| Column | Meaning |
|---|---|
| `limit_m-3`, `numerical_error` | largest density with a hot steady state, average over rho, relative error by half of the cells |
| `first_jump_m-3` | lower density at which the plasma jumps to a colder edge, if it does |
| `no_heat_to_edge_m-3` | density from which no heat crosses the edge, if that happens before the limit |
| `te0_eV` | T_e on the axis at the limit |
| `radiated_part` | radiation over heating at the limit |
| `exponent_*` | derivatives of the logarithm of the limit |

`extract_fuchert.py` reads the collapses of W7-X from the figures of Fuchert et al. 2020, `w7x_collapses.py` runs `density_limit` at their powers. Output of both:
[milca-benchmark-data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/density-limit).
