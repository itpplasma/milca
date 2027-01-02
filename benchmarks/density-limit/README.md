# Density limit of a plasma of the size of W7-X

Results and equations: [docs/density-limit.md](../../docs/density-limit.md).

`scan.py` changes one input of [the deck](../../examples/density-limit/w7x-size.nml) at a time and runs `density_limit`. Its head gives the command, `scan.csv` is its output.

| Column | Meaning |
|---|---|
| `limit_m-3`, `numerical_error` | largest density with a hot steady state, average over rho, relative error by half of the cells |
| `first_jump_m-3` | lower density at which the plasma jumps to a colder edge, if it does |
| `no_heat_to_edge_m-3` | density from which no heat crosses the edge, if that happens before the limit |
| `te0_eV`, `te0_after_eV` | T_e on the axis at the limit and in the steady state 1 % above it, 0 if none was found |
| `radiated_part` | radiation over heating at the limit |
| `exponent_*` | derivatives of the logarithm of the limit |
