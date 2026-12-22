# Iterative and direct solve of the non-nested vacuum problem

`nn1_hx_ladder` solves the vacuum field of a helical coil in an annulus once
with a sparse Cholesky factorisation and once with conjugate gradients
preconditioned by the auxiliary-space method of Hiptmair and Xu. The input is
synthetic and built in the program
([solver](../../docs/equilibrium-nonnested.md#linear-solvers-and-derivatives)).

```sh
cmake --build --preset cpu --target nn1_hx_ladder
build/nn1_hx_ladder ORDER NR [GEO]
```

`ORDER` is the element degree, `NR` the number of radial cells, `GEO` the
geometry order (default 2). One CSV line per toroidal mode:

```text
order,nr,n,threads,unknowns,direct_s,iterative_s,iterations,refinements,
field_difference,direct_residual,iterative_residual,direct_linear_s,iterative_linear_s
```

`build/nn1_hx_ladder 2 4` gives field differences up to 9e-10 with 30 to 68
iterations. The direct solve is faster at this size of 1344 unknowns.
