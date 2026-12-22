# Matrix-free nested map on spectral elements

Experiment with Gauss-Lobatto-Legendre (GLL) elements for the axisymmetric
nested map. The case is Landreman's analytic equilibrium with zero ellipticity
and torsion, built in the program
([formulation and findings](../../docs/ideal-map-gll.md)).

```sh
cmake --preset cpu -DMILCA_BUILD_GLL_SPIKE=ON
cmake --build --preset cpu --target benchmark_ideal_gll test_gll_block_preconditioner
ctest --test-dir build -R ideal_gll_coupled_block_oracle
```

The preconditioners tried do not reduce the iteration count, so the default
solver does not use these elements. No other code is compared.
