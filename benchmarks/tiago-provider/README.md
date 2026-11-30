# Island reconstruction with TIAGO

Reconstruction of the perturbation amplitude of a synthetic helical-coil
annulus from point polarisation angles. MILCA supplies its fixed-wall
nonnested stationary field and implicit derivatives
([nonnested model](../../docs/equilibrium-nonnested-nn2.md)). TIAGO supplies
its motional Stark effect (MSE) polarisation operator and maximum a posteriori
(MAP) optimiser. The adapter copies neither implementation.

## Cases

Geometry, coils and observations are synthetic. Sixteen channels are fitted,
and eight at a different toroidal plane are held out. The only inferred
parameter is the coil perturbation amplitude. Pressure source, current drive
and parallel diffusion are fixed. The angle uncertainty is 1e-4 rad.

| test | model |
|---|---|
| `tiago_island_vacuum` | zero pressure source |
| `tiago_island_pressure` | regularised finite-pressure stationary model |
| `tiago_island_direct` (slow) | observations from the segment Biot–Savart field of the coil with all toroidal harmonics, fitted with the P3, nr = 8, three-mode provider |

## Acceptance checks

- Zero and nonzero perturbations.
- Independently initialised finite differences of the composed field and
  polarisation map, and tangent/adjoint pairing.
- Parameter recovery and held-out prediction. The direct case uses tolerances
  of 1e-2 on the amplitude and 1 sigma on held-out angles, because its
  observations come from a different model than the fit. At the default P2,
  nr = 4, one-mode resolution the coarse field alone has a pitch error far
  above 1 sigma at the held-out points (`island_direct_coil_split`).

The data are noiseless and, except for the direct case, from the same model
family. The checks therefore do not establish posterior coverage or
cross-model topology discrimination. The case is not a machine reconstruction
or a moving-boundary island equilibrium, and the finite-pressure stationary
closure is not automatically ideal MHD or multi-region relaxed MHD. Physical
force-balance defects and numerical refinement are separate acceptance
conditions.

## Commands

Configure with `-DMILCA_TIAGO_SOURCE_DIR=/path/to/tiago`, a TIAGO tree that
provides `cmake/TiagoInferenceCore.cmake`. The adapter links the `fortnum`
target selected by MILCA.

```sh
cmake --build build --target test_tiago_island
ctest --test-dir build -R '^tiago_island_(vacuum|pressure)$' --output-on-failure
```
