# Nested-equilibrium comparison

Cross-code comparison of nested 3D equilibria of MILCA with VMEC++, DESC and
GVEC on exact equilibria and on the Landreman–Paul QA stellarator.

## Inputs

- Exact equilibria: the fields, surfaces, flux and pressure of the integer and
  sheared Landreman families and their Issan variants are in
  `gen/gen_nested_oracles.f90`. `nested_oracle_export` writes matched
  integer-family inputs for VMEC++, DESC and GVEC from
  `examples/nested-oracles/{landreman,issan}-integer.nml` (eps = 0.5,
  delta = 1/64, tau = 0 for Landreman, 0.4 for Issan). Sheared-family exports
  are geometry only.
- `input.landreman-paul-qa`: the fixed-boundary, zero-pressure, zero-current
  Landreman–Paul QA input from
  [stellarator_multiobjective](https://github.com/mishapadidar/stellarator_multiobjective/blob/be13ff521f59f3f6430d2900f1a5ee399ad36946/vmec_input_files/input.LandremanPaul2021_QA).
  Its boundary coefficients are those of
  [`input.LandremanPaul2021_QA` of SIMSOPT](https://github.com/hiddenSymmetries/simsopt/blob/424bc3756dbf443916a7f41ea417cc3ea0431430/tests/test_files/input.LandremanPaul2021_QA).
  It has no exact solution. Its reference is the unmodified input schedule
  (final ns = 201, MPOL = 16, NTOR = 12, FTOL = 2e-17). The adapter replaces
  the tight iteration tolerances of the input for the ladder runs.
- `boundary-inputs.tsv`: the Fourier-input ladder of the exported boundaries.
  Each listed point passes the 1 % boundary-radius gate.

## Comparison quantities

Samples lie on three normalised toroidal-flux surfaces, excluding axis and
edge. Vector components are Cartesian. The verifier compares B and pressure at
the physical positions of the candidate, the exact flux label and the strong
force defect. These are equal-weight sample diagnostics, not volume norms,
surface distances, a D3 dual norm or error bounds.

- 1 % sampled-fields gate (integer families, exact Cartesian oracle): B RMS,
  pressure RMS and maximum normalised flux-label error each ≤ 0.01, with a
  successful solve.
- QA gate (against the QA reference at identical physical points, SIMSOPT
  splines, checked inverse coordinates): B and flux-label differences < 1 %,
  iota-profile difference < 1 % of the reference maximum, zero absolute
  pressure defect. The QA pressure defect is absolute in mu0 p (T²), the QA
  strong force absolute in T²/m. The integer strong force is the relative
  sampled norm and omits interelement face currents.
- C, the number of spatial coefficients: R/Z/lambda in VMEC++
  (`ns * mnmax * 3`, doubled when nonsymmetric) and DESC (actual basis sizes),
  X1/X2/lambda in GVEC (radial degree-5 B-spline basis times the Fourier mode
  count per field), three map-coordinate fields in MILCA. C precedes axis,
  boundary and gauge constraints. MILCA also reports its free reduced
  unknowns. MILCA uses meridional triangular Pk elements (P2 and P3 in
  `ideal_seed_disk_mesh`) and `2*N+1` toroidal modes, so its poloidal
  resolution is the mesh. `pK-nN-bB` denotes degree K, N toroidal harmonics
  and B boundary nodes, with poloidal boundary modes through 8.
- VMEC `FTOL` is a squared force stopping criterion (`FTOL=1e-8` is 1e-4 in
  that norm), not an error bound on B. DESC and GVEC use 1e-6 stopping
  tolerances. On QA, tightening FTOL from 1e-8 to 1e-12 at fixed resolution
  removes most of the flux-label discrepancy.
- The relative free Newton gradient of MILCA is an algebraic stopping test. It
  neither replaces the D3 residual nor bounds field or pressure errors. The
  fixed iota and total toroidal flux are constraints, not independent D7
  readback integrals or field-line traces.

The adapter records the resolved input, actual basis sizes, native-call and
workflow times, peak RSS, threads, external version and convergence status.
Optimizer termination is recorded apart from physical accuracy.

## Commands

```sh
cmake --build build --target benchmark_nested_reference
python benchmarks/nested/run_reference.py vmecpp INPUT 8 OUT
build/benchmark_nested_reference OUT/samples.txt 0.5 0.4 0.015625
bash benchmarks/nested/run_inputs.sh BUILD OUT     # boundary-input ladder
python benchmarks/nested/plot_inputs.py OUT
```

The comparator arguments are eps, tau and delta. The adapter also accepts
`desc` and `gvec`, calls the external codes and their readers, and implements
none of the physics. VMEC uses the radial splines of SIMSOPT.

- `--clockwise` is required for the integer-family inputs, also with VMEC. It
  records iota in the input convention after the internal theta flip of VMEC.
  For GVEC it reverses theta and zeta, which keeps the Jacobian positive.
  Omit it for QA, and never apply the integer-family comparator to QA.
- The DESC adapter maps the all-zero axis of VMEC to the automatic axis of
  DESC. Taken literally it puts the initial axis at R = 0.
- The adapter writes its saved VMEC input through the `resize` API, so axis
  and boundary arrays have consistent dimensions.
- The integer Landreman export contains zero RBS/ZBC arrays, which GVEC takes
  as a nonsymmetric basis. C counts the expanded basis.
- GVEC cold starts at higher resolution can fail its positive-Jacobian gate.
  Such a failure is kept as a failure, not as an equilibrium error.
- Iota profiles are reported in the input orientation. DESC reverses theta for
  a positive Jacobian, and GVEC uses the chart phi = -zeta.

## Limits of the exact references

The exact references are stationary points, not necessarily energy minima.

**Integer family.** Landreman (tau = 0, eps = 0.5, delta = 1/64) has
iota = 2 = nfp on every surface, so every helical displacement with m = n per
field period has k·B = 0 everywhere. With the map Newton solver the label
defect is a pure (1,1) helical displacement that grows with the boundary mesh
from b = 16 on, independent of the Newton tolerance. Scaling the pressure by 0
or 3 weakens or strengthens the growth. The axisymmetric limit eps = 0 with
the same iota and pressure converges in the label, but at b = 16 its discrete
Hessian has a negative, doubly degenerate eigenvalue with a pure (1,1)
eigenvector (confirmed by second differences of the energy). With eps = 0.01,
0.1 or 0.25 the solution carries the same (1,1) label displacement,
independent of the size of the 3D shaping, and from b = 20 on the solved
energy lies below the exact energy. The reference is
an unstable, internal-kink-like stationary point. An energy minimiser that
accepts only energy-decreasing steps (`ideal_map_solve`) converges to the
saturated helical state instead. VMEC++ shows the same (1,1) mode. The family
checks B and coarse discretisations, but its pressure and label metric is not
a convergence oracle beyond b = 12. The instability of the continuum
equilibrium is inferred from these discrete results, not proven.

**Sheared family.** Landreman tau = 0, eps = 1.2, delta = 0.14 (iota from
2.7996 at the axis to 2.8104 at the edge) reaches the map seed through
`milca_nested_seed_input`.

1. The frozen form of the seed has a uniform toroidal-flux density in the
   reference angle, and the position gauge fixes the wall nodes in both
   directions (`ideal_map_position_gauge` in `ideal_map.f90`,
   `ideal_seed_3d.f90` also pins the wall omega). The wall angle is then a
   constraint, and the exact state is admissible only when the boundary is
   given in the straight-field-line angle with geometric phi. The exported
   integer-family angle is that angle, the sheared chart angle is not, and the
   axisymmetric control eps = 0 then stalls with an (m,n) = (1,0) label
   defect. The opt-in boundary field-line angle of the frozen field
   (`ideal_seed_3d_init(..., angle_mpol=M, angle_ntor=N)`,
   [seed contract](../../docs/ideal-seed-3d.md)) keeps the wall pinned and
   relabels the frozen field along its surfaces, which makes the chart-angle
   boundary admissible. On the axisymmetric control (N = 0, M = b/2) it
   converges without an energy below the exact one (`ideal_map_field_angle`).
   With N > 0 it also opens the 3D saddles below, so it is off by default.
2. With the straight-field-line wall, eps = 1.2 and N = 6, the state near the
   exact one is a saddle. The Jacobi-scaled Hessian has negative doubly
   degenerate pairs whose eigenvectors are dominated by (2,3) label
   displacements per field period, and the energy decreases along both signs
   of each. Cold starts converge to a helical state with energy below the
   exact energy. delta = 0.07 and eps = 0.6 behave alike. The continuum
   equilibrium is Mercier-unstable: the finite-radius Mercier criterion is
   negative and d²V/dψ² > 0 (a magnetic hill) on every surface from
   rho = 0.1 to 0.95. The flux-coordinate spectrum has unstable modes in both
   families, the (2,3)-per-period saddle in the periodic family and an
   antiperiodic m = 1, n = 3 mode that the map lane, carrying only n in nfp Z,
   cannot represent
   ([stability.md](../../docs/stability-benchmarks.md#landremans-sheared-exact-equilibrium)).
   An energy minimiser need not recover such an unstable stationary point,
   while a force-residual root finder may. The sheared case is therefore not a
   convergence oracle for an energy minimiser beyond b = 12, and failure of
   the minimiser there is not by itself a defect.

B error alone cannot select a matched point, because P3 can lower the B error
while raising the pressure and label error at the same mesh and angular
resolution.
