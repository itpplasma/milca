# Imported strip jets and radial Fourier preconditioning

These modules extend the isolated full-pressure strip. They do not couple it
to the ideal outer response or impose a physical cut boundary.

## Map and field jets

`milca_response_strip_jets` samples the `psi_grid_t` representation. Its
radial coordinate is `u=sqrt(psin)`, the poloidal coordinate is the geometric
angle about the imported magnetic axis, and the first ray crossing defines the
map. Its Jacobian and second derivatives follow by implicit differentiation of
`psi(X(u,theta))=psi_axis+u^2*(psi_edge-psi_axis)`, with root iterations
inactive. The inverse map is `d(u,theta)/d(R,Z)`. The axis chart is singular.
Only regular, star-shaped annuli inside the represented flux domain are
admissible.

The magnetic derivative and pressure Hessian use physical Cartesian components
`(R,phi,Z)` at `phi=0`, including derivatives of the cylindrical basis. The
full pressure spline, including its nonzero edge value, is retained. Second
profile derivatives come from the cardinal spline definition in
`profiles_of_psin`, without differencing or a refit. `gen/gen_response_strip_jets.f90`
emits the map/field jet leaves and their JVP/VJP with respect to the explicit
jet inputs. Input coefficients, axis-location sensitivities and a smooth
import/root-selection derivative are not supplied.

The fluid background current follows the outer `equilibrium_point`
force-balance definition. The independently derived `curl_current` need not
agree with it for an imported spline. `ampere_defect` is their absolute
difference in A/m^2 and `label_defect` the solved level residual. These are
indicators without representation-error or model enclosure, not a
stationary-equilibrium certificate.

## Radial Fourier preconditioner

`milca_response_strip_preconditioner` keeps the six-field strip action and its
prescribed isolated ring rows. Fields and interior equations are rotated into
local normal/tangent components. Nine radial colors recover five-node
first-derivative and composed second-derivative bands. One-sided endpoint rows
reach six radial nodes, so each complex factor has scalar half-bandwidth 41.
No whole-strip Jacobian or full theta-pair matrix is stored.

Three low-mode probes determine the quadratic continuous angular symbol, and
six probes at the represented Fourier edges retain dominant collocation
aliasing. Smaller grids use every mode. Omitted off-diagonal harmonic blocks
and alias tails affect only the inverse approximation, since FGMRES applies the
full operator. Setup needs at most 486 strip actions, independent of poloidal
resolution, plus the quadratic-cost angular collocation action. Band storage
and factor/solve work grow linearly with grid size at fixed bandwidth.
Iteration counts are not mesh independent.

Two-sided row/column equilibration handles mixed SI units and small rate
scales without a diagonal shift. Krylov RHS/state normalization reduces
cancellation, and the original RHS is reconstructed for the physical residual
check. The caller supplies the positive equation scales used for the full
residual. The preconditioner is rebuilt after changes of geometry,
equilibrium, resistivity or gamma.

The inverse approximation has a Hermitian storage transpose. Forward solves
use `A/scale`, adjoint solves `(A/scale)^*`. A physical adjoint also needs the
caller's volume/surface Riesz weights. Drive tangents solve the same linear
equation. Equilibrium/mesh/rate derivatives of the solve follow from
`A dx=db-dA x` without differentiating the preconditioner. Krylov targets half
the requested residual tolerance to allow for reconstruction and the final
physical action. Stagnation at that internal target is accepted only when the
recomputed physical residual meets the requested tolerance. Returned states
are candidates without inverse bound or certificate. Gamma=0 is rejected
instead of regularizing the static nullspace.

## Reference cases

The checks cover analytic polynomial forcing on a curved pressure-balanced
annulus, both signs of n, retained pressure forces, inverse and transposed inverse, generated jet
products and an independent elliptical-map/pressure oracle. The rate ladder
covers eta/mu0 from 0.2 to 2e-7 and eta=0 at fixed gamma, then gamma from
`0.7+0.2i` to `0.007+0.002i` with eta=0. These manufactured limits do not
establish a device ideal-sheet or Glasser limit.

With an external G-EQDSK file (`MILCA_STRIP_EQDSK_TEST`), B/map/pressure jets
and both columns of the implicit map and pressure Hessians are compared with
independent spatial differences. An imported-background inverse oracle sets
`A=xi=0`, `Phi=exp(i*n*phi)` and supplies the toroidal `-grad Phi` drive
independently. This checks sampling and an isolated inverse, not a coupled
response solve.
