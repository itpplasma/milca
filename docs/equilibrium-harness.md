# Equilibrium verification harness

`milca_equilibrium_harness` owns the case registry, seed descriptions,
resolution validation and report contract. `run_equilibrium_case` invokes a lane
driver and returns `equilibrium_state_t` and `equilibrium_run_report_t`. The
driver is a procedure argument, so the equilibrium layer does not depend on the
MHD map implementation. Its native context keeps the mesh, map or frozen labels
or free-boundary system needed to reproduce the result. The drivers export
through `map_equilibrium` and `gs_equilibrium`. The psi export uses the solved
boundary, plasma-cell mask and resolved profile law. Missing field or chart
exports and inconsistent lane provenance fail the run.

| Lane | Registry cases | Independent oracle |
|---|---|---|
| map | `solovev`, `shaped` | exact flux and a separate 2D GS solve |
| map | `landreman_3d_nested`, `issan_3d_nonsymmetric` | exact nested B/p, matched integer-family boundary, flux and profiles |
| map | `seed`, `seedshaped` | exact flux from a displaced nested-axis seed, and 2D GS |
| psi | `limiter-jump`, `limiter-smooth` | manufactured compact flux bump plus exact coil flux |
| psi | `targets-jump`, `targets-smooth` | the same oracle with target-mean LCFS |
| psi | `xpoint-jump`, `separatrix-smooth` | manufactured two-bump FB-cut/separatrix |

The `ideal_map_n0_*` and `gs_free_boundary_t3_manufactured_newton` ladders run
through this interface with their own Newton settings and analytic refinement
gates. Grid sequencing uses the seed gradient of the current mesh as stopping
scale.

## Map Newton step

Map Newton steps use the symmetric Hessian with an assembly-roundoff check. The
masked matrix is cached per pattern, so a trial only rewrites the diagonal.
Fixed coefficients are identity rows whose zero couplings are excluded from the
factor graph. The damped Hessian uses FortSparse's supernodal pivoted LU, as do
the free-boundary KKT systems. A nonpositive Cholesky pivot does not reject the
Newton trial, because raising the damping before the energy line search changes
the nonlinear path and can change the attained oracle error at the requested
gradient tolerance. The map driver uses no inertia information. `verify_factor`
checks every factorisation and the cached input. The factor follows the caller's
OpenMP budget (`factor_threads = 0`), and a positive `factor_threads` caps it.

`ideal_map_prolong_correction` seeds a resolution ladder. It adds the correction
of a solved coarse map (lower degree, coarser mesh or fewer toroidal modes on the
same reference domain) to a fine seed and keeps the fine wall. The uncorrected
seed gradient is passed as `reference_gradient`, so the fine solve stops at the
same absolute gradient. This holds in the position gauge. In the transversal
gauge the corrected seed can reach another stationary point.

## Offset seeds

An offset seed must be corrected relative to the independent exact flux, since
stationarity alone cannot pass the return gates.
`equilibrium_d8_psi_offset_{reference,rp,rm,zp,zm,el}` runs the P2 limiter
ladder at 24, 48 and 96 boundary nodes. The starts displace the manufactured
plasma bump by +/-15 mm in R or Z, or elongate it by 2%, with forcing, limiter,
coils and profile law fixed. The finest result must have a relative maximum
nodal error below 3% and remove at least 90% of the nonzero seed error, and the
convergence-order gate also applies.

The nested seed uses FortNum's FFT of the supplied boundary and keeps
coefficients down to roundoff. `ideal_seed_boundary_label` checks its label at
exact LCFS points between the Fourier sampling nodes against the `1e-12`
physical-state export precondition. The T3 start keeps its larger displacement,
amplitude change and quadratic-Newton-phase gate. A near-solution offset need
not pass through that quadratic phase.

## Report norms

Each report records case, lane, start, resolution, convergence status,
iterations, independent oracle error, seed error and an a posteriori residual.
The N=0 map residual is the sigma-normalised D3 L2 force measure, where sigma
excludes the curl-free toroidal background. The manufactured psi residual is the
discrete forced-equation residual divided by the manufactured load norm. The
two norms are not comparable. The manufactured body load is not unforced ideal
MHD, so its residual is not D3 force balance.

The boundary/profile 3D driver uses `map_3d_equilibrium` for the physical-field
interface. It checks the returned free gradient normalized by its initial value
and names that coefficient norm explicitly. It is neither a D3 force norm nor a
state-error estimator. See [the 3D initializer](ideal-seed-3d.md) for the
matched integer-family setup.

All results are candidate states without state or derivative error bounds.
Sampled oracle errors and algebraic residuals are not certificates. The harness
rejects missing, negative or nonfinite evidence even when the driver reports
success. The registry contract test checks rejected combinations, the returned
native state, NaN or missing evidence and the absence of automatic certificate
promotion.
