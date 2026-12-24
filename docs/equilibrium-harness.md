# Equilibrium verification harness

`milca_equilibrium_harness` owns the case registry, seed descriptions,
resolution validation and report contract. `run_equilibrium_case` invokes a lane
driver and returns `equilibrium_state_t` and `equilibrium_run_report_t`. The
driver is a procedure argument. Its native context keeps the mesh and the
free-boundary system needed to reproduce the result. The drivers export
through `gs_equilibrium`. The psi export uses the solved
boundary, plasma-cell mask and resolved profile law. Missing field or chart
exports and inconsistent lane provenance fail the run.

| Lane | Registry cases | Independent oracle |
|---|---|---|
| psi | `limiter-jump`, `limiter-smooth` | manufactured compact flux bump plus exact coil flux |
| psi | `targets-jump`, `targets-smooth` | the same oracle with target-mean LCFS |
| psi | `xpoint-jump`, `separatrix-smooth` | manufactured two-bump FB-cut/separatrix |

The `gs_free_boundary_t3_manufactured_newton` ladder runs through this interface
with its own Newton settings and analytic refinement gates.

## Offset seeds

An offset seed must be corrected relative to the independent exact flux, since
stationarity alone cannot pass the return gates.
`equilibrium_d8_psi_offset_{reference,rp,rm,zp,zm,el}` runs the P2 limiter
ladder at 24, 48 and 96 boundary nodes. The starts displace the manufactured
plasma bump by +/-15 mm in R or Z, or elongate it by 2%, with forcing, limiter,
coils and profile law fixed. The finest result must have a relative maximum
nodal error below 3% and remove at least 90% of the nonzero seed error, and the
convergence-order gate also applies.

The T3 start keeps its larger displacement, amplitude change and quadratic-Newton-phase gate. A near-solution offset need
not pass through that quadratic phase.

## Report norms

Each report records case, lane, start, resolution, convergence status,
iterations, independent oracle error, seed error and an a posteriori residual.
The manufactured psi residual is the
discrete forced-equation residual divided by the manufactured load norm. The manufactured body load is not unforced ideal
MHD, so its residual is not D3 force balance.

All results are candidate states without state or derivative error bounds.
Sampled oracle errors and algebraic residuals are not certificates. The harness
rejects missing, negative or nonfinite evidence even when the driver reports
success. The registry contract test checks rejected combinations, the returned
native state, NaN or missing evidence and the absence of automatic certificate
promotion.
