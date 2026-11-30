# Frozen fitted profiles in the non-nested lane

`milca_nonnested_profile` implements the seed, fit, freeze and solve sequence of
[the island design](island-equilibrium.md#b-prescribed-profiles-frozen-fitted-sources-then-projection).
It supplies data to the NN2 A+D equations and adds neither a profile penalty nor
a projected equilibrium solve. Continuous error bounds and geometry derivatives
are not available.

The caller implements `nn_profile_t%evaluate` with owned reference-label and
profile data. It returns pressure, its physical gradient, the parallel-current
target lambda = J.B/|B|^2 and the seed potential gradient. Points have order
(R,Z,phi), and vectors have physical cylindrical order (R,phi,Z). The caller
records label, units, normalisations, seed, boundary traces, transport
coefficients and current constraint in the case provenance. The label is
reference data and need not label surfaces of the final field.

`nn_fit_source` copies seed and profile into a private `nn_fitted_source_t`.
Caller implementations own their data, including data behind pointer
components, and support concurrent read-only sampling, so later edits cannot
change the frozen fit. Null fields, failed sampling, nonfinite targets and
invalid coefficients return failure instead of a field-magnitude floor.

On the fixed seed the fit defines

    q_seed = K(B_seed) grad p_target,
    S = -div q_seed,
    d_seed = lambda_target
             - g_par (B_seed,phi V_seed/(2 pi R)
                      - B_seed.grad Phi_seed)/|B_seed|^2.

The pressure source enters weakly as `<grad v,q_seed>`, which needs no second
derivatives of the profile and keeps the toroidal metric in the weak load.
Dirichlet pressure data are the caller's fixed boundary entries. There is no
Neumann heat-flux interpretation. The signed drive adds `d_seed B` to the NN2
current. The live B, pressure, potential and loop voltage solve the original
coupled equations with this declared parallel drive, so the fit neither replaces
the pressure-driven current nor waives current continuity.

```fortran
problem%closure%pressure = 'B_frozen_fit'
allocate (problem%fitted)
call nn_fit_source(seed, target, problem%chi_par, problem%chi_perp, &
    problem%g_par, problem%g_perp, voltage_seed, problem%fitted, status)
! Check status, supply the fixed trace entries of x and problem%current.
call nc_solve(field, problem, x, report, status)
```

Scalar source hooks and conductivity-shape hooks are rejected when a fit is
present. Base conductivities are uniform and positive, and the signed current
drive is fitted instead of a possibly negative conductivity. The frozen
functions are evaluated on the copied seed during assembly, never on the live
state. Changing live transport coefficients is a different model at the same
frozen source. Equation-level state derivatives hold the fit fixed. Generated
primal/JVP/VJP leaves define the drive fit, current correction and point
diagnostics.

`nn_state_profile_t%init` adapts a uniform-conductivity A+D solution, including
potential and voltage. It applies FortFEM's Fourier gradient operator once and
samples the resulting V1 fields, which keeps all Fourier derivatives and
orientation signs. It does not infer current from a curl of an H(div) field.

`fit%defects` reports weighted RMS pressure/target and lambda/target mismatches,
the seed current-law fit error and the parallel-pressure gradient. The caller
supplies solved gradients, positive weights, voltage and the conductivities of
the frozen fit. An exact local fit can still violate force balance or charge
conservation, so the Ampere and continuity rows of `nc_residual` on the seed are
inspected separately. A small fit defect is not an equilibrium test.

## Case declaration and report

`pressure_closure='B_frozen_fit'` requires a ready `problem%fitted`. The case
reader is transactional. Missing or uninitialised fits stay delegated,
conflicting scalar source or conductivity-shape hooks are rejected, and
`B_projection` is a diagnostic delegation, not a solve. Readiness does not prove
valid sampling, and point-data failures propagate.

The frozen parallel drive enters the residual and the JVP/VJP actions with the
fit held fixed. Net toroidal current uses the phi-mean meridian measure, and
boundary charge uses the full-torus factor 2 pi.

For the weak fitted pressure source the raw pressure reaction is the
live-minus-seed flux reaction. The report gives `weak_heat_reaction` and its
compatibility defect `weak_heat_balance`, which are not physical heat. Physical
`heating`, `outward_heat` and `heat_balance` are NaN with an unavailable
`heat_status`, because no seed normal-flux trace is supplied. Scalar-source A+D
keeps its physical balance semantics.

The regressions cover manufactured pressure convergence, nested-limit pressure
and field convergence, A+D state reproduction, curved-cell sampling at P2/P3,
readiness, transactional rejection, the weak heat reaction, signed toroidal
current, residual finite differences and assembled/JVP/VJP consistency at
nonstationary states.

For a harmonic field at zero pressure the D3 normalization is

    sigma = mean(|B-B0|^2)/mu0 + mean(|p|) = 0.

The absolute finite-test-space load stays available, while `force%normalized` is
NaN with an unavailable `force_status`. The D3 evaluator returns
`NN_RESIDUAL_ZERO_SCALE`, and the island report accepts only this condition and
propagates other errors. There is no substitute scale and no denominator floor.
