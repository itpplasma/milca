# General three-dimensional equilibrium with islands

This design specifies the non-nested increments of
[MILCA](https://github.com/itpplasma/milca) that admit islands, separatrices
and stochastic regions without a global flux label or piecewise-constant
pressure. The first target is static isotropic MHD. Flows, anisotropic
pressure, bootstrap current and kinetic closures need separately specified
equations.

[The common core](equilibrium-core.md) owns the physical state D1,
parametrisation D2, Maxwell-stress residual D3, certificate D4, operator chain
D5, boundary D6, evaluator D7 and harness D8. [NN1](equilibrium-nonnested.md)
defines the closed magnetic two-form and the prescribed-trace vacuum solve.
[NN2](equilibrium-nonnested-nn2.md) defines coupled pressure transport,
current continuity and loop voltage. This document adds closure selection,
compatibility, scaling and gates, without a second equilibrium core.

## Design principles

- No VMEC clone. A flux-surface-aligned grid gives cheap anisotropy resolution
  and few DOFs, but assumes nesting, has a coordinate singularity at the
  magnetic axis, breaks down near separatrices and islands and limits radial
  resolution control. The interior is general FEM with a BEM free boundary
  through [FortFEM's 3D exterior DtN](https://github.com/lazy-fortran/fortfem/blob/main/doc/PARAMETRIC_LAPLACE_BEM_3D.md).
- G-axis. Cartesian, cylindrical or another regular polar-free chart through
  the magnetic axis, or axis-regular bases. No singular 1/r or rho^m treatment
  and no special-cased axis DOFs.
- G-speed. On nested cases, time-to-solution at matched accuracy reaches or
  beats the fastest of VMEC++, GVEC and DESC, with non-nested cases in the same
  framework. DOF counts are secondary to measured time.
- Field alignment is an optional accelerator, never a structural assumption.
  The unaligned path stays complete and gated. This also applies to
  [FortFEM's](https://github.com/lazy-fortran/fortfem) discretisation lab.
- High order is the default within general isoparametric FEM: p=4–8 and higher
  isoparametric or spectral elements and/or periodic B-spline (IGA) angular
  bases, with GVEC-like radial splines times high-continuity angular bases.
  Fourier is reserved for exact symmetry directions. NN2's Fourier coupling
  remains the reference implementation. Nested Newton uses the exact generated
  energy Hessian, including a matrix-free Hessian action.
- Default closure A+D (anisotropic pressure transport with declared sources and
  heat boundary data, plus Ohm's law with V or I_phi) is the relaxed
  equilibrium as it is. An ideal statement requires a measured limit sequence.
- Closure B ("tell it the profile") first fits S and conductivity/current
  drive on the reference label to reproduce p_target and λ_target on the seed,
  freezes them and solves A+D. This keeps a smooth differentiable branch. Π_B
  is a diagnostic first (G1b). Topology detection inside Newton is non-smooth,
  so a projected solve is later and optional (I5c). C is regional and opt-in,
  and single-volume SPEC (G3) verifies only C.
- I7 uses full non-axisymmetric 3D BEM from the start, coupling the interior
  through FortFEM's exterior Dirichlet-to-Neumann (DtN) API. A prescribed coil
  trace on a large Ω remains an independent verification oracle.
- I3/I4 follow I1: matrix-free generated JVPs, mode-block preconditioning and
  FFT tiles gate all machine work. P2/P3 remain the verified reference path,
  with P3 the minimum for the high-anisotropy gates.
- IH1 → IH3: high-order nested efficiency first, then estimator-driven
  hp-adaptive non-nested solves, with high p in smooth regions and local
  h-refinement near islands, separatrices and current sheets, keeping DOFs
  outside those regions close to the nested case. IH2 adds optional
  field-aligned or curve-following local charts built from a VMEC++ or MILCA
  nested solution, without imposing nested topology. High order must show
  control of parallel-to-perpendicular pollution up to chi_parallel/chi_perp
  of 1e6.

## Literature and model distinctions

The HINT 1989 citation is Harafuji, Hayashi and Sato, not Amano. The
HINT-family algorithm below follows Suzuki et al. 2006, §§2–3. SIESTA uses
nested background coordinates but permits a non-nested magnetic field.
BMW/EXTENDER reconstruction can reveal islands without solving a new
equilibrium for the reconstructed field. In the last column "MILCA" is the
proposed formulation. Avoiding a representation restriction is not an
existence or uniqueness theorem and does not remove the compatibility laws of
static MHD.

| code | formulation | what it imposes | limitation for us | MILCA approach |
|---|---|---|---|---|
| HINT / HINT2 [H89], [H06], [H17] | Alternating pressure and resistive/viscous magnetic relaxation on a real-space mesh | HINT2 averages pressure along a finite field-line length and sets it to zero for sufficiently short connections to the exterior | Profile and edge depend on averaging length and relaxation prescription, which are additional model inputs | Declare transport coefficients, sources, open-line boundary conditions and their limits explicitly, with separate pressure and force residuals |
| SIESTA [S11] | Preconditioned energy relaxation with interlaced resistive steps | VMEC-derived coordinate mesh, fixed conducting outer boundary in the 2011 formulation, adiabatic pressure evolution and enhanced numerical resistivity | A nested seed is useful but cannot define the general computational domain or arbitrary final profiles | Physical-space FEEC mesh independent of field topology, explicit closure targets and Γ_c boundary coupling |
| PIES [P86], [P89], [E05] | Alternates magnetic differential equations for pressure-driven current and Ampere inversion | Prescribed profiles with field-line/near-magnetic-coordinate treatment and compatibility in nonintegrable regions | Small denominators and pressure treatment still require a regularisation decision, and convergence is not guaranteed by iteration | Retain its current-continuity physics with finite anisotropic regularisation or invariant-projected profiles, solved as a coupled residual |
| SPEC / MRxMHD [M06], [M12] | Regional constrained energy extrema | Constant pressure and Beltrami field per relaxed volume, helicity/flux constraints, ideal interfaces and total-pressure jump balance | Global stepped-pressure model and selected barriers are not the requested general pressure closure | Continuous-pressure options are the default, while Taylor regions are explicit local choices with interface checks |
| SPEC islands and singular currents [L15], [L16], [Q21], [T23] | MRxMHD island, shielding and saturation studies | Relaxation volumes and surviving interfaces select which islands/current sheets are admissible | Barrier breakup, finite pressure jumps and current flattening affect existence and saturated widths | Diagnose unresolved barriers and current layers, compare only matched closures and report topology and closure sensitivity |
| Free-boundary SPEC [F20] | Vacuum region inside a fixed computational boundary and iterative virtual casing | Exterior coil consistency plus the same MRxMHD plasma constraints | Free boundary removes a geometric restriction but does not change the pressure model | Reuse D6 shell/exterior coupling with the selected pressure/current closure |
| SPECTRE [SP26] | Revised MRxMHD force representation and trust-region least-squares solve | The same constant-pressure subvolumes, Beltrami equations and ideal interfaces as SPEC | Improved numerical robustness does not make pressure continuous within a relaxed volume | Use its island cases as matched regional/vacuum comparators, without importing a stepped-pressure default |
| BMW [B17] | Volume-current and coil Biot–Savart vector potential, then B = curl A | Input currents from VMEC and their numerical reconstruction | Reconstructed islands are not evidence of self-consistent pressure/current force balance | Reconstruct a candidate/seed and re-solve the selected equations, retaining independent D3 checks |
| EXTENDER / EXTENDER_P [E05], [B17] | Generalised virtual-casing field extension from VMEC or PIES | Input equilibrium and casing/interpolation assumptions | Extension and differentiation errors can change islands or divergence, and the interior model is inherited | Use only as a field adapter or exterior check, with commuting magnetic projection and separate trace error |
| JOREK [J17], M3D-C1 [C09], NIMROD [N04] | Time-dependent resistive or extended MHD can approach saturated states | Initial state, resistivity, viscosity, transport, drive, boundary and possibly nonzero flow | Saturation can be time dependent or flow balanced and is not automatically static force balance | Direct stationary solve with an explicit model, while checking matched dynamic end states through D3 and closure residuals |
| MRX [R25] | Admissible-variation magnetic relaxation with FEEC and energy/helicity structure | Initial magnetic data, boundary conditions and choice of variation metric; pressure arises from incompressible projection | Initial invariants select the state, and arbitrary final pressure/current targets are not native independent inputs | Offer explicit pressure/current data and record their compatibility rather than identifying incompressible multiplier pressure with transport pressure |
| Compatible magneto-friction [A26] | FEEC magnetic relaxation with discrete energy dissipation and helicity conservation | Force-free relaxation, specified boundary conditions and a discrete topological barrier | Preserving helicity alone neither preserves every field-line invariant nor supplies finite-pressure closure | Reuse structural identities as tests and keep pressure/current closure separate from the relaxation metric |
| Fractal-pressure ideal theory [K17] | Removes resonant pressure gradients in intervals around dense rationals | A pressure regularity/Diophantine prescription | Shows why an arbitrary smooth profile cannot simply survive all resonances | State the finite regularisation scale and limit path, rejecting unsupported smooth ideal claims |
| VMEC++ / GVEC / DESC [D23] | Nested-surface equilibrium representations | A global foliation and profile laws on it | Islands and stochastic volumes lie outside that representation | Use only for the nested limit with matched pressure, current/transform, flux and boundary data |

These references describe different physical constraint sets. MRX's
energy-dissipating admissible variations, the helicity-preserving
magneto-friction of He et al. and the fractal-pressure construction of
B. F. Kraus and Hudson are not one algorithm, and the last is unrelated to
M. Kraus's kinetic discretisations. Energy dissipation is structural evidence
but certifies neither pressure compatibility nor convergence to the required
stationary solution.

### References

- **H89:** Harafuji, Hayashi & Sato, JCP 81, 169–192 (1989),
  [10.1016/0021-9991(89)90069-7](https://doi.org/10.1016/0021-9991(89)90069-7).
- **H06:** Suzuki et al., NF 46, L19–L24 (2006),
  [10.1088/0029-5515/46/11/L01](https://doi.org/10.1088/0029-5515/46/11/L01).
  §§2–3: alternating steps, the dl/B average and the connection-length cutoff.
- **H17:** Suzuki, PPCF 59, 054008 (2017),
  [10.1088/1361-6587/aa5adc](https://doi.org/10.1088/1361-6587/aa5adc).
  Tokamak RMP continuation, cited bibliographically only.
- **S11:** Hirshman, Sanchez & Cook, PoP 18, 062504 (2011),
  [10.1063/1.3597155](https://doi.org/10.1063/1.3597155).
  §§II–III, VII, IX: adiabatic pressure, background coordinates, wall conditions and resistive steps.
- **P86:** Reiman & Greenside, CPC 43, 157–167 (1986),
  [10.1016/0010-4655(86)90059-7](https://doi.org/10.1016/0010-4655(86)90059-7).
  §§2–3: magnetic differential equations, field-line treatment and Ampere iteration.
- **P89:** Greenside et al., JCP 81, 102–136 (1989),
  [10.1016/0021-9991(89)90066-1](https://doi.org/10.1016/0021-9991(89)90066-1).
  §2: current/profile iteration and near-magnetic coordinates.
- **M06:** Hole, Hudson & Dewar, JPP 72, 1167–1171 (2006),
  [10.1017/S0022377806005861](https://doi.org/10.1017/S0022377806005861).
  Historical regional-relaxation citation with a corrigendum. The model equations here follow M12.
- **M12:** Hudson et al., PoP 19, 112502 (2012),
  [10.1063/1.4765691](https://doi.org/10.1063/1.4765691).
  §§II–III: ergodic pressure compatibility, Beltrami regions and interface constraints.
- **L15:** Loizu et al., PoP 22, 022501 (2015),
  [10.1063/1.4906888](https://doi.org/10.1063/1.4906888).
  §§II–IV: island/shielding solutions, delta-function shielding versus Pfirsch–Schlüter 1/x currents.
- **L16:** Loizu, Hudson & Nührenberg, PoP 23, 112505 (2016),
  [10.1063/1.4967709](https://doi.org/10.1063/1.4967709).
  §§II–IV: vacuum stellarator/island verification against analytic/Biot–Savart fields and partially relaxed equilibria.
- **Q21:** Qu, Hudson, Dewar, Loizu & Hole, PPCF (2021),
  [10.1088/1361-6587/ac2afc](https://doi.org/10.1088/1361-6587/ac2afc).
  §§3–4: HKT islands/chaos, interface breakup and a maximum admissible pressure jump.
- **F20:** Hudson et al., PPCF 62, 084002 (2020),
  [10.1088/1361-6587/ab9a61](https://doi.org/10.1088/1361-6587/ab9a61).
  §II: computational boundary between plasma and coils, vacuum and virtual casing.
- **SP26:** Balkovic et al., SPECTRE, PPCF 68, 115021 (2026),
  [10.1088/1361-6587/aebef8](https://doi.org/10.1088/1361-6587/aebef8),
  preprint [10.48550/arXiv.2607.27135](https://doi.org/10.48550/arXiv.2607.27135).
  §§1.2, 2, 3.3–3.5: unchanged MRxMHD equations, revised force, trust region and island examples.
- **E05:** Drevlak, Monticello & Reiman, NF 45, 731–740 (2005),
  [10.1088/0029-5515/45/7/022](https://doi.org/10.1088/0029-5515/45/7/022).
  p. 734: surface currents -n×B/µ0 and surface charges -n·B on the boundary,
  adaptive integration near the target, and inside the total field minus the
  coil field, as in the
  [EXTENDER documentation](https://princetonuniversity.github.io/STELLOPT/EXTENDER.html).
- **B17:** Lore et al., IEEE TPS 46 (2018),
  [10.1109/TPS.2017.2780624](https://doi.org/10.1109/TPS.2017.2780624).
  Magnetic-field modelling section and Figs. 4–5: BMW volume-current A and EXTENDER alternatives.
- **J17:** Orain et al., NF 57, 022013 (2017),
  [10.1088/0029-5515/57/2/022013](https://doi.org/10.1088/0029-5515/57/2/022013).
  Nonlinear RMP response with transport, resistivity and flows, beyond static isotropic force balance.
- **C09:** Breslau, Ferraro & Jardin, PoP 16, 092503 (2009),
  [10.1063/1.3224035](https://doi.org/10.1063/1.3224035).
  §II: time-dependent M3D-C1 equations and representation.
- **N04:** Sovinec et al., JCP 195, 355–386 (2004),
  [10.1016/j.jcp.2003.10.004](https://doi.org/10.1016/j.jcp.2003.10.004).
  §§2–3, pp. 374–375: resistive MHD, Fourier/high-order elements and perpendicular pollution.
- **R25:** Blickhan, Stratton & Kaptanoglu, MRX (2025 preprint),
  [10.48550/arXiv.2510.26986](https://doi.org/10.48550/arXiv.2510.26986).
  §§III–IV, V.3: admissible variations, helicity, Leray pressure and profile selection.
- **A26:** He, Farrell, Hu & Andrews, SISC 48, B165–B183 (2026),
  [10.1137/25M1727540](https://doi.org/10.1137/25M1727540).
  §§2–4: discrete dissipation, helicity, harmonic forms and tangential discontinuities.
- **K17:** B. F. Kraus & Hudson, PoP 24, 092519 (2017),
  [10.1063/1.4986493](https://doi.org/10.1063/1.4986493).
  §§II–III: small divisors and the pressure construction around dense rationals.
- **H22:** Huang et al., PoP 29, 032513 (2022),
  [10.1063/5.0067898](https://doi.org/10.1063/5.0067898).
  §§II–III: HKT current-sheet convergence with a nested GS solver and SPEC.
- **T23:** Loizu & Bonfiglio, JPP 89, 905890507 (2023),
  [10.1017/S0022377823000934](https://doi.org/10.1017/S0022377823000934).
  §§2–4: cylinder, outer-region Delta-prime, SPEC and resistive-MHD saturation.
  Large islands expose the limitation of the flat-current approximation.
- **D23:** Panici et al., DESC Part 1, JPP 89 (2023),
  [10.1017/S0022377823000272](https://doi.org/10.1017/S0022377823000272).
  §§1–2: nested-limit role.

## Continuous problem and admissible state

On a fixed computational domain Ω with cylindrical chart (R,Z,φ), seek
B, p and declared closure variables. Coordinates cover physical space, not
magnetic surfaces. The first domain excludes R=0. Field components are
Cartesian at the D7 interface and cylindrical internally. The static smooth
target is

\[
 \nabla\cdot B=0,\qquad \mu_0 J=\nabla\times B,\qquad
 J\times B=\nabla p,\qquad B\cdot\nabla p=0.
\]

The last equation follows from force balance and is not a profile convention.
In the weak/current-sheet class, the D3 stress and interface traction define
equilibrium. A pointwise J requires regularity or a declared reconstruction,
since H(div) alone does not give curl B in L². A strong current is never
sampled across a tangential discontinuity.

NN1's vector potential A and harmonic cohomology coefficients c_j give

\[
 B=\nabla\times A+\sum_j c_j H_j,\qquad
 A\in H(\operatorname{curl}),\quad B\in H(\operatorname{div}).
\]

The exact complex gives div curl = 0, and each H_j is closed. The NN1 gauge,
boundary trace and harmonic F_vac/R case are retained, and A is not a core
state. Additional holes or cavities need an explicit harmonic basis with
independent flux/circulation normalisations. Harmonic coefficients are
constrained by the coil/flux contract without double-counting coil flux. The
state passes through D1/D2.

Writing J = B×∇p/|B|² + λB, for a compatible pressure and nonzero B,
current continuity requires

\[
 B\cdot\nabla\lambda=-\nabla\cdot(B\times\nabla p/|B|^2).
\]

On a closed line the right-hand side divided by |B| must have zero line
integral. On nested surfaces Fourier inversion has denominators mι−n. A
generic resonant pressure drive produces Pfirsch–Schlüter singular currents,
distinct from the delta-function shielding current of ideal island
suppression [L15]. Rationals are dense when ι has shear, so removing a few
resonances does not give a globally smooth ideal solution [K17].

A continuous p is constant on the closure of each dense field-line orbit. A
connected ergodic volume therefore has constant p, while an island may carry
p(ψ_island) on its internal surfaces. B·∇p=0 alone does **not** force constant
pressure throughout an integrable island. Full island flattening needs an
additional transport, mixing or relaxation assumption. In a smooth ergodic
volume current continuity also makes λ constant, so a local Beltrami field
follows without a global partition.

## Closure menu and compatibility

A case declares one pressure closure, one compatible current closure,
regularisation parameters, boundary data and the target solution class.
Region-wise combinations need interface conditions, not overlapping source
assignments. Masks represent physical regions and stay fixed during a smooth
Newton step. Topology detection may suggest a later mask update but never
changes the problem during differentiation or convergence. Force balance alone
does not select a general static equilibrium.

### Case declaration

Each region selects A/B + D or opt-in C with regional invariants. The full
namelist, with default A+D:

```fortran
&island_case
 domain='large_coil_free_torus', chart='cylindrical_R_Z_phi', nfp=5
 boundary='full_3d_bem_exterior_dtn', coils='synthetic_filaments'
 region(1)='plasma', pressure_closure(1)='A', current_closure(1)='D'
 source='declared_S', conductivity_drive='declared_g', heat_boundary='declared_heat_data'
 ! B_frozen_fit adds reference_label, target profiles and a frozen seed fit
 ! (fit_on_seed, freeze_fit, source='fit_S', conductivity_drive='fit_lambda').
 ! C instead requires a marked Taylor region and its invariants.
 chi_perp_over_parallel=1.e-4, g_perp_over_parallel=1.e-4, I_phi=0.0 ! or V
 limit_path='refine_then_reduce_both_ratios'
 h_levels=1,2,4, p_levels=3,4,5, K_levels=8,16,24
 observables='B,p,D3,width,phase,flattening,target_defect,fit_defect,trace_defect'
/
```

### I1 interface

`nc_problem_t%closure` defaults to A+D, current drive `I_phi`, Dirichlet heat
and potential data and the `regularised` target class. NN2 callers keep their
coefficients, source hooks, boundary seed and current.
`milca_island_case:island_case_read` reads this single-region subset from an
open unit and leaves a rejected problem unchanged:

```fortran
&island_case
 pressure_closure(1)='A', current_closure(1)='D'
 chi_par=1.e4, chi_perp=1., g_par=1., g_perp=1.e-4
 heat_boundary='dirichlet', potential_boundary='dirichlet'
 target_class='regularised', I_phi=0. ! alternatively V=... (full-torus voltage)
/
```

The case adapter supplies exactly one `source` or `source_3d` hook and
Dirichlet values through the seed, with optional floating-conductor nodes.
Positive finite coefficients obey NN2's parallel ≥ perpendicular contract, and
conductivity shapes stay positive at quadrature points. There is no implicit
zero source or magnetic-null floor. Unknown combinations, simultaneous I_phi/V
data, nonfinite coefficients and unsupported boundary or ideal requests fail.
`nc_validate` and `nc_report_t%message` explain rejections.

| status | meaning |
|---|---|
| 10 | invalid input |
| 11 | unsupported |
| 12 | B delegated to I5 |
| 13 | C delegated to I2/I8 |
| 14 | magnetic null |
| 15 | invalid pointwise data |

B/C names are admitted declarations, not A+D fallbacks.

`island_residual_report(field,problem,x,L,p_scale,report,status)` updates the
field from x and reports Euclidean norms of the free Ampere, gauge, pressure
and Ohm/current-continuity rows in NN2's phi-mean measure, the signed drive
defect, net toroidal current, full-torus source/Dirichlet heat-reaction and
boundary charge balances, algebraic divergence, epsilon_parallel and
perpendicular Ohmic-force RMS. L and p_scale are positive and mandatory. D3 is
the common background-subtracted finite-test-space norm with its sigma, volume
and test modes, not a continuous majorant. A small algebraic residual is not
ideal force balance. Physical sampled divergence, Γ_c and continuous
certification are unavailable, and regional interfaces do not apply.
Derivatives use generated leaves on a fixed smooth branch and equation-level
NN2 linear systems, never differentiated iterations or topology detection.

Tests: `island_closure_declaration` (rejection and defaults),
`island_closure_drive` (independent offset-start V/I solves on three P3
meshes, heat and charge balance), `island_closure_report` (components against
independently integrated analytic toroidal-field data, with a separate D3 load
and Riesz solve). These force-incompatible data verify operators, not an
equilibrium.

### A. Pressure transport with sources

NN2's scalar pressure model, p = n0 T at uniform prescribed density:

\[
 -\nabla\cdot(K\nabla p)=S,\qquad
 K=\chi_\parallel bb+\chi_\perp(I-bb),\quad b=B/|B|.
\]

Admissibility requires positive finite coefficients, specified S and
Dirichlet/Robin heat data, or compatible Neumann data plus a pressure mean.
For pure Neumann data the total source equals the outward heat flux. Varying
density or another equation of state is a new closure. A null in |B| returns
unsupported, and |B| is never floored.

At finite anisotropy this elliptic equation is regularised and can have
B·∇p ≠ 0. The NN2 Ampere current ansatz then solves a regularised stationary
model, not exact static ideal MHD. Its smooth force defect contains −b(b·∇p)
and the perpendicular potential-current force, and D3 measures both even when
all NN2 algebraic rows converge. Exact force balance may be imposed as an
additional compatibility condition only if sources and boundary data permit
it. Incompatible data are rejected.

The ideal claim is a measured sequence in chi_perp/chi_parallel and current
regularisation, with S, heat boundary data, total current and path explicit.
h, degree and modes are refined at each ratio before extrapolation. Raising
chi_parallel at fixed chi_perp and lowering chi_perp at fixed chi_parallel
give different source balances. Only the computed path is quoted.

#### A+D forward provider

`milca_island_provider` wraps the NN2 A+D solve for inference consumers such as
[TIAGO](https://github.com/itpplasma/tiago). The parameters are
theta = [sigma, epsilon, drive, chi_par]:

- sigma scales the declared source S = sigma S_0(R,Z),
- epsilon scales a declared boundary-data direction (fixed dofs = base +
  epsilon perturbation, for example a resonant coil trace),
- drive is I_phi or V according to the closure,
- chi_par is the parallel diffusivity at fixed chi_perp, g_par and g_perp.

`island_provider_solve` warm-starts from the last converged state. On Newton
failure it follows a homotopy from the previous theta (chi_par geometric, the
others linear, steps halved on failure). Without a previous state it uses
`nc_continue` from the seed. `island_provider_sample` returns Cartesian
[B_x, B_y, B_z, p] at Cartesian points. `island_provider_jvp` and
`island_provider_vjp` are equation-level: one sparse LU of the reduced Newton
Jacobian (`nc_tangent_factor`) serves the tangent solve and the transposed
adjoint solve. The residual is affine in sigma, I_phi and chi_par, so their
residual derivatives are exact affine increments. epsilon and V enter through
fixed dofs, so their directions are Jacobian columns. Each solve stores
`island_residual_report`. `island_provider_provenance` returns a key=value
record of case, closure, discretisation, theta, Newton/homotopy history and
status.

The map theta → state is smooth wherever the reduced Jacobian is nonsingular,
at any finite chi_par/chi_perp, including across epsilon = 0 where the island
appears, because no topology detection enters the residual.
`island_provider_tangent_p2` checks the JVP against central differences and the
adjoint pairing on the helical-coil annulus. `island_provider_nested_p2` checks
that the epsilon = 0 state equals the axisymmetric NN2 solve, that the mode-0
deviation is O(epsilon²) and the n ≥ 1 response O(epsilon), and that
epsilon_parallel falls as the ratio rises.

Limits: fixed boundary only, one boundary direction, no source-profile,
chi_perp or conductivity parameters, no field gradients, no NetCDF export, one
bound provider per process (the source scale is module state), direct LU only,
and `IP_DERIVATIVE_UNAVAILABLE` at a singular Jacobian.

### B. Prescribed profiles: frozen fitted sources, then projection

The user supplies a reference label s_ref(x), pressure target f(x) =
p_target(s_ref(x)) and current target λ_target(s_ref(x)), with units and
normalisations. s_ref may come from a vacuum/nested seed or a declared
field-line-averaged label and does not assert global surfaces of the final
field. Prescribing ι where it does not exist is rejected. λ = J_parallel/|B|
or integral current moments are used instead.

I5a fits S and conductivity/current drive on s_ref to reproduce p_target and
λ_target on the seed, freezes them, solves A+D and reports seed-fit and
solved-target defects separately, including incompatible fits. There is no
re-fit inside Newton. I5b adds Π_B as a diagnostic gated by G1b. I5c may use
it in an optional solve with topology-change and unavailable-derivative status.

Define V_B = {q in L²(Ω): B·∇q = 0 weakly}, with compatible boundary data and
means, and Π_B f the orthogonal projection onto V_B in a declared positive
weighted L² inner product. With volume weight one this is conditional
averaging over invariant components:

- closed line: invariant-flow average with time measure dl/|B|, not uniform arclength,
- ergodic volume: volume average,
- surviving irrational torus: average in its invariant surface measure.

The projection diagnostic records either p = Π_B[p_target(s_ref)] or
p = p_target(Π_B s_ref), which differ for nonlinear targets. The default is the
first, because it preserves the component mean of the supplied pressure. On
surfaces where s_ref is already constant the profile is enforced exactly.
Elsewhere "enforced on surfaces" means the specified invariant average, and
its mismatch from the pointwise reference is reported. A finite trace-time
average approximates Π_B and does not prove that a chaotic orbit has explored
its invariant component.

Flat pressure over a whole island chain needs its internal invariant-surface
sets merged into a declared mixing component with one weighted mean.
Otherwise pressure may vary between internal island surfaces. Chaotic
components flatten only within the stated projection/trace tolerance. Open
field lines inherit compatible heat/pressure boundary data.

A penalised projection, with κ>0,

\[
 -\nabla\cdot(K\nabla p)+\kappa p=\kappa f,
\]

with chi_parallel large and chi_perp positive, has a limiting constrained
minimiser that includes perpendicular smoothing and is generally **not**
Π_B f. The unsmoothed projection needs a separately resolved chi_perp→0 limit
and boundary compatibility.

A pressure projection does not solve the resonant-current problem. A
particular λ_PS comes from current continuity. Its component mean is
undetermined, so only the invariant homogeneous part λ0 in λ=λ_PS+λ0 may be
matched to Π_B λ_target. If the magnetic differential equation is
incompatible, declared finite current regularisation (D) or a weak current
sheet is used, and λ_PS is never overwritten by a target profile.
Dense-rational singularities can break a smooth ideal limit even when the
projected pressure is well defined.

### C. Optional Taylor/Beltrami regions

Inside a user-marked region T, curl B = μ_T B and p = p_T constant. A regional
helicity and fluxes select μ_T, or μ_T and an amplitude/flux are supplied when
the boundary-value problem is solvable. Gauge-invariant relative helicity is
required when normal flux crosses a reference boundary. A closed relaxed
region normally has B·n=0 and fixed helicity/flux data. A geometric mask cut
through field lines is not such a region.

Across a magnetic interface, normal B is continuous and the weak Maxwell
traction holds, including [[p+|B|²/(2μ0)]]=0 when B·n=0. Tangential jumps
carry declared sheet currents. For nonzero B·n the full traction and
compatible pressure/current traces apply instead of the magnetic-surface jump
formula. Outside T the pressure closures are A or B. C selected globally gives
a Taylor model, and single-volume SPEC comparisons verify only that restricted
problem.

### D. Current closure and drive

NN2 defines anisotropic Ohm/current continuity with electric potential Φ, loop
voltage V and finite perpendicular conductivity regularisation, reused with its
generated derivatives. The inductive field is V∇φ/(2π) for a full-torus loop
voltage, with Φ single valued. Either V or the net toroidal plasma current
I_phi is prescribed and the other solved. I_phi is the meridian integral of
J_phi averaged over toroidal angle. Both are prescribed only with a
compatibility test for the redundant datum.

Potential gauge, electrical boundary conditions, conductivity profiles and
heat balance are specified separately. Finite perpendicular conductivity
regularises closed-line current solvability but adds a perpendicular force
defect that must decrease along an ideal-limit sequence. A net current is one
global constraint, not a parallel-current profile. Profile constraints from B
use the homogeneous-current freedom and are rejected if they conflict with the
Ohm law or regional helicity. Bootstrap current is a later explicitly coupled
provider with its own residual and uncertainty.

## Free boundary and external drive

I7 uses D6 Γ_c FEM–BEM coupling with full non-axisymmetric 3D BEM through
FortFEM's exterior DtN API. The fixed boundary Γ_c of Ω lies in vacuum, inside
every external coil and outside plasma/current support, with no axisymmetry
requirement. Ω contains a plasma region and a vacuum collar with p=0 and J=0.
No nested plasma boundary is required, but the plasma extent needs an explicit
support/edge law in the closure, matched to the vacuum region. For B, open-line
pressure may be tied to zero exterior pressure. For A, the heat-loss boundary
and support problem are specified, with a sharp edge solved through its weak
traction conditions when chosen. A source-free collar is not automatically
vacuum at finite perpendicular transport. Vanishing pressure and current there
are verified, or the exterior-model defect is reported and the domain
enlarged. The collar is never zeroed after solving.

Coils supply B_coil through Biot–Savart, first through `coils_3d` polylines and
D6's axisymmetric coils. Filaments stay outside Ω or inside excluded cavities
with specified topology. Finite-build coils integrate a declared current
density over their cross-section, with polygon, quadrature and source-geometry
errors reported separately. No coil lies in a cell declared current-free.

The exterior response is separated from the imposed coil field, normal and
tangential matching is enforced through Γ_c, and noncontractible fluxes are
carried explicitly through M4's D6 contract.

[FortFEM's parametric 3D Laplace BEM](https://github.com/lazy-fortran/fortfem/blob/main/doc/PARAMETRIC_LAPLACE_BEM_3D.md)
provides P1 potential/P0 flux and curved P2 potential/P1 flux traces on
geometry curved to any order, and a cached exterior DtN API. Its refined-solve
flux error estimate applies to P0 fluxes, is conditional on saturation and
quadrature convergence, is not a certificate and does not apply to P1 fluxes. Rotational block-circulant P2
assembly reduces repeated-sector work. Generic coincident-pair quadrature and
high-order trace gaps belong in FortFEM, and a compressed operator
(H-matrix/FMM/ACA) is added there only if measured dense cost at machine
surface sizes requires it.

A prescribed coil normal trace on a large coil-free Ω is an optional
verification oracle, exact for vacuum with the harmonic/flux data retained. At
finite beta its plasma-response trace defect is estimated against the coupled
DtN solve and by Ω enlargement.

Virtual casing is an independent exterior oracle and optional adapter for a
smooth enclosing source surface, not the primary nonlinear coupling, since
Γ_c already supplies the D6 residual, coil traces and derivatives. It needs
consistent surface fields, near-singular quadrature, orientation and
circulation treatment [F20], [E05]. Agreement with a casing field does not
verify interior force balance.

Field-period symmetry uses φ in [0,2π/nfp) and modes n=k nfp. Full torus uses
nfp=1 with sine and cosine components. nfp is the symmetry of **all** coils,
masks, sources and targets, so an n=1 LHD RMP needs nfp=1 although the main
helix has ten toroidal periods. Voltage is a full-torus voltage, and
period-integrated energies and currents are converted with declared factors.

## Discretisation and scalable nonlinear solve

NN2 stores dense local derivative blocks scaling as O(E d² M²), with E the
meridian element count, M=2K+1 the real Fourier-block count and d the local
coupled row count per block. The `element` routine of `nonnested_coupled.f90`
builds coupled magnetic, pressure and potential blocks, with gauge and
multiplier in the global system. Later compression does not remove the peak
local quadratic storage, so this is unsuitable for machine-scale Fourier
resolution.

Matrix-free Newton–Krylov (JFNK) uses **analytic generated JVP actions**, not
finite-difference Jacobians: gather, discrete curl, Fourier synthesis,
quadrature-point JVP leaves, transform/test and scatter. Primal/JVP/VJP leaves
come from the same FortSym definitions. Gauge and harmonic constraints, current
rows, boundary response and closure derivatives enter the same action. The
small assembled NN2 solve stays as an independent discrete comparator.

The linear solver is flexible GMRES with bounded restart and a
block-triangular physics preconditioner: mode-wise curl-curl/gauge solves,
anisotropic scalar solves for p and Φ, and a bordered Schur solve for
V/current constraints. Only these sparse meridian blocks are assembled, in
FortSparse, starting from φ-averaged coefficients including the full
axisymmetric field. D5's axisymmetric force operator may augment the magnetic
block where constraints match. Strong mode coupling needs adjacent-mode blocks
or a coarse correction without dense M² storage.

FFT synthesis/testing on tiled quadrature data gives O(M log M) toroidal work.
The coefficients 1/|B| and b b have unbounded harmonic content, so 3/2
padding is only a starting rule. Toroidal quadrature is raised at fixed K until
residuals and observables stabilise. Partial assembly stores fixed
geometry/basis data and bounded tile scratch.

At fixed degree and Krylov-vector count, coefficient storage is O(D M), with D
the assembled spatial unknown count per real block. Operator work is
O(E Q [d M + M log M]) for Q quadrature points per element. A Krylov solve
costs its number of JVP and preconditioner actions plus reductions.
Preconditioner factor fill can dominate memory.

### High-order efficiency gates (IH1–IH3)

IH1 is governed by G-axis and G-speed. Its secondary nested DOF target is at
most 2× VMEC++'s independent real solution DOFs at G6 accuracy and matched
model/input data. [The nested benchmark](../benchmarks/nested/README.md) (N1)
reports DOFs and counting conventions, accuracy, setup/solve wall time,
hardware, threads and peak RSS for VMEC++, GVEC, DESC and MILCA, with
constraint/auxiliary unknowns separate. N1 is the G-speed scoreboard: total
time-to-solution including setup ≤ the fastest of VMEC++, GVEC and DESC at
matched accuracy on the same hardware and thread count. Missing the 2× DOF
target calls for basis/order refinement but does not override G-speed.

Prerequisites: high-order/IGA compatible bases and p-multigrid or
low-order-refined preconditioning in [FortFEM](https://github.com/lazy-fortran/fortfem),
and sum-factorisation kernels generated through
[FortSym](https://github.com/lazy-fortran/fortsym). I3/I4 consume these.
Target O(p^4) work per 3D tensor-product element at quadrature order O(p),
measured per element at p=2,3,4,6,8 and higher. High-order results agree with
the converged P2/P3 reference within combined estimated errors, with all
G0–G8 gates retained.

IH3 freezes each variant's DOFs across chi_parallel/chi_perp=1e2,…,1e6 and
compares low and high order at matched total DOFs against an independent
refined oracle at each ratio, with fixed sources/boundary data and declared
pressure/flux scales with absolute floors. It requires flattening error
|G−G_oracle| ≤0.01 and perpendicular heat-flux error ≤1% of the declared
scale throughout, with high order reducing both relative to low order at 1e6.
The physical ratio dependence of G is kept separate from pollution, and B
without declared mixing is not forced to whole-island flattening.

### Machine sizing

Planning assumptions, not verified meshes: D=10^6 real unknowns per Fourier
block, E=10^5, d=50 effective local rows, Q=25 meridian quadrature points. One
double vector costs 8 D M bytes. Restart-30 flexible GMRES needs 70 vectors
(31 Krylov, 30 preconditioned, 9 state/residual/work).

| target | retained Fourier ladder K; physical n_max | M at middle K | one vector | 70-vector floor | one dense E(dM)² double-block estimate |
|---|---|---:|---:|---:|---:|
| LHD RMP, nfp=1 | K=24,32,48; n_max=24,32,48 | 65 | 0.520 GB | 36.40 GB | 8.45 TB |

Values are decimal and omit sparse factors, geometry, BEM and quadrature
buffers. At Q=25 the middle grid has 1.625e8 element-quadrature-mode samples per
residual/JVP, about 2.44e8 with 3/2 padding. Factors are reused only while
coefficient changes keep the declared preconditioning quality.

LHD has the l=2, toroidal-period-10 main helix and an n=1 RMP. Physical
toroidal harmonics through 2×10 and their sidebands are retained: K=24
includes 20±1, and 32 and 48 test further nonlinear couplings. Keeping only
multiples of ten, or equating the poloidal helical number l with a toroidal
mode, is wrong. The ladders are extended if width, phase, pressure or force
residual remains sensitive to the tail.

NN2's high-anisotropy closed-line tests pass at P3, while P2 can show
mesh-dependent Φ pollution and fail the voltage-order gate even with a
converged nonlinear solve. At fixed unaligned polynomial space,
chi_parallel→∞ can lock the pressure into the wrong discrete near-kernel. P3
is a starting requirement, not uniform accuracy.

IH1–IH3 use the same B in all magnetic and transport operators. IH2's
field-aligned local charts preserve commuting magnetic operators, conservation
and consistent primal/JVP/VJP semantics across separatrices without global
nested coordinates. An FCI parallel operator is an alternative under the same
gates. An asymptotic-preserving transport correction is tested in its owning
library against the closed-line oracle.

Element/quadrature tiles, Fourier batches, tracing seeds and estimator patches
use OpenMP. Hot pointwise kernels are FortSym-generated with checked-in output
and no per-call allocations. Native CUDA is optional behind a thin C ABI and
compared with CPU at matched accuracy. Scaling is reported at 1/2/4/8 threads,
with GPU transfer and solve cost. A serial production hot path is a defect, a
small serial oracle is legitimate.

## Estimators, observables and certificate status

D3's Maxwell-stress residual is reused with background-field subtraction and σ
normalisation. NN1's finite-test-space dual norm is not a continuum majorant,
so test space, quadrature ladder, normalisation and boundary terms are
reported. D4 needs a majorant and a stability/inf-sup bound on the gauge
complement before a residual bounds the state error. At bifurcations or
separatrix changes this bound may be unavailable.

Every result reports separate Ampere/current, pressure-transport or
projection, Ohm/Φ, total-current, interface and Γ_c residuals, algebraic div B
from the exact complex and physical sampled divergence with geometry/trace
error. With positive scales L and p_scale,

\[
 \varepsilon_\parallel = L\,\mathrm{RMS}(b\cdot\nabla p)/p_\mathrm{scale},
\]

and ε_force comes from D3. A small Newton step or algebraic residual waives
none of these.

D7 topology output records section, seeds, field-line integrator, tolerance,
trace length and chart conventions. Elliptic and hyperbolic fixed points of
the q-turn map are tracked through each ladder. Reported are O/X positions,
residues, island radial full width W on a specified chord and helical phase
α=mθ−nφ relative to the coil phase, compared modulo 2π and unavailable as
W→0. Separatrix width and finite-time libration width differ. Chaotic layers
may leave no unique separatrix width, reported as unavailable or as a defined
finite-time interval.

NN2's flattening diagnostic G is the absolute central pressure slope at the O
point divided by the absolute slope across a larger chord, with offsets
±0.03 m and ±0.12 m in `test_nonnested_island.f90`. G≈0 is local flattening,
G≈1 an unchanged slope, and a zero denominator leaves G undefined. The offsets
generalise to declared fractions of W frozen across a comparison. Pressure
spread along traced lines and across each mixing or chaotic component is
reported with independent line-length refinement. G→0 is not forced for
closure B without whole-island mixing. W, α, G and pressure use separate h,
p, K, quadrature, coil discretisation and trace ladders. Error bars are
refinement envelopes plus tracing/input budgets with stated asymptotic rates,
not certified bounds or confidence intervals.

Claim labels are D4's candidate, residual verified, practical estimate or
certified, with named discrete or continuous scope. Current-sheet strength,
closure-limit extrapolation and topology classification each have
available/failed/unavailable status. Numerical, input and model errors stay
separate. Equation-level tangents and adjoints apply on a fixed smooth closure
branch, while topology/mask changes and an unbounded inverse return
unavailable derivatives rather than differentiated solver iterations.

## Verification ladder before machines

These gates apply to new I-lane cases in addition to the NN1/NN2 tests, with
dimensionless scales stated per fixture. Every gate needs nonstationary starts,
source/input provenance, full residual reports and an independent oracle, and
its tolerances are frozen before running. Unless stated otherwise: blockwise
nonlinear backward error ≤1e−10, scaled algebraic divergence ≤1e−12, at least
three mesh/mode levels, and for exact smooth Pk cases B order ≥k−0.3 and D3
falling with order ≥k−0.3. A finite-test D3 threshold is a fixture gate, not a
certificate.

| gate | problem and independent oracle | acceptance |
|---|---|---|
| G0 | NN1 vacuum/Solov'ev and NN2 manufactured, transport, coupled, island and closed-line cases | Existing thresholds unchanged, including P3 high-ratio gates; assembled and matrix-free states agree to 1e−8 relative |
| G-axis | Manufactured solutions and nested equilibria with the magnetic axis inside an element and at a vertex, against analytic/refined oracles | No singular coordinate, 1/r or rho^m treatment or special-cased axis DOFs; optimal order in the declared norms for both placements, smooth fields to rounding across the axis |
| G-speed | N1 scoreboard versus VMEC++, GVEC and DESC on matched data at G6 accuracy | Total time-to-solution including setup ≤ the fastest comparator on the same hardware and threads; DOFs, counting conventions, accuracy, setup/solve times and reuse conditions reported |
| G1a | Closure A manufactured anisotropic transport with analytic B,p, finite-ratio sources and heat boundaries | L² p order ≥k+0.6 at ratio one, existing high-ratio oracle gates, source/heat balance ≤1e−9; force-incompatible data labelled as such |
| G1b | Π_B operator on an integrable field, closed rational lines, an analytic helical island and a declared mixing component | Idempotence and mean preservation ≤1e−9; target/invariant mismatch ≤1e−6 after a trace ladder; island-internal and whole-island-mixed cases distinguished; no projected-solve claim |
| G1c | Closure C forced curl problem, then unforced Taylor eigenfields | Forced residual ≤1e−10; the unforced case meets Beltrami and D3 gates, with no manufactured force admitted as physical equilibrium |
| G1d | Closure D manufactured Φ/V/current-continuity system, voltage- and current-driven solutions | Charge balance ≤1e−9, I_phi error ≤1e−6, matched V/I-driven fields agree to 1e−7, incompatible overconstraint rejected |
| G2 | Force-free Chandrasekhar–Kendall periodic cylinder, B from Bessel/Helmholtz functions | Relative B error ≤1e−4 with expected order, relative curl B−μB ≤1e−6, D3 ≤1e−6; phase/amplitude fixed by symmetry/flux normalisations |
| G3 | Single-volume SPEC at the same wall, μ or helicity, flux and constant pressure, verifying only C | B/energy agreement ≤1e−3 after independent ladders, each solver meeting its own residual gate |
| G4 | Weakly forced resonant island in slab/cylinder, then large-aspect-ratio tokamak; analytic Hamiltonian width and independent outer-region solution | W within 1% or 1e−4 minor radii, whichever larger, phase within 0.02 rad; four amplitudes give log slope of W against perturbation 0.5±0.05 |
| G5 | Ideal shielding/current sheets of L15 and H22 versus the reconnecting/island branch | Correct branch and current jump/outer field within 1%; no smooth pointwise current demanded at the sheet |
| G6 | Nested limit versus VMEC++/GVEC/DESC through D7 and core residuals | Matched B,p RMS ≤1e−3, flux ≤1e−4, ι on surviving surfaces ≤1e−3; unintended modes ≤1e−10 for axisymmetric data |
| G7 | Island W, phase and p for A, B and C with h/p/K/ratio and trace ladders | Finest two widths differ ≤1%, phases ≤0.02 rad, trace contribution ≤0.2% of W; normalised pressure error ≤1% where an oracle exists |
| G8 | Synthetic free boundary with non-axisymmetric Γ_c and 3D exterior DtN versus direct coil/vacuum and virtual-casing oracles | Field/trace error ≤1e−3, interface/Γ_c defect ≤1e−6, displaced seed returns within 1e−3 minor radii; geometry/trace/quadrature ladders and moving Γ_c in the collar keep observables within estimated errors |
| G9 | Nonlinear saturated tearing cylinder of T23 | Current/helicity/flux and closure comparison frozen before running; W within 2% for small islands, large-island closure discrepancy reported, not retuned |
| G10 | LHD n=1 RMP, after G0–G9 | All statuses retained, W and pressure uncertainty ≤1%, phase ≤0.02 rad where defined, mode/mesh ladder extended on failure |

For G4 the local field-line Hamiltonian

\[
 H(x,\alpha)=a x^2/2+\varepsilon\cos\alpha
\]

has separatrix full width W=4 sqrt(|ε/a|), with canonical x,α and a specified
physical radial conversion. It is a known-perturbation oracle, not a
saturation prediction. Delta-prime is [∂r ψ_tilde]/ψ_tilde at the resonant
surface from independent outer solutions, with fixed signs, wall and matching
normalisations. Delta-prime alone does not set a forced or saturated width, and
G9 supplies the current-relaxation/saturation assumptions.

Pressure checks follow the closure: A tests finite-width transport and a
resolved anisotropy limit, B tests frozen fits and target defects and then
invariant averages and mixing, C tests constant regional p and traction. The
ideal claim requires ε_parallel and the perpendicular Ohmic force contribution
each ≤1e−6, with D3 decreasing on spatial and mode ladders. Otherwise the
result is a regularised candidate. Machine comparisons never replace G0–G9.

## Library boundaries and milestones

Generic numerical machinery stays in its owning library and physics
composition in MILCA. Implementation PRs include generated leaves and focused
tests.

| owner | responsibility |
|---|---|
| [FortFEM](https://github.com/lazy-fortran/fortfem) | Commuting FEEC complexes, Piola/trace operators, partial assembly and Fourier testing, regional interface quadrature, generic anisotropic estimators and Γ_c/3D BEM actions |
| [FortSparse](https://github.com/lazy-fortran/fortsparse) | Sparse meridian block setup, factor reuse, gauge-aware block preconditioner and bordered Schur solves, memory/scaling instrumentation |
| [FortNum](https://github.com/lazy-fortran/fortnum) | FFT, Krylov orchestration where owned there, field-line ODE/root routines, Bessel functions, quadrature and verified arithmetic, without island physics policy |
| [FortSym](https://github.com/lazy-fortran/fortsym) | Symbolic differentiation and CPU/CUDA emission, primal/JVP/VJP consistency tools; no MILCA-specific equilibrium model |
| MILCA `gen/`, equilibrium and MHD layers | Pressure/current/Beltrami derivations and emitted leaves, closure admissibility and masks, physical targets/coil composition, shared D3–D8 adapters and topology observables |
| libneo adapter | Equilibrium interchange and conventions, with no imported solver ontology imposed on native states |

Each milestone is one bounded PR with its own gate. Upstream generic changes
land in the owner first, and the consumer pin moves only after rechecking the
consumer. I-names are independent of D1–D8. Every milestone keeps the complete
axis-regular unaligned path and tracks G-axis and, on nested cases, G-speed.
Neither optional charts nor a DOF reduction establishes either gate.

| milestone | smallest complete change | dependency and gate |
|---|---|---|
| I1 | Closure declaration/admissibility and residual/report extension using existing A/D equations | G0/G1a/G1d; no new solver family |
| I2 | Independent CK and matched single-volume Taylor oracles and closure C | I1, G1c/G2/G3; regional interfaces beyond the single volume unavailable |
| I3 | Matrix-free generated JVP/VJP action over existing coupled unknowns | I1, assembled comparison on G0/G1, JVP finite-difference check ≤1e−7 and adjoint pairing ≤1e−10 |
| I4 | Mode-block preconditioner and FFT/tiled action | I3, G0–G3 unchanged; memory grows ≤2.5× when M doubles at fixed mesh, timed 1/2/4/8-thread ladder |
| IH1 | High-order nested path with exact-Hessian Newton and upstream sum-factorised actions | Upstream prerequisites and I3/I4; agreement with P2/P3 within estimated error, G6, G-axis and G-speed through N1; report the secondary ≤2× VMEC++ DOF target and operator cost per element versus p |
| IH2 | Optional local field-aligned/curve-following charts from a VMEC++ or MILCA nested solution | IH1, I1, I3/I4; positive chart Jacobians, commuting/Piola and conservative transfer checks, G-axis/G-speed and G0/G6 retained; charts stay regular through the G4 separatrix while the field may change topology |
| IH3 | hp-adaptive non-nested path with an I6 refinement indicator, high p in smooth regions and local h-refinement at islands, separatrices and current sheets | IH1, I1, I3/I4, I6, IH2 optional; G-axis, nested G-speed, G4/G5/G7 and the fixed-DOF pollution gate; DOFs inside and outside the marked region reported, unmarked-region DOFs ≤1.25× the nested seed at matched accuracy |
| I5a | B via frozen fitted S and conductivity/current drive on the reference label, solving A+D | I1/I3, G1a/G1d and seed-target reproduction on G4; seed-fit and solved-target defects exposed |
| I5b | Π_B diagnostic and explicit whole-island mixing diagnostic | I5a, G1b and G4; trace, target and current-solvability defects exposed |
| I5c | Optional projected solve | I5b, G1b/G4 plus topology-change and derivative-status checks; not a prerequisite of machine work |
| I6 | Width/phase/G estimator integration and resonant/current-sheet cases | I2/I4/I5a/I5b, G4/G5/G7 and independent nested-limit G6 |
| I7 | Free-boundary Γ_c coupling through D6 with full non-axisymmetric 3D BEM and exterior DtN | I4/I6, M4 and the FortFEM/consumer adapter with coincident-pair quadrature resolved, G8 plus coil and casing checks; no duplicate exterior solver |
| I8 | Marked regional Taylor interface coupled to A/B exterior pressure closure | I2/I5a/I7, interface MMS and traction/jump gates of G5/G8, helicity/flux compatibility |
| I9 | Small-island nonlinear saturation comparison and machine-size synthetic memory trial | I6–I8, G9 plus measured action/preconditioner memory and cost |
| I11 | Full-torus LHD helix plus n=1 RMP and sidebands | I9, calibrated RMP coil set from the LHD lane, G10 with K≥24,32,48 extended as needed; no reduction to nfp=10 |

### Execution order

A failed gate is reported, not relaxed.

1. **I7 qualification (G8).** The geometrically displaced seed needs a
   finite-pressure free-boundary case.
2. **Classical-stellarator benchmark** of [S11] Sec. X.B: N_p = 3, analytic
   boundary (S11 eq. 10.1), <beta> about 1e-4, no net current, islands at
   iota = 1/2 (m = 6) and 3/5 (m = 5). Fixed boundary, independent of step 1.
   NN1 vacuum, NN2 low beta, SIESTA and SPECTRE on the same VMEC seed, compared
   in island O/X points, widths, phases and cost. The published comparison is a
   Poincaré plot only, with pressure profile and SIESTA resistivity unstated.
3. **Ideal limit (G6/G9).** At finite beta on the step-2 case, a sequence
   chi_par/chi_perp → ∞, eta → 0 against SIESTA, with residual-floor reporting
   and branch tracking by continuation.
4. **I5b profile prescription**, so cases can be posed with given p and current
   profiles as for VMEC/SIESTA.
5. **I4 and IH1/IH3** to machine resolution, with memory and time against
   SPECTRE at matched island observables.
6. **Stochastic regions.** Connection-length and Lyapunov diagnostics next to
   the island diagnostics, benchmarked on a stochastic edge (HINT CFQS cases)
   and the LHD ergodic layer.
7. **Open field lines.** Wall/sheath pressure boundary data where field lines
   reach the wall, needed for the LHD ergodic layer.
8. **Shielding and penetration.** Static A+D has no flow, so a driven resonant
   field is not screened. Flow screening, diamagnetic and viscous effects come
   from the nonlinear visco-resistive lane
   ([nonlinear-resistive-mhd.md](nonlinear-resistive-mhd.md)) coupled to the
   same exterior. Bootstrap current and its loss inside islands follow the
   kinetic closures. I8 (stepped-pressure regions) only reproduces SPECTRE
   exactly and comes last.
9. **I11 LHD** n = 1 island with calibrated LID coils.

Open mathematical risks: the smooth ideal limit at dense resonances,
closed-line and chaotic averaging without a uniform finite trace bound, and
loss of invertibility near bifurcations. Open computational risks:
anisotropy-uniform preconditioning, Fourier aliasing, factor memory and
scalable BEM. They are reported as failed or unavailable gates, never removed
by changing tolerances.

[H89]: https://doi.org/10.1016/0021-9991(89)90069-7
[H06]: https://doi.org/10.1088/0029-5515/46/11/L01
[H17]: https://doi.org/10.1088/1361-6587/aa5adc
[S11]: https://doi.org/10.1063/1.3597155
[P86]: https://doi.org/10.1016/0010-4655(86)90059-7
[P89]: https://doi.org/10.1016/0021-9991(89)90066-1
[M06]: https://doi.org/10.1017/S0022377806005861
[M12]: https://doi.org/10.1063/1.4765691
[L15]: https://doi.org/10.1063/1.4906888
[L16]: https://doi.org/10.1063/1.4967709
[Q21]: https://doi.org/10.1088/1361-6587/ac2afc
[F20]: https://doi.org/10.1088/1361-6587/ab9a61
[SP26]: https://doi.org/10.1088/1361-6587/aebef8
[E05]: https://doi.org/10.1088/0029-5515/45/7/022
[B17]: https://doi.org/10.1109/TPS.2017.2780624
[J17]: https://doi.org/10.1088/0029-5515/57/2/022013
[C09]: https://doi.org/10.1063/1.3224035
[N04]: https://doi.org/10.1016/j.jcp.2003.10.004
[R25]: https://doi.org/10.48550/arXiv.2510.26986
[A26]: https://doi.org/10.1137/25M1727540
[K17]: https://doi.org/10.1063/1.4986493
[H22]: https://doi.org/10.1063/5.0067898
[T23]: https://doi.org/10.1017/S0022377823000934
[D23]: https://doi.org/10.1017/S0022377823000272
