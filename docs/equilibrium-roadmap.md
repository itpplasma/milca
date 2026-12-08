# Equilibrium roadmap

One ideal-MHD model with two discretisations that are inverse to each other,
and separate physical models where flux surfaces do not exist.

| Layer | Content |
|---|---|
| Shared infrastructure | spline de Rham spaces, Winslow meshes, coil fields, vacuum (BEM, exterior map), Newton with exact derivatives, gauge constraints, continuation, verification |
| Ideal model (surfaces exact) | the Cartesian flux map u: space → flux disc ([flux-map.md](flux-map.md)) and the Lagrangian map X: flux disc → space (`nested_equilibrium`, [ideal-map-3d.md](ideal-map-3d.md)); P3 selects the core |
| Models without imposed surfaces | Grad–Shafranov (axisymmetric, X-points), NN1 (vacuum), Beltrami volumes, NN2 with transport closure ([NN2](equilibrium-nonnested-nn2.md)), used at separatrices, X-lines, open field lines and in chaotic volumes ([flux-map.md](flux-map.md), 5a) |
| Interface | one physical state and diagnostics: reconstruction, ideal stability, linear response, heat loads |

NN2 is a distinct physical model, not an alternative solver for the ideal
equations.

## Standing rules

- A cause enters a plan only with the run that isolates it, otherwise as a
  hypothesis.
- Gates include a realistic B_φ/B_pol (≥ 10), a low-shear case and degree
  ≥ 3.
- Null directions are removed by constraints from the first version.
- Mesh coordinates are never physical unknowns and are never added to cure
  conditioning. A mesh moves by its own equation (Winslow, alignment,
  refinement) between physics solves, and only where the physics has an
  interface (free boundary, region interface).
- No new representation is designed before P3. A defect is repaired where it
  is measured, or the existing Lagrangian map is used.
- When one map hits a problem, the solution of the other is unified into one
  piece instead of writing a second solution.

## Ideal model: two directions of one principle

The flux map u: space → flux disc and the Lagrangian map X: flux disc →
space discretise one variational principle, the energy with the frozen flux
form, in opposite directions. Exact solutions are inverse to each other up to
the gauge θ* → θ* + k(s). They are one ideal model with two discretisations
that check each other.

Gauge and continuation are shared. `milca_gauge_moments` imposes moment
constraints orthogonal to a continuous symmetry and drops dependent
generators. For the flux map the one exact symmetry of the discrete energy is
the rotation of the disc. `flux_map_newton` solves the KKT system by LDLᵀ with
the inertia on the constraints. The continuation driver
(`fortfem_parameter_continuation`) steps stiff parameters (guide field,
anisotropy). Relaxed step acceptance does not help the flux map: far from the
solution the Hessian is indefinite, and that, not the curvature of the
constraint, rejects the steps. Every run checks one sign of ∇ζ·(∇x×∇y) at all
quadrature points and winding one of the wall angle.

## Plan

**P0. Open items of the 3D flux map.**
- QH against a third code.
- The unprojected force-balance residual J×B − ∇p (J = ∇×B_h from the second
  derivatives of the map, `milca_flux_map_force`) of the O-grid flux map on the
  standard decks is far above that of VMEC++, grows with the guide field at
  fixed B error, and does not converge in the edge layer s > 0.9 on QA. This decides the
  standing benchmark of the flux map against VMEC below. On Solov'ev, B converges at order p
  and the force residual at order p − 1. The same residual of the
  spline-Fourier direct map, against the guide field and for s > 0.9, is not
  measured yet.
- The sheared Landreman family stops converging beyond 4 cells at every
  degree. Plane resolution and the pressure-driven saddle are not separated.
- A mesh without symmetry costs the minimiser up to three times the Newton
  steps (soft k(s) directions).
- Gauge constraints still owed: the slide of the Lagrangian map (removed by
  the reduced axis basis `nested_axis_basis`) and the closed-line gauge of Φ
  in NN2. The NN2 Newton iteration is not on the shared loop.
- A projection against guide-field locking is reopened only if P1 shows
  amplification at realistic B_φ/B_pol, with the force-balance check as
  acceptance. No stable per-cell 3D projection is known.

**P1. Head-to-head, flux map against the Lagrangian map**, VMEC++ as the
outside reference, on identical cases and inputs:

| Case | Reference | Reason |
|---|---|---|
| H1 a 3D case with a stable exact state (or the sheared Landreman family in stationary mode) | exact field | absolute error |
| H2 Landreman–Paul QA, prescribed ι (`benchmarks/label-qa`) | VMEC++ at ns 101 | low shear, B_φ/B_pol ≈ 14 |
| H3 one strongly shaped deck (QI nfp 2 of [nested-equilibrium-input.md](nested-equilibrium-input.md), or the CTH-like deck) | VMEC++ | where the map lane folds or stalls |

The integer-transform Landreman equilibrium is a fixed-boundary saddle even
within stellarator symmetry. Its flux and pressure labels are weakly
constrained by magnetic-field error. It is a stationary-solver test, with
normalized flux and angle tracked as well as the field
([exact saddle and discrete curvature](flux-map.md#integer-transform-landreman-saddle)).

Measured for each code at degrees 3 and 4 and at least three resolutions,
compared at equal physical error, not equal grid: unknowns, B error, surface
distance, axis, energy, Newton steps, wall time at 1 and 8 threads, peak
memory, the convergence basin (axis offset, boundary-angle perturbation), the
sign of the Jacobian, the failure mode, and the implicit sensitivities
(boundary and profile parameters) against re-solved finite differences. One
table in `benchmarks/`.

The flux-map Hessian couples all planes of a section cell and is factorised
directly. A sparse toroidal basis or a Krylov solver is needed before a time
comparison is meaningful. QI decks, an equilibrium without symmetry, free
boundary and region coupling have not been run in the flux map.

**P2. Inverse check (gate V1).** With X_h from the Lagrangian map and u_h
from the flux map on the same case: s(u_h(X_h(q))) − s(q), free of the
gauge, and the angle part after removing its mean per surface. First the
axisymmetric Solov'ev case, then H1. Pass: both at the order of the coarser
discretisation.

**P3. Ideal core.** The map with the better robustness and time at matched
error on H1–H3 becomes the core, recorded here with the tables of P1 and P2.
The other is kept as cross-check with parity fixes. Until P3 neither map is
reference only.

**Later: both directions as modes of one stack.** Direction (inverse map X:
flux disc → space, direct map u: space → flux disc) and section
discretisation (splines on the harmonic disc O-grid, curved triangles P_k)
are independent axes. Two of the four combinations exist, in separate code.
Target layering, with duplication only where the physics differs:
- one FortSym energy leaf per direction (pointwise density of the map's jet
  with generated derivatives): w(u, ∇u, R) for the direct map, |DX b|²/(2J) − pJ for
  the Lagrangian map;
- basis jets per space from FortFEM (spline O-grid or triangles, times a
  trigonometric nodal or Fourier toroidal basis);
- one assembly over cells and quadrature points, one Newton with LDLᵀ and
  inertia, gauge by constraints and continuation;
- shared geometry and checks: charts (cylindrical, curve chart), harmonic
  meshes with certificate, wall condition, free boundary through the
  exterior operator, VMEC import and state check, the inverse check of P2.

Features wanted in both: curve chart, 3D free boundary and matrix-free
preconditioners of the Lagrangian map; harmonic meshes, LDLᵀ inertia, exact
wall condition and VMEC state check of the direct map. To settle before any
code: whether the direct map on C0 triangles locks at a strong guide field (as C0 Lagrange
quadrilaterals did, [flux-map.md](flux-map.md) section 3), whether the inverse
map keeps its orders on the spline O-grid, how much of the free boundary
depends on triangles, and whether one assembly generic over spaces is as fast
as the specialised paths. A standing benchmark of the direct map against VMEC (both
converged below their difference, same independent force-balance residual,
time at matched accuracy including setup) belongs with P1.

**P4. Region coupling where the answer is known (gates R1).** Two kinds of
interface:
- numerical: two descriptions of the same ideal equilibrium meet at a good
  surface. Conditions: B·n = 0 from both sides, continuous pressure,
  continuous tangential B (no sheet current), matching fluxes;
- physical: two closures meet (ideal core against NN2, Beltrami or vacuum).
  Conditions from the variation of the shared interface: balance of
  p + B²/2, a sheet current where the model admits one, a transport-flux law
  towards NN2.

Axisymmetric first, numerical interface, ideal core map inside s = s_i and
ψ = R A_φ with f prescribed outside, so that the exact answer is
Grad–Shafranov:
- R1a: Solov'ev split at an interior flux surface. Pass: the one-region F1
  errors, interface at the exact surface.
- R1b: the exact double-null Solov'ev with separatrix and X-points in the
  outer region. Pass: the errors of the one-region Grad–Shafranov solve.
- R1c: s_i = 0.8, 0.9, 0.95. Pass: no dependence beyond the discretisation
  error.

Then 3D with NN1 (vacuum) outside, then the physical interface to NN2
([flux-map.md](flux-map.md), 5a).

**P5. Difficult geometry, after P1–P3.** F3: mesh swept along a guiding
curve with a regular frame and a check that the swept domain does not
overlap itself. Strongly shaped QI and rounded triangular sections need local
resolution at the corners. The 3D spaces are global in the toroidal direction,
and a ridge that rotates with the section may need a local basis. CTH-like
decks fold the shell of the cylindrical chart (helical swing larger than the
margin). `milca_deck_chart` builds the axis-following chart, which
`nested_equilibrium` takes with `chart = 'deck'` in fixed boundary. The
free-boundary shell on it is open.

**P6. Stress test and beyond.** A triangular figure-eight: scan of the
corner rounding against GVEC and DESC on the same smooth equilibrium (an
exact cusp is a separate limit problem). Free boundary on the core chosen in
P3. Regions in 3D (island interiors as their own maps inside good surfaces,
the separatrix layer in A). NN2 on the shared mesh.

**D1. Differentiable free-boundary equilibrium for reconstruction and
optimisation.** The implicit tangent and adjoint from the factorised Newton
matrix replace re-solved equilibria per parameter, independent of the map
direction. It is attached to the map with a working free boundary, the
Lagrangian map (axisymmetric free boundary, exterior operator with analytic
derivatives). The error of the 3D curve-chart free boundary
(`fb3d_synthetic`) against its oracle is set by the coil ripple of the oracle,
not by toroidal resolution. First gate, independent of P0–P3: the exact axisymmetric
free-boundary Solov'ev case ([benchmark](../benchmarks/free-boundary-exact/README.md))
with coil currents and profile parameters, sensitivities against re-solved
finite differences. Then a provider for TIAGO behind the boundary of
[equilibria-inference.md](equilibria-inference.md). No optimiser is built
here. Fixed-boundary shape optimisation favours the Lagrangian map (the
boundary is its parameter, for the flux map it changes the domain).
Quasi-symmetry measures need Boozer angles on top of θ* in either map.
Whether TIAGO's free-boundary derivatives are finite differences is
unchecked.

**D2. Exploratory: exact-force-balance solution families and Boozer/Hamada
consistency**. Can
an analytic or nonlinear representation satisfy interior ideal-MHD force
balance by identity while the fit error lies in boundary, profile, coil or
diagnostic data? Separate (E0) exact restricted Grad–Shafranov/Trefftz
families, (E1) published exact finite-pressure 3D families, (E2) a high-risk
divergence-free stress potential with all nonlinear MHD constitutive
constraints, and (E3) a nonlinear manifold corrector, which gives only
discrete equilibrium accuracy unless independently certified. No new
representation displaces either map at P3.
[libneo's Boozer and Hamada routes](https://github.com/itpplasma/libneo/blob/47b1988cddf5e6544d92eb7418c87f83be3d7ea4/src/boozer_hybrid.f90)
serve as coordinate-compatibility oracles (C0–C2), always with direct
force-balance checks. Machine precision is not attainable near rational
surfaces or from current-based Hamada coordinates at p' = 0. The smallest
slice is exact axisymmetric Solov'ev boundary/profile fitting with
coordinate-route agreement. The track is inactive until admitted under
[ROADMAP.md](../ROADMAP.md).

**X. Exterior, walls and divertors.** One exterior interface for the
nested modes (triangle-Fourier, spline-Fourier inverse and direct map): given the boundary Γ and the coil
field, it returns the vacuum field
$B = B_\text{coil} + I_p h + \nabla u$ outside Γ, the boundary force
$\int_\Gamma \tfrac12|B_t|^2\,\partial_c X\cdot n\,dA$ and its exact
derivative. $h$ carries the circulation of the plasma current, and $u$ is
single valued, harmonic and decaying. Three implementations:
- X1, point sources inside Γ (method of fundamental solutions): the
  setting for smooth boundaries and fast scans. It refines the sources to
  `vacuum_tolerance`. Open: zero net charge, dipole and current-loop
  sources, a kernel (Gaussian-process) error estimate.
- X2, boundary integral equation on Γ, the default: the direct formulation
  $(\tfrac12 I + D)u = S\,g$, Nyström on the $(\theta,\varphi)$ grid,
  partition-of-unity polar quadrature of the singular kernels (Malhotra et
  al. 2019, 2020, implemented from the papers), block-circulant over field
  periods and stellarator parity, dense LU up to about $3\cdot10^4$ points,
  fast multipoles with GMRES above. The shape derivative is one extra
  right-hand side per mode on the same factorisation, checked against
  differences.
- X3, Galerkin BEM for walls and vessels (non-smooth panels): pairs
  classified by distance over size (Gauss far, adaptive subdivision near,
  analytic or Sauter–Schwab for touching pairs), elongated panels subdivided
  along the long side, per-period block-circulant assembly, hierarchical
  compression with ACA and H-LU reused across Newton steps. It serves the
  coil box (NN2) and two-surface exteriors.

X2 gives the triangle-Fourier mode a 3D exterior on its boundary nodes and replaces
the vacuum shell and coupling surface, which fold on helical boundaries.
Gates for each: an exact exterior field (dipoles inside Γ), Solov'ev and
CTH-like free boundaries against each other and VMEC++, the boundary shift
against the misfit.

Walls and divertors share one public wall/target surface mesh (component
labels, field-period symmetry). Uses by mode:
- nested modes: clearance and contact, a limiter or divertor-gap condition
  on the enclosed flux (Γ touches the limiter, or keeps a gap to the
  separatrix or island X-line), and field-line diagnostics in the exterior
  field (connection length, strike lines, footprints of the edge islands);
- ideal wall: $B\cdot n = 0$ on the wall W, the shell between Γ and W with
  the toroidal and poloidal vacuum fluxes held (two harmonic fields), image
  sources in X1, a second surface in X2 and X3;
- resistive thin wall: a current potential on W with circuit equations,
  quasi-static evolution of free-boundary equilibria;
- NN1: the box is the real wall;
- NN2: the box is the real wall and target, with the sheath heat condition
  $q_\parallel = \gamma\,n\,T\,c_s\,(b\cdot n)$ for heat-flux footprints;
  particles and neutrals later.

Done: X1, X2 in the spline-Fourier inverse and direct map (#552), in the
triangle-Fourier mode (#555, #563, exact energy, gradient and Hessian for
axisymmetric decks) and for the NN2 coil box (#554). Order of the rest: the
exact exterior Hessian for 3D triangle-Fourier decks (today an approximate
stiffness), X2 for the MRxMHD free boundary (#553), wall mesh with
diagnostics and the limiter condition, sheath condition in NN2, ideal wall,
resistive wall, X3.

**U. Physics coverage of a general stellarator equilibrium code.** Missing
in the nested modes, in priority order:
- U1, prescribed toroidal current in the spline-Fourier direct map (today
  prescribed ι only, `prescribe_current` is refused). The triangle-Fourier
  mode and the spline-Fourier inverse map have `prescribe_current`;
- U2, boundaries without stellarator symmetry (error fields, tilted coils,
  RMP) in the spline-Fourier inverse and direct map and in the exteriors;
- U3, adiabatic pressure (`GAMMA` ≠ 0) in the spline-Fourier mode;
- U4, anisotropic pressure, $\nabla\cdot\mathsf P = J\times B$ with
  $\mathsf P = p_\perp\mathsf I + (p_\parallel - p_\perp)bb$, for fast ions
  and ICRH. Parallel balance holds for $p_\parallel = F(\text{label}, B)$,
  $p_\perp = p_\parallel - B\,\partial_B F$. Nested modes: label $s$
  (ANIMEC model), variational. NN2: label the transported temperature $T$,
  nearly constant along lines at large χ∥/χ⊥ (island surfaces inside
  islands, flat in stochastic regions), $J_\perp = B\times(\nabla\cdot\mathsf P)/B^2$
  and $J_\parallel$ from $\nabla\cdot J = 0$ as now; then kinetic $p_\parallel$,
  $p_\perp$ from an orbit code with the parallel part projected out.
  MRxMHD: $p_\parallel(B)$ per relaxed region. Firehose and mirror limits
  are checked in every model;
- U5, self-consistent bootstrap and driven currents by iteration with a
  kinetic code (NEO-2), and slow current diffusion between equilibria;
- U6, equilibria with flow (toroidal rotation), lowest priority for
  stellarators;
- U7, interfaces: VMEC wout and Boozer output for stability, transport and
  orbit codes.

Islands and stochastic regions at finite β stay with NN2 and the MRxMHD
regions, and their coupling to the nested core is P4.

**Profile constraint of the nested modes.** Free-boundary and device cases
prescribe the enclosed toroidal current $I(\rho)$ and eliminate ι by the
Legendre transform $W_I$, the default with `free_solver = 'trust'`
([spline-fourier-map.md](spline-fourier-map.md#prescribed-current)).
Prescribed ι, or the frozen flux pair $(\Phi', \chi')$ of toroidal and
poloidal flux derivatives, serves verification, sequences at frozen flux and
reconstruction from motional Stark effect (MSE) data. The inertia of the
[certificate](#equilibrium-certificate) always comes from the Hessian of $W$
at frozen ι.

**Order.** By need, not by item letter:
1. Free boundary and islands for LHD and W7-X: island chains, widths and
   footprints in NN2 with the width fix, the β effect on them, the exterior
   field of the nested modes in the edge.
2. TIAGO coupling of the nested modes (spline-Fourier inverse and direct map) and of NN2 with
   gradients: the implicit tangent and adjoint of D1 on the free-boundary
   Newton, island width and position as differentiable observables
   (periodic-orbit sensitivities), one provider interface.
3. One comparison of X1, X2, the triangle-Fourier exteriors and VMEC++ on
   the same decks.
4. U1 and U2 (prescribed current, no stellarator symmetry).
5. Wall mesh, diagnostics, limiter condition, sheath condition in NN2.
6. U3, U4, then walls with currents, X3, U5–U7.

**Abandoned:** the (χ, g) label solvers with axis unknowns
(`docs/eulerian-label-plan.md` at ea0fea7e), the frozen-map
relabelling (B1–B6, R1), meshes that follow the magnetic axis, gate C as
formulated, and constraining k(s) beyond the disc rotation (it moves the
solution).

**Effort split** (equilibrium development): common infrastructure 35 %,
ideal model and parity with VMEC 35 %, NN2 and island benchmarks 20 %,
stability and reconstruction interfaces 10 %. Until P3 the ideal share goes
to P0–P2.

## Equilibrium certificate

A force-balance residual of zero holds at minima and at saddles of the
energy W alike, and a truncated basis can hide unstable modes, so a
converged residual at one resolution does not show that a device can sit in
that state. Every equilibrium therefore reports:

| Check | Content | Fails when |
|---|---|---|
| residual | force balance or projected gradient of W | above the tolerance |
| refinement | observables after one refinement step of the map | they move by more than the stated error |
| inertia | number of negative eigenvalues of the exact Hessian of W on the constraint null space (gauge and slice rows removed), with free boundary including the vacuum term | nonzero |
| refinement of the inertia | the count after one refinement step | it grows (unstable high-n continuum) |
| Mercier, ballooning | the local criteria on every surface | violated on any surface |
| surfaces (on request) | the same state in the non-nested lane | islands or stochastic regions wider than the stated error |

Only a result that passes every check is reported as a stable converged
equilibrium. A state with negative directions is reported as an unstable
equilibrium with their number. It is the input of stability analysis, not a
prediction of the operating state. The state a device reaches there, with
pressure flattened where the plasma is unstable or with islands, is a
separate result of the relaxed and non-nested lanes and is labelled as a
model.

The inertia becomes a stability statement only after gate E13: discrete
energy Hessians in inverse coordinates can carry spurious unstable modes or
miss real ones (spectral pollution), so the count is checked on cases with
known stability boundaries first.

## Harmonic section meshes

The section mesh of the flux map is the harmonic boundary-conforming map of
Babin, Hindenlang, Maj and Köberl, *Construction of an invertible mapping to
boundary conforming coordinates for arbitrarily shaped toroidal domains*,
arXiv:2411.04683: Δξ = Δη = 0 solved by boundary integrals, then inverted,
with proven invertibility for nonconvex sections. FortFEM implements it from
the paper (`fortfem_harmonic_disc`).
