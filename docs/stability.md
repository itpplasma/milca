# Stability, response and bifurcation

| Question | Document |
|---|---|
| run a case | [user guide](../doc/user/mhd/stability.md) |
| plan for actual stellarators, vacuum and walls | [Realistic stellarators](#realistic-stellarators) |
| equations of the ideal and resistive solver | [stability-flux-coordinates.md](stability-flux-coordinates.md) |
| comparisons with other codes | [stability-benchmarks.md](stability-benchmarks.md) |
| Alfven eigenmodes and fast ions | [stability-alfven.md](stability-alfven.md) |

Walls (ideal, thin resistive with holes, feedback coils) and the resistive-wall
mode eigenproblem are specified in [wall-model.md](wall-model.md). The
plasma-volume spectral solver with physical inertia and shift targeting is in
[s0-spectrum.md](s0-spectrum.md), and the free-boundary Hessian of the map lane
in [ideal-free-boundary.md](ideal-free-boundary.md).

## Principle

Stability is an **analysis type**, not a separate plasma model. Every physical
model that defines a differentiable residual or evolution law exposes, where
mathematically meaningful, steady, linear-response, eigenvalue, nonmodal and
nonlinear-stability questions through the same operator family.

For a state \(U_0\) satisfying

\[
R(U_0;\mu)=0,
\]

let

\[
A = R_U(U_0;\mu).
\]

For an evolutionary model

\[
M(U)\dot U + R(U)=0,
\]

the linear spectrum is a generalized operator problem

\[
A\,\delta U = \lambda M\,\delta U.
\]

MILCA consumes matrix-free actions \(Av\) and \(A^\dagger v\) generated
from the same model definition. A full assembled Jacobian is not a prerequisite.

## Analysis hierarchy

1. **linear initial-value response**
2. **linear eigenvalue/spectrum**
3. **forced response/resolvent**
4. **transient/nonmodal amplification**
5. **parameter continuation and marginality**
6. **bifurcation detection and branch following**
7. **nonlinear saturation/finite-amplitude thresholds**
8. **energy/free-energy or Lyapunov stability where available**
9. **fully nonlinear statistical state**.

These are distinct mathematical claims. A stable eigenvalue spectrum does not
exclude transient amplification in a non-normal operator, and a linearly stable
state need not be nonlinearly stable.

## Matrix-free spectral analysis

The spectral consumers use only

\[
v\mapsto Av,\qquad
w\mapsto A^\dagger w,
\]

plus mass and preconditioner actions. Suitable algorithms are Krylov--Arnoldi,
Lanczos for self-adjoint cases, Jacobi--Davidson and shift-invert methods when a
verified or preconditioned inverse is available.

The reduced-physics preconditioners of steady Newton--Krylov are reused for
spectral work. Shift-invert must not silently promote an approximate
preconditioner into an exact inverse.

A certified eigenvalue requires spectral isolation, normalization, nullspace
constraints and the continuous-discretization error. A finite matrix eigenvalue
is not by itself a continuous plasma stability theorem.

## Non-normal and resolvent analysis

For non-normal operators the consumers answer resolvent and optimal-growth
questions such as

\[
\|(i\omega M+A)^{-1}\|,
\qquad
\max_{\delta U(0)}
\frac{\|\delta U(t)\|}{\|\delta U(0)\|}.
\]

They require primal and adjoint actions and therefore use the FortSym JVP/VJP
leaves directly. Pseudospectra and transient growth matter most for resistive,
kinetic and open-boundary problems, where eigenvalues alone mislead.

## Continuation and bifurcation

A parameterized equilibrium or steady branch is

\[
R(U,\mu)=0.
\]

Pseudo-arclength or another robust continuation method is used, since
\(U(\mu)\) need not be single-valued. Detected features:

- folds/turning points
- pitchfork/symmetry-breaking branches
- Hopf points
- mode crossings
- marginal-stability surfaces
- disappearance of a constrained inverse/coercivity gap.

Continuation derivatives come from the same IFT/JVP/VJP infrastructure as
optimization. Two continuation histories may reach two distinct stationary
solutions at the same external parameters. MILCA keeps them as separate
equilibria and analyzes the stability of each. It does not average them or
assign posterior weights. A downstream inference code may fit the separate
states and form a finite mixture of local Laplace approximations.

## MHD stability ladder

At appropriate model fidelity the MHD branch covers:

- ideal internal/external kink
- interchange and ballooning
- Alfvén continua and discrete Alfvén eigenmodes
- TAE/EAE/BAE/RSAE and energetic-particle drive
- resistive tearing
- resistive-wall modes
- vertical/free-boundary modes
- Hall/XMHD/two-fluid modifications
- nonlinear island and mode saturation.

Tearing and NTM separate linear from nonlinear stability:

\[
\text{linear tearing}
\rightarrow
\text{Rutherford island evolution}
\rightarrow
\text{modified Rutherford/NTM}
\rightarrow
\text{full nonlinear resistive/XMHD/kinetic evolution}.
\]

An NTM model declares its bootstrap deficit, seed threshold,
polarization/current-drive terms and equilibrium assumptions. It is not
a tearing eigenvalue with a renamed label.

ARES, MEPHIT, MARS/GPEC and JOREK/NIMROD-type codes are comparison landmarks
only in their overlapping models.

## Microstability ladder

For gyrofluid/gyromoment/DK/GK/FK models the stability consumers cover the
modes supported by the selected physics:

- drift waves
- ITG/TEM/ETG
- kinetic ballooning
- microtearing
- drift-Alfvén
- zonal/GAM response
- mirror/firehose/whistler
- two-stream/Weibel
- energetic-particle resonances.

Every nonlinear turbulence benchmark begins with the linear
dispersion/growth calculation of the same model whenever that limit exists.

## From stability to transport

Linear stability is also a transport-closure provider. A quasilinear path maps

\[
U
\rightarrow
\{\gamma_k,\omega_k,\xi_k\}
\rightarrow
\text{saturation model}
\rightarrow
\{\Gamma,Q,\Pi,\ldots\}.
\]

The closure is not a hard-coded scalar diffusivity. It may retain mode
structure, cross-phases, spectral tensors and derivatives with respect to the
macro state, so one stability result serves mode studies and transport solvers.

## Nonlinear stability and structure

Where a model has a usable energy or free-energy principle, stronger
statements than eigenvalues are available:

- ideal-MHD energy principle
- energy-Casimir methods
- gyrofluid/GK free-energy bounds
- strongly convex/coercive dissipative blocks
- Lyapunov or trapping-region arguments.

A verified lower bound on a stability or coercivity margin is a result in its
own right. As the bound approaches zero, sensitivities and certificate widths
grow, as expected near marginality.

## Verification and certification

Each stability capability requires:

- analytic dispersion/eigenvalue cases
- symmetry/nullspace/gauge handling
- JVP/VJP duality
- convergence under spatial/velocity/moment refinement
- an independent code/literature reference where possible
- explicit distinction between discrete and continuous spectral claims.

Nonlinear stability or saturation additionally requires a trajectory or
finite-amplitude theorem. A linear eigenvalue interval does not prove it.

## Global 3D ideal-MHD stability (P1e)

Roadmap item P1e is a global ideal-MHD stability capability for 3D equilibria,
fixed and free boundary, that covers the published capabilities of CAS3D,
CASTOR3D, TERPSICHORE and DCON and goes beyond them in certified errors,
derivatives and cost at matched accuracy.

### Structure

Stability is an analysis of MILCA's one model, not a second solver
([Principle](#principle), [equilibrium-core.md](equilibrium-core.md) D5):

- **Ideal spectra** are the generalized eigenproblem of the linearization of
  the one equilibrium residual (D3, for the map lane the Hessian of the
  frozen-in energy, with the adiabatic term gamma p tr A tr C of
  `gen/gen_ideal_dw.f90`) and the physical mass, at a solved state of any
  lane. Alignment with flux surfaces, where they exist, comes from the
  map lane's Lagrangian reference mesh (an O-grid on the reference flux
  levels), not from constructing flux coordinates. States without nested
  surfaces use compatible spaces of the free-B lane. For gamma > 0 the map
  lane carries the parallel displacement as a third unknown, with a free
  boundary or a fixed wall
  ([ideal-free-boundary.md](ideal-free-boundary.md#physical-inertia)). A
  screw pinch bent to major radius R0 approaches the cylinder oracle as
  (a/R0)^2.
- **Resistive and viscous spectra** are the eigenproblem of the Jacobian of
  the visco-resistive section residual with its mass
  ([nonlinear-resistive-mhd.md](nonlinear-resistive-mhd.md),
  [vrmhd-section.md](vrmhd-section.md)). Their ideal limit must agree with
  the ideal spectra, and the linear phase of nonlinear runs with both.
- **TERPSICHORE** (open source) and published CAS3D and DCON results are
  the external references for nested equilibria.
- **The flux-coordinate code** (`milca_ideal_cylinder`, `milca_ideal_flux`,
  `milca_ideal_flux_tokamak`) is an independent oracle, not a production
  solver.

### Reference codes as published

"(secondary)" marks an entry taken from a secondary description, and "?" an
entry not established. A closed code enters only through its publications and
their published inputs and results.

| Capability | CAS3D | CASTOR3D | TERPSICHORE | DCON / DCON3D |
|---|---|---|---|---|
| Equilibria | 3D nested [1,2] | 2D and 3D tokamak [5]; stellarator applications (secondary) | 3D nested [7] | axisymmetric [9]; 3D nested [10] |
| Model | compressible ideal, kinetic energy with density [2] | resistive MHD with viscosity and toroidal flow [5] (secondary); two-fluid terms added later (secondary) | ideal [7,19] | ideal, no kinetic energy [9] |
| Output | unstable global modes, stable spectra, Alfven eigenmodes [2] | growth rates over five orders, from no-wall to resistive-wall time scales [5] (secondary) | low-n global modes [7] | stable/unstable decision without eigenvalues; plasma response matrix [9,10] |
| Boundary | free boundary [3] | ideal and resistive 3D thin walls, coils [5,6] (secondary) | ? | free boundary via plasma plus vacuum response matrix [9]; 3D: ? |
| Walls and feedback | conducting structures and feedback design with STARWALL [4] | STARWALL thin-wall model [4,5] (secondary) | ? | ? |
| Local criteria | ? | ? | Mercier [7] | singular-surface crossing [9] |
| Coordinates | Boozer (secondary) | ? | ? | straight field line flux coordinates [9,10] |
| Derivatives, error bounds | none published | none published | none published | none published |
| Availability | closed | closed | Apache-2.0 [R1] | MIT within GPEC [R2,R3]; DCON3D: ? |

The P1e target is the union of the ideal rows, plus what no publication
reports: an error estimate or bound, or an explicit unavailable status, on
every reported number, derivatives of every observable with respect to
equilibrium and design parameters, and measured cost at a declared accuracy.
The resistive, viscous, flow and two-fluid rows of CASTOR3D are not ideal MHD
and enter only after the ideal gates (stage S8).

### Notation

B, J, p and rho are the equilibrium magnetic field, current density
(J = curl B / mu_0), pressure and mass density. mu_0 is the vacuum
permeability and gamma the adiabatic index. xi is the plasma displacement,
nu the outward unit normal of the plasma boundary, and n the toroidal mode
number. A perturbation proportional to exp(-i omega t) has eigenvalue
lambda = omega^2, and lambda < 0 means growth rate sqrt(-lambda). The unit of
frequency is the on-axis Alfven frequency omega_A = v_A0/R_0, with
v_A0 = B_0/sqrt(mu_0 rho_0) from the field and density on the magnetic axis
and R_0 the major radius of the axis. After discretization, A is the
Hermitian stiffness matrix (twice delta W) and M the mass matrix (twice the
kinetic energy), and A x = lambda M x.

### Model hierarchy

1. **M0 fixed boundary.** Static equilibrium without flow on nested 3D flux
   surfaces, potential energy [11,12]

   \[
   \delta W_p=\frac12\int\Big[\frac{|Q|^2}{\mu_0}
   -\xi^*\cdot(J\times Q)
   +\gamma p|\nabla\!\cdot\xi|^2
   +(\xi\cdot\nabla p)\,\nabla\!\cdot\xi^*\Big]dV,\qquad
   Q=\nabla\times(\xi\times B),
   \]

   which is real on an equilibrium because the force operator is
   self-adjoint, and kinetic energy \(\tfrac12\int\rho|\xi|^2dV\), with the
   boundary condition \(\nu\cdot\xi=0\). Three closures are required:
   gamma = 0 (no pressure perturbation from compression), gamma > 0
   (compressible, the CAS3D model [2]) and the incompressible limit. The
   perpendicular kinetic norm \(\rho|\xi_\perp|^2\) is a second option,
   because published growth rates use either norm. The norm changes growth
   rates, not the unstable count or marginal points. Toroidal harmonics
   couple within one mode family (n fixed modulo the number of field
   periods), and every family must be searched
   ([Local criteria and energy diagnostics](stability-flux-coordinates.md#local-criteria-and-energy-diagnostics)).
2. **M1 free boundary.** M0 plus the vacuum energy
   \(\delta W_v=\int|\delta B_v|^2/(2\mu_0)\,dV\) outside the plasma and the
   surface term on the plasma boundary [11,12], with either no wall (exterior
   to infinity), an ideal conducting wall of arbitrary 3D shape, or
   fixed-current coils.
3. **M2 resistive thin wall.** M1 with a thin 3D wall of finite
   conductivity: the plasma stays ideal and the wall currents add a
   first-order time derivative, so growth rates span the ideal (no-wall) to
   resistive-wall time scales [4,6]. The wall time tau_w is the slowest decay
   time of free currents in the wall without plasma.
4. **M3 local criteria.** Mercier and ideal ballooning on each flux surface
   [7,13,14], as diagnostics and as the high-mode-number limit that the
   global result must approach.

M0 to M3 are P1e. Resistive plasma, viscosity, flow and two-fluid terms
(stage S8) linearize the residual of
[nonlinear-resistive-mhd.md](nonlinear-resistive-mhd.md) instead of adding a
second stability model.

### Observables and acceptance tolerances

The internal column bounds the estimated discretization error: the
difference between the two finest levels of a refinement sequence that shows
the expected convergence rate, or an a posteriori estimate once one is
available. The reference column bounds the difference to a named reference.
Every tolerance is relative, with the absolute floor given where the
observable can cross zero. Passing a tolerance is necessary, not sufficient: the
status of a comparison follows from the
[rule for comparisons](error-control-strategy.md#comparison-of-two-results).

| Id | Observable | Internal | Against references |
|---|---|---|---|
| O1 | number of eigenvalues below -delta, delta = 1e-4 omega_A^2, per mode family (inertia of A + delta M) | exact; floating-point count until stage S4, certified after | exact where the reference states it |
| O2 | growth rate of the most unstable mode, units of omega_A | 1 % | analytic: 1e-4; published codes: 3 % for growth rates above 1e-2 omega_A, smaller ones recorded |
| O3 | marginal point: parameter value (beta, current, boundary coefficient) where the lowest eigenvalue crosses zero | 1 %, floor 1e-3 of the scan range | 2 %, same floor |
| O4 | discrete stable eigenvalues and continuum edges | 1e-3 | analytic: 1e-4; published codes: 1 % |
| O5 | spectral pollution: an eigenvalue that is not in the exact spectrum (where it is known) or that does not converge at the element's rate over three refinement levels | none | none |
| O6 | lowest eigenvalues of the plasma, vacuum and total boundary response matrices W_P, W_V, W_T, harmonics normalized as in [9] | 1e-3 | 2 % against DCON |
| O7 | Mercier criterion and ballooning eigenvalue per surface | 1e-3, floor 1e-3 of the largest magnitude on the profile | 1 %, same floor |
| O8 | resistive-wall-mode growth rate, units of 1/tau_w | 1 % | 3 % |
| O9 | derivatives of O2, O3 and O6 with respect to equilibrium and boundary parameters | tangent and adjoint agree to 1e-10; both agree with central finite differences (complex step on real-arithmetic paths) to 1e-6 | not applicable |
| O10 | wall time and peak memory to reach O2 at 1 % | measured | same hardware as the running comparators |

O1 counts below -delta because the continua accumulate at zero, and at
gamma = 0 the parallel displacements form a neutral subspace. When O7 shows a
locally unstable surface, the continuous problem has infinitely many unstable
modes and O1 grows under refinement. It is then reported with that status and
not as converged. A disagreement with a published or running code beyond
these bands is recorded as unresolved with its suspected cause. Tolerances are
not widened to absorb it.

### Formulation

- **Energy source.** One FortSym definition generates the primal, tangent and
  adjoint leaves. `gen/milca_symbolic_ideal.f90` holds the frozen-in energy of
  [ideal-map-3d.md](ideal-map-3d.md), from which the map, xi, GLL and
  current-sheet leaves are generated. `gen/gen_ideal_dw.f90` emits the
  Hermitian part of the Eulerian delta W (`dw_bernstein`), the adiabatic
  Lagrangian Hessian (`dw_lagrange`), the free-boundary vacuum and surface
  densities (`dw_vacuum`, `dw_surface`) and the five intuitive terms
  (`dw_intuitive`), wrapped by `milca_ideal_dw` for real and complex fields.
  FortSym proves symmetry of both forms, the 81 entries of the Hessian of the
  adiabatic frozen-in energy at the identity, the link between the two forms
  in a uniform medium, and the shear-Alfven and magnetosonic characteristic
  polynomial of the plane-wave matrix. These proofs do not involve the
  current and pressure-gradient terms, so `ideal_dw_pinch_equivalence_and_derivatives`
  integrates both forms on a force-balanced screw pinch with uniform current
  and checks their agreement, the gamma = 0 limit against the xi form, the
  equivalence with the intuitive form of delta W [12] and the tangent and
  adjoint leaves. Further independent checks: the identities repeated in
  SymPy and the reduction to Newcomb's cylinder Lagrangian [16].
- **Discretization.** The operator of [Structure](#structure) is assembled
  on the equilibrium's own mesh. The flux-coordinate oracle uses radial
  finite elements aligned with flux surfaces and Fourier harmonics in the two
  angles: the contravariant density normal to the surfaces continuous of
  degree p, the tangential densities discontinuous of degree p-1. This
  generalizes the hybrid elements of [1,12,15,23,24] and keeps the continua
  unpolluted (O5). Densities rather than physical components are the
  unknowns, and the harmonic window is wide on both sides of the resonance
  ([lessons/ideal-mhd-stability.md](lessons/ideal-mhd-stability.md)).
- **Equilibria.** Solved states of MILCA's lanes. Imported VMEC, GVEC, DESC
  and G-EQDSK states are seeds or adapters. The equilibrium force residual
  and its error enter the error ledger of every stability result.
- **Vacuum.** The exterior energy uses the Steklov-Poincare map of the
  boundary-element operators ([ideal-free-boundary.md](ideal-free-boundary.md)):
  exact to infinity, with an ideal wall or coils as additional boundaries.
  The thin resistive wall is a surface current potential on the wall,
  following the formulation published in [4].
- **Spectrum.** A real-shift LDL factorization of A - sigma M gives the
  number of eigenvalues below sigma by Sylvester's law of inertia, as in
  [s0-spectrum.md](s0-spectrum.md). Shift-invert Lanczos [8] gives the
  eigenpairs. W_P, W_V and W_T are Schur complements on the boundary
  harmonics. A complex Hermitian matrix H = H_r + i H_i has the real
  symmetric embedding [[H_r, -H_i], [H_i, H_r]], whose inertia is twice that
  of H.
- **Derivatives.** For a simple eigenvalue,
  \(\lambda'=x^H(A'-\lambda M')x/x^HMx\), where the prime is the
  derivative with respect to a parameter mu and A', M' come from the tangent
  leaves, including the shape derivative of the vacuum boundary-element map
  when the boundary moves. Derivatives through the equilibrium use the
  adjoint of the equilibrium residual, not the solver iterations. Marginal
  points are Newton roots of lambda(mu) = 0. Degenerate and crossing
  eigenvalues report a failed status instead of a derivative.
- **Certification.** The discrete claim is an interval bound on the inertia
  count and on isolated eigenvalues. Continuous claims are made only where a
  discretization bound exists. Elsewhere the status is certified-discrete
  with an empirical convergence estimate, stated as such.

### Stability of equilibria with islands

An equilibrium with islands is a root of a closure residual R(u; c) = 0 of
[island-equilibrium.md](island-equilibrium.md) (closures A: pressure
transport, B: prescribed profiles, C: Taylor regions, D: Ohm's law), not of
ideal force balance, so the ideal delta W of M0 is not defined on it. Its
linear stability uses the Jacobian K = -dR/du at the root with the
kinetic-energy mass matrix M, restricted to perturbations v that keep a
declared constraint class fixed. Two conventions occur:

\[
M\ddot v=-Kv:\quad Kv=\omega^2Mv,\ \text{unstable for }\omega^2<0;\qquad
M\dot v=-Kv:\quad Kv=-\gamma Mv,\ \text{unstable for }\operatorname{Re}\gamma>0 .
\]

The first holds when R is the gradient of an energy, so K is its Hessian and
symmetric. The second holds for dissipative closures. The class decides the
answer and is part of every result:

1. **Ideal limit:** along the ideal-limit sequence of
   [islands](island-equilibrium.md) the spectrum of each member is reported.
   Its limit is compared with M0 where the limit state has nested surfaces.
2. **Relaxed:** closure C, whose residual is the gradient of the multi-region
   relaxed energy with fluxes and helicity fixed per region. Negative
   eigenvalues of its Hessian predict instability [25,26].
3. **Tearing:** closure C with reconnection allowed at a declared resonant
   surface. For a force-free current sheet the stability boundary equals linear
   tearing theory [27], and a constrained current profile gives the saturated
   island [28].
4. **Dissipative:** closures A and D. K is not symmetric, so the growth rates
   are complemented by the resolvent norm of
   [Non-normal and resolvent analysis](#non-normal-and-resolvent-analysis).

O1 (inertia) applies to classes 2 and 3, O2 to all. Local criteria are
evaluated on the island's own flux surfaces: near the X-point field lines
bunch, and ballooning modes localized there are less stable than without the
island [29]. Pressure varying on a flux surface near X-lines drives currents
that are logarithmically singular in equilibria without stellarator symmetry
[30]. The equilibrium error ledger reports this before a stability result is
accepted.

| Id | Observable | Internal | Against references |
|---|---|---|---|
| OI1 | constraint class and the inertia of K + delta M within it, as O1 | exact | exact where stated |
| OI2 | tearing stability boundary, Delta' = 0 | 1e-3 of the scanned parameter | analytic: 1e-3 |
| OI3 | saturated island width, and whether K has a negative eigenvalue there | 1 % | 2 % against the small-Delta' scaling |
| OI4 | marginal point of relaxed-class modes | 1 % | 3 % against published marginal points |
| OI5 | ballooning eigenvalue on island flux surfaces, as O7 | 1e-3 | qualitative: localization at the X-point |
| OI6 | growth rates of tearing, ballooning and interchange modes in stellarators | 1 % | 3 % against published values |
| OI7 | OI1, O2 and O3 as the island width goes to zero | the nested spectrum of S1 within its O tolerances | not applicable |

The tolerances are MILCA's acceptance bands. The references state agreement,
not these numbers.

| Rung | Case | Reference | Observables | Equilibrium gate |
|---|---|---|---|---|
| RI1 | force-free slab current sheet | linear tearing theory [27] | OI1, OI2 | NN2 slab cases |
| RI2 | saturated tearing island, slab and cylinder | small-Delta' scaling [28]; G9 of [islands](island-equilibrium.md) | OI3 | G9 |
| RI3 | cylinder, then tokamak and stellarator, in the relaxed class | SPEC against M3D-C1 and Delta' in the cylinder [25]; against CAS3D and MISHKA-1 in tokamak and stellarator [26], published values only | OI1, OI4 | G2, G3 |
| RI4 | large-aspect-ratio tokamak with an equilibrium island | ballooning near the X-point [29]. [Order of the O and X phase as in the theory at low shear](../benchmarks/island-ballooning/README.md), the unstable X phase at high shear not reached | OI5 | G4 |
| RI5 | W7-A, QA and QH: tearing, ballooning and interchange on nested states | NIMSTELL, JOREK and CASTOR3D published growth rates [31] | OI6 | P1b E2 |
| RI6 | stellarator with edge islands at finite beta | none published; MILCA nested and island states for the same coils. [W7-X with 5/5 islands](../benchmarks/coil-box-w7x/README.md#ballooning-modes-in-the-edge-island): ballooning indicated at the O phase at 0.48 % beta, open below | OI1, OI5, OI7 | P1b E9 |

### Verification ladder

A rung starts after the earlier one passes or its failure is recorded.

| Rung | Case | Reference | Observables |
|---|---|---|---|
| R0 | algebraic identities of delta W: self-adjointness, equivalence of the two forms, the three gamma closures | FortSym proof, repeated in SymPy | - |
| R1 | homogeneous slab and cylinder | exact Alfven and slow continua and fast modes [12] | O4, O5 |
| R2 | screw pinch | Newcomb criterion [16], Suydam [12], external kink of the uniform-current cylinder, all in [linear-mhd-oracles.md](linear-mhd-oracles.md) and [ideal-free-boundary.md](ideal-free-boundary.md) | O1, O2, O7 |
| R3 | axisymmetric torus | Bussac internal kink, published PEST cases [17], DCON in GPEC run on the same input [R2]; toroidal Alfven gap and its eigenmodes | O1, O2, O4, O5, O6, O7 |
| R4 | low-shear stellarator, low-n and Mercier modes | TERPSICHORE published cases [7] and runs on the same VMEC input [R1] | O1, O2, O7 |
| R5 | stellarator configurations with published CAS3D inputs | CAS3D published results [1,2,3] where the published inputs suffice | O1, O2, O3, O4 |
| R6 | 3D tokamak, vertical and resistive wall modes | CASTOR3D and STARWALL published results [4,5,6] | O2, O8 |
| R7 | compact quasi-axisymmetric stellarator | published TERPSICHORE results [18]; DCON3D [10] if S0 finds it available | O1, O2, O6 |

A case whose published input data are incomplete is listed as not comparable,
not reconstructed from figures by fitting.

### Stages

| Stage | Content | Exit gate | Needs |
|---|---|---|---|
| S0 | confirm every secondary and ? entry of the reference matrix from full text; collect published inputs | matrix holds only full-text entries | - |
| S1 | global ideal spectrum of the D5 operator at solved axisymmetric and 3D map equilibria, O-grid reference mesh, adiabatic term | R1 to R3 against the oracles (cylinder kink, Solov'ev internal kink to 1e-4) and DCON and TERPSICHORE on the same states | - |
| S2 | free boundary on the same operator (boundary-element exterior); W_P, W_V, W_T; toroidal vacuum of the flux-coordinate oracle; stellarators in steps B1 to B3 of [realistic stellarators](#realistic-stellarators) | R2 external kink and marginal wall; R3 O6 against DCON; B1 to B3 | S1 |
| S3 | stellarator map equilibria and mode families | R4, R5 against TERPSICHORE and published CAS3D | S1, P1b E2 |
| S4 | certified two-sided eigenvalue bounds (Rayleigh-Ritz above, Lehmann-Goerisch or residual enclosure below) and interval inertia | O1 certified, O2 enclosed on R2, R3 | S1 |
| S5 | adjoint derivatives of growth rates and marginal points through the equilibrium for design, tolerances and inversion, steps MD4 to MD8 of the [derivative plan](differentiability.md#plan-for-magnetohydrodynamics) | O9; O3 as beta scans on R3, R5 | S1, S2 |
| S6 | error-controlled adaptivity of the mesh and the harmonic window (dual-weighted residuals) | the one-sided-window trap of the [lessons page](lessons/ideal-mhd-stability.md) detected automatically | S1 |
| S7 | ballooning; global-to-local limit; published Mercier profiles | O7 on R2 to R4 | S1 |
| S8 | resistive and viscous spectra from the visco-resistive Jacobian; thin resistive wall, flow and drifts in steps B4 to B6 | ideal limit equals S1; RM-B2 tearing; R6; B4 to B6 | S1, S2 |
| S9 | island states: K of the closure residual with M in a declared constraint class, compatible spaces without global surfaces. [Relaxed class done](equilibrium-mrxmhd.md#second-variation), the tearing boundary of the cylinder in RI3 within 0.2 %. [Ballooning limit on island surfaces done](stability-flux-coordinates.md#local-ballooning-limit) (OI5). [Growth rates of reduced MHD on island states](reduced-mhd-nn2.md#growth-rates) agree with tearing in a cylinder, and that of an unstable island state vanishes at the error field where the state ceases to exist. Open: the same state in JOREK or M3D-C1, RI4 at high shear | RI1 to RI4; OI7 on the nested limit; no pollution (O5) | S1, S8 |
| S9b | stellarators with islands | RI5 (also needs S8), RI6 | S9, S3 |
| S11 | stability report for an actual stellarator, step B7 | B7 | S2, S3, S8, P1b E4 |
| S10 | performance: supernodal and dense-front complex factors in FortSparse, matrix-free and block eigensolvers | O10 against TERPSICHORE and DCON at matched accuracy | S1 |

Within S1 and R3 the flux-coordinate oracle still needs published PEST cases,
DCON on the same input and Boozer-file input. Within S3 the flux-coordinate
lane reads VMEC states and runs TERPSICHORE on the same states, with the open
items of the [LHD benchmark](stability-benchmarks.md#lhd-fixed-boundary-benchmark-n--2-family), and
the map lane still needs 3D map states.
The full texts of [25] to [31] are read before the rung that uses them is
frozen.

### Realistic stellarators

**Target.** From coils, profiles and conductors of an actual stellarator, MILCA
returns for each mode family (toroidal harmonics that differ by multiples of
the number of field periods nfp) the growth rates of the most unstable modes
without a wall and with an ideal wall, each with its numerical uncertainty, and
with the real wall where these two do not decide.

#### Safe verdict

A report gives two results. The **safe verdict** decides whether a device counts
as stable. The **expected behaviour** adds effects whose size is not proven in
experiments on this type of device, and never enters the verdict.

| Effect | Acts mostly | Safe verdict |
|---|---|---|
| plasma edge | a fixed edge stabilizes | free edge, no wall |
| real wall | slows a mode, does not move the ideal limit | growth rate given next to the verdict |
| ideal modes with \(n\to\infty\) | most unstable ballooning limit | local ballooning equation on every surface |
| resistivity | destabilizes, for example tearing modes | included with the profile of the device |
| viscosity | slows modes | zero, or shown to change nothing |
| bootstrap current | either, through the equilibrium | included in the equilibrium |
| diamagnetic drift, thermal-ion kinetics, plasma rotation | mostly stabilizing | left out, expected behaviour only |
| fast ions | either | modes they drive are tested separately |
| kinetic ballooning | can be unstable below the ideal limit [61] | tested separately |
| nonlinear saturation | makes an unstable mode harmless | left out, expected behaviour only |

An ideal mode that grows makes the verdict unstable. Resistive modes with high
n are weakly unstable in most pressure gradients with unfavourable curvature,
so for them the report gives the growth rate at the resistivity of the device
and no yes or no.

The local ideal limit is pessimistic: W7-AS reached a beta above 3.4 % where
about 2 % was predicted. In LHD the highest beta seems to be set by an ideal
(1, 1) mode [62], which the global calculation at low n covers.

The fixed-edge results of this repository are comparisons of codes and no safe
verdict.

#### Bounds on the growth rate with a resistive wall

Take one static equilibrium with ideal plasma and a thin wall \(\Gamma_w\) with
surface conductance \(s=\sigma d\ge0\) (conductivity times thickness), which
may vary over the wall. Unknowns are the displacement \(\xi\) and the
tangential vector potential \(a\) on the wall, in the gauge without scalar
potential, where Ohm's law gives the wall current \(-s\lambda a\) for a
perturbation growing as \(e^{\lambda t}\). \(\delta W_v[\xi,a]\ge0\) is the
magnetic energy of the perturbed vacuum field, whose normal component follows
from \(\xi\) on the plasma edge and from \(a\) on the wall. A mode is a
\(\lambda\) at which

\[
Q_\lambda[\xi,a]=\delta W_p[\xi]+\delta W_v[\xi,a]
+\frac{\lambda}{2}\int_{\Gamma_w}s\,|a|^2\,dS
+\frac{\lambda^2}{2}\int\rho\,|\xi|^2\,dV
\tag{W1}
\]

has a stationary point other than zero.

1. Stiffness \(k\), wall dissipation \(d\ge0\) and mass \(m\ge0\) are Hermitian
   forms. An eigenvector gives \(m\lambda^2+d\lambda+k=0\) with real
   coefficients, so a complex \(\lambda\) has
   \(\mathrm{Re}\,\lambda=-d/(2m)\le0\). For \(m=0\) only the wall field is
   perturbed, \(k\ge0\) and \(\lambda=-k/d\le0\). Every unstable mode has a real
   growth rate.
2. For \(\lambda>0\) let \(\mu_j(\lambda)\) be the j-th eigenvalue of
   \(\min_a Q_\lambda\) in the norm \(\tfrac12\int\rho|\xi|^2dV\). By the min-max
   principle it increases with \(\lambda\), does not decrease with \(s\) and does
   not decrease when the trial space shrinks. If \(\mu_j(0^+)<0\), its zero is
   the growth rate \(\lambda_j\), otherwise \(\lambda_j=0\).
3. Each of these problems follows from the next by a larger \(s\) or a smaller
   trial space: no wall (\(s=0\)), the real wall, the real wall made ideal
   (\(a=0\) on the conductors, free in the ports), a closed ideal wall between
   the plasma and all conductors (no field beyond it), an immobile edge
   (\(\nu\cdot\xi=0\), no vacuum field). Hence

\[
\lambda_j^{\text{fixed edge}}\le\lambda_j^{\text{closed ideal wall}}\le
\lambda_j^{\text{real wall made ideal}}\le\lambda_j^{\text{real wall}}\le
\lambda_j^{\text{no wall}} .
\tag{W2}
\]

4. For \(\lambda\to0^+\) and bounded \(s\),
   \(\min_a(\delta W_v+\tfrac{\lambda}{2}\int s|a|^2dS)\to\inf_a\delta W_v\), the
   vacuum energy without a wall. The number of unstable modes with a resistive
   wall equals the number without a wall.

Three of these limits decide a case:

| No wall | Real wall made ideal | With the real passive wall |
|---|---|---|
| stable | stable | stable, no wall calculation needed |
| unstable | stable | unstable, slowed to the time scale of the wall: resistive wall mode, needs the wall calculation |
| unstable | unstable | unstable at least at the ideal-wall rate, in general on the time scale of the plasma |

For a wall without ports the closed ideal wall at its position gives the second
column. With ports it is only the best case, because a mode stable behind the
closed wall can still grow through the ports. A passive resistive wall slows a
mode and does not move the stability limit.

**Validity.** (W2) assumes the same equilibrium in all problems. It is not
proved for a resistive or viscous plasma, whose operator need not be symmetric.
Plasma flow, drifts, fast particles and feedback can stabilize below the
no-wall limit or destabilize. These cases are computed, not bounded.

#### Ingredients

| Ingredient | Needed because | State | Step |
|---|---|---|---|
| free-boundary equilibrium from coils at finite pressure, with bootstrap current | sets rotational transform, shear and pressure gradient at the edge | done for quasi-symmetric fields ([bootstrap current](bootstrap-current.md)), a stellarator with coils lacks a reference | B7 |
| moving plasma edge and 3D vacuum | external kink and edge modes | done, the family n0 = 0 for an ideal plasma and an ideal wall | B1, B2 |
| ideal wall | best case | done, scaled plasma edge or wall from a file | B3 |
| resistive wall with ports, coils as conductors | growth between the bounds | done for a thin wall with openings and separate parts and for shorted coils | B4, B5 |
| resistivity profile of the plasma | tearing modes, local layer width | done, power series in s | B2 |
| local ballooning limit | strictest ideal test at high n, the global solver covers low and medium n | done, against [COBRAVMEC](stability-benchmarks.md#local-ballooning-limit) | B0a |
| flow and diamagnetic drift | stabilization of wall modes, rotating modes, expected behaviour only | done for a resistive plasma and a flow along the symmetry angle | B6 |
| magnetic axis | the solver replaces a small tube around the axis by a rigid conductor, and core modes shift with its radius | done: the eigenvalues of LHD, W7-X and precise QA change by at most 0.2 % between a normalised flux of 1e-3 and 1e-5 in the tube | B0 |
| all mode families and converged harmonics | the fastest mode may be in any family | done, `n0 = -1` and `accuracy` of `mhd_stability` | B0 |
| magnetic islands and stochastic edge, as in an island divertor | no nested surfaces there | stability boundary with [relaxed regions](equilibrium-mrxmhd.md#second-variation) around the islands done, growth rates missing | S9b |

A linear calculation gives the limit and the growth rate, not the amplitude at
which a mode saturates or the loss of confinement.

#### Steps

The gates are the [reference cases](#reference-cases) below.

| Step | Content | Gates |
|---|---|---|
| B0 | done: rigid core small enough to have no effect, automatic convergence in cells, harmonics and mode families, input file and program for one equilibrium | L10, M4, M5, C1. Growth rates of the LHD, W7-A and precise QA and QH benchmarks unchanged within O2 under refinement of every setting |
| B0a | done: ideal ballooning equation for \(n\to\infty\) along field lines, largest growth rate over field line and ballooning angle | L6, M6, C5 |
| B1 | 3D vacuum energy matrix of the plasma edge for every mode family. [Done](stability-flux-coordinates.md#free-plasma-edge). Open: n0 = 0 with a resistive plasma or a resistive wall | L1, C4 |
| B2 | free plasma edge with this matrix. Done for an ideal and a resistive plasma | L1, L4, M1, M2, C1, C2, C3, P1 |
| B3 | ideal wall as second surface at a given distance or from a file. [Done](stability-flux-coordinates.md#free-plasma-edge) | L1, M2, C1, C4 |
| B4 | closed thin resistive wall: its currents as unknowns of the quadratic eigenproblem. [Done](stability-benchmarks.md#external-kink-with-a-resistive-wall) for n0 ≠ 0 with L2, L3, M2, M3 and the cylinder of C2 (d). Open: the tokamak of C2 (d) misses 3 % at a wall time of 1e2, WG4 | L2, L3, M2, M3, C2, WG2 and WG4 of the [wall model](wall-model.md#6-gates) |
| B5 | wall with ports and separate parts, resistive and ideal. [Done](stability-benchmarks.md#external-kink-with-a-resistive-wall) for n0 ≠ 0, with shorted coils. Open: feedback coils, N4 | M2, M3, C6 |
| B6 | equilibrium flow, diamagnetic drift, parallel viscosity, for the expected behaviour only. [Done](stability-flux-coordinates.md#resistive-modes) with L7, L8 and M7, C2 (e) in the [benchmarks](stability-benchmarks.md#tearing-mode-of-a-rotating-torus) | L7, L8, M7, C2 |
| B7 | report for a device: coils, profiles and conductors in, growth rates per family with uncertainty and the case of the table above out. [First report](stability-benchmarks.md#stability-report-for-precise-quasi-axisymmetric-coils) on precise quasi-axisymmetric coils. Open: a device whose measured limit is known, C1 and C2 on the same state | M1 to M6 on the device state, C1 and C2 on the same state |

B0, B0a and B1 are independent. B1 to B3 follow in order and give the best and the
worst case. B4 and B5 are needed for equilibria between them and for walls with ports.

**Rotating ellipse [59].** Two field periods, major radius 10 m, minor radius
1 m, q = 2 close to the edge, uniform resistivity, no viscosity. CASTOR3D gives
645 1/s with an ideal wall on the edge and 1696 1/s without a wall at
\(\eta=5\cdot10^{-5}\) Ohm m, and JOREK is 3.4 % and 3.5 % higher. At
\(5\cdot10^{-7}\) and below JOREK is more than twice as fast as CASTOR3D with and
without a wall, for an unknown reason. Gate: both CASTOR3D values at
\(5\cdot10^{-5}\) Ohm m within 5 %, and an own resolution study at the lower
resistivities, where the result is reported without a tolerance. If the
boundary and the profiles cannot be rebuilt from the report, the case is not
comparable.

#### Reference cases

A result is accepted after the four checks of the [roadmap](../ROADMAP.md#current-work-ordered-by-priority),
in this order: limiting case (L), second MILCA route (M), open-source code (C),
published result (P). Tolerances are those of [O1 to O8](#observables-and-acceptance-tolerances)
unless given here. Every run is refined until its own numerical error is below a
third of the tolerance. A miss is recorded with its cause and not fitted.

**Limiting cases.** Symbols: poloidal and toroidal mode numbers m and n, cylinder
of length \(2\pi R_0\), plasma radius \(r_0\), axial field \(B_0\), safety factor
\(q_0\) on the axis, growth rate \(\gamma\),
\(\tau_A=\sqrt{\mu_0\rho}\,R_0/B_0\), wall radius \(r_w\), thickness \(d\) and
resistivity \(\eta_w\), \(\tau_w=\mu_0r_wd/(2\eta_w)\), \(\Delta=m-nq_0\) with
m > 0, \(x=(r_0/r_w)^{2m}\). For uniform current up to \(r_0\), a thin wall and
large aspect ratio [63, (21)]

\[
\frac{(\gamma\tau_A)^2q_0^2}{2\Delta^2}=\frac1\Delta-\frac1{1-xg},\qquad
g=\frac{\gamma\tau_w}{\gamma\tau_w+m}.
\tag{L}
\]

\(g=0\) is the case without a wall and \(g=1\) the ideal wall. Without inertia
\(\gamma\tau_w=m(1-\Delta)/(x-1+\Delta)\).

| Id | Limit | Reference | Passed when |
|---|---|---|---|
| L1 | free edge without a wall and with an ideal wall | (L) with \(g=0\) and \(g=1\). Case of [63]: (m, n) = (2, 1), \(R_0\) = 10 m, \(r_0\) = 0.8825 m, \(q_0\) = 1.1, uniform density. Then \(\gamma\tau_A\) = 0.386 without a wall and the marginal wall is at \(r_w\) = 1.569 m. For m = 1 and \(nq_0\) = 0.5 it is at \(\sqrt2\,r_0\) | 1 % after extrapolation in \((nr_w/R_0)^2\), which (L) neglects |
| L2 | resistive wall | (L) for the case of L1 with \(r_w\) = 1.2 m, where \(\gamma\tau_w\) = 1.04 without inertia. Scan \(\tau_w/\tau_A\) from 1 to 1e4 | 1 % after the same extrapolation |
| L3 | eigenmodes of the wall alone | long cylindrical shell: \(\gamma=-m/\tau_w\) | order of the discretisation |
| L4 | tearing mode and resistive kink, fixed and free edge | layer dispersion relation of [linear-mhd-oracles.md](linear-mhd-oracles.md#waves-and-resistive-rates) with the outer solution for the given edge: \(\gamma\propto\eta^{3/5}\) at small \(\Delta'\), \(\eta^{1/3}\) for the (1, 1) mode at ideal marginality | rate within 1 % at the smallest \(\eta\), deviation falling with \(\eta\) |
| L5 | large aspect ratio | torus and bent stellarator approach the cylinder as \((a/R_0)^2\). Internal kink of Bussac [35] | slope 2, marginal \(\beta_p\) as in R3 |
| L6 | infinite n | ballooning boundary of the s-alpha model, Mercier and Suydam criteria | O7 |
| L7 | uniform flow | an axial flow V of the whole cylinder shifts the frequency by \(kV\), with \(k\) the axial wave number, and leaves \(\gamma\) unchanged, without a wall or with an ideal wall | rounding |
| L8 | diamagnetic drift | \(\gamma^2=\gamma_I^2-\omega_{*i}^2/4\) with the ideal rate \(\gamma_I\) and the ion drift frequency \(\omega_{*i}\), marginal at \(\gamma_I=\omega_{*i}/2\) [64] | 1 % for a mode narrow against the pressure gradient length |
| L9 | force-free slab and cylinder with islands | \(\Delta'=0\) as stability boundary [27], small-\(\Delta'\) island width [28]. Cylinder of [25]: \(R_0\) = 10, a = 1, \(q=q_0[1+(r/r_0)^2]\), \(r_0\) = 0.81 a, no pressure, (2, 1) marginal at \(q_0\) = 1.01, (1, 1) at \(q_0\) = 1 | OI2, OI3 |
| L10 | vacuum field without plasma current and pressure | \(\delta W\ge0\), so no mode grows for any edge, wall or resistivity | O1 = 0 in every family |

**Second MILCA route.** Each line states what the two routes share, because a common
part is not tested.

| Id | Comparison | Passed when | Shared |
|---|---|---|---|
| M1 | resistive solver at \(\eta\to0\) without viscosity against the ideal solver, for an ideally unstable mode of the cylinder, W7-A, QH and precise QA, fixed and free edge | \(\gamma(\eta)-\gamma(0)\propto\eta\) over two decades and the extrapolated rate within 1e-3. An ideally stable case has \(\gamma\to0\) with the exponent of L4 | ideal energy, equilibrium |
| M2 | ideal wall at the edge against the fixed edge, wall at infinity against no wall, \(\sigma d\to\infty\) against the ideal wall, \(\sigma d\to0\) against no wall, ports closed against the closed wall | 1e-3 | plasma energy |
| M3 | bounds (W2) and equal number of unstable modes with a resistive wall and without a wall, for an ideal plasma | exact | plasma energy |
| M4 | axisymmetric equilibrium in the stellarator solver against the tokamak solver, with one, two and five field periods assigned to it. [Done](stability-benchmarks.md#axisymmetric-torus-in-the-stellarator-solver) | uncoupled n, same spectrum within O2 | ideal energy |
| M5 | flux-coordinate solver against the Hessian of the map lane, and PEST, Boozer and Hamada angles against each other. [Done](stability-benchmarks.md#hessian-of-the-map-energy) | O2 on an axisymmetric torus, the same energy for the same displacement on precise QA, whose lowest eigenvalue has no limit in n | equilibrium and physics only |
| M6 | global growth rate at rising n against the local ballooning equation | approached from below, for axisymmetry with a difference proportional to 1/n | equilibrium |
| M7 | flow, drift and parallel viscosity switched off one by one against the static solver | rounding | everything else |
| M8 | eigenvalue against the linear phase of the nonlinear visco-resistive run from a small perturbation | 1 % in \(\gamma\), same dominant harmonics | equations and equilibrium |
| M9 | island state at island width \(\to0\) against the nested state | OI7 | equilibrium residual |
| M10 | derivative of a growth rate from the eigenvector against central differences of re-solved equilibria | second order in the step | solver |

**Open-source codes, linear runs.** All codes read the same VMEC++ file, or for an
axisymmetric case the same profiles. The record holds revision, input and the measured
growth over time.

| Id | Code and common model | Cases | Rules and tolerance |
|---|---|---|---|
| C1 | TERPSICHORE [R1], ideal MHD, fixed edge and ideal wall | LHD, W7-X variant [43], precise QA at 1 %, free edge with walls at 1.1 to 3 times the edge | 3 %. Same harmonic table in both codes, then both tables enlarged until each value changes by less than 1 %. The no-wall case is a wall at 3 with a growing table |
| C2 | M3D-C1 [R11], linear, one fluid, full MHD with resistivity and viscosity | (a) W7-A (2, -1) tearing mode at 1.938e-6 Ohm m, where MILCA and CASTOR3D agree. (b) Precise QA at 1 %, \(\eta\) and \(\nu\) of the [recorded table](stability-benchmarks.md#quasi-axisymmetric-resistive-modes). (c) Rotating ellipse with an ideal wall on the edge at 5e-5, 5e-6 and 5e-7 Ohm m. (d) Resistive wall: case of L2, then the same tokamak in both codes. (e) Ion drift and gyroviscosity on (a) | 3 % at \(\gamma>10^{-2}\omega_A\). (a) passes before (b) is judged. 8, 16 and 32 toroidal planes per field period until the rate changes by less than 1 %. \(\gamma\) is read only where the logarithmic derivative is constant within 1 % over three growth times, in every harmonic of the mode |
| C3 | JOREK [R9], linear phase, reduced MHD for stellarators | W7-A tearing at 1.938e-6 and 1.938e-5 Ohm m, W7-A ballooning n = 10, rotating ellipse at 5e-5 Ohm m | 5 %, since the reduced model drops the compression of the field. Below 5e-6 Ohm m on the ellipse without a tolerance |
| C4 | GPEC and DCON [R2, R3], ideal MHD. [Done](stability-benchmarks.md#vacuum-matrix-and-beta-limit-against-dcon-and-gpecjl) | vacuum matrix with and without a wall on the Solov'ev torus of [58] (major radius 1 m, minor radius 0.33 m, elongation 1.6, q = 1.9 on the axis, n = 1, m from -15 to 15) and on the W7-X edge for all three mode families. Tokamak no-wall and ideal-wall beta limit | vacuum eigenvalues 1e-3, beta limit 1 % |
| C5 | COBRAVMEC, local ideal ballooning | done, [results](stability-benchmarks.md#local-ballooning-limit) | O7 |
| C6 | ThinCurr [67, R12], thin conductors without plasma. [Done](stability-benchmarks.md#thin-conductors-against-thincurr) | first 100 decay times of a plate, a cylinder and a torus, then a torus with one port and a wall in two parts. Response of a loop to a coil at 1 kHz | 1 % and second order in the triangle size |
| C7 | SPEC [R13], relaxed regions | L9 and the tokamak of P3 | OI4 |

The rotating ellipse decides between two references. Below 5e-6 Ohm m JOREK and
CASTOR3D differ by more than a factor of 2, so MILCA and M3D-C1 are compared there
with each other, and their common value is set against both.

**Published results with complete input.**

| Id | Source | Case and value | Passed when |
|---|---|---|---|
| P1 | CASTOR3D in [59] | rotating ellipse, see below | 5 % at 5e-5 Ohm m |
| P3 | CAS3D in [26] | circular tokamak, \(R_0/a\) = 4, \(p=p_0(1-\Psi)^2\), \(q=1.2+4.3\,\Psi^\Gamma\) with the normalized poloidal flux \(\Psi\), mode (5, -4): marginal \(2\mu_0p_0/B_0^2\) = 0.035 for \(\Gamma\) = 3 and 0.0375 for \(\Gamma\) = 5 | 3 %, no eigenvalue is compared |
| P4 | CASTOR3D and NIMSTELL in [56] | W7-A tearing and ballooning, QH interchange, [done](stability-benchmarks.md#w7-a-tearing-and-ballooning-modes) | repeated after every change of the solver |

**Published results without complete input.** They show a trend and pass or fail nothing.

| Source | Missing | Replaced by |
|---|---|---|
| CAS3D, two modes of the W7-X variant [43] | formula of the kinetic norm. The kinetic energy and \(\int(\xi\cdot\nabla s)^2dV\) give [other ratios](stability-benchmarks.md#w7-x-low-iota-high-mirror-variant-n--2-family) of the two eigenvalues | C1 |
| CASTOR3D with drift, flow and parallel viscosity in a quasi-axisymmetric stellarator [60] | boundary and profiles as numbers. Rates only in figures | L7, L8, M7, C2 (e) |
| CASTOR3D with drift in tokamaks and a helical core [64] | rotational transform and density only as figures | L8 |
| MARS-F and CarMa, resistive wall mode of a circular tokamak [65] | pressure and safety factor only as figures | L2, C2 (d) |
| STARWALL, wall with holes around a tokamak plasma [4] | wall and equilibrium as numbers | M2, M3, C6 |
| GENE, kinetic ballooning in W7-X, unstable from about 1 % beta against 3 % in ideal MHD [61] | equilibrium file | limit of vanishing drift and gyroradius against B0a, then an open gyrokinetic code on a public W7-X state |
| W7-AS: average beta 3.4 %, CAS3D finds no unstable mode above 2.5 % [66] | coil currents and profiles as numbers | plausibility of the report of B7 |

#### Own public cases

These cases replace published ones without complete input. Boundary, profiles, wall and
settings of every code are stored as numbers in
[milca-benchmark-data](https://github.com/itpplasma/milca-benchmark-data). A case counts
as verified when two codes with different discretisations agree within the tolerance
and the limits hold. A case with MILCA alone counts as unverified beyond its limits.

| Id | Case | Replaces | Compared with |
|---|---|---|---|
| N1 | rotating ellipse with own boundary: \(R_0\) = 10 m, a = 1 m, two field periods, q = 2 close to the edge, uniform resistivity from 5e-5 to 5e-8 Ohm m | [59], if its boundary cannot be rebuilt | M3D-C1 with an ideal wall on the edge, JOREK, M1 |
| N2 | precise QA at 1 % beta with a density and an ion temperature profile, uniform toroidal flow and parallel viscosity, each switched on alone | [60], [64] | M3D-C1 for each term that its model contains, L7, L8, M7 |
| N3 | circular tokamak with analytic pressure and safety factor, closed resistive wall at 1.3 a | [65] | M3D-C1, L2, bounds (W2) |
| N4 | the plasma of N3 and of the precise QA in a torus with one port, then with one feedback coil | [4] | ThinCurr for the conductors without plasma, M2 and M3 with plasma |
| N5 | public W7-X state with analytic density and temperature profiles, beta scan | [61] | GX [R14] on the same flux tube with kinetic electrons, local ideal ballooning limit. GENE-X [R15] at small gyroradius as second code, see below |

**Codes for N5.** GX solves the local linear problem with full gyroradius effects,
reads VMEC files and ships a kinetic ballooning case for a circular tokamak. Its shipped
W7-X case is electrostatic, so the finite-beta W7-X run starts from the tokamak case.
GENE-X is global and keeps the gyroradius only in the long-wavelength limit. It is
compared at \(k_\perp\rho_i\ll1\), first on the circular tokamak. For W7-X at finite beta
it needs the field of the equilibrium through its FLARE interface, because its built-in
stellarator fields are vacuum fields. Both runs use \(\delta B_\parallel\), which is off by
default in both codes.

#### Defects in comparison codes

A disagreement that remains after refinement is traced to its cause in MILCA or in the
comparison code (TERPSICHORE, M3D-C1, JOREK, GPEC, COBRAVMEC, ThinCurr, SPEC). MILCA is
checked first.

1. Reduce the case until a limit (L) or a third code decides which side is wrong.
2. Separate resolution, model difference and defect. Only a defect is changed in the code.
3. Fix a confirmed defect in our fork with the smallest change and a test that fails
   without it.
4. Send the fix upstream as a pull request under the rules of that project. Without a
   known fix, file an issue with the reproducer.
5. Until it is merged, the comparison names the revision and the fix it ran with, and
   gives the result without the fix beside it.

A fix is never chosen to match MILCA. Its reason is the equation the code states to solve.
No code is taken from the comparison code into MILCA.

### Sources

1. C. Schwab, Phys. Fluids B 5, 3195 (1993).
2. C. Nührenberg, Phys. Plasmas 6, 137 (1999).
3. C. Nührenberg, Nucl. Fusion 56, 076010 (2016),
   doi:10.1088/0029-5515/56/7/076010.
4. P. Merkel and E. Strumberger, arXiv:1508.04911 (2015).
5. E. Strumberger and S. Günter, Nucl. Fusion 57, 016032 (2017),
   doi:10.1088/0029-5515/57/1/016032.
6. S. Günter, E. Strumberger, P. Merkel and M. Sempf, Phys. Plasmas 15,
   056110 (2008), doi:10.1063/1.2884579.
7. G. Y. Fu, W. A. Cooper, R. Gruber, U. Schwenn and D. V. Anderson,
   Phys. Fluids B 4, 1401 (1992), doi:10.1063/1.860100.
8. N. Nakajima, M. Okamoto and J. Chen, Comput. Phys. Commun. 113, 1 (1998),
   doi:10.1016/S0010-4655(98)00078-2.
9. A. H. Glasser, Phys. Plasmas 23, 072505 (2016), doi:10.1063/1.4958328.
10. A. H. Glasser, Phys. Plasmas 32, 082504 (2025), doi:10.1063/5.0274154.
11. I. B. Bernstein, E. A. Frieman, M. D. Kruskal and R. M. Kulsrud,
    Proc. R. Soc. A 244, 17 (1958).
12. J. P. Goedbloed and S. Poedts, *Principles of Magnetohydrodynamics*,
    Cambridge University Press (2004); J. P. Freidberg, *Ideal MHD*,
    Cambridge University Press (2014).
13. C. Mercier, Nucl. Fusion Suppl. 2, 801 (1962).
14. J. W. Connor, R. J. Hastie and J. B. Taylor, Phys. Rev. Lett. 40, 396
    (1978).
15. R. Gruber and J. Rappaz, *Finite Element Methods in Linear Ideal
    Magnetohydrodynamics*, Springer (1985).
16. W. A. Newcomb, Ann. Phys. 10, 232 (1960).
17. R. C. Grimm, R. L. Dewar and J. Manickam, J. Comput. Phys. 49, 94
    (1983), doi:10.1016/0021-9991(83)90116-X.
18. W. A. Cooper et al., Comput. Phys. Commun. 141, 55 (2001),
    doi:10.1016/S0010-4655(01)00396-4.
19. D. V. Anderson, W. A. Cooper, R. Gruber, S. Merazzi and U. Schwenn,
    in *Scientific Computing on Supercomputers II*, Springer (1990),
    doi:10.1007/978-1-4613-0659-7_8.
20. M. Landreman and R. Jorge, J. Plasma Phys. 86, 905860510 (2020),
    doi:10.1017/S002237782000121X, arXiv:2006.14881.
21. V. D. Shafranov and E. I. Yurchenko (1968), large-aspect-ratio form
    r B0^2 (q'/q)^2/(8 mu0) + p'(1 - q^2) > 0 as given in C. B. Forest,
    *Classic Problems in MHD*, lecture 23, eq. (23.37),
    https://magnetohydrodynamics.physics.wisc.edu/lecture23.html.
22. M. Landreman, arXiv:2609.26742 (2026). The evaluation in MILCA is in
    [nested-oracles.md](nested-oracles.md).
23. D. N. Arnold, R. S. Falk and R. Winther, Acta Numer. 15, 1 (2006),
    doi:10.1017/S0962492906210018.
24. A. Buffa, G. Sangalli and R. Vázquez, Comput. Methods Appl. Mech. Eng.
    199, 1143 (2010), doi:10.1016/j.cma.2009.12.002.
25. A. Kumar, Z. Qu, M. J. Hole, A. M. Wright, J. Loizu, S. R. Hudson et
    al., Plasma Phys. Control. Fusion 63, 045006 (2021),
    doi:10.1088/1361-6587/abdbd0.
26. A. Kumar, C. Nührenberg, Z. Qu, M. J. Hole, J. Doak, R. L. Dewar et
    al., Plasma Phys. Control. Fusion 64, 065001 (2022),
    doi:10.1088/1361-6587/ac53ee.
27. J. Loizu and S. R. Hudson, Phys. Plasmas 26, 030702 (2019),
    doi:10.1063/1.5091765.
28. J. Loizu, Y.-M. Huang, S. R. Hudson, A. Baillod, A. Kumar and Z. S. Qu,
    Phys. Plasmas 27, 070701 (2020), doi:10.1063/5.0009110.
29. C. C. Hegna and J. D. Callen, Phys. Fluids B 4, 3031 (1992),
    doi:10.1063/1.860414.
30. A. H. Reiman, Phys. Plasmas 23, 072502 (2016), doi:10.1063/1.4954900.
31. S. Patil, C. Sovinec, R. Ramasamy and N. Nikulsin, Phys. Plasmas 33,
    113901 (2026), doi:10.1063/5.0351043.
32. W. Kerner, J. P. Goedbloed, G. T. A. Huysmans, S. Poedts and
    E. Schwarz, J. Comput. Phys. 142, 271 (1998),
    doi:10.1006/jcph.1998.5910.
33. R. Gruber et al., ERATO stability code, Comput. Phys. Commun. (1981),
    doi:10.1016/0010-4655(81)90013-8.
34. J. P. Freidberg, *Ideal MHD* (Cambridge University Press, 2014).
35. M. N. Bussac, R. Pellat, D. Edery and J. L. Soule, Phys. Rev. Lett. 35,
    1638 (1975), Eqs. (3)-(4).
36. L. N. Trefethen, *Spectral Methods in MATLAB* (SIAM, 2000), Program 29.
37. M. Puchmayr, *Magnetohydrodynamic stability analysis of non-axisymmetric
    tokamak plasmas using the linear visco-resistive stability code CASTOR3D*,
    PhD thesis (2024), https://d-nb.info/1321646607.
38. B. A. Carreras, V. E. Lynch, K. Ichiguchi, M. Wakatani and T. Tatsuno,
    Phys. Plasmas 8, 990 (2001), doi:10.1063/1.1349877.
39. G. Y. Fu, L. P. Ku, W. A. Cooper, S. H. Hirshman, D. A. Monticello,
    M. H. Redi, A. Reiman, R. Sanchez and D. A. Spong, Phys. Plasmas 7, 1809
    (2000), doi:10.1063/1.874002.
40. M. H. Redi, A. Diallo, W. A. Cooper, G. Y. Fu, C. Nührenberg, N. Pomphrey,
    A. H. Reiman and M. C. Zarnstorff, Phys. Plasmas 7, 2508 (2000),
    doi:10.1063/1.874090.
41. S. Patil, C. Sovinec, R. Ramasamy and N. Nikulsin, Phys. Plasmas 33,
    113901 (2026), doi:10.1063/5.0351043, p. 113901-5.
42. Y. Nakamura, K. Matsumoto, M. Wakatani, S. A. Galkin, V. V. Drozdov,
    A. A. Martynov, Yu. Yu. Poshekhonov, K. Ichiguchi, L. Garcia,
    B. A. Carreras, C. Nührenberg, W. A. Cooper and J. L. Johnson,
    Comparison of the calculations of the stability properties of a
    specific stellarator equilibrium with different MHD stability codes,
    report PPPL-3092 (1995).
43. C. Nührenberg, Phys. Plasmas 3, 2401 (1996), doi:10.1063/1.871924.
44. W. D. D'haeseleer, W. N. G. Hitchon, J. D. Callen and J. L. Shohet,
    Flux Coordinates and Magnetic Field Structure (Springer, Berlin, 1991),
    Sects. 6.1, 6.6 and 6.8.
45. E. Lanti et al., Comput. Phys. Commun. 251, 107072 (2020),
    doi:10.1016/j.cpc.2019.107072, arXiv:1905.01906.
46. A. Mishchenko et al., Comput. Phys. Commun. 238, 194 (2019),
    doi:10.1016/j.cpc.2018.12.002, arXiv:1811.05346.
47. A. Bottino and E. Sonnendrücker, J. Plasma Phys. 81, 435810501 (2015),
    doi:10.1017/S0022377815000574.
48. N. Tronko, A. Bottino and É. Sonnendrücker, Phys. Plasmas 23, 082505
    (2016), doi:10.1063/1.4960039, arXiv:1604.03538.
49. R. Kleiber et al., Comput. Phys. Commun. 295, 109013 (2024),
    doi:10.1016/j.cpc.2023.109013.
50. F. Holderied, S. Possanner and X. Wang, J. Comput. Phys. 433, 110143
    (2021), doi:10.1016/j.jcp.2021.110143.
51. A. Könies et al., Nucl. Fusion 58, 126027 (2018),
    doi:10.1088/1741-4326/aae4e6.
52. D. A. Spong, E. D'Azevedo and Y. Todo, Phys. Plasmas 17, 022106 (2010),
    doi:10.1063/1.3313818.
53. P. J. Catto, E. A. Tolman and F. I. Parra, J. Plasma Phys. 89,
    905890106 (2023), doi:10.1017/S0022377822001301.
54. N. Nikulsin et al., Phys. Plasmas 29, 063901 (2022),
    doi:10.1063/5.0087104, arXiv:2201.12033.
55. M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022),
    doi:10.1103/PhysRevLett.128.035001, arXiv:2108.03711.
56. S. Patil et al., Phys. Plasmas 33, 113901 (2026), doi:10.1063/5.0351043.
57. M. Landreman, S. Buller and M. Drevlak, Phys. Plasmas 29, 082501 (2022),
    doi:10.1063/5.0098166.
58. J. Halpern, N. Logan, C. Nührenberg, E. Paul and C. Paz-Soldan,
    arXiv:2610.00536 (2026): the 3D vacuum matrix of [R3].
59. S. Kocbay, *No-Wall Boundary Condition for Stellarators*, report IPP
    2026-23 (2026), Sect. 4.3 and Table 4.3,
    https://pure.mpg.de/rest/items/item_3738087_2/component/file_3738088/content.
60. E. Strumberger, J. Puchmayr and F. Hindenlang, J. Plasma Phys. 91, E157
    (2025), doi:10.1017/S0022377825101013.
61. P. Mulholland, K. Aleynikova, B. J. Faber et al., *Enhanced transport at
    high plasma pressure and sub-threshold kinetic ballooning modes in
    Wendelstein 7-X*, arXiv:2306.03694 (abstract).
62. A. D. Turnbull, *Basis and applicability of beta limits to compact
    stellarators*, ARIES-CS project meeting, 15 September 2005,
    https://ncsx.pppl.gov/ARIES/ARIES_2005/2005_Pres/Turnbul_%20ARIES_05.pdf.

63. N. M. Ferraro, S. C. Jardin, L. L. Lao, M. S. Shephard and F. Zhang, Phys.
    Plasmas 23, 056114 (2016), doi:10.1063/1.4948722.
64. E. Strumberger, S. Günter, K. Lackner and J. Puchmayr, J. Plasma Phys.
    89, 905890309 (2023), doi:10.1017/S0022377823000508.
65. A. Portone, F. Villone, Y. Liu, R. Albanese and G. Rubinacci, Plasma Phys.
    Control. Fusion 50, 085004 (2008),
    doi:10.1088/0741-3335/50/8/085004.
66. A. Weller et al., Plasma Phys. Control. Fusion 45, A285 (2003).
67. C. Hansen et al., *ThinCurr: An open-source 3D thin-wall eddy current
    modeling code for the analysis of large-scale systems of conducting
    structures*, arXiv:2412.14962 (2024).

Open-source comparators, studied and run, no code taken from them. Each
comparison records the revision it ran.

- R1. TERPSICHORE, Apache-2.0, https://gitlab.epfl.ch/spc/public/terpsichore.
  The LHD runs use the mirror https://github.com/krystophny/terpsichore at
  the head of pull request 5: tag 1.2 with bounds repairs of the equilibrium
  input and the tangential part of the perpendicular kinetic energy, which is
  zero in tag 1.2. With the reduced kinetic energy it gives the eigenvalues of
  tag 1.2 to 2e-5 (LHD) and 1e-3 (QA).
- R4. VMEC++, MIT, https://github.com/proximafusion/vmecpp, run at
  8ae32bc4387a9af5cfac22de05d5ca175847b127.
- R5. booz_xform, MIT, https://github.com/hiddenSymmetries/booz_xform, run as
  the PyPI package 0.1.0.
- R6. GVEC, MIT, https://gitlab.mpcdf.mpg.de/gvec-group/gvec, run as pygvec
  1.5.2.dev192+gdb4446312 of the fork https://github.com/itpplasma/gvec.
- R2. GPEC (Fortran, includes DCON), MIT,
  https://github.com/PrincetonUniversity/GPEC.
- R3. GPEC (Julia), MIT, https://github.com/OpenFUSIONToolkit/GPEC.
- R7. STELLGAP, MIT, https://github.com/ORNL-Fusion/Stellgap, run at
  9be3aa959bb36bd8c47e8598b6ed283e57a45336.
- R8. ALFVEX (formerly FAX), MIT, https://github.com/uwplasma/ALFVEX.
- R9. JOREK (including JOREK3D), LGPL-3.0,
  https://github.com/iterorganization/JOREK.
- R10. AGNI, MIT, https://github.com/rahulgaur104/AGNI.
- R11. M3D-C1, BSD-3-Clause-LBNL,
  https://github.com/PrincetonUniversity/M3DC1.
- R12. ThinCurr in the Open FUSION Toolkit, LGPL-3.0,
  https://github.com/OpenFUSIONToolkit/OpenFUSIONToolkit.
- R13. SPEC, MIT, https://github.com/PrincetonUniversity/SPEC.
- R14. GX, MIT, https://bitbucket.org/gyrokinetics/gx, read at 3865a53.
- R15. GENE-X, MPL-2.0, https://gitlab.mpcdf.mpg.de/phoenix-public/genex, read
  at 7e00e13, with its geometry library PARALLAX,
  https://gitlab.mpcdf.mpg.de/phoenix-public/parallax, read at d133eff.

STARWALL is used only through [4]. Its public repository,
https://github.com/iterorganization/STARWALL, is empty as of December 2026.
