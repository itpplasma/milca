# Stability, response and bifurcation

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
   ([Local criteria and energy diagnostics](#local-criteria-and-energy-diagnostics)).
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
observable can cross zero.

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

### Flux-coordinate oracle

**Cylinder.** `milca_ideal_cylinder` assembles the stiffness (Eulerian
form) and mass of a periodic screw pinch for one pair exp(i(m theta +
kz z)). The unknowns are the contravariant densities X = r xi_r in the
B-spline space S_p (FortFEM `evaluate_bspline_basis`) and T = xi_theta,
Z = r xi_z in its derivative space S_(p-1). Interior knots of multiplicity p
make this the hybrid pair, continuous X and discontinuous T and Z. X vanishes
on the axis and wall, Z on the axis, T on the axis unless |m| = 1. The
physical components come from a generated leaf. In the limit Btheta = r,
Bz -> 0, |kz| -> infinity the fixed-wall m = 1 kink has omega^2 -> -3, an
analytic reference for the growth rate. The perpendicular kinetic
norm leaves the parallel displacement without inertia and needs
field-aligned components.

**General flux coordinates.** `milca_ideal_flux` takes any nested chart
x(rho, theta, zeta) with its first and second derivatives, the toroidal flux
per radian psi(rho), iota(rho), the jets of a stream function lambda and
p(rho), with

  B = grad psi x grad(theta + lambda) + iota grad zeta x grad psi,

so that VMEC, Boozer and PEST coordinates all fit. The unknowns are the
contravariant densities D^u = sqrt(g) xi^u of one mode family on the hybrid
radial pair. `gen/gen_ideal_flux.f90` emits B, grad B, grad p, the linear map
T from density jets J to (xi, grad xi) and the coefficient matrix C of the
Eulerian form, so that the stiffness integrand is J^H T^T C T J. Harmonics
couple through the angular Fourier coefficients of T^T C T on a uniform angle
grid. The identities div B = 0 and sqrt(g) div xi = d_u D^u are checked
numerically to rounding.

**Toroidal input.** `milca_ideal_flux_tokamak` turns a poloidal-flux grid
(G-EQDSK) into a chart, with rho = sqrt(psin/psin_wall) and the PEST or Hamada
straight-field-line angle of `milca_vacuum_surfaces`, or the geometric angle
with lambda = theta_PEST - theta. R, Z, the toroidal shift and lambda are
Fourier series whose coefficients, divided by rho^k with k = min(m, 2 - mod(m, 2))
(for lambda k = mod(m, 2)) to keep the parity of m, are fitted by quintic B-splines in s = rho^2. The
equilibrium error of EQDSK input is set by the spacing of the flux grid. The
near-marginal toroidal internal kink needs radial cells concentrated at the
q = 1 radius: on uniform meshes the eigenvalue keeps falling under
refinement. Its large-aspect-ratio reference is the Bussac growth rate as
printed in Bussac et al., Phys. Rev. Lett. 35, 1638 (1975), not twice it,
evaluated on the same q profile.

**Hard core.** With edges(0) > 0 the domain is an annulus around a rigid
conducting core: X vanishes on the core and T, Z are free there (hard-core
Z-pinch of [12], Sect. 11.4.4).

**Cylinder free boundary.** The edge density X(a) is free and the vacuum adds

  2 delta W_V = -(a/mu) F_a^2 G |xi_r(a)|^2

per unit 4 pi^2 R0, with G = phi/phi' at the edge from modified Bessel
functions (conducting wall at b, or decay to infinity). On the
uniform-current case with q = 0.5
([ideal-free-boundary.md](ideal-free-boundary.md#independent-cylindrical-external-kink),
`ideal_cylinder_free`) the rigid m = 1 displacement is exactly representable
in the hybrid space and has the analytic plasma-plus-vacuum quotient
q^2 - 1 + f (q - 1)^2. The lowest eigenvalue lies below it (Ritz bound) and
tends to 2q(q - 1) as ka -> 0. A conducting wall stabilizes monotonically as
it approaches, with the analytic marginal wall at b/a = sqrt(2).

### Reproduced benchmarks

MILCA reproduces the following published ideal-MHD stability results.
`test_cylinder_benchmarks` solves the cylinder cases on
`milca_ideal_cylinder` (dense LAPACK spectrum of the same pencil);
`test_toroidal_benchmarks` solves the toroidal cases on
`milca_ideal_flux_tokamak` (PEST angle, sparse shift-invert spectrum and
LDL^H inertia); `test_averaged_interchange` solves the averaged stellarator
cylinder on `milca_averaged_interchange` (below). The tolerance is that of the source (accuracy stated there,
spread of the published codes or of the extrapolated limits, or the reading
resolution of a figure); the numerical uncertainty of MILCA (change over the
last refinement) must stay below a third of it. Units of [15]: mu0 = rho =
r_p = B_z = 1.

| Test | Case | Reference value | Tolerance |
|---|---|---|---|
| `cylinder_benchmark_homogeneous` | homogeneous cylinder, p = 0.05, gamma = 5/3, k = -0.5, m = 1 (test A of [15], Sect. 3.2.1) | Alfven point k^2 = 0.25, slow accumulation 1/52, analytic column of Table 3.1 (n = 4: 2.4873e-6 from the dispersion relation, a misprint in the table; (3.33) needs (1 + gamma p)^2 under the root) | one unit in the fourth printed digit, for the quartic and for MILCA's slow modes (quadruple-precision Rayleigh quotients of the dense eigenvectors); no eigenvalue in the exact gaps |
| `cylinder_benchmark_density_continuum` | test A with rho = 1 - 0.1 r^2 (test B, Sect. 3.2.2) | Alfven continuum [k^2, k^2/0.9], slow continuum | edges to the resolution; no eigenvalue outside the bands |
| `cylinder_benchmark_free_kink_wall` | free-boundary kink, jz = 1, wall at r = 4 (test C, Sect. 3.2.3, 3.7.3) | fifth unstable mode omega^2 = -9.018e-4 | +-0.01e-4 (spread of the extrapolated limits) |
| `cylinder_benchmark_internal_kink` | internal kink, k = -0.2, c1 = 2/7, c2 = 10/7 (test F, Sect. 3.2.6, 3.7.4), B_theta = c1 r/(1 + c2^2 r^2) and p from (3.1) (the c2 of (3.41) and the prefactor of (3.42) are misprints, fixed by Fig. 3.9), gamma = 5/3 assumed | omega^2 = -5.87e-5 (linear), -5.88e-5 (quadratic elements) | +-0.02e-5 |
| `cylinder_benchmark_kink_scans` | fixed-boundary kink scans over \|kq\| = 0.4/jz, m = 1 and 2 (tests D, E, Figs. 3.7-3.8), gamma = 5/3 assumed | ratio of the maxima of Gamma^2/omega_A^2 about 7 (caption of Fig. 3.8) | 5 %. Not reproduced: the figure maxima 0.0102 +- 0.0002 at \|kq\| = 1.00 (D) and 0.00147 +- 0.00003 (E); MILCA gives 0.01060 at 0.985 and 0.001503 at 1.996, for every gamma in [0, 2] at least 0.0105 at 0.984 |
| `cylinder_benchmark_kruskal_shafranov` | uniform-current straight tokamak, n = 1 ([34], (11.185)) | marginal q_a = 1 | 1 % in q_a |
| `cylinder_benchmark_flat_current` | flat current with edge jump, wall at infinity ([34], (11.193)) | unstable for m - 1 < nq_a < m | 1 % in q_a |
| `cylinder_benchmark_flat_current_wall` | the same with a conducting wall ([34], (11.217)-(11.221)) | lower band edge m - 1 + (a/b)^2m | 1 % in q_a |
| `cylinder_benchmark_step_current` | step current ([34], (11.201)-(11.203), Fig. 11.36) | lowest stable q_a = 2 for 1 < q0 < 2 | 1 % in q_a |
| `cylinder_benchmark_zpinch_sausage` | Z-pinch p = p0/(1 + r^2)^nu, gamma = 2 ([34], (11.48)-(11.50)) | marginal nu = 2 | exact, extrapolated in the mesh |
| `cylinder_benchmark_hard_core_pinch` | hard-core Z-pinch p = K(r^2 - r_c^2)/r^5, gamma = 5/3 ([34], (11.57)-(11.72)) | beta limits m = 0: 0.628, m = 1: 0.609 (k -> infinity), equilibrium 0.861 | three digits |
| `cylinder_benchmark_kinetic_norm` | real spectrum; sign of the lowest eigenvalue independent of the kinetic-energy norm ([1], Sec. II) | property | exact |
| `cylinder_benchmark_incompressible_marginal` | marginal point independent of compressibility for F /= 0 ([1], App. B) | marginal jz equal for gamma = 0, 5/3, 1e3 | exact, within the bisection |
| `cylinder_benchmark_scaling_rayleigh` | invariance of the normalised eigenvalue under B, length and density scaling; Rayleigh quotient of each eigenvector | property | rounding |
| `toroidal_benchmark_solovev_1` to `_3` | fixed-boundary Solov'ev tori ([33], (2.7)-(2.8), b = 0), epsilon = 1/3, (n, q0, E) = (2, 0.3, 2), (2, 0.7, 2), (3, 0.75, 1) | lambda_hat = 1.255, 0.284, 0.05384 ([32], Table 2); ERATO / MARS / TERPSICHORE 1.26 / 1.26 / 1.25, 0.284 (all three), 0.0541 / 0.0533 / 0.0538 ([7], Table I, (12)); q(1) and (lambda_hat q(1))^2 of [32], Table 1; ERATO 14 x 15 upper value -1.5883 ([33], Sect. 11.1); n and -n identical | 1 % of the published value, for [7] of the mean of its three codes (code spread, [32] p. 287); MILCA's third case lies 1.25 % above the MARS value 0.0533 and within 0.3 % of the other two |
| `toroidal_benchmark_energy_balance` | energy balance of the unstable n = 2 eigenfunction of the second Solov'ev case in the PEST and Hamada angles ([37], Sect. 4.1) | 2 delta W = omega^2 at unit kinetic energy; the five intuitive terms sum to it, each the same in both charts | 1 % (spread of the converged columns of [37], Table 4.1) |
| `averaged_interchange_dispersion_relation` | averaged stellarator cylinder ([38], (9)), region I of its Fig. 5 (iota = iota0, parabolic p) with the matching r Phi'/Phi = 1 at r_s - W/2, M = 20, (m; n) = (6; 3), W = 0.1, 0.0095, 0.004 | growth rate (15) with z_m1 the first zero of z J_m' - J_m (14); critical beta (19); stabilising width (18); beta_c/beta_S = (2 z_m1)^2 (21) | 1e-9 relative (analytic within the model) |
| `averaged_interchange_suydam_limit` | the same model, iota = 0.32(1 + 2.2 r^2 - 0.46 r^4 + 2.5 r^6), p = 1 - r^2 ([38], p. 991) | Suydam limit (20), with the r^2 iota' curvature of (7) restored; converged unstable modes (m; m/2), m = 2 to 32, at 1.5 times that limit | 1e-12 relative; growth converged to 1e-3 |
| `averaged_interchange_flat_spot_beta` | the same with an (8) flat spot of width W at the iota = 1/2 surface, r = 0.50090 (the paper quotes 0.497) | critical beta of (m; m/2), m = 2 to 10 ([38], Fig. 12, read; its top two tick labels swapped): W = 0.004: 0.0058, 0.0063, 0.0068, 0.0072, 0.0076; W = 0.0095: 0.0067, 0.0078, 0.0087, 0.0095, 0.0104 | +-0.0002 (reading). Not reproduced: W = 0.0095, m = 4 (MILCA 0.00755); MILCA lies 0.00007 to 0.00025 below every W = 0.0095 point |
| `averaged_interchange_flat_spot_width` | the same, (6; 3) | stabilising W at beta0 = 0.006, 0.0069, 0.0088: 0.0019, 0.0040, 0.0100 ([38], Fig. 10, read); d beta_c/dW against differences | +-0.0002. Not reproduced: 0.0069 and 0.0088 (MILCA 0.00432, 0.01053); the paper's own Figs. 10 and 12 differ by 0.0003 in W at the 0.0069 point |
| `toroidal_benchmark_internal_kink_q0_limit` | toroidal internal kink, circular, R0/a = 10, p and current ~ 1 - psibar ([32], Sect. 5), q0 = 0.975, 0.95 | analytic curve of [32], Fig. 5, at MILCA's sqrt(psibar1) | 0.02 in beta_p. Not reproduced: the q0 -> 1 limit 0.3 ([32], p. 289) = sqrt(13)/12 ([34], (12.110)); at q0 = 0.99 (sqrt(psibar1) = 0.14) MILCA lies 0.015 to 0.021 below the curve, at the rounding floor of the inertia count, and the deviation grows towards the axis (printed) |
| `toroidal_benchmark_internal_kink_q1_radius` | the same at q0 = 0.9, 0.85, 0.8, 0.705 | analytic curve of [32], Fig. 5; minimum below 0.2 where q(1) = 2; rise beyond sqrt(psibar1) = 0.55 | 0.02 in beta_p |

The straight-tokamak cases use a cylinder of length 2 pi R0 with k = -n/R0,
zero pressure and B_z for force balance. Their growth rates follow from
(11.172) of [12] and the kinetic energy of the displacement
xi = xi_a (r/a)^(m-1):
omega^2/omega_A^2 = (q - m)[(m - 1 + m Lambda)(q - m) + q + m]/(m q^2),
compared after Richardson extrapolation in (a/R0)^2. Marginal points are
bisections of the O1 count.

The averaged stellarator cylinder (`milca_averaged_interchange`) is the
current-free reduced-MHD model of [38], (2)-(9): the helical field-line
curvature is averaged (Greene-Johnson), dOmega/dr = eps^2 M (4 r iota +
r^2 iota'), and a single helicity Phi(r) exp(i(m theta - n z/R0)) with
F = n - m iota obeys

\[
\gamma^2\!\int\!\Big(r\Phi'^2+\frac{m^2\Phi^2}{r}\Big)dr
=\beta_0\!\int\!\frac{m^2 d\,\Phi^2}{r}dr
-\int\!\Big(r\big((F\Phi)'\big)^2+\frac{m^2F^2\Phi^2}{r}\Big)dr,
\qquad d=-\tfrac12\,p'M(4r\iota+r^2\iota'),
\]

whose Euler-Lagrange equation is (9) (expanding (F Phi)' gives its
coefficients (m iota'/r + m iota'') F); r is in units of a, gamma in units
of R0 sqrt(mu0 rho)/B0, p in units of p(0), and eps cancels. Continuous
Lagrange elements give three band forms. The critical beta is the marginal
point itself, the largest eigenvalue of the pencil (drive, bending), found by
bisection on the band Cholesky factorization (Sylvester) and refined by
inverse iteration; no growth rate is extrapolated. At the marginal point the
ideal displacement may jump at F = 0, so the space may be split there. The
derivative of beta_c with respect to the flat-spot width is the
Hellmann-Feynman quotient and drives a Newton iteration for the stabilising
width. The smooth-profile threshold approaches the Suydam limit only
logarithmically in the mesh (the marginal mode localizes on an exponentially
small scale), so the Suydam check uses the growth well above it.

### Toroidal reference equilibria

The equilibrium is (2.7)-(2.8) of [33] with b = 0:
psi = (psi_s/a^2)[(X^2 - 1)^2/4 + X^2 Z^2/E^2], T = 1, a = 1/3, in units of
the axis radius and the vacuum field there, so q0 = E a^2/(2 psi_s) and
-p' = 2 (psi_s/a^2)(1 + 1/E^2) with p = 0 on the wall. lambda_hat of (5.1)
of [32] is sqrt(-omega^2) with rho = 1. The printed q(1) of Table 1 of [32]
checks this form independently of the stability solve. The lowest eigenvalue
is the one nearest a shift below which the LDL^H inertia counts nothing; the
uncertainty is the change between the two finest radial levels plus the
change from widening the harmonic window, and must stay below a third of the
1 % tolerance.

**Reference equilibrium of the internal kink.** The marginal beta_p1
of the toroidal internal kink is an O(eps1^4) balance (eps1 = r1/R0), so the
chart must hold force balance far better than an EQDSK grid allows (about
4e-4 relative on a 641 x 801 Solov'ev grid); the spline-Fourier map
equilibrium of [spline-fourier-map.md](spline-fourier-map.md) reaches only
about 1e-2 pointwise, because its Ritz solution satisfies force balance
weakly. The test therefore builds its own reference
(`test/support/circular_gs_chart.f90`): the circular fixed-boundary
Grad-Shafranov problem in polar coordinates about the geometric centre,
Chebyshev in r on [-1, 1] with u(-r, t) = u(r, t + pi) times a uniform angle
grid ([36], Program 29), with p = p0 (1 - psibar) and
d(F^2/2)/dpsibar = -k (1 - psibar - b R0^2), b = p0/k. Then Delta* u =
lambda (b (R^2 - R0^2) + 1 - psibar): the flux-surface mean of the current
density stays ~ 1 - psibar ([32], (5.2)) and only the dipolar part grows with
the pressure, so q(r) hardly moves in a beta scan. Newton on (u, lambda) with
the bordered row u(axis) = -1 converges to rounding; Psi then fixes q(0) with
F(1) = R0. The PEST chart traces surfaces along rays from the axis, takes q
and theta* as periodic quadratures and represents R, Z (Fourier in theta*,
divided by rho^k, k = min(m, 2 - mod(m, 2))) and q as Chebyshev series in
s = rho^2 = psibar. Its field equals the GS field to 1e-10 and its force
residual |j x B - grad p|/max|grad p| is about 1e-6.

The internal-kink tests use R0/a = 10, p = p0 (1 - psibar) and a current
density ~ 1 - psibar ([32], (5.2)); beta_p is (5.3) of [32]:
2 (<p>_A - p(psi1))/<B_p>^2, with <p>_A the area average of p inside the
q = 1 surface psi1 and <B_p> = L/(closed integral of dl/B_p) the flux-surface
average of the poloidal field on it (other averages differ at
O((r1/R0)^2)). The abscissa is sqrt(psibar) at q = 1. The lowest eigenvalue
lies within 1e-7 of the stable continuum that ends at zero on q = 1, where
the Krylov residual test cannot converge; it is found by bisection on the
LDL^H inertia, and every run must count exactly one negative eigenvalue.
The harmonics are m = -3..9; the window m = -1..3 of [32] leaves the
internal kink stable in the PEST angle. As in Fig. 6 of [32], the growth rate
at three beta_p just above the
marginal point is extrapolated in beta_p^2 to zero; it is slightly concave
there, so the root is that of the parabola through the three points, and the
uncertainty is its change from 96 to 128 cells (packed at q = 1, width
ratio 50) plus its change to the line through the two lowest points. The
reference is the analytic curve of Fig. 5 of [32] at MILCA's own
sqrt(psibar1), read from the figure; Fig. 5 is flat at 0.300 for
sqrt(psibar1) < 0.03, the q0 -> 1 limit sqrt(13)/12 of [34], (12.110). The
deviation of MILCA from that curve, extrapolated to sqrt(psibar1) -> 0, is
printed but does not reach the limit (see the table). The large-aspect-ratio energy of [35]
(`bussac_critical` of `test/support/rm_mhd_oracles.f90`) is not used as a
reference: it neglects corrections of relative order r1/R0 and 1 - q0.

### Local criteria and energy diagnostics

On any flux-coordinate equilibrium of `milca_ideal_flux`:

- `flux_mercier` (`milca_ideal_mercier`) evaluates the finite-radius Mercier
  criterion D_Merc = D_shear + D_curr + D_well + D_geod > 0 in the form of
  [20], eqs. (4.16)-(4.20), with psi the toroidal flux per radian, and
  independently the equivalent form (4.1) of [20], which agrees with it only
  on an equilibrium because it uses |J|^2 instead of the force-balance split.
  It also returns the magnetic well d2V/dpsi2, stable for d2V/dpsi2 < 0, and
  dp/dpsi. Surface integrals use the generated metric leaf `flux_metric`.
- `flux_energy_terms` splits 2 delta W of a discrete displacement into the
  five terms of the intuitive form [12]: field-line bending |Q_perp|^2/mu0,
  magnetic compression B^2/mu0 |div xi_perp + 2 xi_perp.kappa|^2, sound
  gamma p |div xi|^2, parallel current -J_par (xi_perp x b).Q_perp and
  pressure-curvature -2 (xi_perp.grad p)(xi_perp.kappa), kappa = (b.grad) b,
  and returns the Eulerian value x^H K x beside them. The pointwise leaf is
  `dw_intuitive` of `gen_ideal_dw`.
- `flux_normal_spectrum` gives the Fourier power of delta psi = xi.grad psi
  on one surface in the straight-field-line angle theta* = theta + lambda,
  with lambda integrated spectrally from the chart's lambda_theta and
  lambda_zeta.

Each check compares against a derived limit or identity:

| Test | Reference |
|---|---|
| `ideal_dw_pinch_equivalence_and_derivatives` | sum of the intuitive terms equals the Eulerian form on a force-balanced pinch, and differs without force balance |
| `ideal_flux_energy` | the five terms of a cylinder kink eigenvector sum to x^H K x = omega^2 |
| `ideal_flux_mercier` | screw pinch against Suydam's criterion times the factor below, both Mercier forms; the same pinch in a non-straight angle |
| `ideal_flux_tokamak_mercier` | circular Solov'ev tori against the large-aspect-ratio criterion [21], deviation falling with a/R0 and the sign flip at q = 1 from the factor 1 - q^2 |
| `ideal_flux_spectrum` | D^rho = f(rho) exp(i theta) in an angle theta with theta* = theta + k rho^2 sin theta: power in m is J_(1-m)(m k rho^2)^2 sqrt(1 - k^2 rho^4) |
| `ideal_flux_family` | one field period with nfp = 2 against the full torus for odd n; zero coupling of n = 1 and 2 over the full torus; rejection of mixed families and aliased n |
| `nested_flux_well` | finite-radius d2V/dpsi2 on the sheared Landreman case against its near-axis expansion from the exact volume and flux densities, error falling as rho^2 |

The cylinder factor follows from the definitions of [20]. For a screw pinch
of length 2 pi R0 with psi = toroidal flux/(2 pi), dpsi/dr = r Bz,
dV/dpsi = 4 pi^2 R0/Bz, |grad psi| = r Bz and dS = 4 pi^2 r R0 per surface.
Force balance gives Xi.B = mu0 p' Btheta/Bz and |Xi|^2 = (mu0 p'/Bz)^2 with
Xi = mu0 J - I'(psi) B, so D_geod = 0 and

  D_Merc = mu0 R0^2 Btheta^2/(2 pi^2 r^5 Bz^6) [r Bz^2 (q'/q)^2/(8 mu0) + p'],
  d2V/dpsi2 = -4 pi^2 R0 Bz'/(r Bz^3),

with primes d/dr: Suydam's criterion times a positive factor. On the torus
the same factor with Btheta = r B0/(q R0) multiplies r B0^2 (q'/q)^2/(8 mu0)
+ p'(1 - q^2) [21]. The radius there is that of the toroidal flux,
psi = B0 r^2/2.

The flux space enforces the mode-family structure of M0: all n of one
space satisfy n = n0 mod nfp, and two n that coincide on the toroidal
angle grid are rejected, because the one-period quadrature would alias their
coupling. With nfp = 2 the even n are periodic and the odd n antiperiodic
over a field period. A stability statement needs every family n0 = 0, ...,
nfp/2 (n0 and -n0 are complex conjugates). The map lane carries only
n in nfp Z, the periodic family, so its Hessian cannot see an antiperiodic
mode.

### Landreman's sheared exact equilibrium

The sheared family of Landreman's exact equilibria [22] (eps = 1.2,
lambda = 1.6, S = 1.4, delta = 0.14, two field periods, mu0 = 1,
`examples/nested-oracles/landreman-sheared.nml`) is a **Mercier-unstable
exact equilibrium**. `milca_nested_flux` presents it as a flux-coordinate
equilibrium: the chart is the oracle's surface map, B, grad B and p are the
exact fields, and psi', iota and the stream function follow from B on the
chart (`nested_flux_field`). The CTest `nested_flux_study` (label slow)
evaluates the properties below. rho is the oracle label sqrt(psi_label/delta),
and growth rates are in the oracle's units with density 1.

- **Transform.** iota = 2.799647 on the axis and 2.810439 at the edge, a
  0.39 % variation, with no surface iota = 3.
- **Mercier and well.** D_Merc < 0 on every surface. D_well dominates,
  d2V/dpsi2 > 0 with the pressure falling outward, a magnetic hill at every
  radius, and d2V/dpsi2 = 563.6 on the axis from the near-axis expansion.
- **Unstable modes.** Both mode families have unstable global modes, the
  antiperiodic family (odd n) at the lowest harmonic windows, with the
  dominant mode in (m, n) = (2, -5) and a second mode (1, -3), a helical
  core displacement delta psi ~ cos(theta* - 3 zeta) that is antiperiodic
  over a field period (m iota + n = -0.2, no resonant surface). The periodic
  family (even n) contains the (2, 3)-per-field-period saddle found by the
  map lane ([benchmarks/nested/README.md](../benchmarks/nested/README.md)).
  The axisymmetric control eps = 0 is also unstable, so 3D shaping is not
  needed for instability at these parameters (the control is not at fixed
  beta).
- **Drive.** In every unstable mode the pressure-curvature term supplies the
  drive and the parallel-current term is small. These are not primarily
  current-driven kinks but the instability that the local interchange
  (Mercier) criterion predicts.
- **Resolution.** On a Mercier-unstable equilibrium the unstable count grows
  with the resolved mode numbers (O1 note). Finite-window values are Ritz
  upper bounds on the lowest eigenvalue of each family, not a converged
  spectrum.

The volume-averaged beta 2<p>/<B^2> with zero edge pressure is 24.5 % here
and 26.3 % for eps = 0.

The instability does not invalidate the equilibrium as an exact benchmark of
force balance. An energy-minimizing equilibrium solver need not recover such
an unstable stationary point (a saddle of the energy), while a force-residual
root finder may. The failure of the former on this case is not by itself a
defect.

Open: the converged ideal spectrum per family (harmonic window and
resolution beyond m = 8), whether the (1, -3) mode or a high-m Mercier mode
dominates in the continuum limit, free-boundary effects, and the nonlinear
evolution (saturation, rearrangement, reconnection), which the linear
energy principle does not determine.

### Mode families and VMEC input (stage S3)

**Families.** The chart of an equilibrium with N_P field periods is periodic
in zeta with period 2 pi/N_P, so the angular Fourier coefficient of
T^T C T at a harmonic difference (dm, dn) vanishes unless dn is a multiple
of N_P. In the phase exp(i(m theta + n zeta)), n counted over the full
torus, one family is

\[
n = n_0 + k N_P,\qquad k\in\mathbb Z. \tag{S3.1}
\]

Complex conjugation maps family n_0 to -n_0, so

\[
n_0 = 0, 1, \ldots, \lfloor N_P/2\rfloor \tag{S3.2}
\]

covers the spectrum, 1 + floor(N_P/2) families ([1], Sec. III, [39],
Sec. II, [40], p. 2510). For 0 < n_0 < N_P/2 the complex spectrum of family
n_0 is the spectrum of each stellarator-symmetric parity of the real family
N = n_0 ([1], Eqs. 34-37). For n_0 = 0 and N_P/2 it is the union of both
parities.

**Harmonic windows.** `family_harmonics` (`milca_ideal_families`) takes for
n = n_0 every m resonant somewhere in [iota_min, iota_max], widened by
m_pad on both sides,

\[
m \in \big[\lfloor \min(-n/\iota)\rfloor - m_{pad},\
\lceil \max(-n/\iota)\rceil + m_{pad}\big]. \tag{S3.3}
\]

Sideband k takes its own resonant window or the main window shifted by
k m_step. The shift collects the harmonics that a helical modulation of
poloidal number -m_step per field period couples to the main ones, m ± 2k
for l = 2 torsatrons ([7], p. 1405).

**Family spectrum.** `family_lowest` assembles one family on the space of
the [flux-coordinate oracle](#flux-coordinate-oracle), counts the eigenvalues
below -delta by the LDL^H inertia of A + delta M (O1), lowers a shift until
the inertia counts none below it and takes the eigenvalue nearest to it by
shift-invert Lanczos. `family_identify` gives the share of each harmonic in
the radial integral of |D^rho|^2, the dominant harmonic and the radius where
m iota + n = 0.

**Rigid core.** With edges(0) = rho_c > 0 the space is an annulus around a
rigid conducting core: D^rho vanishes at rho_c, D^theta and D^zeta are free.

**VMEC input.** `milca_ideal_flux_vmec` presents a wout state of
`milca_vmec_state` as a flux-coordinate equilibrium with rho = sqrt(s),
theta the VMEC angle, zeta the cylindrical angle phi and
x = (R cos phi, R sin phi, Z) through the leaf `flux_toroidal_chart`. VMEC's
field is

\[
B^\theta = \frac{\Phi_s(\iota-\lambda_\zeta)}{\sqrt{g_s}},\qquad
B^\zeta = \frac{\Phi_s(1+\lambda_\theta)}{\sqrt{g_s}},\qquad
\Phi_s = \frac{\mathrm{signgs}\,\Phi_{edge}}{2\pi}. \tag{S3.4}
\]

With sqrt(g_rho) = 2 rho sqrt(g_s) this is the field of milca_ideal_flux for

\[
\psi'(\rho) = 2\rho\,\Phi_s,\qquad \psi'' = 2\Phi_s. \tag{S3.5}
\]

iota and p are cubic splines in s. B is in units of B_0 = |F|/R_0, F the
edge value of the poloidal-current function bvco and R_0 a declared major
radius, the pressure enters as mu_0 p/B_0^2 and the density is 1, so

\[
\Lambda \equiv \frac{\omega^2\mu_0\rho R_0^2}{B_0^2} = \lambda R_0^2. \tag{S3.6}
\]

**Straight-field-line angle.** With `straight` the chart uses
theta* = theta + lambda and has lambda = 0. The angle Theta(rho, theta*, zeta)
solves Theta + lambda(rho, Theta, zeta) = theta* by Newton's method at each
point. With D = 1 + lambda_theta and J the Jacobian of (rho, Theta, zeta)
with respect to (rho, theta*, zeta),

\[
\Theta_\rho = -\frac{\lambda_\rho}{D},\qquad
\Theta_{\theta^*} = \frac1D,\qquad
\Theta_\zeta = -\frac{\lambda_\zeta}{D}, \tag{S3.7}
\]
\[
\Theta_{ab} + \lambda_{ij}J_{ia}J_{jb} + \lambda_\theta\Theta_{ab} = 0
\ \Rightarrow\
\Theta_{ab} = -\frac{\lambda_{ij}J_{ia}J_{jb}}{D}, \tag{S3.8}
\]
\[
f_a = f_iJ_{ia}, \tag{S3.9}
\]
\[
f_{ab} = f_{ij}J_{ia}J_{jb} + f_\theta\Theta_{ab} \tag{S3.10}
\]

for f = R, Z. (S3.8) is the second derivative of the identity, with
lambda_theta Theta_ab from the derivative of J. The FortSym leaf
`flux_straight_angle` of `gen/gen_ideal_flux.f90` emits (S3.9) and (S3.10).
The leaf `flux_force` emits the force residual (curl B) x B/mu - grad p from
B and its gradient, the pointwise equilibrium error of an imported state.

**Compressibility.** The stiffness is affine in the adiabatic index,

\[
K(\gamma) = K(0) + \gamma K_p,\qquad
x^HK_px = \int p\,|\nabla\!\cdot\xi|^2\,dV \ge 0, \tag{S3.11}
\]

and the mass does not depend on gamma, so by the min-max principle every
eigenvalue at gamma > 0 lies at or above the one at gamma = 0
(`ideal_families_gamma_bound`, affine to 4e-14 on the twisted cylinder, lowest
-1.058 at gamma = 0 and -0.579 at 5/3, 17 and 13 negative). The marginal
point of an n /= 0 family does not depend on gamma only where the parallel
displacement alpha B can cancel the compression of the perpendicular one,
B.grad alpha = -div xi_perp. With the densities D^u = sqrt(g) xi^u,

\[
\sqrt g\,\nabla\!\cdot(\alpha B) = \partial_\theta(\alpha\sqrt g B^\theta)
+ \partial_\zeta(\alpha\sqrt g B^\zeta), \tag{S3.12}
\]
\[
\sqrt g B^\theta = \psi'(\iota-\lambda_\zeta),\qquad
\sqrt g B^\zeta = \psi'(1+\lambda_\theta). \tag{S3.13}
\]

In a straight-field-line angle (lambda = 0) the factors in (S3.13) are
constant on a surface, so (S3.12) is diagonal in the harmonics,
i psi' (m iota + n) alpha_mn, and alpha_mn = -(sqrt(g) div xi_perp)_mn /
(i psi'(m iota + n)) lies in the window of xi_perp except at the resonance.
In the VMEC angle the factors carry the spectrum of lambda, (S3.12) couples
the harmonics, and the cancelling alpha needs harmonics outside the window.
On the LHD state at beta_0 = 4.72 % in the VMEC angle the gamma = 0 mode has
int p |div xi|^2 = 9.4e-2 in Lambda units against Lambda = -4.7e-5, and the
lowest eigenvalue follows Lambda(0) + gamma S: -3.8e-5 at gamma = 1e-4,
+4.5e-5 at 1e-3, +6.7e-4 at 1e-2.

**Chart providers.** `milca_flux_chart` holds the chart interface,
`flux_equilibrium_t`, whose `evaluate` returns the jets of x, psi, iota,
lambda and p at (rho, theta, zeta). Providers are the VMEC angle and its
straight angle (`milca_ideal_flux_vmec`), the EQDSK charts
(`milca_ideal_flux_tokamak`), and `milca_flux_sfl`, which puts the PEST,
Boozer or Hamada angle over any provider. Every flux-coordinate change that
keeps rho and the straightness of the field lines has the form
([44], (6.1.28) and (6.6.9))

\[
\theta' = \theta + \lambda + \iota\,\nu(\rho,\theta,\zeta),\qquad
\zeta' = \zeta + \nu(\rho,\theta,\zeta), \tag{S3.14}
\]

with the generating function nu, and the stream function vanishes in the new
angles because grad iota is parallel to grad psi. PEST has nu = 0. The
generating function follows from the source chart on each surface:

1. Covariant components of the source chart, with sqrt(g) B^theta =
   psi'(iota - lambda_zeta) and sqrt(g) B^zeta = psi'(1 + lambda_theta),
\[
B_\theta = \mathbf B\cdot\partial_\theta\mathbf x,\qquad
B_\zeta = \mathbf B\cdot\partial_\zeta\mathbf x. \tag{S3.15}
\]
2. Boozer angles have B = beta grad rho + I grad theta_B + G grad zeta_B
   ([44], Sect. 6.6). With I and G the surface averages of B_theta and
   B_zeta, (S3.14) gives B_theta = I(1 + lambda_theta + iota nu_theta) +
   G nu_theta, and the same for zeta, so
\[
\partial_\theta\nu = \frac{B_\theta - I(1+\lambda_\theta)}{G+\iota I},\qquad
\partial_\zeta\nu = \frac{B_\zeta - G - I\lambda_\zeta}{G+\iota I}. \tag{S3.16}
\]
   The two right-hand sides are the gradient of one function only when
   J . grad rho = 0, that is in equilibrium.
3. With a_mn, b_mn the Fourier coefficients of the two right-hand sides in
   exp(i(m theta + n zeta)), n counted over the torus, the least-squares
   gradient fit is
\[
\nu_{mn} = -i\,\frac{m\,a_{mn} + n\,b_{mn}}{m^2+n^2}. \tag{S3.17}
\]
4. Hamada angles have a Jacobian constant on the surface ([44], Sect. 6.8),
   sqrt(g') = <sqrt(g)>, the average over theta and zeta. The angular
   Jacobian of (S3.14) is linear in nu,
\[
\det\frac{\partial(\theta',\zeta')}{\partial(\theta,\zeta)}
= (1+\lambda_\theta)(1+\nu_\zeta) + (\iota-\lambda_\zeta)\,\nu_\theta
= \frac{\sqrt g}{\langle\sqrt g\rangle}. \tag{S3.18}
\]
5. In the PEST angle theta* = theta + lambda, (S3.18) becomes the magnetic
   differential equation
\[
(\iota\,\partial_{\theta^*} + \partial_\zeta)\,\nu = f,\qquad
f = \frac{\sqrt g}{\langle\sqrt g\rangle(1+\lambda_\theta)} - 1. \tag{S3.19}
\]
6. Since d theta* = (1 + lambda_theta) d theta, the PEST coefficients are
   integrals on the source grid,
\[
f_{mn} = \frac1{4\pi^2}\oint\!\!\oint\Big(\frac{\sqrt g}{\langle\sqrt g\rangle}
- 1 - \lambda_\theta\Big)e^{-i(m\theta^*+n\zeta)}\,d\theta\,d\zeta,\qquad
\nu_{mn} = \frac{f_{mn}}{i(m\iota+n)}. \tag{S3.20}
\]
   nu is not band-limited in theta*, so every harmonic the grid resolves is
   kept, and nu is projected back onto the source angles. Hamada angles
   exist only where f_mn vanishes at m iota + n = 0. A grid surface with
   |m iota + n| < 1e-10 m drops that harmonic and takes nu from its four
   regular neighbours, and the number of dropped harmonics and their
   largest f_mn are reported.
7. nu and iota nu are Fourier series on surfaces uniform in s, their
   coefficients over rho^mod(m, 2) cubic splines in s. A point (rho, theta',
   zeta') goes back to (theta, zeta) by Newton's method on (S3.14). With F
   the Jacobian of (rho, theta', zeta') with respect to (rho, theta, zeta),
   J = F^-1, S^2 = d^2(lambda + iota nu), S^3 = d^2 nu and f each Cartesian
   component of x,
\[
u^i_{ab} = -J_{ic}S^c_{jk}J_{ja}J_{kb},\qquad f_a = f_iJ_{ia},\qquad
f_{ab} = f_{ij}J_{ia}J_{jb} + f_i u^i_{ab}, \tag{S3.21}
\]
   which the FortSym leaf `flux_angle_change` of `gen/gen_ideal_flux.f90`
   emits. The leaf `flux_covariant` emits sqrt(g) and (S3.15).

The transform was derived from [44] and implemented without reference to
other transform codes. booz_xform [R5] and GVEC [R6] serve as independent
references (`stellarator_lhd_booz_xform`, `stellarator_lhd_gvec`, which run
`boozer_compare.py` and `gvec_compare.py` when the Python package imports).
On the LHD state at beta_0 = 3.86 % (301 surfaces, nu with m <= 36,
|n| <= 80, 96 x 40 points per period, 101 surfaces in s), on 32 x 32 Boozer
points per period:

| s | \|B\| against booz_xform | phi against booz_xform (rad) | Jacobian ratio spread, booz_xform | \|B\| against GVEC | phi against GVEC (rad) | Jacobian ratio spread, GVEC |
|---|---|---|---|---|---|---|
| 0.25 | 4.1e-6 | 6.6e-7 | 1.7e-5 | 1.6e-5 | 7.5e-7 | 5.1e-5 |
| 0.50 | 3.5e-6 | 5.6e-7 | 1.5e-5 | 3.7e-5 | 3.1e-6 | 1.3e-4 |
| 0.75 | 6.4e-6 | 1.2e-6 | 4.2e-5 | 3.0e-5 | 2.7e-6 | 9.1e-5 |

|B| differences are relative to the mean |B|. The mean of the booz_xform
Jacobian ratio is 2 pi/Phi_edge to 2e-6. In MILCA's Boozer chart B_theta and
B_zeta vary over a surface by 1e-5 to 3e-5 of G, unchanged from m <= 36 to
m <= 48 and from 101 to 201 surfaces in s, the integrability defect of
(S3.16) in the VMEC state. The converted GVEC state runs its toroidal angle
against phi, so GVEC is evaluated at -zeta_B.

| Test | Reference |
|---|---|
| `ideal_families_count` | 1 + floor(N_P/2) families for N_P = 1, 2, 3, 4, 5, 10 ([1, 39, 40, 41]) |
| `ideal_families_harmonics` | the windows (S3.3) of family 2 of N_P = 10 and their acceptance as one family |
| `ideal_families_cylinder` | straight cylinder read as a 3-period chart: lowest eigenvalue and inertia of a family equal the minimum and the sum over its uncoupled single harmonics, the resonant radius the analytic one to 1e-4 |
| `ideal_families_hard_core` | rigid core at rho_c = 0.3: the five lowest eigenvalues of (m, n) = (1, -1) and (2, -1) equal those of the independent hard-core space of `milca_ideal_cylinder` to 1e-8 of the lowest |
| `ideal_families_vmec_chart` | analytic 3D chart written as a wout file, reproduced to 1e-14, and in the straight-field-line angle B at one physical point to 1e-12 and the Mercier terms to 4e-14 |
| `ideal_families_gamma_bound` | K(5/3) - K(0) = 5/3 (K(1) - K(0)) to 4e-14 and every eigenvalue at gamma = 5/3 at or above the one at gamma = 0 (S3.11) |
| `ideal_families_twisted` | cylinder in a helically twisted angle (two field periods, lambda depending on theta - 2 zeta): Mercier terms of the straight chart to 2e-13 |
| `ideal_families_sfl_chart` | generic PEST angle over the wout chart against the VMEC adapter's straight angle to 4e-16; Mercier terms of the slid cylinder (`slid_t`, zeta_geometric = zeta + 0.2 rho sin(theta - 2 zeta)) in its Boozer and Hamada angles to 3e-13; Boozer B_theta, B_zeta and Hamada sqrt(g) constant on a surface to 4e-8 |
| `ideal_families_chart_invariance` | family 1 of the cylinder of `ideal_families_cylinder` slid with six periods: Boozer and Hamada charts give the cylinder eigenvalue on every set to 2e-9, the source and PEST charts converge to it (6, 14, 22 harmonics: -1.2227, -1.32573, -1.325771 against -1.325771) |
| `stellarator_lhd_field` | VMEC++ LHD state at beta_0 = 3.86 %: \|B\| and B^zeta against VMEC++'s Nyquist spectra on the half grid, 1e-3 measured, 2e-3 accepted |
| `stellarator_lhd_mercier` | the same state: D_Merc of `flux_mercier` against VMEC++'s DMerc for 0.1 <= s <= 0.9, 2.5 % of max \|D_Merc\| measured, 3 % accepted |
| `stellarator_lhd_vacuum_family` | vacuum field of the same boundary: no eigenvalue of family 2 below -1e-4 omega_A^2 with the rigid core at s = 0.03 |

The `stellarator_lhd_*` tests (label slow) run when CMake finds VMEC++'s
`vmec_standalone` and Python with h5py and netCDF4
([benchmarks/stellarator-stability](../benchmarks/stellarator-stability/README.md)).

**Near-axis current of VMEC states.** The field reconstructed between VMEC's
first surfaces carries a current: on the LHD vacuum field (ns = 99,
mpol = 10, ntor = 6), |curl B|/|B| is 0.33 m^-1 at rho = 0.07 and
2e-4 m^-1 at rho = 0.7. Without a core, family 2 of that vacuum field has
17 eigenvalues below -1e-4 omega_A^2 (lowest -0.42), localised in the first
radial cells and growing in number under refinement. A least-squares spline
in s through the VMEC data and the axis behaviour rho^min(m, 2 - mod(m, 2))
do not remove them. The core at s = 0.03 does, and is part of every LHD
result below.

### LHD fixed-boundary benchmark (n = 2 family)

**Case.** Nakamura et al. [42]: boundary of their Table I (LHD with the axis
shifted 15 cm inward, M = 10 periods), zero net current on every surface,
p = p_0 (1 - s^2)^2 (their Eq. 3, s the normalised toroidal flux), fixed
boundary, beta_0 = 2 mu_0 p_0/B_0^2 and Lambda of (S3.6) with R_0 = 3.9 m.
Table I has Z_10 < 0, so theta runs clockwise, and theta -> -theta gives the
VMEC input. B_0 is the edge poloidal-current function over R_0. VMEC++
(ns = 99, mpol = 10, ntor = 6, ftol 1e-14) gives iota = 0.43 on the axis
and 1.17 at the edge at beta_0 = 3.86 %, the range of Fig. 2 of [42]
(0.40-0.43 and 1.15-1.2 at 4 %). TERPSICHORE [R1] runs on the same states
with its ideal-MHD model and reduced kinetic energy (MODELK = 0), as in
[42], Sec. VII. Both codes use one Fourier set: TERPSICHORE rows n = -2
(m = 0 to 15), n = 8 (m = 0 to 9) and n = -12 (m = 2 to 11) in its phase
m theta - n phi, MILCA the complex harmonics (m, 2), (m, -8), (m, 12) with
the same m ranges and 48 cells uniform in s outside the core at s = 0.03.
The two sets live in different angles (Boozer in TERPSICHORE, VMEC in MILCA)
and do not span the same space.

**Result.** Lowest Lambda of family 2 with its dominant harmonic (the
TERPSICHORE run in its own normalisation, which [42] reports as Lambda):

| beta_0 (%) | TERPSICHORE [42], Table III | TERPSICHORE run | MILCA, gamma = 0 | MILCA, gamma = 5/3 |
|---|---|---|---|---|
| 1.8 | - | -3.1e-6, (3, -2) | +5.8e-4 | +8.3e-3 |
| 2.07 | -3.00e-6 | -1.4e-5, (5, -2) | +4.4e-4 | +7.3e-3 |
| 2.97 | -4.30e-4 | -3.9e-5 | +2.3e-4 | +7.0e-3 |
| 3.86 | -1.39e-3 | -9.3e-5, (3, -2) | +1.1e-4 | +7.4e-3 |
| 4.72 | -2.19e-3 | -1.5e-4, (3, -2) | -4.7e-5, (4, 2) 0.48 and (3, 2) 0.31 | - |
| 5.55 | -2.44e-3 | - | -2.4e-4, (3, 2), with 96 cells -5.8e-4, (4, 2) | +7.5e-3 |

Not reproduced:

- Disputed: the published TERPSICHORE column of [42]. TERPSICHORE run on
  the VMEC++ states of the same published input counts 3 eigenvalues below
  -1e-6 already at 1.8 % and is about 15 times weaker than [42] at 3.86 %
  (-9.3e-5 against -1.39e-3) and 4.72 % (-1.5e-4 against -2.19e-3), with
  the same dominant (3, -2) harmonic, unchanged on 301 instead of 99 surfaces
  (below). [42] gives neither its VMEC resolution, nor its Fourier set, nor
  its model switches. Candidate causes on the 3.86 % state with 301
  surfaces and the set above:
  - VMEC radial resolution: not the cause (shown). 99 and 301 surfaces give
    -9.3e-5 and -8.7e-5.
  - Model switch: probable, not shown. MODELK = 0 and 1 (ideal fluid,
    reduced kinetic energy, the setting [42], Sec. VII, describes) give
    -8.7e-5 with (3, -2). MODELK = 2 and 3 (physical kinetic energy) count 5
    eigenvalues below -1e-3, -7.5e-4 with (4, -2) nearest -1e-3 and
    -7.7e-3 with (11, -12) nearest -1e-2, the order of the published
    -1.39e-3, but with dominant harmonics other than the published 3/2
    ([42], Fig. 6b). The same switch gave -1.5e-2 at 1.8 % on 99 surfaces.
  - Fourier set and radial grid of [42]: open (aCluster ladder below).
- Agreement of MILCA with TERPSICHORE on the same states. With gamma = 0
  MILCA's lowest Lambda crosses zero between 3.86 % and 4.72 %, while
  TERPSICHORE's lies below zero from 1.8 %. Lambda = -1e-4 is reached near
  3.9 % by TERPSICHORE and near 4.9 % by MILCA. TERPSICHORE's lowest mode is
  (3, -2) at the iota = 2/3 surface at 3.86 % and 4.72 %. MILCA's mixes
  (4, 2) and (3, 2) at 4.72 % and is (3, 2) at 5.55 % with 48 cells, and its
  value at 5.55 % changes with the radial resolution. With gamma = 5/3 MILCA
  finds family 2 stable up to 5.55 %. In the VMEC angle the parallel
  displacement that cancels the compression of a resonant interchange needs
  harmonics outside the set, while TERPSICHORE removes the compression
  analytically ([42], Sec. VII). In the straight-field-line angle MILCA with
  gamma = 5/3 finds 17 eigenvalues below -1e-4 at 3.86 %, but also 49 in the
  vacuum field, where TERPSICHORE finds none, so that chart is not used for
  results.

**Equilibrium resolution and chart.** The same comparison on VMEC++ states
with 301 surfaces (`LHD_NS=301` in `lhd_vmecpp.py`):

| beta_0 (%) | TERPSICHORE: count below -1e-6, lowest | MILCA, VMEC angle, gamma = 0 | MILCA, straight angle, gamma = 0 and 5/3 |
|---|---|---|---|
| 0 | 0 | none below -1e-6 | none below -1e-6 |
| 2.07 | 2, -1.1e-6 (3, -2) | +7.5e-4 | none below -1e-6 |
| 2.97 | 3, -2.4e-5 (3, -2) | +5.4e-4 | - |
| 3.86 | 3, -8.7e-5 (3, -2) | +3.9e-4 | none below -1e-6 |
| 4.72 | 3, -1.5e-4 (3, -2) | +3.0e-4 | - |

TERPSICHORE gives the same lowest eigenvalue on 99 and 301 surfaces
(-9.3e-5 and -8.7e-5 at 3.86 %, -1.5e-4 and -1.46e-4 at 4.72 %). MILCA's
weak gamma = 0 instability on 99 surfaces at 4.72 % (-4.7e-5) is gone on
301 surfaces, and the straight-field-line chart, spurious on 99 surfaces (49
eigenvalues below -1e-4 in the vacuum field), has none on 301. Neither MILCA
chart finds the TERPSICHORE mode with 48 radial cells, and the straight
chart has no eigenvalue below -1e-6 at 3.86 % with 192 cells either, so the
gap is not a property of the chart. Radial and Fourier convergence of both codes is
the open question (aCluster ladder, `ladder.sbatch`).

**Boozer chart.** With `chart='boozer'` (nu with m <= 36, |n| <= 80 on
101 surfaces) the MILCA set is TERPSICHORE's set in the same angles:
complex harmonics (m, 2) for m = 0 to 15, (m, -8) for m = 0 to 9 and
(m, 12) for m = 2 to 11, which are TERPSICHORE's rows n = -2, 8, -12 in its
phase m theta - n phi (iota < 0 in both codes, so (3, 2) is resonant at
iota = -2/3, s = 0.60). Count of eigenvalues below Lambda = -1e-6, gamma =
0, 128 x 24 angle points per period, on the 301-surface states:

| beta_0 (%) | radial cells outside the core at s = 0.03 | MILCA, Boozer angle | TERPSICHORE |
|---|---|---|---|
| 3.86 | 48 uniform in s | 0 | 3, lowest -8.7e-5 (3, -2) |
| 3.86 | 96, packed at iota = 2/3 (density 1 + 20 exp(-((s - 0.604)/0.02)^2)) | 0 | 3 |
| 4.72 | 48 uniform in s | 0 | 3, lowest -1.5e-4 (3, -2) |

The count is the Sylvester inertia of the stiffness and does not depend on
the mass, so the different kinetic energies of the two codes do not enter.
With gamma = 0 MILCA's delta W is at or below that of any compressible
model for the same displacement (S3.11). The aCluster ladder gives, at
3.86 % in the VMEC angle with the same set, Lambda = +3.9e-4, +3.7e-4,
+3.6e-4 with 48, 96 and 192 cells, and TERPSICHORE -8.7e-5, -9.3e-5 and
-2.5e-4 with the three Fourier sets of `ladder.sbatch`.

Cause of the MILCA-TERPSICHORE difference:

- Angle of the Fourier basis: not the cause (shown). In Boozer angles with
  TERPSICHORE's set MILCA has no eigenvalue below -1e-6 at 3.86 % and
  4.72 %, as in the VMEC and PEST angles.
- Radial resolution at the resonant surface: not the cause at the
  resolutions run (shown for 96 cells packed at iota = 2/3). Higher
  packed resolution is not run.
- A term of delta W or the displacement model: open. The next check
  evaluates MILCA's delta W on TERPSICHORE's eigenfunction (its XI and ETA
  per harmonic, written with LEFCPR = 1) mapped to MILCA's Boozer chart,
  term by term.

Boozer stays an option and the VMEC angle the default chart.

Both VMEC++ states are Mercier-unstable between s = 0.27 and 0.85 (D_Merc
down to -0.35 at iota = 2/3), so the unstable count grows with the resolved
mode numbers (O1 note) and these beta_0 have no converged family spectrum.
At 3.86 % with the windows (S3.3) (m_pad = 3, one sideband on each side
shifted by m_step = 2) and gamma = 0, MILCA's lowest Lambda is +2.6e-5,
+1.0e-4, +9.8e-5, +8.0e-5 for n_0 = 0 to 3 and -3.8e-5 for n_0 = 5 with
dominant (10, 5).

Open: the delta W term or displacement model behind the MILCA-TERPSICHORE
difference (near-axis treatment, reconstruction of the equilibrium current),
convergence in the Fourier set and the radial resolution, the n = 3 family with the
self-consistent profile (Eq. 4 of [42]) against CAS3D, and the published
W7-X, W7-AS and compact quasi-axisymmetric cases.

### W7-X low-iota high-mirror variant (N = 2 family)

**Case.** Nührenberg [43]: boundary of Table II (N_P = 5), mass profile
m(s) = 1e-2 (1.5 - 9 s^2 + 12 s^3 - 4.5 s^4) of Table V row B, zero net
current, <beta> = 1 % (VMEC betatotal), fixed boundary. VMEC++ with 301
surfaces (`w7x_vmecpp.py`, mpol = 12, ntor = 8) gives iota = 0.67 on the
axis and 0.83 at the edge ([43]: about 2/3 to 0.818). [43], Sec. III B,
reports for the N = 2 family with CAS3D2MN (incompressible, density 1)
lambda_0 = -5.3365e-4 with the dominant harmonic (3, -2) at L = 139
harmonics and 48 surfaces.

**Result.** Same Fourier set in both codes: TERPSICHORE rows n = 2, -3, 7
with m = 0 to 12 (39 harmonics, 128 x 64 angle points per period, Boozer
table m <= 30, |n| <= 8 periods), MILCA (m, -2), (m, 3), (m, -7), m = 0 to
12, 48 cells outside the core at s = 0.03, gamma = 0. TERPSICHORE counts no
eigenvalue below -1e-6 (lowest found -5.3e-7, dominant (3, 2) in its phase).
MILCA has none below -1e-6 in either chart. In the VMEC angle its lowest is
+2.6e-4 with dominant (3, -2). The two codes agree on this set. The
published value is not reached with 39 of the 139 harmonics of [43], so it
is open, not disputed.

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
| RI4 | large-aspect-ratio tokamak with an equilibrium island | ballooning near the X-point [29] | OI5 | G4 |
| RI5 | W7-A, QA and QH: tearing, ballooning and interchange on nested states | NIMSTELL, JOREK and CASTOR3D published growth rates [31] | OI6 | P1b E2 |
| RI6 | stellarator with edge islands at finite beta | none published; MILCA nested and island states for the same coils | OI1, OI5, OI7 | P1b E9 |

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
| S2 | free boundary on the same operator (boundary-element exterior); W_P, W_V, W_T; toroidal vacuum of the flux-coordinate oracle | R2 external kink and marginal wall; R3 O6 against DCON | S1 |
| S3 | stellarator map equilibria and mode families | R4, R5 against TERPSICHORE and published CAS3D | S1, P1b E2 |
| S4 | certified two-sided eigenvalue bounds (Rayleigh-Ritz above, Lehmann-Goerisch or residual enclosure below) and interval inertia | O1 certified, O2 enclosed on R2, R3 | S1 |
| S5 | adjoint derivatives of growth rates and marginal points through the equilibrium | O9; O3 as beta scans on R3, R5 | S1, S2 |
| S6 | error-controlled adaptivity of the mesh and the harmonic window (dual-weighted residuals) | the one-sided-window trap of the [lessons page](lessons/ideal-mhd-stability.md) detected automatically | S1 |
| S7 | ballooning; global-to-local limit; published Mercier profiles | O7 on R2 to R4 | S1 |
| S8 | resistive and viscous spectra from the visco-resistive Jacobian; thin resistive wall | ideal limit equals S1; RM-B2 tearing; R6 | S1, S2 |
| S9 | island states: K of the closure residual with M in a declared constraint class, compatible spaces without global surfaces | RI1 to RI4; OI7 on the nested limit; no pollution (O5) | S1, S8 |
| S9b | stellarators with islands | RI5 (also needs S8), RI6 | S9, S3 |
| S10 | performance: supernodal and dense-front complex factors in FortSparse, matrix-free and block eigensolvers | O10 against TERPSICHORE and DCON at matched accuracy | S1 |

Within S1 and R3 the flux-coordinate oracle still needs published PEST cases,
DCON on the same input and Boozer-file input. Within S3 the flux-coordinate
lane reads VMEC states and runs TERPSICHORE on the same states, with the open
items of the [LHD benchmark](#lhd-fixed-boundary-benchmark-n--2-family), and
the map lane still needs 3D map states.
The full texts of [25] to [31] are read before the rung that uses them is
frozen.

## Alfven eigenmodes and structure-preserving kinetic-MHD (P1h)

Roadmap item P1h extends MILCA's shared 3D equilibrium, ideal-MHD stability
(P1e) and drift-kinetic resonant-transport (P1a) infrastructure to 3D Alfvén
eigenmodes, linear kinetic drive/damping and nonlinear wave-particle saturation
on a single structure-preserving FEEC and guiding-centre foundation.

The goal is an open stellarator benchmark of Alfvén eigenmodes driven by
energetic particles, built like the ITPA-EP TAE benchmark for tokamaks [51]:
published equilibria (Landreman-Paul QA, then W7-X), a prescribed fast-ion
distribution, published inputs and open-source comparators. Stages A1 to A4
each supply one column of that comparison, and each starts once the P1e and
P1b gates of its equilibrium have passed.

### Unified action-angle connection to NTV

In action-angle variables \((J,\theta)\) of the unperturbed guiding-centre
Hamiltonian \(H_0(J)\), any electromagnetic perturbation takes the form

\[
H_1(J,\theta,t) = \sum_m H_m(J)\,e^{i(m\cdot\theta - \omega t)},
\qquad
m_2 \omega_b(J) + n \Omega_{\mathrm{tor}}(J) = \omega.
\]

- At \(\omega = 0\), this operator is resonant 3D neoclassical toroidal
  viscosity (NTV) and error-field torque, with zero net energy exchange
  (\(dE/dp_\varphi = \omega/n = 0\)).
- At \(\omega = \omega_A \neq 0\), the same resonance integral yields the
  perturbed kinetic energy \(\delta W_k(\omega)\), linear Alfvén-eigenmode
  drive and Landau damping, with energy-momentum lock
  \(dE/dp_\varphi = \omega_A/n\).
- Near resonance, both share the pitch-layer broadening operator
  \(i\,\Omega_{\mathrm{res}}(\eta)\,g - \nu\,g'' = S\), linking collisional
  Dupree broadening and nonlinear wave-trapping width
  \(\delta\eta_{\mathrm{NL}} = 2\sqrt{|H_m|/|m\cdot\Omega'|}\).

Extracting \((\omega_b,\Omega_{\mathrm{tor}},H_m)\) directly from MILCA's 3D
guiding-centre orbits generalizes single-well axisymmetric action-angle methods
(NEO-RT) to general multi-well 3D stellarator equilibria, including helically
trapped particle resonances.

### Three-way internal verification benchmark

Every linear and nonlinear kinetic-MHD claim in P1h is checked across three
independent numerical methods sharing the same equilibrium, FortSym kernels
and background distribution \(f_0\):

1. **Method A (zero-noise action-angle / continuum):** deterministic
   \(\delta W_k(\omega)\), growth rate \(\gamma\) and quasilinear diffusion
   from the 3D orbit-spectrum harmonic solver or MILCA \(hp\) drift-kinetic
   discretization.
2. **Method B (prescribed-mode Monte Carlo / symplectic pusher):** an
   independent guiding-centre ensemble pushed in fixed eigenmode fields
   \((\omega_A,\delta\phi,\delta A_\parallel)\). In the small-amplitude limit,
   \(\gamma = -\langle\dot E\rangle/(2 E_{\mathrm{wave}})\) must converge as
   \(1/\sqrt{N_p}\) to Method A. At finite amplitude, Method B measures exact
   wave-particle trapping, resonance overlap and fast-ion loss without field
   feedback.
3. **Method C (self-consistent 3D structure-preserving FEEC / \(\delta f\) PIC hybrid):**
   variational pullback electromagnetic \(\delta f\) PIC [45,46,47,48,49] or
   FEEC MHD-kinetic hybrid [50] on MILCA's curved 3D FortFEM mesh (avoiding
   flux-coordinate axis singularities). Its linear phase must agree with both
   Methods A and B and published benchmarks [51]. Its nonlinear phase is
   checked by replaying C's saved field trace \((\delta\phi(t),\delta A_\parallel(t))\)
   through Method B to separate PIC weight noise, pullback error and charge
   deposition defects from physical saturation.

### P1h stages

| Stage | Content | Exit gate | Needs |
|---|---|---|---|
| A1 | 3D shear-Alfven continua ([continuum](alfven.md)) and gap eigenmodes via shift-invert on MILCA's linearised ideal-MHD operator | analytic cylinder and circular-tokamak continua and TAE gap, the omega -> 0 limit against TERPSICHORE [R1] and AGNI [R10], continua and gap modes against STELLGAP [52,R7] and FAX [R8] on the Landreman-Paul QA and W7-X equilibria | S1, S3 |
| A2 | 3D orbit-spectrum harmonic extractor and pitch-layer kernel for \(\omega = 0\) and \(\omega = \omega_A\) | \(\omega = 0\) matches NEO-RT NTV torque and superbanana plateau in axisymmetry and the near-quasisymmetric limit [53], \(\omega = \omega_A\) reproduces the published ITPA-EP TAE \(\delta W_k\), \(\omega_r\) and \(\gamma\) [51] | A1, P1a |
| A3 | Prescribed-mode Monte Carlo / symplectic guiding-centre energy-exchange and loss harness (Method B) | linear \(\gamma\) at \(\delta B/B \ll 10^{-5}\) converges at \(1/\sqrt{N_p}\) to A2, at \(\delta B/B \sim 10^{-4}\) to \(10^{-3}\) the resonance width \(\delta\eta_{\mathrm{NL}}\), Chirikov overlap and wall losses checked against SIMPLE and ASCOT5 | A1, A2 |
| A4 | Self-consistent 3D structure-preserving FEEC / pullback \(\delta f\) PIC hybrid (Method C) | linear phase matches A2, A3 and [51], nonlinear saturation checked by field-trace replay in A3 and against JOREK3D [54,R9] | A2, A3 |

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

Open-source comparators, studied and run, no code taken from them. Each
comparison records the revision it ran.

- R1. TERPSICHORE, Apache-2.0, https://gitlab.epfl.ch/spc/public/terpsichore.
  The LHD runs use the mirror https://github.com/krystophny/terpsichore at
  4627e5bc00f8f7bdb40af334e76d09b2561f06c7 (tag 1.2 with bounds repairs of
  the equilibrium input), which gives the eigenvalue of tag 1.2 on the 1.8 %
  state.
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

STARWALL is used only through [4]. Its code is not public.
