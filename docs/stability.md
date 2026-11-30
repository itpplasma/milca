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
DCON on the same input and Boozer-file input. Within S3 the map lane still
needs 3D map states and the comparison with TERPSICHORE on the same states.
The full texts of [25] to [31] are read before the rung that uses them is
frozen.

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
7. W. A. Cooper, U. Schwenn, G. Y. Fu, R. Gruber and D. V. Anderson,
   Phys. Fluids B 4, 1401 (1992).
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

Open-source comparators, studied and run, no code taken from them. Each
comparison records the revision it ran.

- R1. TERPSICHORE, Apache-2.0, https://gitlab.epfl.ch/spc/public/terpsichore.
- R2. GPEC (Fortran, includes DCON), MIT,
  https://github.com/PrincetonUniversity/GPEC.
- R3. GPEC (Julia), MIT, https://github.com/OpenFUSIONToolkit/GPEC.

STARWALL is used only through [4]. Its code is not public.
