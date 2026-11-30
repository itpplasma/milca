# Equilibria, imported candidates and TIAGO inference

The [nonnested vacuum](equilibrium-nonnested.md) and
[finite-pressure stationary](equilibrium-nonnested-nn2.md) models provide
island-capable fields and derivatives. The
[TIAGO benchmark](../benchmarks/tiago-provider/README.md) connects them to
polarization and inference code.

## Stationary state

An equilibrium or stationary state is a solution of the selected physical
equations,

\[
R(U;\theta)=0.
\]

It is not tied to EQDSK, VMEC, nested flux surfaces or any other file or
coordinate representation. Open systems with sources, collisions, walls or
transport have stationary states that are neither thermodynamic nor
ideal-MHD equilibria, and they use the same residual and implicit-derivative
structure.

The map from inputs to stationary state need not be unique. Two valid
stationary solutions are two equilibria and stay separate. Each result records
its initial state, external data, continuation or evolution history and
solution identifier where these matter.

## Imported equilibria as candidates

Imported data serve as usable field or state data, as an initial guess for a
native stationary solve, as an independent cross-code comparator, and as a
source whose residual, interpolation and convention errors can be checked.

Physical units, orientation, flux and toroidal-angle conventions, field
periods and vector-component conventions are normalised at the adapter
boundary, so the source code's coordinate assumptions never enter the physical
model. libneo readers and converters perform this normalisation where they
exist. An evaluator too entangled to differentiate or certify only normalises
the source data, from which a native MILCA representation is built.

## Axisymmetric MHD

MILCA solves Grad–Shafranov natively for fixed and free boundary
([Grad–Shafranov](grad-shafranov.md)). An imported EQDSK/gEQDSK is read and normalised, its field and profiles are
reconstructed, its divergence, Ampère, Grad–Shafranov and boundary residuals
are evaluated, its inputs are recovered, and it is re-solved natively for
comparison of observables.

A free-boundary equilibrium cannot in general be reconstructed from the EQDSK
alone. Coil geometry and currents, or an equivalent vacuum or boundary
specification, are additional physical inputs.

## Three-dimensional MHD without nested surfaces

Nested surfaces are useful where they exist. A VMEC/DESC/GVEC state can be the
cheapest representation of a smooth nested equilibrium and serves directly, as
initializer or as preconditioner. The general physical-space formulation stays
valid through islands, stochastic regions, separatrices and wall contact.
Reference families:

- VMEC/DESC/GVEC assume nested flux surfaces
  ([MRX §1.2](https://arxiv.org/abs/2510.26986)) and are the
  nested-equilibrium references.
- [MRX](https://arxiv.org/abs/2510.26986) (Blickhan, Stratton, Kaptanoglu) is
  the closest structure-preserving, differentiable, physical-space comparator:
  FEEC splines, relaxation and inexact Newton, finite-β islands and chaos.
- The resistive finite-pressure solver of
  [Zhang, Zhu and Hegna](https://arxiv.org/abs/2412.18922) (CPC 320,
  109961, 2026) is the closest resistive non-nested comparator: isoparametric
  C¹ triangles in the poloidal plane times toroidal Fourier modes, no
  nested-surface assumption.
- HINT/HINT2 and PIES are earlier nonnested full-pressure iterations.
- SPEC and [SPECTRE](https://doi.org/10.1088/1361-6587/aebef8) solve
  multi-region relaxed MHD (MRxMHD), with stepped pressure and a different
  constraint set.
- ANIMEC ([Cooper et al., CPC 180, 1524, 2009](https://doi.org/10.1016/j.cpc.2009.04.006))
  is the 3D free-boundary anisotropic-pressure comparator.

Dropping nested surfaces does not drop ideal-MHD force balance. For smooth
static ideal MHD,

\[
\nabla p=J\times B,\qquad B\cdot\nabla p=0.
\]

An ergodic magnetic region therefore cannot support a smooth pressure
gradient. Pressure flattening, ideal barriers or current sheets, relaxed
regions and nonideal evolution are model choices.

Grad doubted that smooth toroidal equilibria with non-constant pressure exist
without a continuous symmetry. Two 2026 preprints give counterexamples:

- [Landreman, arXiv:2609.26742](https://arxiv.org/abs/2609.26742): closed-form
  analytic families with two field periods, stellarator symmetry and exact
  nested surfaces, with ∇p vanishing only on the axis. One family has uniform
  ι=2, the other sheared ι. This refutes Cardona et al. 2025, Conj. 2.5.
- [Gómez-Serrano, Liehr and Taylor, arXiv:2609.24739](https://arxiv.org/abs/2609.24739):
  smooth solutions with cyclic symmetry, certified in Lean 4.

Existence is thus not an obstruction in principle. Existence for a given boundary and profile set, and the behaviour on rational
surfaces with sheared ι, remain case-specific. The analytic families serve as
exact 3D benchmarks ([benchmarks](benchmarks.md)).

## Solution classes

A 3D computation states its class, which fixes the function space, the
residual and the meaning of convergence.

| Class | Solutions | Space and residual |
|---|---|---|
| (a) Smooth ideal | Smooth B, p with J×B=∇p, B·∇p=0 | Conforming FEEC, B ∈ H(div), J = curl B strongly |
| (b) Weak ideal | Current sheets, tangential discontinuities, pressure jumps, singular rational-surface currents | Broken/interface FEEC; B ∈ H(div), J = curl B in an interface-aware sense (jump conditions on interfaces) |
| (c) Resistive stationary | Steady states of resistive (or Hall/XMHD) evolution | Residual of the stated non-ideal stationary equations |
| (d) MRxMHD relaxed | Stepped-pressure Taylor-relaxed states | Multi-region energy functional with declared invariants |

A class (a) solver does not certify a class (b) state, and a class (b) state is
not a class (c) or (d) state, even when the fields look alike.

## Topology rules

- In an ergodic connected region p is constant, because B·∇p=0.
- Islands carry p(ψ_island) on their internal surfaces.
- Ideal evolution cannot reconnect. A topology different from the initial one
  needs initial or continuation data with that topology, an admissible weak
  state (class b), an ideal bifurcation, or non-ideal physics.
- The physics model, not a numerical switch, decides which topology changes
  are allowed. A regularisation is never tuned until islands appear or vanish.
- History dependence enters through the selected equations and initial or
  continuation data, not through a topology flag. Ideal evolution preserves
  its frozen-in constraints, MRxMHD-like models retain a finite declared
  invariant set, and resistive MHD/Hall/XMHD reconnect according to their
  equations.
- Increasing and decreasing a control parameter may reach different
  stationary states, and both are kept if distinct.

## Certification outcomes

Besides "certified", a 3D result may be a candidate equilibrium, residual
verified, topology diagnostic converged, or existence certificate unavailable.
Near bifurcations and in stochastic regions certification can fail, and the
result carries the label of what was established.

## Kinetic and open-system stationary states

The same contract extends from MHD to DK/GK/FK. Collisionless kinetic
equilibria are highly nonunique. With collisions, sources, transport, neutrals
and walls the relevant object is a balanced stationary solution rather than a
collisionless equilibrium.

## Physics-exact families as forward models

The [exact-force-balance and coordinate-consistency plan](exact-force-balance-coordinate-plan.md)
asks whether an analytic or certified coefficient family can enforce interior
ideal-MHD force balance identically while boundary, coil, profile and
measurement inputs are imperfect targets. A converged finite-element/Newton
residual is not a pointwise-exact equilibrium, and a fixed-profile analytic
family may lack the freedom to reproduce measured data. The fit defect is
reported separately from the physical residual and the numerical
certification.

For regular nested equilibria the Boozer and Hamada routes of libneo are
compatibility tests, not proofs of force balance. Their resonant small
divisors and the degeneration of the current-based Hamada route at zero
pressure gradient stay explicit.

## Interface to TIAGO

MILCA provides the differentiable forward model: stationary or evolution
solve, physical state and observables, JVP/VJP and implicit tangent and
adjoint actions, numerical certification, and model-reduction error.

TIAGO holds measurements and diagnostic likelihoods, correlated noise and
calibration models, nuisance parameters and priors, MAP/least-squares
reconstruction, posterior/Laplace covariance, and the comparison of candidate
equilibria. Its VMEC++ exact-adjoint reconstruction is an independent
reference.

## Several equilibria and local Laplace UQ

If the same data are compatible with equilibria A and B, two local inverse
problems are solved:

\[
p(\theta\mid d,A)\approx N(\hat\theta_A,C_A),\qquad
p(\theta\mid d,B)\approx N(\hat\theta_B,C_B).
\]

TIAGO may attach evidence- or prior-derived weights and report a finite
mixture of these local Laplace approximations. The physical states stay
separate. An average of A and B may satisfy neither set of equations.

## Uncertainty components

These stay separate: measurement and calibration uncertainty, posterior
uncertainty conditional on a model and equilibrium, diagnostic-model
uncertainty, numerical error, physical model and reduction error, stochastic
sampling uncertainty, and the existence of several distinct stationary
solutions. Deterministic intervals, posterior standard deviations and
model-error bounds are not combined by root-sum-square without a justified
joint probability model.
