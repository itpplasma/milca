# Moment models: fluid, gyrofluid, Landau-fluid and gyromoments

## Role in the hierarchy

Moment models are controlled reduced states between bulk fluid descriptions and
kinetic distributions:

\[
{\rm MHD/fluid}
\rightarrow
{\rm anisotropic\ fluid}
\rightarrow
{\rm gyrofluid/Landau\ fluid}
\rightarrow
{\rm gyromoments}
\rightarrow
{\rm GK}
\rightarrow
{\rm FK}.
\]

## Parent structure

Where available, derive reduced moments from a variational gyrokinetic or
kinetic parent rather than guessing closures term by term. A typical
gyrokinetic expansion is

\[
F_s(R,v_\parallel,\mu)
=
\sum_{p,j} N_s^{pj}(R)\,
H_p(v_\parallel)\,L_j(\mu B),
\]

or an explicitly declared equivalent basis.

The kinetic equation generates an infinite hierarchy for \(N_s^{pj}\).
Selecting a finite index set plus a closure gives a moment model.

Very small retained sets give gyrofluid equations. Larger sets produce a
gyromoment representation. A closure may represent unresolved phase mixing,
collisions or both, but these physical effects must not be conflated.

## Fluid and anisotropic moment branches

Ordinary fluid options include density, momentum, scalar pressure and selected
heat fluxes. Space-plasma and strongly magnetized applications also need
anisotropic pressure states such as

\[
p_\parallel,\qquad p_\perp
\]

and CGL/six/ten-moment closures.

A ten-moment pressure tensor does not close itself. The third moment or a
nonlocal closure is a physical model choice.

Braginskii, CGL and Landau-fluid closures are not a monotone accuracy ladder.
Their assumptions differ.

## Gyrofluid

A gyrofluid model retains a declared subset of gyrocenter moments together
with the consistent polarization, magnetization, FLR and field couplings of
their ordering.

The defining structural requirement is a correct free-energy/energy-transfer
ledger. Scott's GEM work is an important reference for deriving coupled terms
from free-energy consistency. Kendl's TIFF/T3FF are useful full-f/full-k
gyrofluid comparison cases when their assumptions match.

"Full-k" or "full-f" in a reference model does not mean full kinetic. It names
particular retained nonlinear/FLR amplitudes within a gyrofluid ordering.

## Landau-fluid closure

Hammett--Perkins-type closures approximate collisionless phase mixing and
Landau response through rational or nonlocal moment closures. They bridge fluid
dynamics and kinetic linear response.

A Landau-fluid closure must declare:

- the response function/rational approximation
- parallel geometry and boundary realization
- retained moments
- collision treatment
- free-energy/damping interpretation

Landau damping represented by closure is not Coulomb entropy production.
On open SOL field lines, a periodic Fourier closure is not automatically valid.

## Gyromoment hierarchy

The gyromoment branch makes the retained index set explicit and configurable.
Increasing moments helps only if the numerics also control

- streaming recurrence/reflection from the truncation
- collision coupling
- phase-space measure
- nonlinear products
- moment-tail reconstruction

The same calculation can be repeated at increasing moment count with geometry
and physical inputs fixed.

A successful finite hierarchy is a certified solution of that finite model.
Calling it GK requires a separate tail/closure remainder argument or convergence
evidence with the correct status.

## Hamiltonian, metric and open-system structure

A closed reversible moment system has the form

\[
\dot U=J(U)\nabla H(U),\qquad J^\dagger=-J.
\]

Collisional and dissipative pieces have the form

\[
\dot U=M(U)\nabla S(U)
\]

with the correct symmetry, positivity and degeneracies for the selected model.

Sources, profile maintenance, sheath losses, curvature drive and other open
terms are ports. Their energy/free-energy contribution is shown explicitly.

A structure claim requires more than a visually conserved scalar. If a Poisson
bracket is claimed, Jacobi or the appropriate reduced structure must be
established for the semi-discrete form.

## Numerical machinery

The lowest-dimensional slab models use Fourier actions directly. General geometry
uses the common FortFEM/FCI infrastructure.

Reusable primitives include:

- perpendicular Laplacian/Helmholtz solves
- Poisson brackets
- parallel derivative/FCI actions
- gyroaverage/FLR operators
- moment coupling matrices
- closures
- electromagnetic field blocks

All continuous project-owned local leaves are FortSym-generated with
primal/JVP/VJP.

Small moment counts give compact dense or tensor blocks instead of a general
sparse representation.

## Turbulence ladder

1. Hasegawa--Mima
2. Hasegawa--Wakatani
3. interchange/blob
4. minimal ITG gyrofluid
5. electromagnetic drift-Alfvén
6. a Scott/Kendl-compatible gyrofluid case

Each case starts with a linear dispersion or growth benchmark and an exact
semi-discrete invariant, source and sink ledger before nonlinear turbulence.
The cases are cheap enough for students and profiling, and their operators and
free-energy structure stay compatible with the full hierarchy. They do not
displace the direct steady kinetic spine.

## Link to GK

For common physical observables and inputs, a sequence

\[
N_{\rm moments}=N_1<N_2<\cdots
\]

is compared with a gyrokinetic reference. Numerical error is recorded separately
from moment truncation and model discrepancy.
The adjoint of the higher-fidelity problem can weight the unresolved moment
defect and select the moments that matter for the requested observable.

## Acceptance

- analytic wave and instability limits
- exact low-moment invariant identities
- Scott/GEM or Kendl TIFF/T3FF overlap where the equations match
- gyromoment/GK cross-comparison
- collision and entropy limits
- adjoint pairing
- performance scaling with moment count

## External references

A named external code is an oracle only for the overlapping model, not for the
entire gyrofluid category.
