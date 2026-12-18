# Differentiability and adjoint policy

Derivative policy and its mathematics. The
[general damped-transport case](general-transport.md) is the first consumer:
generated primal/JVP/VJP leaves, implicit source/damping tangents, continuous
tangent bands and a certified cosine-density directional derivative, with a
Euclidean coefficient pairing in its nodal VJP. Continuous physical goal
adjoints and general nonlinear certified gradients are still to be built.

## Principle

MILCA differentiates mathematical operators and implicit equations, not the
incidental algorithms used to solve them.

Every continuous production operator should expose, where its domain is smooth,

\[
F,\qquad DF\,v,\qquad DF^\dagger w.
\]

Hessian-vector products are added only for a concrete consumer.

FortSym is the primary source of project-owned primal/JVP/VJP expressions.
FortAD, analytical formulas, finite differences and complex-step checks are
independent verification tools. LLVM/Enzyme is optional and must never limit the
supported Fortran compiler set.

## Symbolic source and generated families

A local symbolic definition should be able to emit a family such as

\[
\{K,\ K_{\rm JVP},\ K_{\rm VJP},\ K_{\rm HVP},
  \ K_{\rm strict},\ K_{\rm enclosure},\ K_{\rm CUDA}\}.
\]

Not every member must exist from day one, but no handwritten derivative fork is
introduced merely because an emitter is missing. Add the generic capability
upstream or leave the derivative target explicitly unavailable.

Symbolic common-subexpression elimination is cost-aware. Fewer FLOPs can lose
to additional live temporaries/register spills. Hardware scheduling therefore
remains separate from mathematical simplification.

## Indexed reductions and bounded memory

Derivative generation must preserve lazy/tiled operator structure.

For

\[
a_i=\sum_jF(x_i,y_j),
\]

the JVP and VJP are themselves reductions. Do not materialize the pairwise
matrix or Jacobian.

The VJP should reverse the reduction direction as needed and recompute cheap
tile-local intermediates. The default is **no global derivative tape**.

This policy applies to:

- pairwise kernels
- PIF/particle-in-basis
- FEM quadrature
- sparse angular couplings
- reaction graphs
- collision reductions.

## Implicit function theorem

For a steady/equilibrium state

\[
R(U,\theta)=0,
\]

the tangent solves

\[
R_U\,\delta U=-R_\theta\,\delta\theta.
\]

For a scalar objective \(Q(U,\theta)\), solve the adjoint

\[
R_U^\dagger\lambda=Q_U^\dagger,
\]

then

\[
\frac{dQ}{d\theta}
=
Q_\theta-\lambda^\dagger R_\theta.
\]

This is the default for equilibrium-constrained optimization and mirrors the
useful DESC strategy while remaining compiler-independent and matrix-free.

When the number of parameter directions is small, forward tangents/JVPs are
natural. When the number of scalar objectives is small relative to parameters,
the adjoint/VJP formulation is preferred.

Requested gradients are scientific outputs with their own units, scales,
absolute floors, interval radii and status. Apply the observable accuracy and
arithmetic budgets in [certification](certification.md#accuracy-targets-and-arithmetic-budgets)
to each requested component. Report components whose stability or event
premises fail. Do not omit them or present an uncertified direction as a
certified gradient. Statistical sensitivities retain separate probability and
sampling-error statements.

## External inference consumers

TIAGO is the reconstruction/inference consumer for experimental data. MILCA
must expose enough of the implicit stationary map that TIAGO can compute
diagnostic derivatives without differentiating through the solver algorithm.
The preferred contract is matrix-free: evaluate the forward state/observable,
apply JVPs, and apply VJPs/adjoints in the declared physical pairings.

For a diagnostic map H(U,eta), TIAGO may compose its own reverse-mode
diagnostic derivative with MILCA's implicit adjoint. MILCA does not own the
likelihood, measurement covariance, calibration nuisance parameters, priors or
posterior covariance. The existing TIAGO/VMEC++ exact-adjoint path remains an
independent reference implementation while a future MILCA provider is added.

If several distinct equilibria are supplied to TIAGO, derivatives/covariances
are local to each one. A finite mixture of local Laplace approximations is an
inference-layer construction, and no derivative of an artificial average
equilibrium is required.

## Operations for Python frameworks

JAX, PyTorch and Warp call MILCA operations through the C contract
`fortad.op.v1` of [fortad](https://github.com/lazy-fortran/fortad): value, JVP,
VJP and a self-description, float64 arrays in Fortran order, the fortad status
codes, no state kept between calls. MILCA builds without fortad. The shared
library `libmilca_operations` (option `MILCA_BUILD_OPERATIONS`, on by
default) exports the operations, and the Python package `fortad` loads it. It
is built in its own position-independent tree (`operations-pic` in the build
directory), because position-independent code slows the GS solver by about
5 %, and the ordinary libraries stay non-PIC.

`milca_gs_solovev_fixed` (src/equilibrium/gs_solovev_operation.f90) is the
fixed-boundary Solov'ev equilibrium with \(\mu_0=1\):

\[
A\psi=b(\theta),\qquad \theta=(p',FF',F_{\rm edge}),\qquad
(\psi_s,R_a,Z_a,\psi_a,q_0)=G(\psi,\theta,x_s),
\]

with \(b\) linear in \((p',FF')\) and \(A\) the symmetric stiffness of curved P3
cells after Dirichlet elimination. The tangent is one solve \(A\,\delta\psi=b(\delta\theta)\),
the adjoint one solve with the same factor. The axis is the stationary point
\(x_*\) of a moving weighted \(L^2\) projection \(q\) of \(\psi_h\) onto quartics,
started from the discrete minimum:

\[
q_x=\arg\min_{q\in P_4}\int_{|y-x|<\rho}\Big(1-\frac{|y-x|^2}{\rho^2}\Big)^3\,(\psi_h-q)^2\,dy,
\qquad \nabla q_{x_*}(x_*)=0,
\]

with \(\rho=2r_0(h/r_0)^{3/5}\), \(R_a,Z_a=x_*\), \(\psi_a=q(x_*)\) and
\(q_0=F_a/(R_a\sqrt{\det\nabla\nabla q(x_*)})\). The integral is taken with the
cell quadrature, which reproduces quartics exactly. The radial weight keeps
remainder terms of odd degree out of even coefficients, so the remainder gives
\(O(\rho^6)\) in \(\psi_a\) and \(O(\rho^4)\) in \(x_*\) and \(\nabla\nabla q\),
independent of the mesh. The flux error enters the \(k\)-th derivative as
\(\int g_k(\psi-\psi_h)\) with \(\|g_k\|_{H^m}\sim\rho^{-1-k-m}\), which is
\(O(h^{2p}\rho^{-p-k})\) by duality for cells of degree \(p\), \(O(h^6\rho^{-3-k})\)
for P3. Together:

\[
x_*:\ O(\rho^4+h^6\rho^{-4}),\qquad q_0:\ O(\rho^4+h^6\rho^{-5}),\qquad
\psi_a:\ O(\rho^6+h^6\rho^{-3}+h^4),
\]

where \(h^4\) comes from the spline boundary: \(O(h^{12/5})\) for \(x_*\) and
\(q_0\) and \(O(h^{18/5})\) for \(\psi_a\), with the mesh-dependent flux term
of higher order. With P2 cells the flux term of \(q_0\) is \(O(h^4\rho^{-4})\).
At 64 to 512 boundary points it exceeds the remainder term for every \(\rho\)
that fits inside the plasma, so the error depends on the mesh. A sum over nodes
instead of the integral breaks the symmetry through the node layout. Tangents
follow \(\nabla q_{x_*}(x_*)=0\): \(\delta x_*=-K^{-1}\nabla q[\delta\psi]\), with
\(K\) including the motion of the weights, and \(\delta\psi_a\) is the fitted
flux change at fixed \(x_*\) (envelope). Unlike the discrete minimum, \(x_*\)
has a derivative when the discrete minimum lies on a mesh node or edge. Fewer
than 30 nodes in the cells of the fit give code 1. The boundary contour is a fixed input: the mesh changes with it discontinuously, so
it has no derivative. A sample point on a cell edge gives code 4.

`milca_gs_free` (src/equilibrium/gs_free_operation.f90) is the free-boundary
FEM-BEM equilibrium of `milca_gs_free_boundary` in SI units. With circuit
currents \(I\), law coefficients \(\lambda=(p',FF')\) (cubic pieces in
\(s=(\psi-\psi_a)/(\psi_b-\psi_a)\)) and \(A=K+S_h\),

\[
F(\psi;I,\lambda)=A\psi-B(\psi)\lambda-CI=0,\qquad
J=A-M-u_ag_a^T-u_bg_b^T,
\]

where \(M\) holds the source derivative and the moving-boundary term
\(\sigma\oint_{\Gamma_p}f|_{s=1}v_iv_j/|\nabla\psi|\,dl\), and
\(\delta\psi_{a,b}=g_{a,b}^T\delta\psi\). The axis and the X points are the
stationary points of the weighted \(L^2\) quartic fit of the Solov'ev
operation (`milca_gs_critical_fit`), with the radius
\(\rho=2r_0(h/r_0)^{3/5}\) of the chain (\(r_0=\sqrt{\text{area}/\pi}\), \(h\)
its spacing):

\[
\nabla q_{x_*}(x_*)=0,\qquad \psi_*=q_{x_*}(x_*),\qquad
\delta x_*=-K^{-1}\nabla q[\delta\psi](x_*),\qquad
\delta\psi_*=q[\delta\psi](x_*)+\partial_c a_0\cdot\delta x_*,
\]

with \(K\) the derivative of \(\nabla q_c(c)\) in the centre and \(\partial_c a_0\)
the moving-weight term; \(\nabla q=0\) removes the gradient term (envelope).
\(\psi_a\), \(\psi_b\) and \(g_{a,b}\) therefore do not jump where a critical
point crosses a cell edge or vertex, and the residual is continuous there.
With X points and limiter points (modes 1 and 2), the candidate with the
larger \(\sigma\psi\) sets \(\psi_b\): the equilibrium is limited or diverted
by itself, and Newton keeps the candidate of its iterate along each line
search. Newton runs from a filament seed to \(\|F\|/\|b+CI\|\le10^{-12}\) and
one more step; where it stalls, it is repeated after two Picard steps
\(\psi\leftarrow A^{-1}(B(\psi)\lambda+CI)\), and after one. Tangent and adjoint are

\[
J\,\delta\psi=C\,\delta I+B\,\delta\lambda,\qquad
J^Tw=G_\psi^T\bar y,\quad \bar I=C^Tw,\quad \bar\lambda=B^Tw+G_\lambda^T\bar y,
\]

with the Newton factor of \(J\) (LDL\(^T\) of \(A-M\) and a rank-two
Woodbury update) and one load per law coefficient for \(B\). The outputs move
as

\[
\delta x_{a,X}=-K^{-1}\nabla q[\delta\psi](x_{a,X}),\quad
\mu_0\delta I_p=1^TB\,\delta\lambda+1^T(A-J)\,\delta\psi,\quad
\delta t^*=-\frac{\delta\psi_h(x^*)+\nabla\psi_h\cdot\delta o-\delta\psi_b}
{d\cdot\nabla\psi_h(x^*)},
\]

for the fitted critical points (as above), the plasma current, and the
crossings \(x^*=o+t^*d\) of the LCFS rays (\(o=x_a\)) and gap segments
(\(o\) fixed). Currents, \(p'\), \(FF'\) and the sample points are
differentiable. The outer curve, the chain, coils, knots, targets, hints, seed,
segments and settings are fixed inputs: the mesh depends on them
discontinuously or they select a branch. The output `errors` (relative
residual, chain distance from the LCFS in units of the chain spacing, inf-sup
estimate \(\beta\)) is a fixed output without derivative; \(\beta\) is
reported, not thresholded. The mesh refit stays with the caller, so every
derivative is the derivative of the returned value.

The output `figures` holds \(q_{95}\), \(\beta_p\) and \(l_i\); the
differentiable input `f_vac` is the vacuum \(RB_t\), with
\(F^2=f_\text{vac}^2+2\int_{\psi_b}^{\psi}FF'\,d\psi\). With
\(\Phi(s)=\int_{s'<s}F/R\,dA\) the toroidal flux inside the level \(s\),
\(\psi(s)=\psi_a-s(\psi_a-\psi_b)\), \(P=\int p\,dV\) and
\(W=\int B_p^2\,dV\) over the plasma,

\[
q_{95}=\frac{\Phi(0.96)-\Phi(0.94)}{2\pi\,(\psi(0.96)-\psi(0.94))},\qquad
\beta_p=\frac{2\mu_0P}{W},\qquad l_i=\frac{2W}{\mu_0^2R_aI_p^2},
\]

\(\beta_p\) and \(l_i\) as in FreeGS (`poloidalBeta`, `internalInductance2`).
\(q_{95}\) is the secant of \(q=(1/2\pi)\,d\Phi/d\psi\) over the band and
differs from \(q(0.95)\) by \(0.02^2q''/24\); the area integrals are
\(C^1\) in the levels, so the band average has a derivative wherever the band
edges are regular contours. Each region bounded by a level \(c\) moves with
\(\sigma(\delta\psi-\delta c)/|\nabla\psi|\):

\[
\delta\int_{\sigma(\psi-c)>0}g\,dA=\int\delta g\,dA
+\sigma\oint_{\psi=c}g\,\frac{\delta\psi-\delta c}{|\nabla\psi|}\,dl .
\]

\(p\) vanishes at \(s=1\), so \(P\) has no boundary term. For \(W\) the
boundary integrand \(2\pi|\nabla\psi|/R\) is bounded also at an X point, and
its contour integral in a cell follows from the divergence theorem with the
cell polynomial, without tracing the contour through the saddle. The band
edges use the contour integral of the moving-boundary term of \(J\) with
\(f=F(c)/R\).

The derivative calls return code 4, and name the event, where the derivative
does not exist or the Jacobian is inexact. The value call still returns.

| Event | Margin |
|---|---|
| sample point or ray/segment crossing on a cell edge | \(10^{-9}\) |
| two X points or two limiter points, or a limiter and an X point, bounding together | \(10^{-9}\lvert\psi_a-\psi_b\rvert\) |
| degenerate critical point of the fit, \(\lvert\det H\rvert<10^{-6}\lVert H\rVert_F^2/2\) | |
| bounding limiter point on a mesh vertex (#742) | \(10^{-9}\) |
| ray grazing the level or through the saddle, \(\lvert d\cdot\nabla\psi_h\rvert t^*<10^{-6}\lvert\psi_a-\psi_b\rvert\) | |
| nonzero edge source with the boundary on the separatrix, where \(\oint dl/\lvert\nabla\psi\rvert\) diverges, or on a cell face | |

A singular \(J\) or Schur block gives code 3; a branch jump (the axis or X
point moving more than the search radius from its hint during Newton) gives
code 2. When a limiter point crosses the separatrix at fixed currents and law
amplitudes, \(\psi_b\) and with it the normalised law change everywhere, so
the limited solution need not lie near the diverted one; Newton may then end
with code 2. Concurrent
calls from several threads are safe: the BEM cache, option reading and timers
are guarded, and each call owns its mesh, system and factor.

## Linear solves, roots and eigenproblems

Do not differentiate through iterative solvers when the exact implicit rule is
known.

For

\[
Ax=b,
\]

\[
A\,dx=db-dA\,x.
\]

The reverse solve uses \(A^\dagger\).

For a simple root

\[
g(z,\theta)=0,
\]

\[
dz=-g_z^{-1}g_\theta\,d\theta.
\]

A derivative certificate requires a transversality bound
\(|g_z|\ge\gamma>0\). At root mergers/grazing events, the exact derivative may
be undefined or unbounded. Do not hide this with regularization.

Eigenvalue/eigenvector derivatives require spectral isolation, normalization
and treatment of degeneracies.

## Physical adjoints

The adjoint depends on the physical/discrete pairing. If

\[
\langle x,y\rangle_M=x^\dagger My,
\]

then

\[
A^\dagger=M^{-1}A^*M.
\]

Do not use raw Euclidean transpose as a universal definition.

Operator metadata should declare:

- natural pairing
- self-adjoint or skew-adjoint structure
- nullspace/complement
- time-reversal parity
- positivity/coercivity status.

This connects derivative correctness to energy principles and
Onsager--Casimir reciprocity.

## DESC-style equilibrium projection

When a design parameter changes an equilibrium constraint \(F(x,c)=0\), the
design derivative contains

\[
G_c-G_xF_x^{-1}F_c.
\]

MILCA should realize this with matrix-free JVP/VJP and linearized solves rather
than forming full Jacobians or sensitivity matrices.

A re-solve/projection after each design step is a solver policy. The derivative
of the equilibrium manifold remains the IFT relation above.

## Delta-f and control variates

For

\[
f=F_0(\theta)+\delta f,
\]

differentiate both pieces consistently. A changing reference state contributes
to the tangent/adjoint even if only \(\delta f\) is represented dynamically.

Control variates used only for variance/preconditioning do not change the
target derivative. Record whether \(F_0\) is a physical model component or an
estimator aid.

## Particles, PIC, PIF and blobs

Deterministic particle and blob trajectories are ordinary differentiable
finite-dimensional systems away from events.

PIF is particularly convenient because

\[
\rho_k=\sum_pq_pw_p\widehat S(k)e^{-ikX_p}
\]

has analytic coordinate/weight derivatives that FortSym can emit directly.

For PIC, deposition/gather and field solves must use mutually adjoint
definitions in the declared pairing if that property is claimed.

Particle sorting/binning changes execution order but need not change the
mathematical map. Discrete cell-crossing/event logic may be nonsmooth and must
declare its derivative domain.

## Stochastic methods

Random algorithms have separate derivative semantics. Possible choices are:

- pathwise/reparameterized derivatives with fixed base randomness
- common-random-number directional comparisons
- score/likelihood-ratio estimators
- finite-difference statistical estimators.

These carry variance and may be poor optimization directions. When a
deterministic/control-variate model exists, use its implicit adjoint for design
and treat stochastic gradients/validation separately unless the scientific
target itself is statistical.

## Transient adjoints

For long trajectories, reverse sensitivities require a deliberate
checkpoint/recompute strategy. Do not store the entire trajectory by default.

The plan records:

- state checkpoint memory
- recomputation factor
- event/topology handling
- adjoint stability
- observable time support.

A chaotic/turbulent long-time average may need shadowing/statistical response
methods rather than a naive terminal adjoint.

## Topology and events

Examples of derivative-event surfaces include:

- particle-wall impact
- trapped/passing transition
- separatrix crossing
- magnetic topology change
- adaptive mesh/model switch
- collision/reaction event selection.

A differentiability report states a margin to these events or declares the
gradient unavailable/non-smooth.

Optimization may use a deliberately smoothed surrogate, but the surrogate is a
different model and must be labeled.

## Verification

Every derivative family has at least one independent check:

- analytic derivative
- centered directional difference
- complex step where valid
- JVP/VJP pairing identity
- FortAD/Enzyme comparison where available.

For implicit sensitivities also verify the linearized residual equation.

Check the weighted JVP/VJP identity using the declared physical pairings and
independently evaluated metric/normalization factors. Euclidean leaf duals,
continuous adjoints and the discrete Riesz maps have different interfaces.
Verify source, boundary, constraint and metric derivatives as well as the
interior operator. Integer modes, branch switches and adaptive events are
declared discrete choices, and their algebraic partial derivatives do not establish
a physical derivative across the event.

Performance records include primal, JVP and VJP time/memory for material
operators. A fast primal with an unusable VJP is not automatically the winning
schedule for optimization workloads.

For an implicit consumer, also measure tangent/adjoint solves, rigorous
derivative evaluation, certificate preparation and postprocessing. Compare
total time and peak memory to the requested gradient radius, including primal
error amplification and necessary checkpoint/recompute work. Reuse immutable
certificate data across requested components when their theorem inputs permit.

## Certified sensitivities

A generated derivative is not automatically a certified derivative of the
continuous solution.

A rigorous sensitivity/gradient claim additionally needs:

- continuous differentiability on the verified branch
- inverse/stability bound for \(R_U\)
- rigorous \(R_\theta,Q_U,Q_\theta\) evaluation
- adjoint/tangent solve error
- event/topology margin
- discretization/tail bounds.

The first general consumer uses the arbitrary-source transport equation
`L f=g`, `L=nu+v*d_x`, nu>0, on a fixed periodic spatial and bounded velocity
domain. For source/damping parameter directions its tangent obeys
`L df=dg-dnu*f`. If the certified primal radius is r_f and a reconstructed
tangent has continuous residual `r_t=dg-dnu*fbar-L dfbar`, then

```
||df-dfbar||_infinity <= (||r_t||_infinity + |dnu|*r_f)/nu.
```

Rigorous source/parameter derivative evaluation errors enter r_t. This bound
uses the same proved continuous inverse as the primal and does not
differentiate the numerical solver. With the unweighted physical pairing
`integral dx dv`, the adjoint is `nu-v*d_x` under periodic boundaries. Its
continuous residual and goal-evaluation errors need their own enclosures.
Changing the domain, chart, velocity measure or pairing adds the corresponding
derivative terms.

For nonlinear states, primal uncertainty also changes the tangent/adjoint
operator and parameter/goal derivatives. Bound those variations on the
certified branch, together with solve error and nonlinear remainders. A small
linearized residual at the candidate alone is insufficient. Record event
margins and explicitly unavailable derivatives. Interval gradients for the
supported smooth cases are required outputs when requested. Lean assurance
is optional and does not replace the Fortran containment argument.
