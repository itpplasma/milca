# Certification specification

## Result states

A MILCA result states exactly what has been established.

| State | Meaning |
|---|---|
| candidate | floating-point result and diagnostics only |
| certified-discrete | rigorous enclosure of a finite algebraic problem |
| certified-continuous | rigorous enclosure for the named continuous model |
| formally-certified-continuous | continuous certificate additionally checked by a proof assistant |
| probabilistically-certified | statistical confidence statement with declared probability assumptions |
| approximate-bound | error may exceed the reported radius by declared epsilon_b, with analytical or scoped validation support, not a certificate |
| indicator | diagnostic without a supported remainder or coverage guarantee |
| certification-failed | one or more required premises did not close |

The priority is useful certified-continuous results. Interval arithmetic and
early scientific promotion do not require a proof assistant.

A Monte Carlo statistical interval is not a deterministic inclusion. When
deterministic discretization bounds and statistical uncertainty coexist, both
are reported.

The [error-control strategy](error-control-strategy.md) distinguishes two
relaxations. Loosening keeps `e_true <= eta` and reports the efficiency index
where an independent reference exists, with about ten as a useful target.
Approximate evaluation permits `e_true <= (1+epsilon_b)*eta`, default
epsilon_b=5%, with its own status and justification, and the inflated radius is
accepted against the observable budget. Neither a guessed percentage nor
small-reference calibration proves a general remainder.

Tiers: E indicators drive adaptation, P states a confidence law for the
algorithm's randomness, D uses proved aggregate arithmetic budgets, A reports
controlled approximate evaluation, and S keeps strict audit arithmetic. D and
S share the same deterministic containment requirement. Final or checkpoint
certification is valid when it covers the entire intervening residual and all
requested outputs. A primal certificate never upgrades a derivative whose
error status is unavailable.

## Certified model and outputs

A certificate names

- the continuous equations or operator
- the phase space or domain and boundary conditions
- constraints, gauges and nullspaces
- all physical parameters and input data
- the function space and norm
- the reconstructed numerical candidate
- the observable
- the stability or existence theorem used.

It covers the named model only, not model reduction, uncertain atomic data,
experimental calibration, posterior or reconstruction uncertainty, or physical
adequacy.

Every reported state, field, cell quantity, observable and requested gradient
carries its own bound and status, and the whole requested set is covered. A
pointwise band needs a pointwise or whole-cell theorem. An L2 or energy
enclosure can bound a suitable cell average or weak observable. Statistical
bands state their probability assumptions. An unavailable bound is reported
as candidate or failed certificate with the missing premise named, never as a
manufactured finite band.

Plots keep full interval widths and reconstruction semantics. A sampled
endpoint band does not enclose a nonlinear curve between endpoints without a
remainder, while whole-cell ranges do. The theorem covers the declared
reconstruction, not a smoothed display curve.

## Reconstruction and inference uncertainty

A TIAGO posterior or covariance describes uncertainty in physical and nuisance
parameters conditional on a forward and diagnostic model. A MILCA numerical
certificate encloses the solution or observable of that forward model. A MILCA
model-reduction bound compares physical models. These are separate
components. A Gaussian or Laplace posterior standard deviation is not combined
with a deterministic interval radius or a model-reduction enclosure by
root-sum-square unless an explicit probabilistic dependence model justifies it.

When the same measurements support several distinct equilibria, each MILCA
solution is certified locally and fitted separately, as separate fits or a
finite mixture of local Laplace approximations. One closing local radii or
Krawczyk argument does not imply global uniqueness, and physically or
topologically distinct states are not averaged into one equilibrium.

## Accuracy targets and arithmetic budgets

Each observable or gradient component Q declares units, scale s_Q, relative
tolerance rtol_Q and absolute floor atol_Q. A certified interval is accepted
when its radius is at most

```
tau_Q = atol_Q + rtol_Q*s_Q ,
```

default rtol_Q = 1%. Near-zero or signed quantities need a meaningful scale
and absolute floor, since relative error to a possibly zero candidate is
undefined.

At most 1% of tau_Q goes to arithmetic after stability and observable
amplification, about `1e-4*s_Q` for a negligible floor. This is a stopping and
refinement budget, not a statement about floating-point error. Residual
evaluation, inverse and stability constants, goal correction and final
observable arithmetic are bounded and propagated through the theorem.
Discretization, source approximation, boundary and complement, and nonlinear
remainder terms fit the total radius. Parameter, model and statistical
uncertainties keep separate budgets.

## Solver and certifier separation

The production solver is untrusted and may use FP64, GPUs, approximate
preconditioners, mixed precision, relaxed or nondeterministic reductions and
heuristic continuation. It produces a candidate \(\bar U\).

The Fortran certifier independently evaluates the quantities of the theorem
with FortNum interval, ball and verified primitives. The workhorse path uses
FP64 centers with proved aggregate rounding and analytical remainder bounds. A
reduction bound needs its operation count, magnitude bounds and rounding
assumptions, and a fixed percentage inflation proves nothing. Transcendental
errors, conditioning, reductions, underflow, overflow and conversion to
reported endpoints are enclosed. Unsupported arithmetic conditions fail
explicitly or select a supported evaluator.

Strict mode uses outward interval operations and higher precision where
needed. Workhorse and strict modes meet the same containment contract and
differ in cost and tightness. The workhorse error-bound accumulation and
emitted endpoints themselves use rigorous arithmetic. Strict-mode agreement
verifies but does not replace the workhorse proof. Numerical leaves come from
retained FortSym definitions, with rigorous targets where supported. A shared
symbolic DAG prevents formula drift but does not prove that the formula is the
intended physics, so independent mathematical and physical oracles remain
necessary.

A certificate is prepared once for immutable candidate, source and parameter
data and reused in batched postprocessing. Point or cell rendering does not
repeat a global normalization, inverse or residual audit per sample. Any
change of a bound input requires recomputation. Solve, certificate preparation
and postprocessing time and memory are recorded separately.

## Certificate gates for unknown solutions

The gates are, in order, damped periodic transport, the bounded reflecting
Fokker-Planck problem with arbitrary compatible sources, and self-consistent
nonlinear VPFP. Each keeps independent analytical benchmarks, corrupted-data
rejection, two-resolution evidence and time and memory at the requested
observable and gradient accuracy.

### Damped periodic transport

On a finite velocity interval, with prescribed E=0, constant nu>0 and a
declared smooth periodic source `g=nu*B+S`,

```
L f = (nu + v*d_x) f = g,
L^-1 g(x,v) = integral[0,infinity] exp(-nu*t)*g(x-v*t,v) dt.
```

The characteristic resolvent gives existence and `||L^-1||_infinity <= 1/nu`,
including v=0. The checker evaluates only the continuous residual
`r=g-L fbar` and concludes

```
||f-fbar||_infinity <= ||r||_infinity/nu ,
```

without evaluating the solution formula. It requires a periodic reconstruction
differentiable in x, rigorous whole-domain source and residual evaluation, all
omitted source modes and velocity-cell remainders, and a bounded observable.
For `Q(f)=integral q*f` the coarse goal bound is `||q||_L1*||r||_infinity/nu`
plus observable arithmetic and quadrature. An approximate adjoint can tighten
it under the matching continuous theorem. The continuous inverse controls
every spatial mode, which a finite residual alone does not. No whole
velocity-line claim is made. The argument is in
[transport-certificate.md](transport-certificate.md).

### Bounded reflecting Fokker-Planck

For arbitrary compatible sources, the positive equilibrium weight makes the
diffusion operator symmetric. The mass nullspace is fixed, a continuous
weighted stability bound is proved, and a weak equilibrated-flux defect is
certified. Piecewise-linear candidates have derivative jumps, so cellwise
strong residuals that omit them are invalid. Load integration, flux balance,
boundary and mass defects are accounted for, and any pointwise bridge is
established separately
([flux contract](adjoints-structure.md#continuous-flux-and-variational-bounds)).

Self-consistent nonlinear VPFP does not inherit the prescribed-field `1/nu`
bound. It needs a local inverse and existence argument that controls
kinetic-field coupling, charge compatibility, potential gauge, boundaries and
continuous complements. Exact solutions are benchmark oracles, not production
error estimators.

## Nonlinear steady states

For

\[
F(U)=0
\]

the general mechanism is a Newton--Kantorovich, Krawczyk or radii-polynomial
theorem. With an approximate inverse \(A\) and

\[
T(U)=U-AF(U),
\]

rigorous bounds

\[
\|AF(\bar U)\|\le Y,
\qquad
\sup_{U\in B(\bar U,r)}\|I-ADF(U)\|\le Z(r)
\]

and a self-mapping and contraction inequality prove a nearby solution and,
when the theorem provides it, local uniqueness. Nullspaces from conservation,
gauge, translations or equilibrium families are constrained explicitly, since
a pseudoinverse is not a proof. A continuous certificate controls both the
resolved space and the unresolved complement.

## Coercive and SPD problems

Positive and coercive operators are early certificate targets. For

\[
Au=b,\qquad A=A^\dagger\succeq\alpha I,\quad \alpha>0,
\qquad r=b-A\bar u,
\]

\[
\|u-\bar u\|\le \frac{\|r\|}{\alpha},\qquad
\|u-\bar u\|_A^2=r^\dagger A^{-1}r.
\]

A preconditioner \(P\) with verified spectral equivalence

\[
c_1P\preceq A\preceq c_2P
\]

turns \(r^\dagger P^{-1}r\) into cheap upper and lower energy estimates, so
the same preconditioner accelerates the solver and supports the estimator.
CG and Lanczos recurrence data give further energy-error bounds when their
spectral assumptions are verified.

## Continuous PDE discretization error

An algebraic residual bound alone does not certify the continuous PDE. For
elliptic and coercive FEM problems, equilibrated-flux and Prager--Synge
functional a posteriori estimates are preferred, using FortFEM's compatible
\(H^1\) and \(H({\rm div})\) spaces. A conforming approximate state \(v\) and
an equilibrated flux \(y\) satisfying the continuous balance bound the energy
error by a computable constitutive defect. DG or broken states need a
conforming reconstruction or a theorem that accounts for jump distributions.

## Kinetic and spectral complements

Continuous kinetic certification may need bounds for

- omitted spatial modes or elements
- momentum-domain tails
- radial basis truncation
- spherical harmonics above \(L\)
- Fourier modes outside the retained band
- collision-potential solves
- nonlinear mode coupling into omitted complements
- characteristic and interpolation defects
- field reconstruction and exterior boundaries
- arithmetic rounding.

Tail estimates are analytical or numerical bounds, not extrapolation from the
last few coefficients.

## Adjoint quantity-of-interest bounds

For

\[
Au=b,\qquad Q(u)=q^\dagger u,\qquad A^\dagger z=q,
\]

with approximate primal and adjoint states,

\[
r=b-A\bar u,\qquad r_z=q-A^\dagger\bar z,
\]

the observable correction is \(\bar z^\dagger r\), and in the SPD case

\[
\left|
Q(u)-Q(\bar u)-\bar z^\dagger r
\right|
\le
\|r_z\|_{A^{-1}}\|r\|_{A^{-1}}.
\]

This gives tight certificates on scientific observables without tight
full-state norms. Nonlinear problems use the linearized adjoint plus a
rigorous nonlinear remainder and stability argument.

## Model defects

Model error is deterministic structure first, not automatically a random
variable. For a cheap model \(R_0(U_0)=0\) and a richer model \(R_1\), lift
\(U_0\) into the richer state space and evaluate

\[
d_{0\to1}=R_1(LU_0).
\]

With the richer-model adjoint \(R_{1,U}^\dagger\lambda=Q_U^\dagger\),

\[
-\lambda^\dagger d_{0\to1}
\]

is the leading observable-specific model correction. A verified stability
constant plus a nonlinear or reduction remainder turns it into a rigorous
model-error bound. For an asymptotic derivation with small parameter
\(\epsilon\), the actual truncation formula is kept with, where possible,

\[
|\mathcal R_{p+1}|\le C\epsilon^{p+1}.
\]

Sparse richer-model solves may calibrate constants or detect breakdown.

For a decomposed defect \(d=\sum_k d_k\), \(-\lambda^\dagger d_k\) is the
first-order contribution of each part to the observable and decides whether to
refine spatial resolution, velocity tails, collision fidelity or a reduced
model. It is an indicator until the remainder and stability theorem holds.

For \(F_1=F_0+\Delta F\), the rich-model defect at a cheap-model candidate may
close a validated nearby-solution theorem, which makes a full rich nonlinear
solve unnecessary. If it does not close, no model-error certificate is
claimed.

## Structural checks for collisional transport

Scoped structural evidence covers invariant nullspaces, weighted
self-adjointness or the Onsager--Casimir transformation, nonnegative entropy
production, constrained coercivity or spectral gap, and reciprocal transport
coefficients. A discrete PSD matrix is not a continuous collision spectral
gap, so the function space and complement belong to the theorem.

## Rare-event and wall observables

Loss fractions, hitting times and wall loads are often discontinuous
functionals of trajectories, which a generic \(L^2\) ball does not bound.
Certification may require event-location enclosures, transversality and
grazing margins, boundary trace bounds, the measure of an ambiguous set,
validated quadrature or QMC discrepancy, and probabilistic bounds for MC
estimators. The alpha-loss certificate has the form

\[
L_-(T)\le L(T)\le L_+(T),
\]

with the unresolved or grazing initial-condition measure bounded explicitly.

## Monte Carlo and QMC

A random-estimator certificate names the sampling law, independence or
dependence assumptions, estimator, variance or concentration method and
confidence level. A statement

\[
\Pr(Q\in I)\ge1-\delta
\]

differs in meaning from deterministic inclusion. Deterministic QMC may use a
discrepancy and variation bound when both are rigorously established.
Randomized QMC carries both low-discrepancy structure and statistical
uncertainty.

## Uncertainty components

Result metadata keeps these contributions separate:

1. spatial, velocity and angular discretization error
2. time-integration error
3. nonlinear and linear solver and arithmetic error
4. model-reduction error
5. model-interface, promotion and reconstruction error
6. omitted-correlation error
7. classical-quantum reduction error
8. surrogate, interpolation and cache error
9. physical-data and input uncertainty
10. reconstruction and diagnostic posterior uncertainty
11. stochastic sampling uncertainty.

Unresolved systematic or model discrepancy is treated, in order of
preference, by

1. a rigorous analytical or asymptotic remainder
2. an a posteriori rich-model defect with a stability or remainder estimate
3. an enclosed sparse richer-model comparison
4. an empirical cross-model envelope with explicit non-rigorous status
5. probabilistic discrepancy, only as an explicitly chosen model of epistemic
   uncertainty.

Intervals, confidence statements and posteriors are combined only when a
justified mapping and dependence model shows they refer to the same physical
quantity, and heterogeneous uncertainties are not root-sum-squared by default.

## Formal verification

Lean is optional and downstream. Formal targets are small generic theorems
reused across many runs:

- contraction, Krawczyk and radii-polynomial results
- SPD residual and energy bounds
- the adjoint QoI identity and bound
- the Prager--Synge functional estimate
- selected model-defect theorems
- exact finite-dimensional conservation and Onsager identities.

Model-level derivations and their formal targets are in
[theory-map.md](theory-map.md). The HPC solver is not formalized. The trusted
numerical core stays small even without Lean: exact model definition, rigorous
arithmetic, certificate data and a small checker.

## Refinement

Refinement follows checked error contributions and observable sensitivity,
not visual mesh convergence. Controls include spatial \(h/p\), momentum
extent and order, harmonic cutoff, Fourier bandwidth, collision-potential
tolerance, nonlinear tolerance, interval precision and model fidelity. A
larger approximation space can worsen conditioning or interval dependency, so
promotion uses measured certificate width, not resolution.
