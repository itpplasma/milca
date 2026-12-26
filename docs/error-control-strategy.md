# Error control and performance

The fast solver is untrusted. Every reported observable or requested
derivative carries a named error statement or an explicit unavailable/failed
status. Numerical, model, input/reconstruction and stochastic contributions
stay separate. An inexpensive indicator can drive refinement while a final
check decides whether the requested claim closes.

## Two independent relaxations

**Loosening** retains deterministic containment, `e_true <= eta`. A coarse
enclosure, crude stability constant or goal-only check reduces cost while
overestimating the error. The efficiency index `eta/e_true` is reported
against an independent reference where one exists. About ten is a design
target, not a proof premise or cap. On a production problem with unknown true
error the index is unavailable, and zero true error gives no finite index.
Validation reports the worst index over times, norms and parameters, not the
best.

**Error in the bound** allows underestimation: `e_true <= (1+epsilon_b)*eta`.
The status is `approximate-bound` with the declared epsilon_b (default 0.05),
its justification, and the worst observed `e_true/eta` and audit-radius/eta
ratio. Evaluation error includes omitted rounding, integration remainders,
sampled suprema, linearization and surrogate residual terms. A percentage
chosen without analysis or scoped audit is an indicator, not Tier A. An
approximate bound is never displayed as an uninflated certificate. Empirical
validation holds on its documented domain and cannot prove a large-system
theorem by calibration on small systems.

Both can coexist: a pessimistic bound may also be evaluated approximately,
with loosening and epsilon_b reported separately. Probability is a third
independent ingredient and never hides unknown systematic error.

Each observable has the tolerance `tau = atol + 0.01*scale` by default. Tier
D/S requires `eta <= tau`, Tier A `(1+epsilon_b)*eta <= tau`, Tier P a
confidence radius within tau. A tenfold loose bound that exceeds tau fails the
request. 1% of tau is reserved for bound-evaluation error after stability and
observable amplification.

## Tiers and claim strength

| Tier | Work and target | Reported status | Acceptance and escalation |
|---|---|---|---|
| E | Already computed RK defects, floating residuals, embedded quadrature, cutoff or goal indicators; overhead target 10–20% or less | `indicator`, with norm, time/cell and missing terms | Drives adaptivity; above the overhead target sample at checkpoints or replace the estimator; never closes a certificate |
| P | Randomized a posteriori norm/trace/integral estimator with a proved tail inequality | `probabilistically-certified`, confidence `1-delta`, named quantity and algorithmic law | Includes numerical evaluation and stability/integration terms; budgets repeated/adaptive failure probabilities; escalate if the interval is too wide |
| D | Floating-point centres plus proved aggregate budgets, coarse enclosures, final/checkpoint residual audits, goals only where a theorem permits | `certified-discrete` or `certified-continuous`, exact model and norm | Target total/solve about 2–5 for large evolution runs; arithmetic allowance and total radius must close; use S or refine when premises fail |
| A | Bound formula with controlled approximate evaluation; default epsilon_b = 5% | `approximate-bound`, epsilon_b, analytical/empirical support and validation domain | Fits the inflated observable budget; a failed epsilon_b gate means `certification-failed`; promotion requiring a certificate uses D/S |
| S | Outward arithmetic throughout checker and strict residual action | Same deterministic status vocabulary as D; `strict audit` is an arithmetic mode | Small references/audits tolerate about 100×; larger multipliers need an explicit cost record; not a routine large-run schedule |

The status names the established mathematical claim, the tier its evaluation
strategy. `candidate`, `certification-failed`, reference comparison and
statistical interval are distinct states. Batch-means/CLT intervals are
statistical with mixing assumptions, neither deterministic bounds nor
finite-sample Tier P statements.

## Comparison of two results

Results \(Q_1\), \(Q_2\) of two solvers, or of a solver and a measurement, have
numerical error bands \(e_1\), \(e_2\) and inputs that differ by known
\(\delta\theta_i\). The deviation that these can explain is at most

\[
D=\Big|\sum_i\frac{\partial Q}{\partial\theta_i}\,\delta\theta_i\Big|+e_1+e_2+e_\mathrm{lin},
\]

with the [derivatives](differentiability.md#uses-of-the-derivatives) of the
equilibrium and the observable. \(e_\mathrm{lin}\) is the second-order remainder,
from \(H\) or from a re-solve at \(\theta+\delta\theta\). Inputs known only within
bounds \(|\delta\theta_i|\le\Delta_i\) contribute
\(\sum_i|\partial_iQ|\,\Delta_i\). Deterministic parts add linearly. A
statistical input error enters as an interval of stated confidence.

\(D\) is an upper limit for what may be left unexplained, not evidence. A match
inside \(D\) only excludes defects larger than \(D\): with a sensitive observable or
a coarse run, \(D\) is wide and nearly any result matches.

**Order of work.**

1. Remove input differences instead of budgeting them: same equilibrium data,
   profiles, wall, boundary condition of every advanced field, normalisation and model
   terms in both codes. Only a difference that
   cannot be removed enters \(D\).
2. Fix the observable, the refinement series and the target before the comparison.
   The target is \(D\le1\,\%\) of the scale of the observable, or less where the
   purpose needs it.
3. Measure \(e_1\) and \(e_2\) by refining each side in every direction (mesh, modes,
   planes, time step, box). Assumed or fitted bands do not count.
4. Refine the side with the larger band until the target is met.
5. Compare more than one number: a scan in a parameter, the mode shape or the profile,
   with sign and phase.

**Verdict.**

| Status | Conditions |
|---|---|
| verified | deviation and \(D\) both at most 1 %, and no pattern in the deviations |
| accepted with explained deviation | all four conditions below |
| undecided | deviation inside \(D\), \(D\) above 1 %. Not listed as agreement |
| open | deviation outside \(D\), or any pattern without a shown cause, however small |

A pattern is an offset or shift, one sign over a scan, a trend with a parameter or
with resolution, a wrong phase, a wrong convergence order, or a jump. It points to a
defect also below 1 %, and it is traced to its cause and fixed.

A deviation or a band above 1 % is accepted only if

1. it lies inside \(D\) with measured bands,
2. every part of it has a shown cause: changing that one term, input or resolution
   alone removes the predicted amount,
3. nothing else in the comparison looks odd,
4. the next refinement is prohibitively expensive, with its estimated time and memory
   recorded.

- Tolerances state the accuracy that a use needs. Passing one is not a verdict, and
  neither tolerance nor band is widened after the comparison.
- A high sensitivity is a finding about the case. The comparison then uses a less
  sensitive case or observable as well.
- A comparison code gets the same scrutiny as MILCA. A published value without a
  refinement series has an unknown band, so its row is undecided unless the
  deviation is below the printed accuracy.
- Near a marginal point \(\gamma\propto\sqrt{\theta-\theta_c}\), so \(\gamma\) has no
  useful linearisation. The comparison uses \(\gamma^2\) or \(\theta_c\).
- With estimated bands a verdict is an indicator, with enclosures a proof.

## Error bands of magnetohydrodynamic results

Equilibria and growth rates are candidates today. Their errors come from
refinement series. For a discrete state \(U_h\) with residual \(R\) and
an adjoint \(\lambda\) of the observable in a richer space,

\[
Q(U)-Q(U_h)\approx-\lambda^\dagger R(U_h),
\]

which is an indicator. A bound needs a stability constant and a nonlinear
remainder. For a Hermitian pencil \(A-\mu M\) the residual
\(r=Ay-\bar\mu My\), \(y^\dagger My=1\), gives an eigenvalue within
\(\lVert r\rVert_{M^{-1}}\) of \(\bar\mu\), and with a proven gap \(g\) to the rest
of the spectrum the distance is at most \(\lVert r\rVert_{M^{-1}}^2/g\).

| Step | Content | Status it reaches | Gate |
|---|---|---|---|
| EB1 | algebraic error of each growth rate and state, from residual and factor. Ideal modes: \(\lVert r\rVert_{M^{-1}}\) is printed as `solver error of Lambda`, done. Outward arithmetic is left out: the solver error is below 1e-8 of the rates, far below the discretisation. The equilibrium state has the correction of its last Newton step ([statement](spline-fourier-map.md#convergence-statement-of-the-pressure-balance-newton)) | indicator, for Hermitian pencils certified-discrete with outward arithmetic | contains the value of a higher precision |
| EB2 | discretisation error of growth rates: refinement of the harmonics, cells, core and angles (`accuracy`) and of the equilibrium (`equilibrium_fine` of `mhd_stability`, [done](../doc/user/mhd/stability.md#accuracy)). A re-solve costs as much as the adjoint residual in the richer space and has no linearisation error. The search at the next four n of the family finds modes outside the table. Estimate over true error on a tearing mode (628.9 1/s): 1.6, 4.9 and 4.6 at accuracies of 0.1, 0.03 and 0.01. Open: pressure-driven modes, whose rate still rises with n | indicator | efficiency index 0.5 to 2 on Solov'ev, cylinder and re-solved 3D cases |
| EB3 | two-sided bounds of ideal eigenvalues, stage S4 of the [stability plan](stability.md#stages). [Done in the cylinder](stability-flux-coordinates.md#bounds-in-the-cylinder) with a fixed and a free edge, 1e-6 wide, and for [coupled harmonics](stability-flux-coordinates.md#bounds-for-coupled-harmonics), 5e-4 of the rate for precise QA | certified-continuous in the cylinder, else certified in the radius for a given mode table | contains the analytic value |
| EB4 | the same estimate for island states, done for the [coil box](equilibrium-nonnested-nn2.md#error-band-of-the-coil-box) and [MRxMHD](equilibrium-mrxmhd.md#input-and-output), and for non-Hermitian spectra, with left and right vectors and the condition number of the eigenvalue | indicator | manufactured states, tearing in the cylinder |
| EB5 | stability constant and nonlinear remainder of the nested equilibrium (Newton-Kantorovich). Estimated by `newton_h`, not certified: a proof would bound the algebraic error, about 1e-8, while refinement (EB2) gives the discretisation error that decides comparisons | indicator | contains re-solved states |
| EB7 | error band of every nested equilibrium from two more resolutions, elements and harmonics together ([derivation](spline-fourier-map.md#error-bands)). `mhd_stability` takes it into the growth rate from the file that `nested_equilibrium` writes next to `wout_file` | indicator | contains the distance to a far finer solve |
| EB6 | table of the benchmarks with \(Q_1\), \(Q_2\), \(e_1\), \(e_2\), input term, patterns and status, then work on every row that is undecided or open | | no row of [stability benchmarks](stability-benchmarks.md) without a status |

EB1, EB2 and EB6 come first, because they decide open comparisons. The derivatives
of steps MD2 to MD6 of the
[derivative plan](differentiability.md#plan-for-magnetohydrodynamics) are their input.

## Probabilistic estimators for deterministic computations

The probability space can be the estimator's own randomness while
Hamiltonian, input and candidate are fixed. Gaussian sketches can use a
chi-square lower-tail bound for a norm, Rademacher quadratic forms
Hanson–Wright bounds. Hutchinson trace estimators need their actual matrix
assumptions and concentration inequality. Randomized QMC needs a declared
randomization and an applicable error theorem.

The FortNum sampler draws iid uniform coordinates of a fixed vector r of
length N, given a proved envelope `M >= max_i |r_i|`. With `m` samples,
`X_j=(r_(I_j)/M)^2` lies in [0,1]. A one-sided
[Hoeffding bound](https://doi.org/10.1080/01621459.1963.10500830) gives

```
||r||_2 <= M sqrt(N min(1, mean(X) + sqrt(log(1/delta)/(2m))))
```

with probability at least `1-delta`. Callback values, scalar reductions and
tail arithmetic are enclosed. Coordinate rejection avoids integer modulo
bias. Threefry seeds and draw counts are recorded. The confidence theorem
assumes the ideal independent uniform-bit law, and a fixed pseudorandom seed
is a replayable realization, not a proof of independence.

Repeated checkpoints use fresh conditional randomness and a total failure
budget `sum delta_k <= delta_run`. Adaptive selection cannot reuse confidence
statements. Input/model randomness, Monte Carlo ensemble error and
algorithmic probability are separate fields. Both delta_run and the
consequence of a false acceptance enter the decision.

For Q0 the sampler gives a residual norm at one time only. It does not
certify the integrated residual, trajectory or observable. The global row-sum
envelope M is rigorous but cancellation-blind and too loose for the residual
budget. A useful large-state route needs a tighter analytic envelope or
sketches with controlled action/evaluation error.

## Case schedules

| Case class | Default schedule and next escalation |
|---|---|
| Elliptic production consumers (NN1, NN2, D3, sheet recovery) | Equilibrated estimator per solve; keep setup and reused-solve costs distinct |
| Streaming snapshot / comparison | E during evolution, final D where implemented, S for small references; immutable source/cell packets prepared once |
| Damped transport | E residual/adaptation, final D goal and tangent checks; tighten the goal inverse before full-state over-refinement |
| Bounded OU/FP | E flux diagnostic, final S reference packet; general forced-FP D open |
| Poisson / manufactured VPFP | Final D/S; general nonlinear existence and complement are separate missing premises |
| Per-n ideal-MHD response | E at the final state; discretization, current sampling and ideal stability unavailable |
| Cold slab | E embedded RK indicator, final S; D action budgets for larger trajectories |
| Planar shielding | E during candidate evolution, checkpoint/final D; all segment residuals kept, not only endpoint agreement |
| Debye sphere | Prepared S for small references; D transcendental tables upstream when many queries dominate |
| C0 interaction tube | E structure/step diagnostics, S for short encounters; local tube existence margins need online continuation |
| Q0 / quantum evolution | E RK indicator, final/checkpoint D, S audit, A opt-in, P only as a named norm diagnostic |
| Q1 encounter | E; the residual-rate and projection formulas contain unenclosed upstream quantities, so D needs enclosed eigen/residual/orthogonality and the continuum complement |
| Q2 packet models | E only at sparse reference checkpoints, since the sampled Duhamel estimator is costly and can be vacuous; goal-specific stability next |
| Q3 ideal fermions | Final S for small canonical sums; D aggregate recurrence budgets only after a conditioning audit |
| Q8 NR / relativistic Fermi EOS | Prepared EOS packets, D at queried thermodynamic states, S regression audit |
| Q4 jellium kick | E Krylov/RK residuals, final S for small cells; matrix-free D needs its own action proof |
| Q5 HF/Temple | E by default; D requires a verified excited-state/gap premise, interval arithmetic around a candidate gap is insufficient |
| Q7 screening | Checkpoint/cached E quadrature differences, separate D/S tails; full response stays candidate until integration/input remainders close |
| C3/C4 PME | Parameter estimate outside hot steps; E only, since the positional law and omitted mesh/self terms give no all-configuration bound |
| NN1 axisymmetric P2/P3 | Local mapped source oscillation; quadrature/arithmetic and physical trace error unenclosed |
| NN2 phi-dependent transport | Separate Fourier/phi-quadrature and trace errors; ellipticity from the declared chi_perp |
| H1a/H1b | Statistical intervals with autocorrelation/mixing checks; algorithmic P needs a finite-sample law |

## Q0 arithmetic and approximate mode

The finite Hermitian Hamiltonian H is immutable binary64 input. FortNum stores
outward row magnitude sums once and performs point matrix actions with the
allowance `gamma_(2n)*sum |H_ij|*max |v_j|`, interval-input widths and
absolute underflow allowances. MILCA composes real/imaginary actions and hbar
division through the symbolic RHS/scaling definitions. Hermite coefficients,
Bernstein residual reduction, norm, radius accumulation and endpoints are
outward. D needs no dense interval multiplication, S retains it.

`certify_quantum_evolution` audits a solved trace once and integrates every
cell's residual. Reporting at selected frames never skips the intervening
residual. Partial-cell queries use the prefix plus the fraction of the
current-cell residual allowance.

A evaluates the dense action at point coefficient endpoints without outward
action rounding. A generated allowance covers at most `8n+4` rounded
operations per path, input coefficient widths, hbar scaling and underflow. The
sum of coefficient-action allowances bounds the omitted contribution to the
residual polynomial. Each prefix must pass
`evaluation_allowance <= epsilon_b*eta`, otherwise the query reports
`certification-failed`. Thus

```
e_true <= eta + allowance <= (1+epsilon_b)*eta
```

has analytical support. A's certification flag stays false, and
`(1+epsilon_b)*eta` must fit the observable budget. The D radius retains a
triangle-inequality pessimism near cell endpoints that stricter arithmetic
cannot remove.

## Elliptic discretization error: equilibrated residuals

For every elliptic or coercive spatial model the standard error metric is the
patchwise equilibrated-residual (Prager–Synge) energy bound. FortFEM owns one
implementation per operator family, MILCA wraps it with the physical
coefficient, source and guaranteed constants
([GS estimator](grad-shafranov.md#fixed-source-error-estimators)). Local patch
problems are O(N) and parallel. Any H(div)/H(curl) reconstruction gives a
valid bound, so local solve errors only loosen it, and the measured divergence
defect absorbs algebraic and load-quadrature inconsistency. Sampled paths stay
approximate because their non-polynomial quadrature is unchecked.

Strict audit for affine P1–P3 constant-profile GS (FortFEM
`verified_bernstein_majorant`): the sampled RTp flux becomes an exact H(div)
Bernstein field, the 1/R weights are bounded by chords, and the resulting
polynomials are integrated exactly in outward interval arithmetic. Its
certified radius replaces the sampled one. A fixed-source callback may supply
a Bernstein polynomial plus a proved whole-cell numerator remainder, whose
weighted L2 norm FortFEM adds by Minkowski in outward arithmetic
(`gs_checked_fixed_source_majorant`). Automatic profile-law enclosures, mapped
geometry and Neumann traces are not covered by the strict audit.

Observable bands are `Q_h + r(z_h) +- M_psi*M_z`, with both majorants
equilibrated and one adjoint solve per goal. Nonlinear and free-boundary
problems add a stability constant. Affine fixed-Dirichlet GS with one
absolute-flux cubic/affine profile has an outward-rounded global monotonicity
lower bound `1-L*C_F^2` without an eigenvalue solve. Its sampled residual
keeps the complete nonlinear result practical. Free-boundary GS has only
a power-iteration estimate: its flux-level point evaluations are unbounded in
the H1 energy space, so a discrete eigenvalue enclosure cannot validate the
continuous stability premise or nonlinear goal bands
([gs-free-boundary.md](gs-free-boundary.md#error-estimates)).

Operator-specific scope:

- Fixed-boundary GS: RT equilibration on affine and mapped P1–P3 meshes.
  Absolute-flux profile laws get a strong-monotonicity test from a bounded
  one-sided source slope. Unsupported normalization or noncoercivity keeps
  frozen-residual status. Fixed-source linear goals use an independently
  solved adjoint and the product majorant. The `grad_shafranov_demo`
  constant-q inverse state uses the same fixed-source path with its
  zero-pressure FF' table as profile law (practical estimate, approximate
  quadrature).
- Coupled/free-boundary GS: RT recovery plus the BEM interface defect and the
  practical stability estimate M0/beta. The interface norm tests only the
  finite reference-BEM trace space and not its continuous complement, so
  results report `majorant_exterior_status=unavailable-bem-remainder`. The
  finite single-layer residual energy measures an enriched flux correction,
  not an upper bound of the complement. A full-trace Neumann residual bound
  and a continuous single/double-layer remainder are needed before combining
  it with the interior bound.
- NN1 axisymmetric ([equilibrium-nonnested.md](equilibrium-nonnested.md)):
  isoparametric RT recovery with a local mapped-cell Poincare bound from
  Bernstein Jacobian/determinant hulls. A global C_F on curved cells inflates
  the P3 index through source oscillation, not through the RT3 flux defect.
- D3 Riesz solve (`equilibrium_residual` with `error_estimate`): practical
  upper bound `sqrt(dual^2 + M^2)` of the continuous dual norm, with `M` the
  equilibrated bound of the weighted vector-Laplace Riesz error with discrete
  flux `A grad r_h - g`, added to the finite-test-space lower bound `dual`.
- NN2 transport (`nt_solve(..., estimate_error=.true.)`): the N = 0 block uses
  tensor RT recovery with A = R K_pol and A_min = R_min chi_perp when K does
  not depend on phi. A phi-dependent K uses the full Fourier system: FortFEM
  projects `K grad p - f`, retains its toroidal component and reconstructs
  `R j_pol` with RT fluxes mode by mode, with source
  `(R f0 + d_phi j_phi)_b`. The defect norm uses the guaranteed ellipticity
  constant chi_perp and Parseval weights 1 and 1/2, with scope
  `phi-sampled-fourier-galerkin` and the discrete Dirichlet trace fixed. Cost
  is O(cells * nphi log nphi) sampling plus O(cells * modes) reconstruction,
  storage O(cells * modes).
  The bound holds for any anisotropy, but hat-function localisation is not
  robust in it: at large chi ratio the index grows with h, and the dominant P2
  pollution is a discretization effect, not an estimator defect. Opt-in FortFEM
  `correction_sweeps` (damped divergence-free vertex corrections) reduce the
  index but do not contract uniformly under refinement
  ([NN2 diagnosis](equilibrium-nonnested-nn2.md#anisotropy-estimator-correction)).
- Per-mode Ampere: a coupled discrete residual-energy indicator (the
  algebraic residual energy of the discrete system), an optional fixed-trace
  interior reconstruction and the coupled reconstruction
  `ampere_n_coupled_error`, also written by `gs_response_3d` per unit-sheet
  solve. Sheet loads enter as a jump of R H_phi and the discrete
  Steklov–Poincare trace as a prescribed boundary trace, so the bound holds
  for the problem with the Galerkin exterior, whose Steklov term vanishes by
  construction. An
  optional `sheet_derivative = dG/dtau` adds FortFEM's local lift majorant for
  `G - I_k G`. The curl_n Prager–Synge constant is one in the gauge
  `R A_phi = 0`, and an unequilibrated volume defect has the weighted factor
  `1/|n|` ([argument](mhd-linear-response.md#error-estimators)).
  Exact-exterior and derivative remainders and enclosed quadrature are
  unavailable.
- Ideal response `mhd_ideal_n`: recomputed frozen-current algebraic defect at
  the GMRES final state, including sheet elimination, and a directional
  contraction estimate in the coupled discrete Ampere energy norm. The sampled
  ratio is not a contraction upper bound, and current-sampling,
  discretization and continuous ideal stability remainders are unavailable.

Local formulas of these estimators (integrands, geometry factors, reference
jets) are FortSym-generated
([tooling](tooling.md#fortsym-as-source-of-project-owned-leaves)).

| Approach | Use | Limitation |
|---|---|---|
| Equilibrated flux, patchwise | Default energy bound and refinement indicator | Needs a reconstruction per operator family |
| NN2 tensor divergence-free correction, opt-in | Reduces weighted flux defect; practical sampled bound | No uniform tensor robustness, cost above the solve |
| Global functional majorant | Superseded fallback | O(N^1.5) global recovery; efficiency about 2 |
| `\|\|\|z_h\|\|\|*M` goal radius | None for linear goals | First order: 10^2–10^6 too wide |
| Product goal band `M_psi*M_z` | Default goal band | One adjoint and estimator per goal |
| Outward global GS coercivity `1-L*C_F^2` | Affine fixed-Dirichlet, one absolute-flux polynomial | Refuses noncoercivity, unbounded positive slope, curved/normalized/multiple-piece laws; residual quadrature separate |
| DWR, enriched adjoint | Indicator; nonlinear primal only | Equals a P(p+1) re-solve for linear problems; misses energy goals; radius does not shrink |
| p-, h-refined re-solve, Richardson | Reference checks | Not a bound; Richardson unreliable on non-nested meshes |
| Outward Bernstein audit of the RTp flux | Continuous energy certificate | Affine P1–P3; polynomial numerator or caller-proved remainder; homogeneous Dirichlet only |
| Free-boundary FEM-BEM interface | Practical finite trace-space indicator | Continuous exterior remainder `unavailable-bem-remainder`; enriched flux residual norms are not upper bounds |
| Per-mode sheet interpolation lift | Practical correction for `G - I_k G` | Needs `dG/dtau`; sampled quadrature; exact exterior unavailable |

Priorities: (1) the equilibrated bound for each operator family (H1 affine,
curved and Neumann, tetrahedral, mixed and SIPG, planar H(curl) and the per-n
`curl_n` operator), (2) guaranteed stability lower bounds, (3) goal bands,
later two-sided parallelogram bounds, (4) explicit quadrature remainders.

## Derivatives and long-time dynamics

An equation-level tangent/adjoint has its own norm, scale, stability,
reconstruction, arithmetic and model ledger. A primal certificate does not
certify a gradient. Q0 D/S tangents keep the forcing and primal-radius term,
A tangent certification is unavailable, and the initial-state adjoint
enclosure stays separate from the unavailable Hamiltonian-gradient remainder.
No Tier E/P indicator upgrades these claims. Random draws are held fixed when
comparing smooth candidates. Seed, sample count, mesh and model switches are
discrete controls with explicit derivative semantics.

Chaotic C3/C4/H1 trajectories amplify local error and tangent norms until
trajectory bounds are useless, and a tighter tube does not restore a useful
long-time bound. Short-time deterministic checks validate kernels. Long-time
science needs ensemble, invariant-measure or shadowing statements with
mixing/finite-sample hypotheses. A confidence interval is not a deterministic
trajectory certificate, and a shadowing orbit names the changed initial
condition/model and theorem.

Large runs perform E continuously and D/P at final/checkpoint goals. They
escalate when the radius budget, epsilon_b support or probability assumptions
fail, or an invariant/model/interface defect changes applicability. Cost
records give total solve-plus-error cost, setup/reuse, memory and requested
derivatives at matched model and observable width. Costly audit work is
explicit reference evidence, never the hidden default of a large run.
