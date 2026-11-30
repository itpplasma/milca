# General finite-basis quantum evolution

The model is

\[
i\hbar\dot\psi=H\psi,\qquad \psi(0)=\psi_0\in\mathbb C^D,
\quad H=H^*,\quad \hbar>0,
\]

with a constant Hermitian matrix \(H\). The certificate covers this finite
Hilbert space and the exact represented inputs. It does not cover the
continuum Coulomb Hamiltonian, a basis truncation or a many-body model
reduction ([quantum scope](quantum-plasma.md),
[certificates](certification.md)).

`Hre`, `Him` and the initial real and imaginary amplitudes are finite binary64
arrays, interpreted as exact real parameters. Hermiticity is checked exactly,
including a zero imaginary diagonal. Negative energies, signed or complex
amplitudes, a zero state and arbitrary dimension are admitted, and no Gaussian
or density positivity is assumed. The assembled Hamiltonian action is a dense
reference, independent of the Fock/CAR matrix-free action. Time-dependent and
non-Hermitian generators are rejected.

## Candidate and continuous certificate

The candidate uses FortNum's six-stage Cash–Karp RK5(4) with generated
contractions `-i H psi / hbar`. Its embedded error estimate is not the
certificate. Scalar action, sampling, enclosure and derivative kernels are
generated from `gen/gen_quantum_evolution.f90`. The Hermite enclosure,
Bernstein residual bound and radius accumulation are FortNum's
`fortnum_ode_residual_certificate`, with MILCA supplying the action
`-i H x/hbar` and the tangent forcing `-i dH x/hbar`. `QE_WORKHORSE` uses point
matrix actions with proved aggregate rounding, coefficient-width and underflow
allowances. `QE_STRICT` uses a dense outward interval action for audits.
Both enclose the same finite model ([error-control strategy](error-control-strategy.md)).

Each time cell stores its binary64 endpoint amplitudes and right-hand-side
slopes. These define an exact cubic Hermite reconstruction \(p(s)\),
\(0\le s\le 1\), continuous at every node, whose coefficients are enclosed by
interval arithmetic. The checker forms, without any exact solution,

\[
r(s)=p'(s)/h+iHp(s)/\hbar. \tag{1}
\]

\(r\) is a vector polynomial of degree at most three. Exact rational weights
convert its power coefficients into four outward interval Bernstein control
vectors. Squared absolute component maxima bound each control's Hilbert norm,
and the maximum of the four upper endpoints bounds \(\sup_s\|r(s)\|_2\),
because a Bernstein polynomial is a convex combination of its controls.

The generator \(A=-iH/\hbar\) is skew-adjoint, its propagator is unitary, and
Duhamel's formula gives

\[
\|\psi(t)-p(t)\|_2\le
\|\psi(0)-p(0)\|_2+\int_0^t\|r(\tau)\|_2\,d\tau. \tag{2}
\]

The initial defect is zero. Outward accumulation of \(h\,\sup\|r\|\) gives
endpoint bounds, and a cell's endpoint radius covers every time inside the
cell. The nonnegative domain of a known sum of squares is intersected before
the strict square root, after checking finite endpoints, and discards no
overflow.

Sampling returns a floating candidate and a Hilbert radius that also covers
reconstruction versus floating evaluation. Component boxes may be widened by
the same radius, because a coordinate projection has norm one. This is a
finite-vector statement, not a pointwise continuum wavefunction, density or
pair-density band.

`solve_quantum_evolution(...,certify=.false.)` followed by
`certify_quantum_evolution(...,error_mode=QE_WORKHORSE)` checks a frozen trace
at final or checkpoint times, auditing every intervening cell. A query at
fraction \(s\) uses the prefix radius plus \(s\) times the current-cell
residual budget and encloses sampling error separately.

`QE_APPROXIMATE` reports `approximate-bound` with \(\epsilon_b\) (default 5%)
through `quantum_evolution_error`, with `bounded` false. A generated allowance
must prove the omitted evaluation error at most \(\epsilon_b\) times the
displayed radius at each prefix, otherwise the mode fails, and the inflated
radius must fit the observable budget.

`quantum_evolution_indicator` returns the maximum embedded RK norm with status
`indicator`. `quantum_evolution_sampled_residual` returns a probabilistic upper
bound for the residual norm at one time. It bounds neither the residual
integral nor the trajectory. Neither query changes the primal, continuum or
derivative status.

## Derivatives and observables

For a Hermitian direction \(dH\) and complex \(d\psi_0\), the tangent
satisfies \(z'=Az+dA\,\psi\) at fixed \(\hbar\) and physical time. Its
candidate uses the primal polynomial as forcing. The checker bounds the
full-cell residual \(r_t=q'-Aq-dA\,p\). With primal radius \(\rho\), unitarity
gives the incremental tangent radius

\[
h\bigl(\|r_t\|_{\infty,2}+\|dA\|_F\rho\bigr). \tag{3}
\]

The Frobenius norm bounds the induced norm, and the cell's endpoint primal
radius covers the forcing discrepancy for the whole cell. Both initial data
are exact.

`quantum_evolution_vjp` uses the real pairing \(\mathrm{Re}(\lambda^*\psi)\).
For a terminal covector it solves the backward adjoint equation and returns an
initial-state VJP with a certified Hilbert radius. The real and imaginary
matrix VJP is the adjoint quadrature of
\(\mathrm{Re}(\lambda^*(-i\,dH\,\psi/\hbar))\), restricted to Hermitian
directions. It is a candidate, and `h_gradient_bounded=false` reports the
missing quadrature certificate. Adaptive decisions and Cash–Karp stages are not
differentiated, nor are dimensions, step counts and cell selection.
Derivatives with respect to \(\hbar\) or observation time are
not provided. The generated square-root norm derivative has domain
`value > 0`, while the primal and tangent certificates admit a zero state.

For a bounded operator \(B\), the unnormalised expectation discrepancy is
bounded by

\[
\|B\|\,\rho\,(2\|p\|+\rho), \tag{4}
\]

with contraction rounding added separately. Generated `qe_goal_error_interval`
emits this factor. Normalised observables need a positive denominator
enclosure. Normalisation and RDM representability are not inferred from
arbitrary amplitudes.

## API and result status

Module `milca_quantum_evolution`, private type `quantum_evolution_t`:

- `initialize_quantum_evolution(state,Hre,Him,psi_re,psi_im,steps,h,hbar,ok[,budget])`
  allocates the trajectory and stage buffers once.
- Solve with `(state,ok[,certify,error_mode])`. Candidate-only calls clear the
  bounded status.
- Sample with `(state,cell,fraction,re,im,radius,ok,bounded)`. The interval-box
  variant returns widened component boxes.
- The model time is `(cell-1+fraction)*h` with fraction in `[0,1]`, enclosed by
  generated `qe_time_interval`.
- Tangents take `(state,dHre,dHim,dpsi_re,dpsi_im,ok[,certify])` and have their
  own sampler, radius and status. Certifying a tangent prepares a missing
  primal certificate.

Nonfinite data, wrong shapes, non-Hermitian input, invalid time or fraction,
allocation failure and failed interval arithmetic reject the operation. A
certificate holds only for the immutable inputs and retained trajectory, and
rebuilding the primal clears derivative results. `bounded` means a valid
continuous-time finite-basis enclosure. `quantum_evolution_accepted` checks the
radius against the accuracy budget, default `1e-12 + .01 * initial_norm_upper`.
Consumers check the sampled or observable radius against each output's target.

Hamiltonian assembly rounding, continuum-basis complement, physical data and
model errors are separate and not available through this API. An operator-norm
matrix defect would add a unitary perturbation bound, which is not provided.

## Tests and cost

The test oracle is a binary128 two-level matrix exponential, a signed
five-dimensional diagonal unitary case and the zero generator. It checks
interior Hilbert and component containment, candidate order, tangent finite
differences, a certified initial adjoint, terminal matrix and initial pairing,
and failure states. No analytic trajectory enters the production checker.

Work is \(O(\text{steps}\,D^2)\) for the dense action and residual audit.
Nodes, slopes and cubic coefficients cost \(O(\text{steps}\,D)\) storage, and
tangent storage is allocated on first request. The VJP retains an adjoint
trajectory and \(O(D^2)\) quadrature scratch. There is no global Jacobian,
iteration tape or per-stage allocation.
