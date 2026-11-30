# Invariant visco-resistive MHD volume assembly

The invariant section assembler evaluates the mixed-current volume residual,
its matrix-free state Jacobian action and the state-dependent mass terms of
[the Cartesian weak form](vrmhd-weak-form.md) for the rotation, translation
and screw cases of `gs_symmetry_t`. The stationary wrapper adds fixed boundary
values and a mixed Coulomb gauge. No continuous error certificates are
supplied.

## Representation and measure

Each harmonic block stores six scalar H1 coefficient vectors in the order
`rho, vx, vy, vz, Te, Ti`, followed by the H(curl) vectors `A, J`. Each
H(curl) vector stores the section Nedelec coefficients followed by the scalar
H1 coefficients of `a = xi.A` or `xi.J`, where xi is the case's Killing field.
H1 controls values and first derivatives, H(curl) values and curls. The
section build takes one invariant block. Nonzero Fourier harmonics are the
separate operators of
[Fourier harmonics](#fourier-harmonics-about-an-invariant-state).

The default section components are the pullback of the horizontal one-form,
orthogonal to xi. On the screw chart, with `s=1+k^2(x^2+y^2)`,

```
A = (u1, u2, k(y u1 - x u2)) + a (-k y, k x, 1)/s.
```

With `coordinate_coframe=.true.` in `vrmhd_section_build` and
`vrmhd_fourier_build` the closed coordinate one-forms `dq1,dq2,dt` of a screw
chart are used instead. At the section

```
A = (u1, u2, k(y u1 - x u2) + a),   a = xi.A,
(q1,q2) = R(-k t)(X,Y),
```

with R the planar rotation and `(X,Y,t)` Cartesian. This coframe is required
for nonzero screw twist with Fourier harmonics, because gradients then lie in
the tensor-product complex. FortSym derives its physical curl and
contravariant two-form map and verifies the gradient, curl and coordinate-map
identities.

For rotation the physical section at orbit coordinate zero is `(R,0,Z)` and
`A=(u1,a/R,u2)`. Physical vectors and all gradients passed to the weak-form
leaves are Cartesian. Velocity components on the section are transported by
the isometry, not constant Cartesian components along an orbit, and scalar
gradients and vector gradients and curls include that transport. FortSym
differentiates the Killing-field ansatz including screw twist and checks that
only the section curl of the Nedelec field is needed, that a scalar gradient
has zero curl, and that `curl(xi/s)=2 k xi/s^2` on the Cartesian screw chart.

FortFEM supplies section topology, oriented Nedelec and Lagrange bases,
quadrature, Piola maps and discrete curl and gradient. The measure is
`R dR dZ` for rotation and `dx dy` for translation and screw. As in
[the GS reduction](grad-shafranov.md), the quotient area is `dA_q=dx dy/|xi|`,
so `|xi| dA_q=dx dy` and no screw norm factor enters. Integration is per unit
orbit parameter, without an orbit period.

## Polynomial degrees and quadrature

`vrmhd_section_build` takes the magnetic edge order `degree = k_A`, optional
`scalar_degree = k_s` (default `k_A`), optional `velocity_degree = k_v`
(default `k_s`) and optional `edge_kind`, the edge family of A and J. The
default is equal degrees. The second-kind mixed family
`(k_s,k_v,k_A)=(k,k+1,k+1)` is available explicitly. Other unequal choices
require `study_pairing=.true.` and `k_s >= k_A-1`. Availability does not
admit a family spectrally. Static modes are allowed only under the structural
and dissipative checks below, and their presence alone shows neither spectral
pollution nor stability of the full system.

[FortFEM](https://github.com/lazy-fortran/fortfem)'s `fortfem_meridian_feec_n`
provides two magnetic complexes of order `k`:

| `edge_kind` | Lagrange | edge space | local edge coefficients | curl / face space |
|---|---|---|---|---|
| `VRMHD_EDGE_SECOND` (default) | `P_{k+1}` | `N2_k`, complete `[P_k]^2`, `k+1` moments per edge | `(k+1)(k+2)` | discontinuous `P_{k-1}`, face `BDM_k` with `P_{k-1}` orbit component |
| `VRMHD_EDGE_FIRST` | `P_k` | `N1_k`, `[P_{k-1}]^2` plus degree-`k` rotational enrichment, `k` moments per edge | `k(k+2)` | face Raviart-Thomas degree `k-1` |

First-kind order `1` is the lowest-order Nedelec/Raviart-Thomas pair.

The edge family matters through the projected magnetic form. Let `P_h` be the
L2 projection into the A space. Eliminating the current and the induction
equation from the uniform-field linearization gives

```
(curl P_h(v x v_A), curl P_h(w x v_A)),   v_A = B0/sqrt(mu0 rho0),
```

with trial and test velocities `v, w`. `N1_k` contains only complete
`P_{k-1}`, so `||u - P_h u|| = O(h^k)` and the inverse estimate allows a curl
error `O(h^(k-1))` on general meshes, one order below interpolation. `N2_k`
contains complete `P_k`, so `||u - P_h u|| = O(h^(k+1))` and the curl error is
`O(h^k)`. Structured meshes cancel the leading first-kind error. This is an
argument, not a proof of the spectral order.

`op%fs` is the order-`k_A` magnetic complex for A and J, including their orbit
component in its Lagrange space, and supplies the Coulomb multiplier in that
space. `op%scalar_fs` supplies continuous `P_{k_s}` for density and both
temperatures. When `k_v /= k_s`, `op%velocity_fs` supplies continuous
`P_{k_v}` per velocity component. All complexes share mesh and quadrature.
Orbit-component basis values always come from the magnetic complex. The
second-kind reference element is assembled numerically from monomial
candidates, while its meridian gradient maps use exact defining moments
generated by FortSym.

For `p=max(k_s,k_v,k_A)` and geometry degree `g` all complexes use triangle
quadrature degree `4 p + 2 g + 2`. On affine translation elements fluid
advection products have degree at most `4 p-1`. Second-kind induction and
Lorentz products have degree at most `2 k_A+k_v+1`, because current and orbit
potential have degree `k_A+1`. Both bounds lie below `4 p + 2`, and the extra
degree oversamples geometry. Rotation and screw metric factors and
state-dependent closures are nonpolynomial, so no finite rule integrates them
exactly. Energy exchange uses identical quadrature points and weights on both
sides of each pairing. The generated pointwise leaves take physical values,
gradients and curls and do not depend on degree, edge family or layout.

Target orders for smooth solutions:

| field | norm | order |
|---|---|---|
| density, `Te`, `Ti` | H1 | `k_s` |
| each velocity component | H1 | `k_v` |
| A | H(curl) | `k_A` (A value alone `k_A+1` with second-kind edges) |
| recovered J | L2 | `k_A` |
| wave frequencies | relative | `2 k_A` |

The mixed family targets the same frequency orders indexed by the
thermodynamic degree `k` and replaces the default only after passing the
unchanged spectral, energy, nullspace and damping gates. The zero continuous Coulomb multiplier has no
reference error from which to infer a rate.

## Operator contract

The coefficient order is density, three velocity components, `Te`, `Ti`, A and
J. `op%offset(1:9)` gives zero-based cumulative global ranges, field `i`
occupying `offset(i)+1:offset(i+1)`, and `op%local_offset` the element ranges.
The BDF consumer uses the J range to identify algebraic coordinates.

- `vrmhd_section_residual` returns `M(U) U_dot + R(U)` and its directional
  derivative with respect to both coefficient arguments. Parameters, geometry
  and sources are fixed.
- `vrmhd_section_mass` returns `M(U) U_dot` through the same generated mass leaves.
- `vrmhd_section_jacobian` assembles `R_U + (M U_dot)_U + shift M` from the
  pointwise tangent matrix. The integrand is linear in the test data, so one
  reverse sweep of the generated VJP leaves per test slot gives the derivative
  with respect to all 33 state and 12 rate values: 36 sweeps per quadrature
  point instead of 1620 directional evaluations.
- `vrmhd_section_vjp` applies the sparse transpose in the Euclidean
  coefficient/test pairing. Physical Riesz maps belong to the consumer.

Sources have six channels per quadrature point, `Js(1:3), Srho, Qe, Qi`, with
units and signs of the weak form. Rows include every boundary test. The
`fixed` mask marks scalar boundary values and the tangential traces of A and J
for consumers that impose Dirichlet data. The volume operator does not apply
it. Current is `J_wall + J0` with `J0` in H0(curl): wall coefficients are
data, interior coefficients satisfy weak Ampere, and constrained consumers use
only zero-tangential tests.

## Boundary and stationary gauge

For positive resistivity `v.n=B.n=0` implies `(v x B)_t=0`. Ohm's law with
`n x (E-V h)=0` then prescribes

```
J_t = Js_t + (V h)_t/eta.
```

For ideal studies the equilibrium supplies `J_t`. `vrmhd_current_lift`
extracts the prescribed wall coefficients and zeros every interior
coefficient. The same total current enters every magnetic and thermal term.
Induction and Ampere use H0(curl) tests, so Ampere has no surface residual.
The power of the prescribed affine current constraint is in
[the weak form](vrmhd-weak-form.md#conducting-wall-current-and-its-power).

`vrmhd_stationary_build` uses an H1 multiplier `lambda` with zero boundary
trace in the Lagrange space of the magnetic complex, so that its gradients
span the whole curl-free part of the A space. `vrmhd_section_gauge_basis`
returns its values and Cartesian gradients. With

```
G_ij = integral W_i . grad(lambda_j) dx
```

the stationary residual adds `G lambda` to induction and `G^T A` as the gauge
equation, the weak Coulomb condition `div A = 0`. This covers the
higher-order scalar gradient kernel without a graph tree–cotree reduction. The
multiplier of a compatible continuous solution is zero. Its computed value and
the nonsingularity of the Jacobian are checked separately.

The wrapper fixes scalar Dirichlet values, all velocity components and the
tangential traces of A and J. Zero velocity traces are a no-slip ideal wall, nonzero manufactured traces a
prescribed boundary-value problem. Only interior current tests remain free.
Boundary values are lifted before volume evaluation, fixed rows are identity
rows and their columns are removed from free equations. The load is an
assembled volume right-hand side without an Ampere surface term, with zero
state derivative. The sparse Jacobian and matrix-free derivative use the same
lifting and gauge. Time-dependent assembly keeps Weyl gauge and the
vector-potential mass row.

### Stationary stability gate

Fixed trace coefficients are removed and the algebraic current is eliminated
with its L2 mass, giving the reduced Jacobian `S` of
[the weak form](vrmhd-weak-form.md). With the Riesz Gram `H=L L^T` (H1 for
scalar, velocity and multiplier, H(curl) for A, unit reference scales) the
gate measures

```
B = L^(-1) S L^(-T),   sigma_min(B) > 1e-4,
sigma_min(B)(h/2) >= 0.75 sigma_min(B)(h).
```

The diagonally normalized current mass must not grow in condition number by
more than `1/0.75` per refinement. Extreme singular values are the square
roots of the extreme eigenvalues of `B^T B`, found by FortNum's Lanczos method
on the matrix and on its inverse through a Cholesky factor. Cholesky
factorizations of the matrix minus `(1 - 1e-6)` times the lowest value, and of
`(1 + 1e-6)` times the highest value minus the matrix, check the enclosing
interval in floating point. These are numerical gates, neither rigorous
spectral certificates nor proofs of uniform continuous bounds. The raw coefficient condition number is not
used, because edge and orbit nodal bases scale differently with the mesh. The
Jacobian is evaluated at the Newton solution of the manufactured stationary
problem with lifted boundary values and prescribed current trace.

## Driven-state conventions

A current source uses `eta (J - Js)` at zero loop voltage. A loop-voltage
drive uses a harmonic one-form `h` with `integral_loop h = 1` and voltage `V`
in volts:

```
rotation:            h = grad(phi)/(2 pi)
translation, screw:  h = grad(z)/L_z
```

for axial period `L_z`. `grad(z)/L_z` is screw-invariant and curl-free. The
screw field `xi/|xi|^2` has nonzero curl and is unsuitable.

In Weyl gauge write `A = Atilde - t V h`. Then

```
B = curl Atilde,
Atilde_dot = V h + v x B - eta (J - Js),
```

so the induction residual gains `-V h.W` and the magnetic power gains
`V h.J`. A stationary Ohmic state satisfies `eta (J - Js) = V h`, with limits
`Js=J, V=0` and `Js=0, eta J=V h`. For GS consistency the loop-voltage
convention prescribes the electron heat sink `Qe=-eta |J_GS|^2` from the
analytic GS current at quadrature points. The ideal and prescribed-current
conventions keep `Qe=0`.

Discrete harmonic coefficients are edge integrals of the multivalued
coordinate divided by its period, with `curl_h h=0` to roundoff. A projection
with a small nonzero curl does not qualify. Other source channels are kept.
`vrmhd_drive_build` selects

- `VRMHD_CURRENT_SOURCE`: prescribed `Js`, zero voltage,
- `VRMHD_LOOP_VOLTAGE`: `Js=0`, positive voltage load subtracted by the stationary wrapper,
- `VRMHD_LOOP_VOLTAGE_SOURCE`: the same load with `Js` retained, a non-inductive current at fixed loop voltage.

The harmonic cochain has zero increments on section edges and unit integral on
every periodic orbit edge. It uses the full coordinate one-form, not the
horizontal A/J decomposition. Its metric-free FortFEM curl is zero and its
Cartesian lift divides by the orbit period. This affine component of
`Atilde-t V h` is evaluated separately from the polynomial state space,
because projecting it would destroy exact closedness for screw symmetry.

## Time evolution

`milca_vrmhd_evolve` integrates

```
M(U) U_dot + R(U) - V h.W = 0
```

with [FortNum](https://github.com/lazy-fortran/fortnum)'s matrix-free
variable-step BDF2 (`fortnum_ode_bdf`, backward Euler first step). A keeps
Weyl gauge without the Coulomb multiplier. Its mass row makes the induction
block well posed, and a gradient part of `A_dot` is gauge drift that changes
neither B, J nor the fluid. The loop voltage enters as the load of
`vrmhd_drive_build`, a current source through the `Js` channel.

The state is `U = U_lift + P y`, tested with `P^T`. A conducting wall takes
`P` as the selection of free coefficients and `U_lift` as the boundary data. A
periodic slab takes `P` as the identification of periodic copies of nodal and
edge coefficients with the edge orientation signs of the Bloch transform
(`vrmhd_periodic_slab` on `[0, 2 pi]^2`). The non-periodic potential of a
uniform field stays in `U_lift`, because the residual uses A only through its
curl. Scaling the A columns by `sqrt(mu0)` and the J columns by
`1/sqrt(mu0)` keeps roundoff of the weak Ampere solve below the Newton
tolerance of near-zero SI current coefficients.

The current rows have zero mass and Jacobian block `mu0 M_J`, so J is an
index-one algebraic constraint when the fluid mass blocks are nonsingular.
Solvability of every nonlinear BDF step is not guaranteed. FortNum computes
an initial derivative only for a nonsingular mass, so
`vrmhd_evolve_consistent` supplies a consistent start: weak Ampere for J at
the given A, then `M U_dot = -R` on the differential rows together with
`R_J,U U_dot = 0`, the time derivative of the algebraic rows.

Newton's operator is `R_U + (M U_dot)_U + alpha M` with BDF shift `alpha`,
applied matrix-free. The right preconditioner is a FortSparse supernodal
direct factor of `P^T J P` with weighted matching, scaling and sparse
ordering. FortSparse checks a refined solve and falls back to its scalar
pivoted factor if factorization or backward-error checks fail.
`sparse_refactor` keeps ordering and matching for the fixed pattern.
`problem%solver%options%lu_method=FORTSPARSE_LU_SCALAR` selects the scalar
factor. With `lag > 1` a factor is reused while `alpha` changes by at most
`shift_tolerance`, and FGMRES corrects the stale factor. `lag=1` is exact
Newton.

### Evolution gates

The `rm2-evolve` tests use second-kind edges and the production residual,
Jacobian and mass. Energies and powers are evaluated from the physical
definitions of [the weak form](vrmhd-weak-form.md), independently of the
leaves. Orders are `log(e(dt)/e(dt/2))/log 2`.

- **Energy** (`vrmhd_evolve_energy`): periodic slab, four cells, degree one,
  `B0=(0.6,0,0.8) T`, `rho=1 kg/m^3`, `Te=Ti=0.3 J`, amplitude 0.1 in every
  field, `t=2 s`, `dt=1/4 ... 1/32 s`. Ideal case: relative drift of
  `E_K+E_B+E_int` converges at order > 1.8. Dissipative case
  (`eta0=nu0=0.02`, `chi_perp=0.01 m^2/s`, `T0=0.3 J`, prescribed `Js`): total drift and
  the mechanical ledger defect

  ```
  Delta(E_K+E_B) - integral (p div v - tau:grad v - eta J.(J-Js)) dt
  ```

  (trapezoidal) converge at the same order.
- **Resistive decay** (`vrmhd_evolve_decay`): `B = 1e-3 (0, sin x, cos x) T`
  decays at `eta k^2/mu0 = 0.05 s^-1` (`k=1 m^-1`, `mu0=1`, `v=0`). Degree
  two, four and eight cells, `dt=0.5 s`, `t=8 s`. The exact BDF2 recurrence
  for that rate removes the time error. The spatial rate error converges at
  order > 1.8 and is at most `1e-2` on the finer mesh.
- **Linear waves** (`vrmhd_evolve_waves`): `B0=sqrt(mu0) (0.6,0,0.8) T`,
  `rho=1 kg/m^3`, `Te=Ti=0.3 J`, four cells, degree one, amplitude `1e-4` of `v_y = cos x` (Alfven) or `v_x = cos x` (fast),
  `t=4 s`, `dt=1/4 ... 1/32 s`. A left eigenvector `w` of
  `M y_dot + K y = 0` gives `s = w^H M y` with `s_dot = lambda s` exactly.
  `lambda` is undamped to `1e-10` and agrees with the Bloch spectrum to
  `1e-8`, `s` follows the scalar BDF2 recurrence to `1e-6`, and the frequency
  converges at order > 1.8. The ladder starts at `dt=1/4 s` because the
  coarsest Alfven pair from `dt=1/2 s` (`omega dt = 0.33`) is pre-asymptotic.
- **Steady state** (`vrmhd_evolve_steady`): conducting-wall unit box, two
  cells per side, `V=0.02 V`, unit axial period, wall current `J_z = V/eta0`,
  all dissipation and particle diffusion `0.2` (SI). Adaptive BDF2
  (`rtol=1e-5`, Newton tolerance `1e-4` of it) from a start perturbed in every
  interior field
  reaches the stationary Newton solution in fluid, J and B to `1e-7` by
  `t=16 s`.

These are convergence and consistency checks of the time discretization, not
a stability proof of the nonlinear system. The BDF error estimate includes the
algebraic current, and its efficiency for stiff transients is not measured.
Continuous error certificates and transient adjoints are not supplied. The
[wall-slab island checks](vrmhd-island-benchmark.md) use the mixed-degree BDF2
problem with conducting radial walls and an exactly force-balanced current
source. They admit the benchmark setup, not a Rutherford or plasmoid result.

## Fourier harmonics about an invariant state

`vrmhd_fourier_build` takes the section's independent scalar and velocity
degrees and adds a real Fourier factor in the orbit parameter `t`
(rotation angle, or axial coordinate for translation). Harmonic `n` has

```
kappa = n/r0,   U(x,t) = U_c(x) cos(kappa t) + U_s(x) sin(kappa t),
```

with orbit scale `r0` (`phi = z/r0` on a periodic cylinder of length
`2 pi r0`, `r0 = 1` for rotation). Fields are transported along the orbit as
above. A block stores the section layout once for `n = 0` and twice, cosine
then sine, otherwise.

The orbit derivative adds `kappa` times generated orbit leaves: `f grad t` for
scalars, `v (x) grad t` for velocity gradients and `grad t x A` for curls,
with `grad t = e_phi/R` for rotation and `e_z` for translation.
`gen_vrmhd_section` proves `xi.grad t = 1` and these Cartesian components. The
pointwise weak form is unchanged (`vrmhd_point`). With `P` the section data
and `Q` the orbit data,

```
cos data = P U_c + kappa Q U_s,
sin data = P U_s - kappa Q U_c.
```

Residuals are orbit averages, so `n > 0` blocks carry the factor `1/2` of
`cos^2` and `n = 0` equals the section operator.

Since `a = xi.A` and `xi.grad t = 1`, the per-harmonic operators are
FortFEM's `grad_n`, `curl_n`, `div_n` with `n` replaced by `kappa`: the scalar
gradient is `(grad f, i kappa f)` in edge and orbit coefficients, and
`curl grad = 0`, `div curl = 0` hold as matrix identities. On the
straight-cylinder chart FortFEM's physical slots `(x, z, y)` are left-handed,
so its face field is `-B` before the helical push. Screw symmetry with
`k /= 0` and `n > 0` requires `coordinate_coframe=.true.`, because the
horizontal part of `grad t` is not a section gradient. The closed-coframe
two-form push is `(b1-k y b3, b2+k x b3, b3)`. Axial periodicity requires
integer `k r0`.

`vrmhd_fourier_residual` returns `R(u0)` and its JVP in the `n = 0` block and
the matrix-free JVP in every `n > 0` block, about an invariant state `u0`.
`vrmhd_fourier_jacobian` assembles the same derivative, block diagonal in the
harmonics, for small reference problems.

The `rm3` (equal degree) and `rm3-mixed` tests check, for rotation and
translation at degrees one and two:

- exactness for `n = 0, 1, 2` (`r0 = 0.7`): `curl_n grad_n` and
  `div_n curl_n` vanish relative to their operator products, `A = grad_n f`
  has zero curl and the gradient data of `f`, and the curl data of a random A
  equal FortFEM's `curl_n A`, all below `1e-13`. With second-kind edges `f` is
  taken of degree `k`, in both scalar and Lagrange spaces, and the pointwise
  curl is measured against `|curl phi| |coefficients|`, because second-kind
  basis values carry the conditioning of their moment inverse. Gradient
  coefficients use FortFEM's exact defining moments, because a mass-matrix
  normal-equation solve loses accuracy.
- `n = 0` reduction: residual, JVP and sparse Jacobian equal the section
  operators, also in a layout `n = 2, 0, 1`.
- decoupling: the sparse Jacobian equals a dense Jacobian from 12 orbit
  samples of the cos/sin products, with inter-harmonic coupling below `1e-13`.
- manufactured `n = 1` perturbation of the RM2 state, differentiated in
  Cartesian coordinates by `gen_vrmhd_mms_fourier`: orbit-averaged
  natural-norm projection errors of all eight fields and the scaled weak
  defect of the linearised residual against the strong linearised source
  converge at least at `k - 0.2` on the finest pair. The mixed family requires
  `k` for density and temperatures and `k+1` for velocity, A and J, with the
  same margin. Its projection solves the positive-definite natural-norm Gram
  and checks the residual against the full assembled matrix.
  The strong source includes the skew momentum term `-v (mass defect)/2`.

### Energy and spectra per harmonic

`vrmhd_harmonics_spectra` applies the
[structural spectral gate](#structural-spectral-gate) to one harmonic of the
translation slab. The cos/sin pair has Jacobian structure `[[D, C], [-C, D]]`.
The complex amplitude `w` placed as `w` in the cosine and `i w` in the sine
copy spans an invariant subspace and represents `w exp(i kz t)`, `kz = n/r0`.
Its Bloch block is

```
T3^* J T3,   T3 = [T; i T],
```

with the section Bloch transform `T`. The time mass is the same projection of
the shift derivative of `vrmhd_fourier_jacobian` at shift `2^30`, a power of
two, so no stiffness cancellation remains. The energy Gram uses
`curl_n = curl_a + i kz curl_b`, the gauge nulls are `grad_n` of the Bloch
scalars, the resolved power adds `i kz` times the orbit data, and the folded
oracle aliases keep `kz`. All gate-2 thresholds of the section apply
unchanged.

The case is `r0 = 2` (`kz = 0.5, 1` for `n = 1, 2`), `k = (1, 0, kz)` and
`B0 = sqrt(mu0) (0.6, 0.48, 0.64)`. The `y` component makes `k.B0` differ
between in-plane aliases. With `B0` in the `x-z` plane the Alfven frequency is
alias invariant, and on the perturbed mesh the base Alfven wave mixes with its
`ky = n/2` alias. `kz < 0` makes `k` nearly perpendicular to `B0` and is not
used.

The Bloch block of a translation-invariant operator does not depend on the
number of periods. The test assembles a patch of `2 b` cells per direction at
cell width `h = 2 pi/N`. Over a patch the Bloch phases do not cancel in the
equilibrium check, so the residual is projected at `k = 0`. A full-period
Bloch projection cancels any translation-invariant residual by the phase sum
alone.

For a patch of `b` cells per direction let `s=(b k)^2` (thermodynamic Bloch
coefficients), `v=(b(k+1))^2` (per velocity component), `a` (for A) and
`g=(b(k+2))^2` (gauge). The reduced dynamic dimension is `3s+3v+a`. The energy
kernel has exactly `2s+g` entropy and gauge vectors. The positive-energy
static count is `a-g-v-s`: `a-g-2v` magnetic vectors and `v-s`
parallel-velocity vectors annihilated by the pressure projection. The test
verifies induction rank `2v` and parallel compression rank `s` and checks the
extra velocity nulls for zero evolution defect and positive energy. This holds
for the uniform slabs, not as an inf-sup theorem for general geometry.

An independent displacement assembly uses only scalar and velocity Lagrange
data, the pressure mass and the uniform magnetic direction. Its magnetic
energy is the direct form of `(v_A.grad) v - v_A div v` with orbit derivative
`i kz`, without A, J or the generated leaves. Every positive frequency of its
Hermitian velocity pencil matches the full MHD spectrum within `1e-9`, and its
`v-s` velocity nulls stay zero at `1e-12`.

Before the energy quotient the test applies `S E S` with
`S_ii=1/sqrt(E_ii)` for positive diagonal entries, leaving verified
zero-energy coordinates unscaled and transforming the analytic nulls by
`S^-1`. This balances velocity-mass and magnetic-curl energies, whose
coefficient scales separate as `h^-4`.

Order requirements: > 1.8 on (16, 32) for `k=1`, > 3.8 on (16, 32) and, in
the fine gate, on (32, 64) for `k=2`, for both harmonics and both mesh
families, with exact static counts, energy skewness and dissipative decay on
every block. The equal-degree family fails the distorted `n = 2` slow-wave
order at degree one and the fast-wave order at degree two, so the harmonic
gates use the mixed family. Equal degrees remain available as
`spectra_equal` and `spectra_equal_fine`.

### Nonlinear Fourier coupling

`milca_vrmhd_fourier_nonlinear` reconstructs the retained state at uniform
orbit angles, evaluates the generated Cartesian weak form and projects
residual and tangent onto all retained harmonics. It accepts the
`vrmhd_fourier_t` layout with independent field degrees and nonconsecutive
harmonics, and requires an invariant block.
`vrmhd_fourier_nonlinear_residual` returns the residual and its directional
derivative, `vrmhd_fourier_nonlinear_jacobian` the shifted state/rate
derivative. Sources have shape `(6,nangle,nq,nt)` with physical values per
angle and quadrature point. Integration is the normalized orbit average.

For largest harmonic `N` at least `4N+1` angular samples integrate the
quartic weak products without aliasing. State-dependent transport is
nonpolynomial, so callers must refine the angular rule and check convergence.
No angular-error controller is supplied. The flux-limited tests refine from 65
to at most 1025 samples and require consecutive residuals and tangents to
differ by less than `1e-10`.

Checks:

- an analytic density/velocity product generating the zero and second
  harmonics from a first harmonic.
- centered finite differences, sparse/matrix-free agreement and transpose duality.
- exact reduction of the invariant-state tangent to the linear Fourier operator.
- closed-wall ideal and visco-resistive states in translation and screw
  geometry: with J from weak Ampere and the mass equation solved, kinetic,
  internal and magnetic energy rates sum to zero to relative `1e-12`.
- the residual of an invariant helical state has no nonzero harmonic
  component (spatial preservation of helical symmetry).
- a manufactured state with first-harmonic amplitude `0.3` from
  `gen_vrmhd_mms_fourier`, which differentiates the complete Cartesian fields
  and strong equations before evaluating the amplitude, in rotation,
  translation and screw geometry for both families at thermodynamic degrees
  one and two: field orders exceed the approximation degree minus `0.2`, the
  weak-defect order exceeds the thermodynamic degree minus `0.2`, and the
  production residual and strong load are checked under angular refinement
  from 17 to 33 samples.

Nonlinear boundary solves, harmonic time evolution and general stability are
not verified.

## Verification limits

The `rm2` tests compare the assembled volume residual including mass with
independently written weak forms, check centered finite differences, sparse
versus matrix-free action, transpose duality and thread agreement, and compare
the invariant geometry with Cartesian isometry flows. A separate FortSym oracle
differentiates three-dimensional nonpolynomial fields in Cartesian
coordinates to obtain manufactured strong sources. Three refinements check H1
norms per scalar and velocity component, H(curl) norms for A and J and
decreasing weak defects after natural-norm projection. The weak defect uses
diagonal natural-norm scaling, not a certified dual norm. The mixed section
is checked the same way at thermodynamic degrees one and two against exact
polynomial values and gradients. A solved mixed-family nonlinear boundary
problem is not verified.

Stationary tests check weak Ampere on zero-tangential tests against the
analytic current and field, and the lifted and gauged sparse Jacobian against
its matrix-free action and centered differences. The harmonic-drive gate
checks closedness and an independent Cartesian voltage load.

The solved manufactured stationary test uses H1 for scalar and velocity, H(curl)
for A and L2 for the weakly recovered J, as in the weak form. It converges
over three refinements in all three symmetries with quadratic Newton
convergence. It is a lifted boundary-value problem with prescribed current
trace, not a homogeneous conducting-wall solution. Interior `curl J` is
not a convergence gate.

The GS consistency gate solves the RM0 flux equation with analytic pressure,
projects the flux lift into the section spaces and recovers J by weak Ampere
with the prescribed equilibrium current trace:

| symmetry | flux | field | current | pressure |
|---|---|---|---|---|
| rotation | `psi=0.1 R^2(log R-1/2)` | `Bz=0.2 log R` | `Jphi=-0.2/R` | `p=6-0.02(log R)^2` |
| screw, `k=0.7/m` | `psi=0.25(x^2+y^2)` | `B=(-0.2 y,0.2 x,1)` | `J=(0,0,0.4)` | `p=6-0.04(x^2+y^2)` |

with SI units, `Te=Ti=1 J`, `mi=mu0=1` and `rho=p/2`. The pressure is a
function of the monotone radial flux in each case. The gauged residual in
the dual of the constrained Riesz norm converges at least at first order in
the ideal limit, with `Js=J_GS`, and with loop voltage plus the prescribed
heat sink.

The voltage drive keeps the Ohmic heating term and the separate heat sink. The
skew momentum split closes the hydrodynamic energy ledger including the
mass-source/diffusion coupling. The magnetic ledger includes the power of the
prescribed current lift.

## Structural spectral gate

The linear spectrum uses the production Jacobian and mass in a periodic Bloch
block of the uniform translation slab (equilibrium below). Every coefficient
is kept, cell-scale modes included. Each Bloch coefficient row has one Bloch
column and phase, so `T^H A T` is accumulated in one pass with
quadruple-precision sums. At the uniform state on affine cells every Jacobian
and time-mass integrand is a product of two basis polynomials with constant
coefficients, of degree at most `2 max(k_s, k_0)` with `k_0` the Lagrange
degree of the magnetic complex, so that quadrature degree suffices. One
matrix-free product at production quadrature applied to the sum of all Bloch
columns must match the reduced-degree block to `1e-12` relative to its
Frobenius norm, for the ideal Jacobian, the time mass and the dissipative
Jacobian. Test-side projections and identity reductions accumulate in
`real128` from exactly converted double inputs. Projected matrices and LAPACK
solves stay in double precision.

Write `L=-R_U`. Scaling A by `sqrt(mu0)` and J by `1/sqrt(mu0)` and eliminating
J through its mass gives the time mass `M_r`, the Schur complement `L_r` and
the generator `F=M_r^-1 L_r`. The conserved wave energy is

```
Q = (1/2) integral [rho0 |v'|^2 + |curl A'|^2/mu0 + |p'|^2/(gamma p0)] dx,
p' = 0.6 rho' + Te' + Ti',  rho0=1, gamma p0=1,
```

with perturbations primed, density in kg/m^3, pressure in Pa, temperatures in
joules and `mi=1 kg`. The Hermitian Gram `E` represents `2 Q`.

Nonzero ideal couplings are `L_rho,v`, `L_v,rho`, `L_v,Te`, `L_v,Ti`,
`L_Te,v`, `L_Ti,v`, Lorentz `L_vJ` and induction `L_Av`. The Ampere row holds
`L_JA` and `L_JJ`. Background velocity and current vanish, so advection and
magnetic self-couplings vanish, and the test checks that no remaining block is
unpaired. Gate 1 (relative Frobenius tolerance `1e-14`,
`*` conjugate transpose):

1. Adjoint pairs. `L_vJ + L_Av^* = 0`, because magnetic energy tests induction
   with current before current is eliminated. Adding the two internal-energy
   equations gives the pressure rate without a mass inverse, so with
   `C_v=(2/3)(L_Te,v+L_Ti,v)` each
   `f=(rho,Te,Ti)` satisfies `L_v,f + beta_f C_v^*=0`, `beta=(0.6,1,1)`. The
   species compression blocks equal `0.75 L_rho,v` and `C_v=L_rho,v`.
2. Grams. With the FE L2 mass `S`, assembled independently of the production
   time-mass leaves, kinetic blocks equal `S`, pressure energy
   is `beta beta^T S`, the species mass diagonal is `1.5 S` with density-rate
   block `0.45 S`, induction time mass equals `-L_JJ` and magnetic energy
   equals `L_JA`.
3. Kernel. `E` is Hermitian with kernel exactly the analytic entropy and gauge
   space `Z`, `||E Z_j||/(||E||_F ||Z_j||) <= 1e-14`, and Cholesky succeeds on
   the complement. `M_r` admits an LU factorization whose 1-norm condition
   estimate at most doubles per halving of cell width.

The primitive mass is nonsymmetric: the species mass is
`3/2 (rho Ts_dot + Ts rho_dot)/mi`, so `M_Ts,rho=0.45 S` while `M_rho,Ts=0`.
Invertibility, the adjoint pairs and the Grams give

```
E F + F^* E = 0,   F = M_r^-1 L_r.
On the E-quotient F_q is skew-adjoint in x^* E_q y.
Hence F_q has imaginary spectrum and i F_q real angular frequencies.
```

`E_q^(1/2) i F_q E_q^(-1/2)` is Hermitian. Neither symmetry of the primitive
mass nor positivity of the full `E` is needed.

For `b` cells per periodic direction and equal degree `k`, `s=(b k)^2`. The
entropy directions per scalar coefficient are `(rho',Te',Ti')=(1,-0.6,0)` and
`(0,1,-1)`, both with `p'=0`. The gauge directions are discrete gradients of
the Bloch basis of the magnetic Lagrange space, degree `k0=k+1` (second kind)
or `k0=k` (first kind), `g=(b k0)^2` of them. In translation a curl-free A has
zero orbit component and a section component in the gradient space, and a
nontrivial Bloch phase makes the gradient injective without constant or
harmonic gauge directions, so the energy nullity is `2 s + g`, independent of
the cells per period. With second-kind edges this is 6 and 17 at degrees one
and two for `b=1` and 24 and 68 for `b=2`. First-kind edges give `3 s`: 3, 12,
12 and 48. A QR factorization checks the rank of `Z` and supplies its
Euclidean complement. Since `E Z = 0` every vector is E-orthogonal to `Z`, so
E-orthogonality alone does not select a complement. Positivity on that complement excludes further energy
nulls, and every analytic null is static under the full operator with J
restored. The formed-product defect `||E F + (E F)^*||_F / ||E F||_F` and
`100 epsilon kappa_1(M_r)` (double-precision `epsilon`, LAPACK `zgecon`
estimate from the LU factor of `F`) are diagnostics, because curl-curl entries
growing as `h^-2` amplify cancellation roundoff in formed products even when
the mass condition stays bounded. The Hermitian eigensolve uses the
roundoff-Hermitian representative on the positive-energy quotient, and the
nonsymmetric `max |Im(omega^2)| / max |omega^2|` is diagnostic.

Gate 2 places the cutoff in a folded-oracle gap: midway between the largest
retained oracle frequency not above the base fast frequency `sqrt(1.8) rad/s`
and the next larger folded-oracle frequency. Both endpoints and the cutoff are
reported. The one-sample structured degree-one band has no larger frequency,
so adjacent aliases `jx,jy=-1,0,1` give the upper endpoint without adding
branches. For a block of `b` cells the wave
vectors are

```
q0 + 2 pi j/(b h) = (1 + n jx/b, n jy/b, 0) m^-1,   q0 = (1,0,0) m^-1,
```

with `n` cells per period, `h=2 pi/n m` and integer indices
`-floor(b k/2) ... floor((b k-1)/2)`. The structured mesh uses `b=1`, the
perturbed mesh `b=2`. With at least 16 cells per period each nonzero mode
below the cutoff is classified by `r`, its fraction of total physical
wave-energy L2 power in the base Fourier mode `q0`: resolved for `r>=0.9`,
unresolved for `r<=0.1`, failing for `0.1<r<0.9`. The resolved signed count
must equal the analytic `G=0` count, and a bipartite one-to-one matching must
cover all resolved and analytic modes with frequency error below half the
distance to the nearest distinct folded-oracle frequency. Unresolved modes
are not assigned an alias and remain subject to every energy, staticity and
dissipation check.

`r` is the product of the captured fraction and the retained share at `G=0`.
The fields `(v', curl A'/sqrt(mu0), p'/sqrt(gamma p0))` are projected on
`exp(i (q0+G).x)` for retained offsets `G` with element quadrature. They avoid
entropy and gauge content. The retained share alone cannot show how much power
lies outside the retained alias set, so classification uses total resolved
power rather than a dominant alias or a frequency-band count. An independent
test uses `p'=x` and `A_z'=x^2/2` on `[0,2 pi]^2`, whose x Fourier
coefficients are `i/m` up to the magnetic sign.

Orders are `log(|e(n1)/e(n2)|)/log(n2/n1)` with relative frequency error
`e(n)=omega(n)/omega_exact-1`. Synthetic regressions reject an extra high-`r`
mode without a `G=0` partner and a mode at `r=0.5`, and keep the cutoff
regression for a fast wave approaching its oracle from above. The folding test
uses analytic frequencies at `(1,0,0)`, `(-1,0,0)`, `(1,-2,0)` and
`(-1,-2,0) m^-1`.

Ladders: `k=1` on 4, 8, 16, 32 cells per period with order checked on
(16,32), `k=2` on 8, 16, 32, 48, 64 with order on (32,64), both required to
exceed `2 k-0.2`. The degree-two (16,32) pair is pre-asymptotic. Below 16
cells frequency estimates are diagnostic. `vrmhd_section_spectra` covers
degree one and degree two through 32 cells. `vrmhd_section_spectra_fine`
(`mhd;slow`, not `rm2`) covers degree two at 32, 48, 64, recomputing the
32-cell reference and keeping every per-mesh gate and the mass-condition bound
over the unequal steps. Both are required:

```sh
ctest --test-dir build -L rm2 -j 8 --output-on-failure
ctest --test-dir build -R '^vrmhd_section_spectra_fine$' -j 8 --output-on-failure
```

Gate 3 counts energetic static modes. Per cell, A modulo gradients has
`n_A - k0^2` directions, with `n_A = 3 k^2+k` (first kind) or
`(3 k+2)(k+1)` (second kind). The ideal Lorentz force tests them only with the
`2 k^2` velocity components normal to `B0`, so at least `n_A - k0^2 - 2 k^2`
stay static. The gate requires exactly this count, which also checks full rank
of the Lorentz coupling: `k` per cell for first-kind and `3 k+1` (4 and 7 at
degrees one and two) for second-kind edges. Every static direction satisfies
`||L x|| / (||L||_F ||x||) <= 1e-12`. With `eta/mu0 = nu/rho0 = 1e-3 m^2/s`
the dissipative generator `F_d` has no eigenvalue with positive real part
above `1e-12 ||F_d||_F`, all energetic modes decay, and entropy and gauge stay
static. The slowest decay is reported relative to `(eta/mu0) k_cell^2`,
`k_cell=2 pi/h`.

On coarse meshes branch isolation can fail without growth or a spurious
branch: at structured `k=1` with four cells the Alfven frequency is
`0.6995 rad/s` against `0.6 rad/s`, more than half the Alfven/slow
separation. Isolation is therefore required only on resolved meshes.

### First-kind edges on perturbed meshes

With `edge_kind=VRMHD_EDGE_FIRST` the perturbed degree-two ladder fails the
order gate while the structured ladder passes. The cause is the projected magnetic form of
[polynomial degrees](#polynomial-degrees-and-quadrature): the first-kind L2
projection of `v x v_A` has curl error one order below interpolation on a
perturbed mesh, and structured meshes cancel the leading error. A linear
reference that replaced only the projected magnetic form by the direct
`(curl(v x v_A), curl(w x v_A))` reproduces the second-kind orders. No
full-system inf-sup bound or continuous spectral non-pollution result is
claimed for either family.

## Pairing study for the ideal uniform equilibrium

Pairs are written **`(k_s,k_A)`** with continuous Lagrange degree `k_s` for
the fluid and Nedelec order `k_A` for vector potential and current. The
equilibrium has density `1 kg/m^3`, pressure `0.6 Pa`, `gamma = 5/3` and
`v_A=(0.6,0,0.8) m/s`, with `k=(1,0,0) m^-1` on a square period of side
`2 pi m`. The analytic Alfven, fast and slow frequencies are `0.6`,
`sqrt(1.8)` and `sqrt(0.2) rad/s`. One cell has two triangles. The perturbed
mesh repeats a two-by-two vertex displacement pattern, in cell widths
`(0,0)`, `(0.13,-0.11)`, `(-0.09,0.16)`, `(0.18,0.07)` for parities `(0,0)`,
`(1,0)`, `(0,1)`, `(1,1)`, with periodic copies displaced alike.

On first-kind edges every pairing keeps energy-bearing static defects that
refinement and mesh perturbation do not remove. Equal degrees give `k`
magnetic static nulls per cell. `k_A=k_s+1` gives more magnetic nulls, and
`k_s>k_A` adds kinetic nulls. Equal degree is the default because it minimizes
the energetic static kernel among these pairings. This does not waive the
structural spectral gate. Unequal pairs keep velocity degree `k_s`. The
mixed family `k_v=k_A=k_s+1` is not part of the study. Second-kind edges give
`3 k+1` magnetic nulls per cell and no kinetic nulls, the extra
curl-carrying directions of `N2_k` that the `2 k^2` normal velocity
components cannot test. They are exactly static, damped by resistivity and
fixed in number per cell under refinement. Degrees of freedom per cell,
including the algebraic current, are

```
first kind:  6 k_s^2 + 2(3 k_A^2 + k_A)
second kind: 6 k_s^2 + 2(3 k_A + 2)(k_A + 1)
```

The study splits static modes after quotienting entropy and gauge: the
positive part of `E_K+E_B` (production mass and discrete curl) is whitened and
`E_B` diagonalized, which avoids choosing a basis of a degenerate zero
eigenspace. Modes with `E_B/(E_K+E_B) >= 0.9` are magnetic, `<= 0.1`
velocity. Directions below an energy floor of `1e-10` times the larger of
the largest null energy and the largest velocity-mass entry count as mixed.
Extra eigenvalues in a supercell include entropy and gauge cell
patterns and folded Fourier branches, so not every extra eigenvalue is
spectral pollution. `vrmhd_pairing_study` writes the table and
[plot_vrmhd_pairings.py](plot_vrmhd_pairings.py) plots it.

### Literature and scope of the compatibility conditions

`H(curl)` and `H(div)` are square-integrable fields with square-integrable
curl and divergence, `H1` has square-integrable first derivatives. RT and BDM
elements have continuous normal traces, Nedelec elements continuous
tangential traces. `CG` and `DG` are continuous and discontinuous polynomial
spaces.

- [Rappaz, Numer. Math. 28 (1977) 15–24](https://doi.org/10.1007/BF01403854):
  a sufficient non-pollution condition, pairing not given in the abstract.
  [Ida, Todoroki and Sanuki, NIFS-PROC-040, p. 108 after (20)](https://www.nifs.ac.jp/report/NIFS-PROC-040.pdf#page=116)
  attribute to Rappaz continuous degree `p` derivative-bearing and
  discontinuous degree `p-1` algebraic displacement, `p>=1`, for a
  one-dimensional formulation.
- [Gruber and Rappaz (1985), Sec. 4.1.1, p. 80, (4.8)](https://page-one.springer.com/pdf/preview/10.1007/978-3-642-86708-8_5):
  continuous linear triangles for all displacement components give a
  deficient discrete Alfven constraint.
  [Gruber, J. Comput. Phys. (1978)](https://doi.org/10.1016/0021-9991(78)90076-1)
  uses independent displacement derivatives, auxiliary constraints and
  cellwise-constant Lagrangian terms at lowest hybrid order, without a
  velocity/edge-potential degree rule.
- [Gawlik and Gay-Balmaz, incompressible MHD (2021), Sec. 3, (20)–(23), Prop. 3.1](https://arxiv.org/html/2012.04122):
  velocity and magnetic field in `RT_s`, mean-zero pressure `DG_s`, density
  `DG_m`, auxiliary `NED_s` (lowest Nedelec numbered zero). Pointwise
  divergence constraints and conservation, no spectral non-pollution theorem.
- [Gawlik and Gay-Balmaz, compressible MHD (2021), Sec. 3](https://arxiv.org/html/2105.00785):
  velocity `CG_(r+1)` in `H1_0`, magnetic field `RT_r`, density `DG_s`,
  auxiliary `NED_r`. De Rham inclusion and balance identities. Velocity is not
  in `H(div)` alone, and spectral correctness for a vector potential is not
  established.
- [Claes, De Jonghe and Keppens, *Legolas*, App. A.1, (A1)–(A2)](https://arxiv.org/html/2010.14148):
  quadratic density, tangential velocity, temperature and normal potential,
  cubic Hermite normal velocity and tangential potentials, chosen for exact
  representation of incompressible eigenfunctions of a 1D equilibrium with two
  Fourier directions, not a triangle degree rule.
- [Sovinec, Patil and Cauilan (2026 preprint), App. A, pp. 25–28, Fig. 14](https://arxiv.org/pdf/2606.28613#page=26):
  cubic continuous velocity and pressure, discontinuous cubic normal
  potential, continuous quartic tangential potentials and quartic
  damping-gauge scalar. Total pressure reproduces oscillatory frequencies, but
  five solenoidal mesh-scale potential modes stay uncoupled. Equal continuous
  potential and velocity degrees add oscillatory pollution. No tested
  formulation is strictly stable near marginality.

Conservation or a discrete de Rham sequence alone does not prove spectral
non-pollution of the coupled MHD system.

### H(div) velocity requirements

FortFEM's triangular RT degree `r>=0` and BDM degree `r>=1` have local sizes
`(r+1)(r+3)` and `(r+1)(r+2)`. An H(div) velocity needs new coefficient maps,
mass and divergence couplings, boundary traces and consistent
induction/Lorentz pairings. Normal continuity alone does not make the velocity
conforming for symmetric viscous stress: tangential jumps need facet terms
(interior penalty or a mixed stress formulation), and no-slip needs weak
tangential enforcement (Nitsche terms or a hybrid trace) with a matching
viscous-heating ledger.
