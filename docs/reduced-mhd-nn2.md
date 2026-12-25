# Reduced MHD in an external field as a reduction of NN2

Which steady reduced-MHD model in an external field follows from the NN2
equations under the ordering of JOREK model 183? Which terms does it drop, at
which order in $\beta$ and $\epsilon$? How large is the change of the resonant
field $c_{21}$ that these terms cause in the
[island-pressure case](../benchmarks/island-pressure-jorek/README.md)?

## Full model

NN2 ([spec](equilibrium-nonnested-nn2.md)) with a rigid external field $B_v$,
in units with $\mu_0 = 1$:

$$-\nabla\cdot(K\nabla p) = S,\qquad K = \chi_\parallel bb + \chi_\perp(I - bb),\qquad b = B/|B|, \tag{N1}$$

$$B = B_v + B_p,\qquad \langle\nabla\times\delta A, B_p\rangle = \langle\delta A, J\rangle\quad\forall\,\delta A\in H_0(\mathrm{curl}), \tag{N2}$$

$$J = \underbrace{\frac{B\times\nabla p}{|B|^2}}_{J_\perp(B)}\;\underbrace{-\,\sigma_\parallel b\,b\cdot\nabla\Phi}_{J_\parallel}\;\underbrace{-\,\sigma_\perp(I - bb)\nabla\Phi}_{J_\sigma(B)},\qquad \langle\nabla\chi, J\rangle = 0\quad\forall\,\chi\in H^1_0, \tag{N3}$$

with zero loop voltage. $p$ is the pressure, $S$ the heat source, $\Phi$ the
electrostatic potential, $\sigma_\parallel = 1/\eta$ and $\sigma_\perp$ the
parallel conductivity and its regularisation, and
$\langle f, g\rangle = \int f\cdot g\,dV$. The external current
$J_v = \nabla\times B_v$ enters neither (N2) nor the force balance.
$\nabla_\perp f = \nabla f - b_v(b_v\cdot\nabla f)$ is the gradient
perpendicular to $b_v = B_v/|B_v|$.

## Ordering

The small parameters are

$$\delta = \frac{|B_p|}{|B_v|},\qquad \beta = \frac{2p}{|B_v|^2},\qquad \epsilon = \frac{a}{R_0},\qquad \frac{|b_v\cdot\nabla f|}{|\nabla_\perp f|}\sim\frac{\epsilon}{q}, \tag{O1}$$

with minor radius $a$, major radius $R_0$ and safety factor $q$. Force
balance with the Pfirsch-Schlueter current
$J_\parallel \sim 2q|\nabla p|/|B_v|$ gives $\delta\sim q\beta$.
JOREK 183 represents the plasma field by a scalar $u$ and keeps each term at
the lowest order in $\delta$ at which it is nonzero, except in the conduction
tensor, where $\chi_\parallel/\chi_\perp\gg\delta^{-2}$ forbids any truncation of $b$.

## Derivation

Lift:

$$B_p = \nabla u\times B_v + b_v\,\delta B_\parallel\quad\longrightarrow\quad B_p = \nabla u\times B_v, \tag{D1}$$

which drops $\delta B_\parallel$. Perpendicular force balance gives
$|B_v|\,\delta B_\parallel = -(p - \bar p) + O(\delta^2)$, with
$\bar p$ fixed by the toroidal flux of $B_p$, so
$\delta B_\parallel/|B_v| = O(\beta/2)$.

Ampere (N2) tested with $\delta A = vB_v$, $v\in H^1_0$:

$$\langle\nabla\times(vB_v), B_p\rangle = \langle vB_v, J\rangle, \tag{D2}$$

$$\nabla\times(vB_v) = \nabla v\times B_v + vJ_v\quad\longrightarrow\quad\nabla v\times B_v, \tag{D3}$$

which drops $\langle vJ_v\cdot B_p\rangle$. With $B_{v,\mathrm{pol}}$ the
poloidal part of $B_v$, $J_v$ toroidal and $L_u$ the gradient length of $u$,
its ratio to the kept term is
$|J_v|\,|B_{v,\mathrm{pol}}|\,L_u/|B_v|^2$. The island case ($a = 1$,
$R_0 = 3$, $|B_v| = 1$, at $u = 0.7$: $q = 2$, $|J_v| = 0.25$,
$|B_{v,\mathrm{pol}}| = 0.12$, $L_u\approx a/m$ with $m = 2$) gives $10^{-2}$.

$$(\nabla v\times B_v)\cdot(\nabla u\times B_v) = |B_v|^2\,\nabla_\perp v\cdot\nabla_\perp u. \tag{D4}$$

With $J = \lambda B + J_\perp + J_\sigma$ and $B_v\cdot B = |B_v|^2$ by (D1),

$$B_v\cdot J = \lambda|B_v|^2 + B_v\cdot J_\perp(B) + B_v\cdot J_\sigma(B)\quad\longrightarrow\quad\lambda|B_v|^2, \tag{D5}$$

which drops $B_v\cdot J_\perp(B) = B_v\cdot(B_p\times\nabla p)/|B|^2$, of
relative order $\delta/(2q) = O(\beta/2)$, and $B_v\cdot J_\sigma$, of order
$\delta\,\sigma_\perp/\sigma_\parallel$. With $j = -\lambda$:

$$\langle|B_v|^2\nabla_\perp v, \nabla_\perp u\rangle + \langle v, |B_v|^2 j\rangle = 0. \tag{R2}$$

Ohm, the $B$ component of $J_\parallel$ in (N3), $-j|B|^2 = -\sigma_\parallel B\cdot\nabla\Phi$, with
$|B|^2 = |B_v|^2(1 + |\nabla_\perp u|^2)$:

$$B\cdot\nabla\Phi = \eta|B|^2 j\quad\longrightarrow\quad\langle v, B\cdot\nabla\Phi/|B_v|^2 - \eta j\rangle = 0, \tag{D6}$$

which drops a term of relative order $\delta^2$. Both parts of
$B\cdot\nabla\Phi = B_v\cdot\nabla\Phi + B_p\cdot\nabla\Phi$ are of order
$\epsilon/q$ by (O1) and stay.

Current continuity (N3) with the perpendicular currents at $B_v$:

$$J_\perp(B)\to J_\perp(B_v),\quad J_\sigma(B)\to J_\sigma(B_v):\qquad\Big\langle\nabla\chi,\,-jB + \frac{B_v\times\nabla p}{|B_v|^2} - \sigma_\perp\nabla_\perp\Phi\Big\rangle = 0, \tag{D7}$$

which drops relative changes of order $\delta$. Conduction (N1) keeps $b$
of the lifted $B$:

$$-\nabla\cdot(K(b)\nabla p) = S,\qquad b = \frac{B_v + \nabla u\times B_v}{|B_v + \nabla u\times B_v|}. \tag{D8}$$

The reduced model consists of (D1), (R2), (D6), (D7) and (D8), for
$u, j, p, \Phi$ with $u = j = \Phi = 0$ and $p = p_b$ on the wall. (D1)
and (D2) choose the trial and test spaces. (D5) to (D7) truncate the NN2
currents $J_\perp$ and $J_\sigma$ at order 0 and the Ohmic current at
order 1 in the amplitude of $\nabla u\times B_v$, and (D8) keeps
$K\nabla p$ to all orders. `gen/gen_reduced_mhd.f90` applies these
truncations to the NN2 definitions in `gen/milca_nn2_symbolic.f90`, from
which `gen_nonnested` also emits the NN2 leaves, and emits the dropped
remainders as the defect leaf.

### Agreement with JOREK 183

The terms of `models/model183/mod_equations.f90`
([iterorganization/JOREK](https://github.com/iterorganization/JOREK)
963d5790a, LGPL-3.0, read, not copied) at $\partial_t = 0$, $v = 0$, with
$\Phi_J$ the potential of that model:

| Reduced model | JOREK 183 term | Difference |
|---|---|---|
| (D1) | `B0_parderiv` $= B_v\cdot\nabla + B_v\cdot(\nabla\,\cdot\times\nabla\Psi)$ | none, $u = \Psi$ of the equations (the stored $\Psi$ over $F_0$) |
| (R2) | `current definition` | none |
| (D6) | `v x B ideal component` $+$ `resistivity` | $\Phi_J = -\Phi$ |
| (D7) | `j x B component` $+$ `grad(p) component` | JOREK tests $B\cdot\nabla j$, (D7) $\nabla\cdot(jB)$: they differ by $j\nabla\cdot B = -j\nabla u\cdot J_v$, relative order $\delta\epsilon/q$. JOREK closes $\Phi$ with $\nu\nabla_\perp^4\Phi$, (D7) with $\sigma_\perp$ |
| (D8) | `K_perp grad(T)`, `(K_par - K_perp) grad_par(T)` | none |

JOREK and the reduced model fix $j = 0$ on the wall. The remaining
differences are the two of the (D7) row and JOREK's flow terms (items 1
and 2 of the benchmark README).

### Structure: NN2 and the R12 residual

R12 is MILCA's visco-resistive MHD residual
([vrmhd-weak-form](vrmhd-weak-form.md)). Its rows are RJ, which defines
the auxiliary current by weak Ampere with an $H(\mathrm{curl})$ test field
$W$, RA (Ohm's law), Rv (momentum) and RT (temperatures).

| R12 row | NN2 steady state | Reduced model |
|---|---|---|
| RJ: $\langle J, W\rangle = \langle B, \nabla\times W\rangle$ | (N2), $J$ the closure (N3) | (R2): $W = vB_v$, $J = -jB + J_\perp(B_v)$ |
| RA: Ohm with $\partial_t A = \nabla\Phi$ (Weyl gauge) | $J_\parallel$ of (N3) | (D6), with $\vert B\vert\to\vert B_v\vert$ |
| Rv at $v\to 0$: $J\times B = \nabla p$ | $J_\perp(B)$ | $J_\perp(B_v)$ |
| charge continuity | $\langle\nabla\chi, J\rangle = 0$ | (D7) |
| RT | (N1) | (D8) |

NN2 is the R12 steady state without inertia, viscosity and convection, with
$\sigma_\perp$ in place of the perpendicular Ohm law. The reduction maps both
by the same lift (D1), the test space $vB_v$ of Ampere and the truncations
(D3) to (D7).

### Size of the reduced-MHD error in $c_{21}$

Let $\Delta c_{21} = |c_{21}|_\mathrm{red} - |c_{21}|_\mathrm{full}$ and
$\delta c_{21} = |c_{21}|_\mathrm{full} - |c_{21}|_\mathrm{vac}$ the plasma
response. At fixed $\chi$ and $\sigma$, $p\propto s_0$ to leading order, so
$\beta\propto s_0$.

1. Linear part. As $\beta\to 0$, $B\to B_v$ and the dropped terms of (D5)
   to (D7) vanish relative to the kept ones, so $p$ and $j$ of the two
   models differ by $O(\beta)$ relative. The fields still differ at linear
   order: (D1) drops $\delta B_\parallel = O(\beta/2)$, and (D2) keeps only
   the $B_v$ component of Ampere, which loses the field of the currents
   perpendicular to $B_v$, among them the toroidal component of
   $J_\perp(B_v)$. $\delta B_\parallel$ relative to the kept plasma field
   is $(\beta/2)/\delta\sim 1/(2q)$, so $\Delta c_{21}\approx\delta c_{21}/(2q)$,
   linear in $\beta$ because $\delta c_{21}$ is.
2. Quadratic part. (D5) and (D7) evaluate $J_\perp$ at $B_v$. Its
   poloidal direction changes by $|B_{p,\mathrm{pol}}|/|B_{v,\mathrm{pol}}|$,
   of the order of the poloidal beta $\beta_p = 2p/|B_{v,\mathrm{pol}}|^2$,
   so this part is $O(\beta_p)\,\delta c_{21}\propto\beta^2$.

Hence $\Delta c_{21} = a_1 s_0 + a_2 s_0^2$, with the local order in $s_0$
between 1 and 2 and falling to 1 as $s_0\to 0$. In the island case at
$s_0 = 0.15$, $\beta(\mathrm{axis}) = 2\,\%$, $|c_{21}|_\mathrm{vac} = 6.5,
7.0, 7.5\times10^{-4}$ and $\delta c_{21}/|c_{21}|_\mathrm{vac} = -4.5, -8.0,
-9.7\,\%$ at $u = 0.65, 0.70, 0.75$ (P4, 16 rings). Item 1 predicts
$|\Delta c_{21}|\approx 1.1, 2.0, 2.4\,\%$ of $|c_{21}|$. At $u = 0.70$,
$p = 2.3\times10^{-3}$ gives $\beta_p = 0.32$, so item 2 is of the same size.

Measured (P4, 16 rings, $n\le 1$, $\Delta c_{21}$ in units of $10^{-4}$;
benchmark README):

- $\Delta c_{21}/|c_{21}|_\mathrm{full} = -1.57, -1.75, -1.22\,\%$ at
  $s_0 = 0.15$. At 16 rings MILCA full exceeds the extrapolated JOREK
  values by 1.91, 1.74 and 1.07 %.
- The local order in $s_0$ falls from 1.6 ($0.15\to 0.075$) to 1.3, 1.3 and
  1.5 ($0.0375\to 0.015$). Weighted least squares over
  $s_0 = 0.15, 0.075, 0.0375, 0.015$ gives $a_1 = -0.21, -0.22, -0.11$ and
  $a_2 = -3.0, -3.6, -3.1$, within 4 % of every point. The quadratic part
  is 69 to 80 % of $\Delta c_{21}$ at $s_0 = 0.15$ and 18 to 29 % at
  $s_0 = 0.015$. The fitted linear part at $s_0 = 0.15$, 0.5 % of
  $|c_{21}|$ at $u = 0.70$, is a quarter of the item 1 estimate.

## Discretisation and solve

`milca_reduced_mhd` uses the NN2 mesh, the P$_k$ Lagrange space and the real
Fourier blocks of NN2 for all four fields, the NN2 inner products and $\varphi$
rule, and the same `nc_problem_t` data. The rows are the generated leaf
`reduced_rows`. Its JVP gives the exact Newton Jacobian. Newton is
`nc_newton` of the full model and the anisotropy continuation follows
`nc_continue`. `rm_defect` reports the dropped terms of (D5) to (D7),
evaluated on the reduced state, relative to the kept terms. `rm_field_t`
samples $B$ and $p$ for field-line tracing and $c_{21}$.

## Growth rates

Which small perturbations $y\,e^{\gamma t}$ of a state $x = (u, j, p, \Phi)$
grow? The time-dependent model adds to (D6), (D7) and (D8) the parallel
electric field of $A = uB_v$, the inertia of the drift
$v = B_v\times\nabla\Phi/|B_v|^2$ at mass density $\rho$, and the motion of the
pressure with adiabatic index $\Gamma$:

$$\partial_t u + \frac{B\cdot\nabla\Phi}{|B_v|^2} - \eta j = 0, \tag{G1}$$

$$\nabla\cdot\Big(J - \frac{\rho}{|B_v|^2}\nabla_\perp\partial_t\Phi\Big) = 0, \tag{G2}$$

$$\partial_t p + v\cdot\nabla p + \Gamma p\,\nabla\cdot v = \nabla\cdot(K\nabla p) + S, \tag{G3}$$

with (R2) unchanged. The weak form of the motion in (G3) needs no derivative
of $B_v$:

$$\langle w, v\cdot\nabla p + \Gamma p\,\nabla\cdot v\rangle
= \langle w, (1-\Gamma)\,v\cdot\nabla p\rangle - \langle\nabla w, \Gamma p\,v\rangle. \tag{G4}$$

With $\mathcal J$ the Jacobian of the steady rows plus that of (G4) and
$\mathcal M$ the matrix of the time derivatives,

$$\mathcal J y = -\gamma\,\mathcal M y. \tag{G5}$$

`rm_pencil` assembles $\mathcal J + \sigma\mathcal M$ and $\mathcal M$ from the
leaves `reduced_rows` and `reduced_motion`, and `shift_invert_spectrum` finds
the $\gamma$ nearest the shift $\sigma$. The advection of $\Phi$ by the steady
drift and viscosity enter with (E5), changes of $\rho$ are left out. $\gamma$ depends on
$\chi_\perp$ and $\eta$ separately, unlike the steady state.

| Test | Reference | Result |
|---|---|---|
| 2/1 tearing mode, $q = 1.4(1 + (r/0.7a)^2)$, no pressure, $\eta R_0/(a^2v_A) = 10^{-3}$ | cylinder, Chebyshev collocation: $\gamma R_0/v_A = 2.2762\times10^{-3}$ | P3, 20 rings: $-0.73, -0.19, -0.05\,\%$ at $R_0/a = 20, 40, 80$, as $1/R_0^2$ |
| same, $\eta R_0/(a^2v_A) = 10^{-4}$ | $5.293\times10^{-3}$ | 24 rings, $R_0/a = 40$: $-0.3\,\%$ |
| (G4) in $B_v = (F/R)\,e_\varphi$ | $\nabla\cdot v = 2\,\partial_Z\Phi/F$ | $10^{-6}$ |
| slowest decay of the island state, $s_0 = 0.15$ | current diffusion in a cylinder, $-5.783\,\eta/a^2$ | $-5.90\,\eta/a^2$, P3, 8 rings |

An unstable island state: the tearing-unstable cylinder with
$q = 1.4(1 + (r/0.5a)^2)$, $\eta R_0/(a^2v_A) = 10^{-3}$, $R_0/a = 40$ and
$g_\perp = 10^{-5}$, in an error field $u = \varepsilon r^2\cos(2\theta-\varphi)$
on the wall. The mode that changes the island amplitude $A$ slows down with
$\varepsilon$ (P3, 12 rings packed at $q = 2$):

| $\varepsilon/10^{-6}$ | 0 | 2 | 3 | 4 | 4.8 | 5.06 | 5.09 |
|---|---|---|---|---|---|---|---|
| $\gamma R_0/v_A\,/\,10^{-4}$ | 8.86 | 8.21 | 7.30 | 5.73 | 3.32 | 1.49 | 1.03 |

The branch ends at $\varepsilon_c$, where it meets the state with the larger,
saturated island. There $\gamma^2$ and $(A_c - A)^2$ vanish linearly in
$\varepsilon_c - \varepsilon$. The growth rates give
$\varepsilon_c = 5.12\times10^{-6}$, and the steady equations have no solution
near this branch at $5.125\times10^{-6}$. On 8 rings
$\varepsilon_c = 4.670\times10^{-6}$ from $\gamma$ and from $A$, equal within
$0.01\,\%$ (test `reduced_mhd_island_state_fold`), and on 16 rings
$5.143\times10^{-6}$, 0.4 % above 12 rings. The mode that shifts the phase of
the island stays unstable at $7.4\times10^{-4}$.

**Derivatives of a growth rate.** The data $\theta$ are the external field $B_v$ (currents
and positions of coils), the wall data, the heat source and the coefficients. They
change the state, $\mathcal R(x, \theta) = 0$ with $\mathcal J_0 = \partial_x\mathcal R$, and
the matrices of (G5). With the left mode $z^T(\mathcal J + \gamma\mathcal M) = 0$ and

$$S = z^T(\mathcal J + \gamma\mathcal M)\,y, \tag{G6}$$

$$\mathcal J_0^T w = \partial_x S, \tag{G7}$$

the derivative needs one transposed eigenvalue problem and one transposed solve for all $\theta$ together:

$$\frac{d\gamma}{d\theta} = -\frac{\partial_\theta S - w^T\partial_\theta\mathcal R}{z^T\mathcal M y}. \tag{G8}$$

`rm_eigenvalue_gradient` returns it for $B_v$ at every quadrature point, so that a sum with
the field of a unit current is the derivative in that current. $\partial_x S$ contains second
derivatives of the rows and comes from the generated leaf `reduced_pencil`. The test
`reduced_mhd_growth_gradient` compares ten parameters with central differences of re-solved island
states and modes, for a complex $\gamma$ of a heated plasma:

| Step of the differences, relative change of $\gamma$ | $3\times10^{-4}$ | $1\times10^{-4}$ |
|---|---|---|
| largest error relative to $\max(\lvert\gamma\rvert, \lvert\theta\,d\gamma/d\theta\rvert)$ | $1.7\times10^{-6}$ | $2.2\times10^{-7}$ |

At the end of the branch above $\mathcal J_0$ is singular, and the derivative is infinite.

**Saturated tearing mode.** Growth rates of a state that the [evolution](#evolution) has reached must describe how the
evolution approaches it. `reduced_tearing` with `eigenvalues` gives them for the [tearing mode of the circular
torus](stability-benchmarks.md#saturation-of-a-tearing-mode) (8 rings of degree 2, n <= 2, 56 ms):

| | rate (1/s) | frequency (rad/s) |
|---|---|---|
| eigenvalue of the saturated state | -212.5 | 529.4 |
| damped oscillation of the energy, fit from 30 to 50 ms | -212.2 | 529.1 |

- One eigenvalue is zero (4.6e-3 1/s), the rotation of the island about the axis of the torus. All others decay, so the island is stable.
- With 16 rings of degree 3 and n <= 3 the energy oscillates at -224 1/s and 613 rad/s. JOREK gives 575 to 617 rad/s. Its energy keeps
  oscillating by 1 to 4 % after 18 ms, so its damping depends on the time window.

**Derivatives of a state.** An observable $Q(x)$ of the island state, such as the resonant flux, needs one transposed
solve for all data (`rm_state_gradient`):

$$\frac{dQ}{d\theta} = -w^T\partial_\theta\mathcal R,\qquad \mathcal J_0^T w = \partial_x Q. \tag{G9}$$

The same test compares the derivative of the flux at the resonance in the coil current, the wall data, the heat source
and the four transport coefficients with re-solved states: largest error $4\times10^{-7}$ of the larger of flux and response.

## Evolution

How does an unstable state move on, and where does it end? With the steady rows
$\mathcal R$, the pressure motion $\mathcal V$ of (G4) and the load $\ell$
(loop voltage), (G1) to (G3) read

$$\mathcal M\,\partial_t x + \mathcal N(x) = 0,\qquad
\mathcal N = \mathcal R + \mathcal V - \ell. \tag{E1}$$

Ampère's law (R2) has no time derivative, so $\mathcal M$ is singular.
`rm_step` takes a step $\Delta t$ in two implicit stages with
$g = 1 - 1/\sqrt2$, an L-stable method of order 2:

$$\mathcal M\,\frac{x_1 - x}{g\,\Delta t} + \mathcal N(x_1) = 0,\qquad
k = \frac{x_1 - x}{g\,\Delta t}, \tag{E2}$$

$$\mathcal M\,\frac{x_2 - x - (1-g)\,\Delta t\,k}{g\,\Delta t} + \mathcal N(x_2) = 0. \tag{E3}$$

$x_2$ is the new state and meets (R2) itself. Each stage is one call of `nc_newton` with the
Jacobian of the growth rates. The change of $u$ against the solution of order 1,
$x_2 - x - \Delta t\,k$, sets the step in `rm_evolve`. Changes of $\rho$ are left out.

**Error field and rotation.** `rm_evolution_t%wall_rate` moves the wall data of $u$ with a constant rate, which gives an error field that grows in time.
`reduced_tearing` starts with $\Phi = -\int_\rho^1\Omega\,d\psi$ for the rotation $\Omega(s)$. The load $\ell$ contains the
torque that holds it. The rotation shields the resonance until the torque of the field stops it
([benchmark](stability-benchmarks.md#penetration-of-an-error-field)).

**Advection and viscosity of the flow.** `rm_motion_t%vorticity` adds a fifth field, the parallel
vorticity of the drift times $\rho\lvert B_v\rvert$ with opposite sign, $W = 0$ on the wall:

$$\langle w, W/B_v^2\rangle - \langle\nabla w, \rho\nabla_\perp\Phi/B_v^2\rangle = 0, \tag{E4}$$

and in (R4) the flux

$$\langle\nabla w, (W v - \nu\nabla_\perp W)/B_v^2\rangle. \tag{E5}$$

- $w = \Phi$ in (E5): the advection does no work because $v\perp\nabla\Phi$, and the viscosity dissipates
  $\nu W^2/(\rho B_v^2)$.
- Without a flow along $B$ the compression $\Gamma p\,\nabla\cdot v$ of (G3) cannot vanish in a curved field, which suppresses pressure-driven modes.
  An infernal (2, 1) mode ($R_0/a = 10$, 1.2 % beta on the axis) grows at 2.0e3 1/s in full ideal MHD. (G1) to (G3) have no such mode with
  $\Gamma = 5/3$. With $\Gamma = 0$ it grows at 6.0e3 1/s, faster by the missing inertia of the parallel flow, $\sqrt{1 + 2q^2} = 3.0$.
- Dropped: the gradient of $\rho v^2/2$ across a gradient of $B_v^2$, of relative order $a/R_0$.
- $\nu$ is uniform. JOREK's reduced model has $\nu B_v^2$ in its place, which lowers the energy of a
  [saturated tearing mode](stability-benchmarks.md#saturation-of-a-tearing-mode) by 1.5 %.
- Without (E5) a saturated tearing island is unstable to a rotation that the missing advection
  cannot balance. In a circular torus ($R_0/a = 10$, $q = 2$ at $0.86\,a$) its energy decays to 6 % within
  $30/\gamma$. With (E5) the island stays.
- One toroidal mode is not enough: with $n\le1$ the island ends with 16 times the energy of $n\le2$.

| Test `reduced_mhd_tearing_flow`, case of `reduced_mhd_tearing_growth` | Result | Reference |
|---|---|---|
| $\gamma R_0/v_A$ at $\nu R_0/(a^2v_A) = 10^{-6}$, $R_0/a = 40$ | $1.6069\times10^{-3}$ | $1.6120\times10^{-3}$, cylinder, Chebyshev collocation |
| frequency in a rigid rotation $\Omega$ | $1.99993\,\Omega$ | $2\,\Omega$ |
| change of $\gamma$ by the rotation | $1.4\times10^{-4}\,\Omega$ | 0 |

Test `reduced_mhd_evolution`: the unstable island above at $\varepsilon = 4\times10^{-6}$
(P2, 6 rings), moved by $10^{-4}$ of its amplitude for the linear phase and by $10^{-2}$ for
the nonlinear one.

| Quantity | Evolution | Reference |
|---|---|---|
| growth in the time $1/\gamma$, 4 and 8 steps | 1.0025, 1.0007 | 1 from (G5) |
| same, extrapolated to $\Delta t\to0$ | 1.00005 | 1 |
| $10^6u$ at the resonance after $100/\gamma$, 27 steps, start $-0.569$ | 4.00894 | 4.00894 from the steady solver |

Moved the other way, the island first grows in the unstable phase of the error field, and the
phase mode then turns it.

## Mapped domains

`problem%map` puts the reduced model on the image of the mesh under a map $(R, Z)(x, \varphi)$, such as the plasma of a stellarator.
Gradients of the reference domain become physical ones by the frame of the map, and its volume factor multiplies the rows.
The derivatives of `rm_defect` and `reduced_mhd_gradient` with respect to data refuse a map.

Test `reduced_mhd_mapped`: a manufactured solution on a tilted, elongated and helically shifted domain with $n\le4$, elements of degree 2.
The errors of $u$, $j$, $p$ and $\Phi$ fall with the orders 2.84, 2.71, 2.77 and 3.47 from 8 to 16 rings, expected 3. The Jacobian agrees with
differences of the residual to $10^{-10}$.

## Nested equilibrium as initial state

`rm_nested_state` turns an equilibrium with field $B$, current $J$ and pressure $p$ on nested surfaces, of a tokamak or a stellarator,
into the fields $u, j, p$ of the model. A disc is mapped onto the surfaces (previous section), with their label and poloidal angle as
polar coordinates. The external field is the vacuum field inside the edge,

$$B_v = F\nabla\varphi + \nabla\chi,\qquad \langle\nabla v, B_v\rangle = 0\quad\forall\,v, \tag{S1}$$

with the constant $F$ equal to $RB_\varphi$ of the equilibrium on the edge, averaged over both angles. The test functions $v$ are free on the edge, so
$B_v$ is tangential to it. The plasma field and the current follow from

$$\langle\nabla v\times B_v, \nabla u\times B_v\rangle = \langle\nabla v\times B_v, B\rangle,\qquad v = u = 0\text{ on the edge}, \tag{S2}$$

$$\langle v, |B_v|^2 j\rangle = -\langle v, J\cdot B_v\rangle. \tag{S3}$$

$\nabla\times B_v = 0$ and (S2) give $\langle\nabla v\times B_v, B\rangle = \langle v, J\cdot B_v\rangle$, so $u$ and $j$ meet Ampère's law (R2). In a tokamak
$\chi = 0$ and $Fu$ is the poloidal flux. $\partial_t x$ of (E1) starts at zero because the load $\ell$ balances the state.

- The toroidal angle of the equilibrium has to be the geometric one. Harmonics up to `modes` have to resolve the surfaces to $10^{-3}$ of
  the minor radius. Otherwise the call fails.
- Dropped: $\delta B_\parallel$ of (D1), of relative size $(a/qR_0)^2$. The tilt of $B_v$ against the surfaces turns it into a field across them.

Test `reduced_state_ellipse`: [rotating ellipse](stability-benchmarks.md#tearing-mode-of-a-rotating-ellipse), harmonics up to 3, degree 2.
$(a/qR_0)^2 = 0.01$ and the tilt 0.05 allow a field across the surfaces of $5\times10^{-4}$.

| Rings | field across the surfaces, rms over the field | residual of (R2) over its terms |
|---|---|---|
| 4 | 3.6e-4 | 1.6e-4 |
| 8 | 2.0e-4 | 5.1e-5 |

Without $\chi$ the first number is 1.5e-2.

## Bootstrap current

How large does an island grow that flattens the pressure and with it the bootstrap current? The current $(k\cdot\nabla p)B$ of
[NN2](equilibrium-nonnested-nn2.md#continuous-problem) is part of $j$ in Ohm's law (D6):

$$\langle v, B\cdot\nabla\Phi/|B_v|^2 - \eta\,(j + k\cdot\nabla p)\rangle = 0. \tag{B1}$$

`problem%bootstrap` holds $k$. For a tokamak or a quasi-symmetric field `bootstrap_ratio` and `bootstrap_vector` give
$k = c\,\nabla s/|\nabla s|^2$, $c = \langle j\cdot B\rangle/(\langle B^2\rangle\,dp/ds)$, from the
[formula](bootstrap-current.md) on the surfaces $s$ of the nested equilibrium. The derivatives of a state and of its growth rates include $k$ (`gradient%bootstrap`).

**Drive of a small island.** Island of full width $w$ at the resonance $r_s$, $x = r - r_s$, helical angle $\zeta$, helical flux
$\tfrac12\chi''x^2 + u_1\cos\zeta$, $k = \kappa\hat r$, $\chi_\parallel/\chi_\perp\to\infty$. With $\Omega = 8x^2/w^2 - \cos\zeta$, $X = \sqrt{\Omega + \cos\zeta}$ and
the mean $\langle\cdot\rangle$ over $\zeta$, the pressure is constant for $\Omega < 1$, and the conserved heat flux gives outside

$$\partial_x p = p_0'\,X/\langle X\rangle. \tag{B2}$$

$j$ is constant on a surface and equals the surface average of the bootstrap current, whose change is

$$\kappa p_0'\,g(\Omega),\qquad g = -1\ (\Omega < 1),\qquad g = \frac{1}{\langle X\rangle\langle1/X\rangle} - 1\ (\Omega > 1). \tag{B3}$$

Ampère's law integrated over the island, with $w^2 = 16|u_1/\chi''|$, adds to the stability index $\Delta'$ of the tearing mode

$$\Delta_b = -\frac{16 I}{\sqrt2}\,\frac{\kappa p_0'}{\chi'' w} = 6.340\,\frac{\kappa p_0'}{\chi'' w},\qquad
I = \int_{-1}^\infty g\,\langle\cos\zeta/X\rangle\,d\Omega = -0.5604. \tag{B4}$$

A stable tearing mode, $\Delta' < 0$, therefore keeps an island where $\Delta' + \Delta_b = 0$.

**Reference at finite width.** `benchmarks/reduced-mhd/helical_island.py` solves the model with harmonics $0..N$ of $\zeta$ in a
straight cylinder. Its coefficient in (B4) at $w = 0.037$ to $0.039$ approaches the limit $6.340$ as the critical width $w_c$ of
[Fitzpatrick 1995](https://doi.org/10.1063/1.871434), below which the pressure does not flatten, decreases ($N = 4$, at $w_c/w = 0.6$
within 0.3 % of $N = 7$):

| $w_c/w$ | 1.2 | 0.8 | 0.6 | 0.45 |
|---|---|---|---|---|
| coefficient | 2.415 | 4.223 | 5.518 | 6.185 |

**Test `reduced_mhd_bootstrap`.** (3, 1) island of width 0.11 in an error field, $q = 2.05(1 + (r/0.9)^2)$, $R_0/a = 40$,
$\chi_\parallel/\chi_\perp = 10^8$, $N = 1$. Flux $u_1$ of the island at the resonance against the reference:

| rings of degree 3 | without $k$ | with $k$ | change by $k$ |
|---|---|---|---|
| 6 | -3.4e-3 | -1.3e-2 | -12 % |
| 8 | -2.9e-4 | -2.4e-3 | -2.5 % |
| 10 | 3.8e-4 | -7.6e-5 | -0.5 % |

At $\chi_\parallel/\chi_\perp = 10^{10}$ (`test_reduced_mhd bootstrap RINGS 40 1e10`), where the bootstrap current changes the flux by 27 % instead of 9 %:

| rings of degree 3 | without $k$ | with $k$ | change by $k$ |
|---|---|---|---|
| 8 | 7.0e-3 | -8.8e-3 | -6.8 % |
| 10 | 3.8e-5 | -4.1e-3 | -1.9 % |
| 14 | 3.2e-4 | -1.5e-3 | -0.8 % |

Newton's method takes 2 to 5 steps at every ratio from $10^2$ to $10^{14}$, on 6 and on 10 rings, since each linear system is
factorised. The anisotropy therefore costs mesh and no iterations.

**Test `reduced_mhd_tearing_neoclassical`.** The drive acts already in the linear phase, where the pressure follows the
perturbed field lines outside a thin layer. Rates $10^3\gamma R_0/v_A$ of the 2/1 mode of `reduced_mhd_tearing_growth` with
$p = p_0(1 - r^2)$ and the bootstrap current $\pm0.2\,r^2$ over $B_0/R_0$, for a pressure without force, against
`benchmarks/reduced-mhd/cylinder_growth.py`, $R_0/a = 80$:

| bootstrap current | cylinder | P3, 14 rings | P3, 20 rings |
|---|---|---|---|
| none | 2.2762 | | |
| along the plasma current | 3.6367 | 3.6391 | 3.6347 |
| against it | 1.2164 | 1.2241 | 1.2158 |

## Verification

- Leaves against the closed forms (D4) to (D8): $2\times10^{-15}$. Leaf
  JVP against central differences: $3\times10^{-9}$.
- Assembled Jacobian against central differences of the residual:
  $4\times10^{-10}$ (P2) and $7\times10^{-10}$ (P3).
- Manufactured $u, j, p, \Phi$ (modes 0 and 1) in the island field on 8,
  16 and 32 rings: L2 order from 16 to 32 rings of $u, j, p, \Phi$ 2.97,
  2.87, 2.90, 3.64 for P2 (expected 3) and 3.77, 3.54, 3.57, 4.16 for P3
  (expected 4). The polar axis fan of the mesh limits P3 as in the NN2
  transport test.
- Low-$\beta$ limit (P2, 6 rings, $\chi_\parallel/\chi_\perp = 10^3$,
  $s_0 = 0.04, 0.02, 0.01$): $|p_r - p_f|/|p_f - p_b|$ falls with order 1.00,
  and the $\beta$-dependent part of $\Phi_r - \Phi_f$ with order 0.99. The
  $\beta$-independent part falls from 6.4 % on 6 rings to 1.8 % on 12. It
  is therefore a discretisation difference, consistent with $j$ being a
  P$_k$ field where NN2 evaluates the Ohmic current at the quadrature
  points.
- `fo lint` reports no issue in the new sources and the generated leaves.

## Open

- $\Delta c_{21}$ is measured, not bounded: the coefficients $a_1, a_2$ have
  no derivation beyond their order.
- An adjoint-weighted model-defect estimate
  $\eta_{0\to 1}\simeq-\lambda^\dagger R_\mathrm{NN2}(Lx_\mathrm{red})$
  ([DESIGN](../DESIGN.md)) needs a lift of $u$ into the NN2 $H(\mathrm{curl})$
  space and is not implemented. `rm_defect` sizes the dropped terms only.
- The wall data change linearly in time at most, and `rm_eigenvalue_gradient` takes no viscosity.
- Mapped domains, conductivity shapes, loop voltage and fitted sources are
  rejected.
