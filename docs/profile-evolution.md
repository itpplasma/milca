# Profiles of temperature and density in time

How do $T_e$, $T_i$ and $n_e$ of a tokamak or stellarator follow a change of heating, fuelling or edge?

## Equations

The terms of (P1) to (P17) of the [steady profiles](profile-transport.md) with the time derivatives back, on surfaces that do not move:

$$\frac32\frac{\partial}{\partial t}(n_aT_a)+\frac{1}{V'}\frac{\partial Q_a}{\partial\rho}=P_a,\qquad
\frac{\partial n_e}{\partial t}+\frac1{V'}\frac{\partial\Gamma}{\partial\rho}=S,\qquad a=e,i. \tag{T1}$$

| Left out | Consequence |
|---|---|
| motion of the surfaces, $\partial V'/\partial t$ | shape and toroidal flux stay, without `&current` also $q$. No compression |
| slowing-down time of fast ions | beams and fusion products heat at once, wrong within about 0.1 to 1 s after a step of their source |
| density of each ion species | composition uniform and constant |
| with a given density: flow that changes it | particles appear where the density rises, at the local temperature that the heat balance gives them |
| `mode_radii`, `kinetic_radii`, `tungsten` | refused, for steady profiles only |

## Solver

Each cell $k$ stores $W_k=\big(\tfrac32n_eT_e,\tfrac32n_iT_i,n_e\big)_kV_k$. With $R(u,t)$ the outflow less the sources of the steady solver, $u=(\ln T_e,\ln T_i,\ln n_e)$ and
$\gamma=1-1/\sqrt2$, a step $\Delta t$ from $W^0$ is the L-stable method of order 2

$$W^1=W^0-\gamma\Delta t\,R(u^1,t+\gamma\Delta t),\qquad
W^2=W^0-\Delta t\big[(1-\gamma)R(u^1,t+\gamma\Delta t)+\gamma R(u^2,t+\Delta t)\big]. \tag{T2}$$

- What leaves a cell enters the next, so (T2) keeps energy and particles to rounding at any step.
- $R=0$ is the steady solver, so $\Delta t\to\infty$ gives its state.
- Newton's method with the exact Jacobian solves each stage. A given density replaces the third row by $n_e=n_e(t)$.
- Heating, particles, density and edge temperatures are linear in time within a step.

**Derivatives.** `profile_step` carries $du/d\ln p$ for the 24 inputs $p$ of the steady solver through both stages. `profile_step_adjoint` is the transpose of a
step: from $\partial J/\partial u$ at the end to $\partial J/\partial u$ at the start, to the inputs, and to heating and particles of each node at both ends of the step.
A shape of the heating in time and radius so has its gradient at the cost of about one more run.

**Cost.** 100 cells and 120 steps take below 1 s on one thread, derivatives in all inputs included.

## Limits

| Test `profile_evolution_*` | Reference | Relative deviation | Ratio when steps and cells double |
|---|---|---|---|
| `decay` | $T-T_{\rm edge}\propto J_0(j_{01}\rho)\,e^{-t/\tau}$, $\tau^{-1}=\tfrac23\chi\langle\lvert\nabla\rho\rvert^2\rangle j_{01}^2$ | 1.6e-5, 160 cells, 80 steps | 4.00 |
| the same, density | $\tau^{-1}=D\langle\lvert\nabla\rho\rvert^2\rangle j_{01}^2$ | 1.6e-5 | 4.00 |
| `pulse` | heating $\propto1+0.3\sin\omega t$: $\tilde T\propto1-I_0(k\rho)/I_0(k)$, $k^2=\tfrac32i\omega/(\chi\langle\lvert\nabla\rho\rvert^2\rangle)$, amplitude and phase at $\rho=0$, 1/2 | 1.6e-4, 160 cells, 160 steps per period | 4.01 |
| `manufactured` | chosen $T_e,T_i,n_e(\rho,t)$ with convected heat and moving edge | 1.1e-4, 160 cells, 80 steps | 4.00, density 3.85 |
| `balance` | gain of the plasma against sources less flux at the edge, all terms, burning | 3e-13 | |
| `steady` | state and derivatives of `profile_solve` after a change of all sources | 2e-15, 1e-11 | |
| `derivatives` | central differences, adjoint against tangent, with and without beams and all isotopes | 6e-7, 3e-12 | |

## With the current

With `&current` the [diffusion of the current](current-diffusion.md) runs on the same surfaces. Each passes to the other:

| From the profiles | From the current |
|---|---|
| resistivity with trapped electrons, [bootstrap current](bootstrap-current.md) $\langle J_b\cdot B\rangle$ of Redl et al. | $q$ and its shear in the transport laws |
| | heat of the electrons $V\,\partial I/\partial\rho$ per $d\rho$, $V$ the local loop voltage (T3) |

(T3) is the work of the electric field on the whole current. With it the energy of the poloidal field $W_p$ and that of the plasma close:

$$\frac{dW_p}{dt}=V(1)\,I_p-\int_0^1V\frac{\partial I}{\partial\rho}d\rho. \tag{T4}$$

A step solves the current from its start with coefficients that are linear in time up to those of the profiles at the end, then the profiles with the mean $q$ and with the heat
at both ends. A second pass takes the profiles of the first for the end. This is of order 2. The current has as many cells as the profiles, equal in $\rho$. The derivatives of the profiles
hold at a given current, the adjoint does not pass through it.

| Test `plasma_evolution_*` | Reference | Deviation |
|---|---|---|
| `energy`, rise of heating and current in a torus | (T4), 50, 100, 200 cells with 40, 80, 160 steps | 3.8e-3, 1.3e-3, 4.4e-4 |
| the same, steps doubled twice | ratio of the changes of $T_e(0)$, $\iota$, $V(1)$, 4 in second order | 4.2, 4.4, 2.6 |
| `steady`, 0.9 MA, long after a start at other temperatures | [steady plasma](steady-plasma.md) of `nested_equilibrium`: one loop voltage, iteration instead of time | $T_e(0)$ 0.19 %, 0.03 % with 400 cells. Loop voltage 0.03 %, stored energy 0.02 % |

The loop voltage at the edge follows from the slope of the current next to it, which adapts faster than a step, and converges with order 1.4.

## Comparison with TORAX

[TORAX](https://github.com/google-deepmind/torax) solves (T1) on its own grid with the backward Euler method. Circular tokamak, $R=6.2$ m, $a=2$ m, 5.3 T, D-T, ion law of
[1] with $\chi_s=2$, $\chi_e=\chi_i/2$, $D=\chi_e/5$. Both start from $T=0.3+2.7(1-\rho^2)$ keV, $n_e=(1-0.2\rho^2)\,10^{20}$ m$^{-3}$ with 30 MW, in the second case with $2\cdot10^{21}$ particles per
second ([script, decks, table](../benchmarks/profile-transport/README.md), test `profile_evolution_torax`). Largest difference of $T_e$, $T_i$, $n_e$ at 0.25, 0.5, 1, 2, 4 s in %:

| Case | $\rho=0$ | $\rho=0.2$ to 0.8 | Change of MILCA, TORAX from 100 to 200 cells, half the step, $\rho=0$ | the same, $\rho=0.2$ to 0.8 |
|---|---|---|---|---|
| given density | 0.31 | 0.11 | 0.03, 0.31 | 0.06, 0.09 |
| calculated density | 0.29 | 0.11 | 0.02, 0.30 | 0.06, 0.09 |

- Same: surface averages, $q$, heating and births of TORAX, mass 2.51505 u. Shared: the ion law. Independent: equations, grid, time steps, exchange between electrons and ions.
- The difference on the axis is the value of TORAX there, which changes by as much with its cells and falls with them in first order.
- This model of TORAX leaves the convected heat $\tfrac52T\Gamma$ out, so `model%convection = 0` here. With it $T_e$ is up to 2.7 % lower and $n_e$ up to 0.9 % higher after 4 s. Its form is checked by `manufactured`.
- Not compared: fusion, radiation, moving edge values.

### Current against TORAX

Tokamak with $R=3$ m, $a=1$ m, elongation 1.6, 2.5 T, deuterium, 5 MW. The current rises from 1.1 to 2.2 MA in 2 s and then stays
([script, deck, table](../benchmarks/profile-transport/README.md), test `plasma_evolution_torax`). Largest difference at 1, 2 and 4 s in %, 200 cells in both:

| Case | $T_e$, $T_i$, $\rho=0.2$ to 0.8 | the same, $\rho=0$ | loop voltage | ohmic heat | $l_i$ | bootstrap current |
|---|---|---|---|---|---|---|
| no bootstrap current | 0.10 | 0.39 | 0.46 | 0.63 | 0.39 | |
| with it | 0.76 | 0.67 | 0.92 | 26 | 0.54 | 0.30 |
| with it, TORAX changed in the two points below | 0.11 | 0.41 | 0.25 | 0.23 | 0.18 | 0.01 |
| change from 100 to 200 cells, MILCA, TORAX | 0.12, 0.01 | 0.18, 0.25 | 0.09, 0.04 | 0.07, 0.05 | 0.07, 0.02 | 0.13, 0.01 |

- Changed in TORAX for the last case: its ohmic heat $\sigma\langle E\cdot B\rangle^2/\langle B^2\rangle$ leaves out the work on the bootstrap current, which makes the heat of MILCA 15 to 26 % higher
  here, so that (T4) does not close. (T3) replaces it. The trapped fraction is the integral over the surfaces instead of a formula, 0.3 % apart at $\rho=0.5$.
- Same: surface averages, conductivity and bootstrap formulas, ion law with the major radius of each surface in its diffusivity. Independent: equations of both, their coupling, grids, steps.
- The bootstrap current reverses the shear next to the axis. TORAX raises the ion threshold with the absolute value of the shear, MILCA by default only with positive shear.
  `model%limit_reversed = 1` takes the absolute value and is set here. Without it $T_e$ at $\rho=0.2$ is 0.9 % lower after 4 s.
- On the axis TORAX still changes by 0.25 % from 100 to 200 cells and MILCA by 0.18 %.

[1] TORAX v2.0.0, `critical_gradient.py`, [arXiv:2406.06718](https://arxiv.org/abs/2406.06718). The original, Guo and Romanelli, Phys. Fluids B 5, 520 (1993), was not read.
