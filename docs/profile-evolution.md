# Profiles of temperature and density in time

How do $T_e$, $T_i$ and $n_e$ of a tokamak or stellarator follow a change of heating, fuelling or edge?

## Equations

The terms of (P1) to (P17) of the [steady profiles](profile-transport.md) with the time derivatives back, on surfaces that do not move:

$$\frac32\frac{\partial}{\partial t}(n_aT_a)+\frac{1}{V'}\frac{\partial Q_a}{\partial\rho}=P_a,\qquad
\frac{\partial n_e}{\partial t}+\frac1{V'}\frac{\partial\Gamma}{\partial\rho}=S,\qquad a=e,i. \tag{T1}$$

| Left out | Consequence |
|---|---|
| motion of the surfaces, $\partial V'/\partial t$ | shape, toroidal flux and $q$ stay. No compression |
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

[1] TORAX v2.0.0, `critical_gradient.py`, [arXiv:2406.06718](https://arxiv.org/abs/2406.06718). The original, Guo and Romanelli, Phys. Fluids B 5, 520 (1993), was not read.
