# Steady plasma

Which temperatures, density, current and nested equilibrium belong together in a tokamak or stellarator with given
heating?

Use: [nested equilibrium](../doc/user/nested-equilibrium.md#steady-plasma). Code: `src/import/steady_plasma.f90`,
`app/nested_equilibrium.f90`.

## Model

$s$: normalised toroidal flux, $\rho=\sqrt s$, $\iota$: rotational transform, $I(s)$: enclosed toroidal current, $\langle\cdot\rangle$:
flux-surface average, $2\pi\psi$: toroidal flux, $2\pi I_\theta/\mu_0=I$, $G$: average of the toroidal covariant component of $B$.

| Unknown | Equation |
|---|---|
| surfaces, $\iota$ | $J\times B=\nabla p$ with $p$ and $I$ given ([map](spline-fourier-map.md)) |
| $T_e,T_i,n_e$ | [steady transport](profile-transport.md) (P1) on these surfaces |
| $p$ | $n_eT_e+\sum_jn_jT_i$ |
| $I$ | $dI/ds+\mu_0p'I/\langle B^2\rangle=2\pi\psi'\langle j\cdot B\rangle/\langle B^2\rangle$ |

The parallel current is the sum of the [bootstrap current](bootstrap-current.md), a prescribed driven current and the ohmic one,

$$
\langle j\cdot B\rangle_\Omega=\sigma\,\frac{V_L}{2\pi}\langle B\cdot\nabla\varphi\rangle
=\sigma\,\frac{V_L}{2\pi}\,\frac{\langle B^2\rangle}{G+\iota I_\theta}. \tag{1}
$$

In steady state $\partial_tB=0$, so the loop voltage $V_L$ is the same on every surface. The total current sets it. $\sigma$ is
the conductivity of Spitzer times the factor (17), (18) of Redl et al. for trapped electrons
([reference](bootstrap-current.md#references)). Between two surfaces the electric field heats the electrons with

$$
\delta P_\Omega=V_L\,\delta I. \tag{2}
$$

The bootstrap and driven currents dissipate nothing, so $\eta j^2$ with the total $j$ would be too large, by 60 % in the example.

**Sawteeth.** Below $q=1$ they flatten the current of a tokamak repeatedly. Their average is taken as
$I\le I(\iota=\iota_{\max})$ with $\iota_{\max}=$ `sawtooth_iota`. Outside this region $I$ is unchanged, because reconnection conserves
the current within the surface where $q=1$. The limit leaves out the mixing of heat and the region beyond that surface.

Dropped: fast-ion pressure, rotation, current driven by $\nabla\psi$ in islands, diffusion of the current in time
([current diffusion](current-diffusion.md)).

## Iteration

Transport and current on the last surfaces give $p$ and $I$ of the next equilibrium, which starts from the last map. It ends when
$I$ and $p$ change by less than `current_tolerance` of their maxima.

| Case | Equilibria | Time, 8 threads |
|---|---|---|
| ITER, 15 MA, below | 8 | 5 s |
| the same without the limit of sawteeth, $q(0)=0.29$ | 28 | 9 s |
| quasi-axisymmetric stellarator, 50 MW, $\beta=0.6$ % | 3 | 48 s |

## Tests

| Test | Reference | Deviation |
|---|---|---|
| `bootstrap_current_conductivity` | independent implementation in TORAX | below 1e-13 |
| `steady_plasma_voltage`, uniform $T$ | [conductivity on concentric circles](../benchmarks/steady-plasma/ohmic.py), $R/a=10$, 20, 40 | 1.07 %, 0.33 %, 0.08 %, falls as $(a/R)^2$ |
| the same at high collisionality, $R/a=100$ | voltage of Spitzer in a cylinder with (18) | 3e-6 |
| `steady_plasma_balance` | heating $=P_{\rm ext}+P_{\rm fus}/5+V_LI$ | below 2 % of $V_LI$ |

## Example

[ITER](../examples/steady-plasma/iter.nml) at 15 MA and 50 MW without X-point, with assumed 4.5 keV at $\rho=0.94$ and without helium ash and
line radiation:

| Quantity | Value |
|---|---|
| bootstrap current | 4.15 MA |
| loop voltage | 42.6 mV |
| $T_e(0)$, $T_i(0)$ | 31.7, 30.7 keV |
| fusion power | 1.02 GW |
| energy confinement time | 1.79 s |

The numerical error is below 1e-3. The errors of the transport coefficients and of the assumed edge temperature dominate and are those of
[`profile_transport`](profile-transport.md) on the same equilibrium.
