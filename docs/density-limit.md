# Density limit from the profiles

Up to which density does a heated plasma stay hot against its own radiation?

## Model

The [steady profiles](profile-transport.md) of $T_e$ and $T_i$ at a density of given shape, $n_e=\lambda\,n_0(\rho)$, with a light impurity of uniform $f=n_z/n_e$ that radiates $n_e^2f\,L_z(T_e)$ in coronal
equilibrium. With $u=(\ln T_e,\ln T_i,\ln n_e)$ at all nodes and the inputs $p$ the balances are $F(u,\lambda,p)=0$. The hot state ends at a turning point, where a null vector $w$ exists,

$$w^TF_u=0,\qquad \frac{d\ln\lambda}{d\ln p}=-\frac{w^TF_{\ln p}}{w^TF_{\ln\lambda}}. \tag{D1}$$

(D1) gives the exponents of the limit in heating, impurity, edge temperature and all coefficients of the transport from one more solution of a linear system. Next to the limit the plasma moves along
$a\,\dot u$, $\dot u$ the direction of the branch with $\ddot\lambda=-\beta$ there. With the contents $W(u)$ of the [evolution in time](profile-evolution.md)

$$\frac{da}{dt}=G\Big(\delta+\frac\beta2a^2\Big),\quad G=-\frac{w^TF_{\ln\lambda}}{w^TW_u\dot u},\quad \delta=\ln\frac n{n_{\lim}}\qquad\Rightarrow\qquad
t_{\rm collapse}=\frac{\pi}{G\sqrt{\beta/2}}\,\delta^{-1/2}. \tag{D2}$$

| Left out | Consequence |
|---|---|
| edge outside of $\rho=1$ | edge temperature given. Its exponent in (D1) tells how much the limit depends on it |
| transport of the charge states | light atoms that come from the wall radiate more than in coronal equilibrium, so the limit is an upper one |
| variation of the radiation in the surface (MARFE, islands) | radiation that gathers at one place lowers the limit |
| atoms, recombination | states below about 10 eV have no meaning. They only show that the plasma is lost |
| growth of transport with density, current profile | limits by turbulence or by tearing modes are not in the model |

## Solver

Continuation by arc length in $(u,\ln\lambda)$ with the exact Jacobian and a bordered system, regular where $F_u$ is not (`src/mhd/profile_limit.f90`). The turning point is the root of $d\lambda/ds$.
$L_z$ has a peak for each shell of electrons, so there can be several turning points. From each the steady solver looks for the state 1 % above it:

- If the axis keeps a fifth of $T_e(0)-T_{\rm edge}$, the plasma jumps to a colder edge and stays hot. The search goes on, and the jump is printed.
- Otherwise this is the limit.

The fifth is a convention. It decides one case of the table below: at a heating of width 0.6 $T_e(0)$ falls from 613 to 183 eV at $1.39\cdot10^{20}$ m$^{-3}$, and that state holds up to $2.20\cdot10^{20}$.

**Cost.** 200 cells take 0.6 s on one thread, derivatives and a second search with 100 cells included.

## Checks

| Test `profile_limit_*` | Reference | Deviation |
|---|---|---|
| `cylinder`, no heating, $L\propto T^{-2}$ | $\nabla^2y=c\,y^{-2}$, $y=1$ at the edge: largest $c$ from one initial value problem, 0.78923. Published for a membrane between electrodes [1]: 0.789 | 1.4e-5 with 160 cells, second order |
| the same | exponents 1, -1, -1, 3 in $\chi$, $f$, $L$, $T_{\rm edge}$ | 2e-13 |
| `heated`, uniform heating, carbon | integration from the axis outwards, largest density over $T_e(0)$ | 3e-6, 100 cells. 3e-7, 200 and 400 |
| `layer`, $L\propto T^{-3}$, uniform heating | (D3), thin radiating layer | -0.5, -0.3, -0.16 % at $T_{\rm edge}/T(0)=0.040$, 0.025, 0.016 |
| the same, heating of width 0.3 | density from which no heat crosses the edge | 2.0, 1.3, 0.9 %. The limit lies 2.0 to 0.9 % above (D3) |
| `derivatives`, stellarator with all terms | limits at inputs changed by 0.1 % | 4e-7 |
| `passage` | `profile_evolution` above the limit, (D2) | time 2.5 % short between $\delta=10^{-3}$ and $2.5\cdot10^{-4}$, 1.2 % between $2.5\cdot10^{-4}$ and $6\cdot10^{-5}$, falls as $\sqrt\delta$ |
| the same | 0.4 % below the limit: steady state. 1 % above: cold after 5 s | 4e-15 |

In a layer that is thin against the radius the heat flux $q$ from inside is radiated if

$$q^2=2\,e\chi\,n^3f\int_{T_{\rm edge}}^\infty L_z\,dT\qquad\Rightarrow\qquad n\propto\Big(\frac{q^2}{\chi f}\Big)^{1/3}. \tag{D3}$$

The evolution shares the fluxes and sources with the steady solver, the other references share nothing with it but the constants.

## A plasma of the size of W7-X

$R=5.5$ m, $a=0.5$ m, 2.5 T, hydrogen, $n_e\propto1-0.8\rho^2$, transport of electron-heated W7-X plasmas ([deck](../examples/density-limit/w7x-size.nml),
[script and table](../benchmarks/density-limit/README.md)). One input changed at a time, average of $n_e$ over $\rho$, numerical error below 2e-4:

| Case | Limit, $10^{20}$ m$^{-3}$ | Exponent of heating | of $f$ | of $T_{\rm edge}$ | of $\chi$ |
|---|---|---|---|---|---|
| 5 MW, 1 % oxygen, 50 eV | 1.66 | 0.53 | -0.45 | 0.09 | -0.04 |
| 1, 2, 10 MW | 0.78, 1.05, 2.42 | 0.41, 0.47, 0.55 | -0.58, -0.53, -0.42 | 0.31, 0.19, 0.06 | 0.17, 0.07, -0.08 |
| 0.25, 4 % | 3.36, 0.95 | 0.42, 0.62 | -0.56, -0.35 | 0.28, 0.02 | 0.15, -0.18 |
| edge at 5, 20, 100, 200 eV | 1.49, 1.53, 1.83, 2.26 | 0.62, 0.59, 0.44, 0.33 | -0.35, -0.38, -0.56, -0.68 | 0.01, 0.05, 0.19, 0.28 | -0.20, -0.14, 0.12, 0.32 |
| width of the heating 0.15, 0.6 | 1.73, 2.20 | 0.52, 0.50 | -0.46, -0.49 | 0.11, 0.16 | -0.02, 0.00 |
| carbon | 2.65 | 0.52 | -0.45 | 0.09 | -0.03 |

- The power balance with a global confinement time by ISS04 [2] has the exponents 0.6 and -0.4, and the Sudo law 0.5 in the heating. Here they follow from the profiles and are no fixed numbers.
- The limit hardly depends on the edge temperature below 50 eV, where the radiating layer lies inside of $\rho=1$. From about 100 eV on a part of the radiation would lie outside, and the limit needs the edge model.
- Halving or doubling the diffusivity of the electrons changes the limit by less than 4 %.
- At the limit the radiation is 0.74 to 1.02 of the heating in the cases up to 50 eV, and up to 1.36 at 200 eV, where the edge heats the plasma.

Comparison with measured limits: open.

## References

1. J. A. Pelesko, D. H. Bernstein, Modeling MEMS and NEMS, Chapman and Hall (2002), pull-in of a circular membrane. The book was not read, the number is the commonly cited one.
2. G. Fuchert et al., Nucl. Fusion 60, 036020 (2020), (4) to (6), [doi:10.1088/1741-4326/ab6d40](https://doi.org/10.1088/1741-4326/ab6d40), [manuscript](https://www.osti.gov/pages/servlets/purl/1650348)
