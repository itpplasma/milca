# Density limit from the profiles

Up to which density does a heated plasma stay hot against its own radiation?

## Model

The [steady profiles](profile-transport.md) of $T_e$ and $T_i$ at a density of given shape, $n_e=\lambda\,n_0(\rho)$, with a light impurity of uniform $f=n_z/n_e$ that radiates $n_e^2f\,L_z$. $L_z(T_e)$ holds in coronal
equilibrium, $L_z(T_e,n_e\tau)$ if an ion leaves after the time $\tau$ and a neutral atom takes its place. With $u=(\ln T_e,\ln T_i,\ln n_e)$ at all nodes and the inputs $p$ the balances are $F(u,\lambda,p)=0$. The hot state ends at a turning point, where a null vector $w$ exists,

$$w^TF_u=0,\qquad \frac{d\ln\lambda}{d\ln p}=-\frac{w^TF_{\ln p}}{w^TF_{\ln\lambda}}. \tag{D1}$$

(D1) gives the exponents of the limit in heating, impurity, edge temperature and all coefficients of the transport from one more solution of a linear system. Next to the limit the plasma moves along
$a\,\dot u$, $\dot u$ the direction of the branch with $\ddot\lambda=-\beta$ there. With the contents $W(u)$ of the [evolution in time](profile-evolution.md)

$$\frac{da}{dt}=G\Big(\delta+\frac\beta2a^2\Big),\quad G=-\frac{w^TF_{\ln\lambda}}{w^TW_u\dot u},\quad \delta=\ln\frac n{n_{\lim}}\qquad\Rightarrow\qquad
t_{\rm collapse}=\frac{\pi}{G\sqrt{\beta/2}}\,\delta^{-1/2}. \tag{D2}$$

| Left out | Consequence |
|---|---|
| edge outside of $\rho=1$ | edge temperature given. Its exponent in (D1) tells how much the limit depends on it |
| transport of the charge states | coronal equilibrium gives an upper limit. A finite $\tau$ lowers it, but is one given number for the whole plasma |
| variation of the radiation in the surface (MARFE, islands) | radiation that gathers at one place lowers the limit |
| atoms, recombination | states below about 10 eV have no meaning. They only show that the plasma is lost |
| growth of transport with density, current profile | limits by turbulence or by tearing modes are not in the model |

## Solver

Continuation by arc length in $(u,\ln\lambda)$ with the exact Jacobian and a bordered system, regular where $F_u$ is not (`src/mhd/profile_limit.f90`). The turning point is the root of $d\lambda/ds$.
$L_z$ has a peak for each shell of electrons, so there can be several turning points. From each the [evolution](profile-evolution.md) follows the plasma at a density 0.1 % higher:

- If its radiation exceeds the heating, the plasma is lost and this is the limit. The collapses of experiments are defined in the same way [2]. It needs no evolution if the radiation exceeds the heating already at
  the turning point.
- If it settles in a steady state with a colder edge that still radiates less than its heating, the search goes on from there, and the jump is printed.

**Cost.** 200 cells take 0.4 s on one thread, derivatives and a second search with 100 cells included.

## Checks

| Test `profile_limit_*` | Reference | Deviation |
|---|---|---|
| `cylinder`, no heating, $L\propto T^{-2}$ | $\nabla^2y=c\,y^{-2}$, $y=1$ at the edge: largest $c$ from one initial value problem, 0.78923. Published for a membrane between electrodes [1]: 0.789 | 1.4e-5 with 160 cells, second order |
| the same | exponents 1, -1, -1, 3 in $\chi$, $f$, $L$, $T_{\rm edge}$ | 2e-13 |
| `heated`, uniform heating, carbon | integration from the axis outwards, largest density over $T_e(0)$ of the hot plasma, where it jumps | 3e-6, 100 cells. 3e-7, 200 and 400 |
| the same | largest density over $T_e(0)$ of the plasma after the jump | 1.4e-5, 3.5e-6, 9e-7 with 100, 200, 400 cells |
| `layer`, $L\propto T^{-3}$, uniform heating | (D3), thin radiating layer | -0.5, -0.3, -0.16 % at $T_{\rm edge}/T(0)=0.040$, 0.025, 0.016 |
| the same, heating of width 0.3 | density from which no heat crosses the edge | 2.0, 1.3, 0.9 %. The limit lies 2.0 to 0.9 % above (D3) |
| `derivatives`, stellarator with all terms, $\tau=\infty$ and 5 ms | limits at inputs changed by 0.1 % | 4e-7, 2e-6 |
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
| edge at 5, 20, 100, 200 eV | 1.49, 1.53, 1.83, 1.69 | 0.62, 0.59, 0.44, 0.60 | -0.35, -0.38, -0.56, -0.37 | 0.01, 0.05, 0.19, 0.13 | -0.20, -0.14, 0.12, -0.14 |
| width of the heating 0.15, 0.6 | 1.73, 1.39 | 0.52, 0.64 | -0.46, -0.33 | 0.11, 0.03 | -0.02, -0.22 |
| carbon | 2.57 | 0.61 | -0.33 | 0.06 | -0.19 |

- The power balance with a global confinement time by ISS04 [2] has the exponents 0.6 and -0.4, and the Sudo law 0.5 in the heating. Here they follow from the profiles and are no fixed numbers.
- The limit hardly depends on the edge temperature below 50 eV, where the radiating layer lies inside of $\rho=1$. From about 100 eV on a part of the radiation would lie outside, and the limit needs the edge model.
- Halving or doubling the diffusivity of the electrons changes the limit by less than 5 %.
- At the limit the radiation is 0.61 to 1.09 of the heating. Above 1 the edge heats the plasma.

## Collapses of W7-X

Line-averaged density of 42 collapses in hydrogen with electron cyclotron heating, read from the vector graphics of Figs. 2 and 3 of [2], against the limit at 0.5 to 5 MW for the standard configuration
($a=0.51$ m, 2.41 T, edge 50 eV). Impurity fractions are those that [2] gives for its $Z_{\rm eff}$: 1.8 % O or 3.3 % C for $Z_{\rm eff}=2$, the bound with boron on the wall, 5.4 % O or 10 % C for
$Z_{\rm eff}=4$, a value within 1.5 to 5 without boron. Ranges: O and C, $n_e\propto1-0.8\rho^2$ and $1-0.8\rho^6$. [Script](../benchmarks/density-limit/README.md),
[results](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/density-limit).

| $n$, $10^{19}$ m$^{-3}$, $P$ in MW | measured | coronal | $\tau=10$ ms |
|---|---|---|---|
| boron on the wall | $4.4\,P^{0.52\pm0.05}$, scatter 16 % | 5.3 to 6.4 $P^{0.48\ldots0.62}$ | 2.6 to 3.6 $P^{0.73\ldots0.75}$ |
| no boron | $1.7\,P^{0.26\pm0.09}$, scatter 15 % | 3.1 to 4.2 $P^{0.54\ldots0.62}$ | 1.2 to 1.7 $P^{0.78\ldots0.83}$ |

- The coronal limit lies above the measured one in both campaigns, as an upper limit has to, and with 10 ms the limit lies below it with boron. No coefficient was adjusted.
- Undecided: the time $\tau$ and the impurity fraction were not measured, and each alone moves the limit by a factor of two. A comparison within a few per cent needs the charge states of the impurity and its content
  in the same discharge.
- The weak rise with power without boron is not reproduced at constant impurity content. [2] names a content that rises with power, as in W7-AS, and changing density profiles.

## References

1. J. A. Pelesko, D. H. Bernstein, Modeling MEMS and NEMS, Chapman and Hall (2002), pull-in of a circular membrane. The book was not read, the number is the commonly cited one.
2. G. Fuchert et al., Nucl. Fusion 60, 036020 (2020), (4) to (6), [doi:10.1088/1741-4326/ab6d40](https://doi.org/10.1088/1741-4326/ab6d40), [manuscript](https://www.osti.gov/pages/servlets/purl/1650348)
