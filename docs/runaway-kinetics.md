# Kinetic equation of runaway electrons

`milca_runaway_kinetics` gives the distribution of relativistic electrons on one flux surface of any nested equilibrium: the rate at which electrons
run away, the growth of an avalanche, and the electrons too fast to cool with the plasma in a thermal quench. The surface enters through averages, so that
tokamaks and stellarators share one code. The laws of the [current quench](disruption-runaways.md) can be tested against it.

## Equation

$p$ is the momentum over $m_ec$, $\xi$ the cosine of the angle to $\mathbf B$, $b = B/B_\mathrm{max}$, $\gamma = \sqrt{1 + p^2}$. Time is in units of
$\tau_c = m_ec/(eE_c)$ and the electric field $E = \langle\mathbf E\cdot\mathbf B\rangle/\langle B\rangle$ in units of the critical field $E_c$. Along a field line

$$\partial_t f + \xi v\,\partial_\ell f = -\nabla_p\cdot\left[(\mathbf F_E + \mathbf F_R - \nu_s\mathbf p)f - \nu_s\gamma\Theta\,\hat{\mathbf p}\,\partial_p f\right]
+ \frac{\nu_D}{2}\,\partial_\xi(1-\xi^2)\partial_\xi f + C_1[f]. \tag{1}$$

- $\nu_s$, $\nu_D$: friction and deflection by thermal electrons of temperature $\Theta = T/m_ec^2$ from the relativistic Beliaev-Budker operator, by ions and by
  partially screened nuclei as in the quench model.
- $C_1$: momentum that the thermal electrons return, first Legendre degree.
- $\mathbf F_R$: synchrotron radiation and bremsstrahlung.

The bounce frequency is far above $\nu_D$. Then $f = f(p, \lambda, \sigma)$ with $\lambda = (1 - \xi^2)/b$ and $\sigma = \mathrm{sgn}\,\xi$, equal for both signs of trapped
electrons. With $S(\lambda) = \langle\sqrt{1 - \lambda b}\rangle$ the average of (1) over the surface has

$$\left\langle\frac{b}{|\xi|}\right\rangle = -2\frac{dS}{d\lambda},\qquad
\left\langle\frac{b}{|\xi|}\right\rangle\partial_t f\Big|_D = 2\nu_D\,\partial_\lambda\left(\lambda S\,\partial_\lambda f\right),\qquad
\left\langle\frac{b}{|\xi|}\right\rangle\dot p\Big|_R \propto \lambda\,\frac{d}{d\lambda}\langle b^3\sqrt{1-\lambda b}\rangle, \tag{2}$$

and $C_1$ the factor $\langle b^2\rangle$. The field acts on passing electrons only.

## Rates

$A$ is the operator of (1) with a free outflow at the largest momentum, $M$ the mass matrix.

- *Dreicer mechanism:* the decay rate $\Gamma_1$ of the slowest mode, $-Af = \Gamma_1Mf$.
- *Sources:* the adjoint problem $-A^TP = \text{outflow}$ gives the probability $P(p, \lambda)$ to run away. A source $s$ yields $\int sP\,d^3p$. The avalanche uses the
  source of Rosenbluth and Putvinski [1], tritium decay and Compton scattering those of the quench model.
- *Cooling:* implicit time steps with given temperature, density and current. The field follows from the current. The electrons of the impurity are born cold. The start
  value of the quench is $ec\int fP\,d^3p$, or the current that Ohm's law does not explain, if this is larger.

## Solution

Galerkin elements of degree 4 in $p$ and $\xi_0 = \sigma\sqrt{1 - \lambda b_\mathrm{min}}$, refined at $\xi_0 = 1$ and at the trapping boundary. The constant is a test function: particles
are conserved to rounding. Block elimination from the largest momentum downwards keeps the relative accuracy of tails of 1e-20. $C_1$ has low rank and enters by the
formula of Woodbury. Time integration is L-stable of order 2. The collision integrals come from `milca_beliaev_budker`, which the continuum codes share.

One steady state takes 0.08 s, one time step 0.1 s, on 4 cores for 1e4 unknowns.

## Verification

| Test `runaway_kinetics_*` | Reference | Deviation |
|---|---|---|
| `frequencies` | integrals of the Beliaev-Budker kernel | 5e-14 |
| `conductivity`, 5 keV to 511 keV | Braams and Karney [2] | 1.5e-3, 4e-4 with half the element size |
| `trapped`, tokamak and three-dimensional wells | $\sigma/\sigma_\mathrm{Sp} = 1 - f_t$ for large charge | 2e-5 |
| `dreicer`, 100 eV to 10 keV, rates over 5 decades | CODE [3] | 1e-4 to 4e-3 |
| `avalanche`, $E = 300$, $Z = 10$ | $\sqrt{\pi/(3(Z+5))}\,(E-1)/\ln\Lambda$ [1] | 1.2 % |
| `threshold`, neon, 5.3 T | effective critical field [4] | growth falls by 100 from 1.1 to 0.9 $E_\mathrm{eff}$ |
| `radiation` | energy and momentum loss of a drifting distribution | 5e-4 |
| `cooling`, 5 keV to 50 eV with 1 ms, given field | DREAM [3], extrapolated in the time step | 0.3 % |
| `steps` | order in time, particles, Maxwellian | 2.0, 1e-13, 4e-4 |

## Results

- **Returned momentum.** CODE and DREAM let test particles collide with a Maxwellian at rest. With $C_1$ the Dreicer rate at $Z = 1$ is larger by 30 % at 0.015
  Dreicer fields and by 60 % at 0.04.
- **Avalanche of the quench model.** The law of [5] over the kinetic growth rate, 5 eV, 1e20 m^-3 of hydrogen, 5.3 T, largest momentum 20 $m_ec$:

| $E/E_\mathrm{eff}$ | 1.2 | 1.6 | 2 | 5 | 20 | 100 |
|---|---|---|---|---|---|---|
| no neon | 0.29 | 0.47 | 0.56 | 0.73 | 0.82 | 0.83 |
| 3e19 m^-3 of neon | 0.36 | 0.61 | 0.71 | 0.93 | 1.03 | 1.00 |
| 1e20 m^-3 of neon | 0.41 | 0.67 | 0.78 | 0.99 | 1.09 | 1.07 |

  The shape is the same in all mixtures. The [current quench](disruption-runaways.md) multiplies the law by
  $1 + 0.42\,x/(x^2 + 0.07^2)$, $x = E/E_\mathrm{eff} - 1 > 0$, and is then within 0.79 to 1.38 of the kinetic rate above 1.2 $E_\mathrm{eff}$ for neon and argon
  (argon was not used in the fit and gives the 1.38, at 3 argon ions per deuteron). Below 1.1 $E_\mathrm{eff}$ the kinetic rate depends on the largest momentum.
- **Dreicer rate with bound electrons.** Kinetic rate over that of complete screening, 5 eV, 3e19 m^-3 of hydrogen, 2.5 T:

| $E/E_D$ | 0.02 | 0.03 | 0.04 |
|---|---|---|---|
| 1e18 m^-3 of argon | 0.036 | 0.15 | 0.32 |
| 1e19 m^-3 | 8e-4 | 0.015 | 0.059 |
| 1e20 m^-3 | 3e-6 | 8e-4 | 0.0075 |

  The current quench interpolates this ratio in field, temperature and mixture, within 4 % at 0.033 $E_D$ and a factor of 1.2 at 0.02 $E_D$ for neon, 1.4 for argon.
- **Onset in the flat top.** A share of 1e-9 of the electrons runs away within 1 s at 10, 7.5 and 5.4 $E_c$ for 0.7, 1 and 1.5 keV ($Z$ = 2, 3e18 to 1e19 m^-3). A ten times
  larger share needs 0.5 $E_c$ more. TEXTOR, FTU and DIII-D saw the onset at 7 to 12 $E_c$ ([data](../benchmarks/disruption-runaways/thresholds.csv)). The Dreicer mechanism explains
  the distance to $E_c$ at temperatures near 1 keV without waves. The temperatures of these discharges are not in the source, which leaves the comparison open by a factor of 2.
- **Trapped electrons.** At $B_\mathrm{max}/B_\mathrm{min} = 1.9$ they lower the avalanche at $E = 10$, $Z = 1$ by a factor of 2.4.
- **Conductivity.** At $Z = 1$, without collisions of trapped electrons, over the value without trapped electrons:

| Trapped fraction | 0.25 | 0.46 | 0.75 |
|---|---|---|---|
| this equation | 0.6919 | 0.4748 | 0.2061 |
| full operator of the drift kinetics (`dk_collop`), returned momentum of degree 1 | 0.6921 | 0.4750 | 0.2062 |
| the same, all degrees | 0.6969 | 0.4832 | 0.2119 |
| fit of Redl et al. used in MILCA | 0.7228 | 0.5265 | 0.2536 |

  The two equations agree within 6e-4. The degrees 3, 5, ... of the returned momentum, which this model leaves out, add 0.7 to 2.8 %. The fit is 4, 9 and 20 % too high
  in this limit (test `model_pairs_resistance`). At $\nu_{*e} \ge 0.07$ and $\epsilon = 0.15$ it is within 3 % of the drift kinetics.

## Range of validity

- Fields below 0.06 Dreicer fields. Above, the bulk accelerates, and the steady state does not exist (`status` 2).
- The largest momentum has to stay below that at which radiation balances the field, 20 $m_ec$ for the table above.
- The avalanche source assumes primary electrons of infinite energy.
- Trapped electrons of different wells at the same $\lambda$ have the same $f$.
- Strong fields move electrons out of a well within one bounce time. This raises the avalanche again [6] and is missing.

## References

1. Rosenbluth and Putvinski, Nucl. Fusion 37, 1355 (1997), source and rate as given in Embreus et al., J. Plasma Phys. 84, 905840102 (2018), [doi](https://doi.org/10.1017/S002237781700099X)
2. Braams and Karney, Phys. Fluids B 1, 1355 (1989), table as given in the source of [3]
3. Hoppe et al., Comput. Phys. Commun. 268, 108098 (2021), [doi](https://doi.org/10.1016/j.cpc.2021.108098), [code](https://github.com/chalmersplasmatheory/DREAM) (MIT, commit 536ad443) with rates of CODE in `tests/physics/code_runaway`
4. Hesslow et al., Plasma Phys. Control. Fusion 60, 074010 (2018), [doi](https://doi.org/10.1088/1361-6587/aac33e)
5. Hesslow et al., Nucl. Fusion 59, 084004 (2019), [doi](https://doi.org/10.1088/1741-4326/ab26c2)
6. McDevitt and Arnaud, [arXiv:2610.33917](https://arxiv.org/abs/2610.33917)
