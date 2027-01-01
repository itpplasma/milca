# Operating map of a burning plasma

Which density and heating give the largest fusion gain inside of all limits, and how probable is a given gain?

## Equations

$n$ line average of the electron density, $V$ volume, $\langle\cdot\rangle$ volume average, $h,c$ helium and impurity ions per electron, $Z$ charge of the
impurity, $f=1-2h-Zc$ fuel ions per electron, $\tau$ energy confinement time, $\rho_*$ residence time of helium over $\tau$, $p$ central over mean value,
$b$ edge over mean value, $x$ the normalised minor radius.

$$W=\tfrac32\langle n_eT_e+n_iT_i\rangle V,\qquad P=\frac W\tau,\qquad P_{\rm fus}=\tfrac14f^2\langle n_e^2\sigma v\rangle\,17.59\,{\rm MeV}\,V, \tag{O1}$$

$$P_{\rm ext}=P+P_{\rm br}+P_{\rm syn}+\lambda P_{\rm line}-0.2\,f_\alpha P_{\rm fus}-P_\Omega,\qquad
\tfrac14f^2\langle n_e^2\sigma v\rangle=\frac{h\langle n_e\rangle}{\rho_*\tau}. \tag{O2}$$

$$\frac{T}{\langle T\rangle}=b+(p-b)(1-x^2)^{\alpha},\qquad \alpha+1=\frac{p-b}{1-b}. \tag{O3}$$

$f_\alpha$ is the share of the alpha power that stays, $\lambda$ the share of the line radiation subtracted before the heat counts in the confinement law. The
density has the form (O3) too. $P_{\rm ext}<0$ means more alpha heating than losses.

(O1) and (O2) hold for equal parts of D and T. With given amounts of H, D, T and He-3 the four reactions, the charge balance and the ash follow [(F1) and (F2)](fuel-mixture.md).

With `absorbed_beam_power` and `beam_energy` the reactions of the [beam ions](beam-fusion.md) with the plasma add to them. With $R_k=f^2n_e^2p_k\langle\sigma v\rangle_k+fL_k+C_k$

$$P_{\rm fus}=\sum_kE_k\langle R_k\rangle V,\qquad P_{\rm ext}\ge P_b,\qquad
\langle L_k\rangle=\frac{P_b}{VE_b}\frac{\ell_k(\ln n)}{\ln\Lambda_e},\qquad \langle C_k\rangle=\Big(\frac{P_b}{VE_b}\Big)^2\frac{c_k(\ln n)}{(n\ln\Lambda_e)^2}. \tag{O6}$$

$\ell_k$ and $c_k$ are volume averages over the shapes (O3) and Gaussian births. They change little with $n$, and are calculated at both ends of the density range and taken as linear in between.
States with $P_{\rm ext}<P_b$ or with more fast ions of an isotope than there are ions of it are not allowed.

| Route | $\tau$ | Shapes |
|---|---|---|
| confinement law | $\tau_1P^{-a}$ of the [tables](../doc/user/quantities/transport.md) | (O3) with given $p$ |
| calculated profiles | heat through the edge of the [transport solver](profile-transport.md), over which $W$ is divided | temperature calculated, density (O3) |

Every other law is a power law of the tables. With $y$ the logarithms of all quantities and $\delta$ the errors and changes of inputs and laws

$$y=y_0+(1-A)^{-1}\delta,\qquad A_{ij}=\frac{\partial\ln f_i}{\partial y_j}, \tag{O4}$$

so any limit may depend on any quantity, also on $P$, $W$, $\beta$ and the power through the separatrix $P-(1-\lambda)P_{\rm line}$.

A law that is no power law, such as core plus pedestal (`examples/operating-map/iter-two-term.nml`), enters with its tangent at the state. (O1) then gives a new state, and both
steps repeat until it stays. Only row $i$ of $A$ changes, by $\Delta$, so with $G=(1-A)^{-1}$

$$G'=G+\frac{Ge_i\,\Delta G}{1-\Delta Ge_i}. \tag{O4a}$$

At the solution the derivatives of the tangent system are those of the law. Refused are such laws behind the installed power and behind the density limit, which the start
power follows with one exponent.

**Best point.** Least $P_{\rm ext}/P_{\rm fus}$ with $g_k(n,T,\delta)\le0$ for all limits. With the multipliers $\mu_k$ of the active limits

$$\frac{d}{d\delta}\frac{P_{\rm ext}}{P_{\rm fus}}=\frac{\partial}{\partial\delta}\frac{P_{\rm ext}}{P_{\rm fus}}+\sum_k\mu_k\frac{\partial g_k}{\partial\delta}. \tag{O5}$$

**Stability.** The larger eigenvalue of the linearised energy and helium content at fixed $n$ and heating. Positive means that the heating or fuelling needs feedback.
With calculated profiles the helium is held.

**Start.** Of all paths from a cold plasma to the best point through steady states, the largest $P_{\rm ext}$ on the path is minimised. The maximum lies at the pass
$\partial P_{\rm ext}/\partial n=\partial P_{\rm ext}/\partial T=0$. In a tokamak and in a stellarator this is the same calculation.

**Probability.** Samples of $\delta$ with the errors of all inputs and laws, common causes and given correlations. Each sample has its own best point.

## Program

```
operating_map CASE.nml [KNOWLEDGE_DIRECTORY [MAP.csv]]
```

The output lists the laws used outside of their tested ranges, at the design and at the best point. Errors that the case does not state
[grow with the distance](confinement-laws.md#outside-of-the-data) at the design, or at the best point if the design has no steady state.

[Examples](../examples/operating-map). `case`, `given_value`, `choose`, `correlated` are those of [`plasma_chain`](../doc/user/quantities/index.md#use).
`limit_of` names a quantity and its bound. `candidate_measurement` lists measurements to [rank](next-measurement.md). `map` holds ranges, $\lambda$, $b$, the factors on size and field at fixed shape and safety factor, and the
input of the transport solver. A state takes 2 µs, 2000 best points 0.3 s, 2000 calculated profiles 2 s on 16 cores.
`beam_shares` of `map` holds the parts of the beam power at $E_b$, $E_b/2$, $E_b/3$ for H, D and T, `beam_width` the width of the births over the minor radius. Six parts cost 0.5 s of one core for a best point.

The route with a confinement law also runs [in the browser](../doc/apps/index.md) from the same source. Its numbers are compared with the
native program within the rounding of both ([check](../web/operating-map/check.mjs)).

| Limit | Tokamak | Stellarator |
|---|---|---|
| density | Greenwald, H-mode limit of ASDEX Upgrade, Giacomin | Sudo, radiative collapse with ISS04 |
| pressure | Troyon with internal inductance | 5 %, reached in LHD |
| H-mode | Martin with $1/M$ | not needed |
| wall, target | neutron load, heat flux on the wetted ring | neutron load, wetted area of W7-X |

## Ranges of the inputs

An earlier estimate for ITER at 50 MW gave 437 MW with all inputs in the middle and a median of the samples of 272 MW. The gap is curvature: the burn amplifies losses more than
gains, and the shift grows as the square of the errors. Changing one input at a time in that estimate:

| Change | Median [MW] |
|---|---|
| none | 272 |
| helium residence 3 to 10 instead of 4 to 15 confinement times | 366 |
| no error of the confinement time | 352 |
| no separate errors of fusion rate, burn temperature and profile factor | 328 |

| Input | Earlier | Here | Evidence |
|---|---|---|---|
| $\rho_*$ | 4 to 15 | 3 to 10 | with pumping: 2.8 and 3.9 in JT-60U [2], 6 to 8 in JT-60U and 8 to 10 in DIII-D [1]. ITER assumed 5 [3]. Up to 20 in DIII-D without strong pumping [1] |
| $\ln\tau$, ITER | 0.336 | 0.22 | interval of [1] for ITER. It already holds the extrapolation. Tokamaks left out of [our fit](scaling-laws.md) deviate by 0.21 |
| fusion rate | 20 %, burn temperature 20 %, profile factor 20 %, peaking 1.8 to 4 | peakings of $n$ 1 to 1.4 and $T$ 2 to 3 | the reactivity is known to 3 %. The four entries described one unknown, the shape |
| line radiation | 10 to 40 MW, all subtracted | $\lambda P_{\rm line}$, $\lambda=1/3$, proportional to the impurity content | the design subtracts $121-22-7-86=6$ of 17 MW [3]. The laws were fitted without subtracting radiation inside of the separatrix [1] |
| impurity content | 20 %, independent of radiation | 20 %, enters dilution and radiation | $Z_{\rm eff}$ 1.4 to 1.8 in the design studies [3] |

With these ranges the middle is 536 MW and the median 511 MW.

## Verification

`test_operating_map`

| Case | Reference | Deviation |
|---|---|---|
| (O1), (O2) and four limits at 10 and 20 keV | hand calculation, reactivity of Bosch and Hale | 5e-4 |
| ignition | $n\tau=12T/(\langle\sigma v\rangle E_\alpha)$ with bremsstrahlung | 2e-4 |
| start, $\tau=1$ s, no radiation | 333 kW/m³ [4], $d\ln\langle\sigma v\rangle/d\ln T=2$ | 0.1 % |
| ITER design at 0.70, 0.85, 1.00 of the Greenwald density with its helium content | 260, 400, 580 MW [3] | 264, 396, 569 MW |
| the same, 0.85 | $W$ 323 MJ, $T_e$ 9.1 keV, $P_{\rm br}$ 22 MW [3] | 313 MJ, 8.8 keV, 21.9 MW |
| derivatives of a state and (O5) | central differences | 4e-7, 6e-4 |
| calculated profiles of ITER against (O3) through their axis, mean and edge barrier, same $\tau$ | $W$, $P_{\rm fus}$, $h$, $P_{\rm ext}$ | 1.3, 1.9, 2.4, 0.05 % |

The report [3] states $\rho_*=5$ and 4.3 % helium. (O2) gives 3.3 % for 5 and needs 6.8 for 4.3 %. With $\rho_*=5$ the middle case gives 440 MW.

## Validation

| Discharge | Quantity | Calculated | Measured |
|---|---|---|---|
| JET 42982, H-mode, 24 MW [5] | $W$ | 11.5 MJ | 10.5 MJ, diamagnetic |
| | $T(0)$ | 9.1 keV | 8.5 keV |
| | $P_{\rm fus}$ | 4.2 MW (2 to 7) | 4.1 MW with beam-plasma reactions |
| JET 42976, hot ions with [beams](beam-fusion.md#comparison-with-discharges), $W$ and $T(0)$ given [6] | $P_{\rm fus}$ | 14.1 ± 2.1 MW | 14.2 ± 1.1 MW |
| | thermal share | 0.59 ± 0.08 | 0.61 ± 0.05 |

- Stored energies of present devices test the confinement laws alone. Tokamaks left out of the fit deviate by [0.21 in the logarithm](scaling-laws.md), stellarators by 0.45.
- TFTR reached 9.3 and 10.7 MW, but the sources read here do not give the profiles and the thermal share together.
- No discharge tests a plasma heated by its own alpha particles.

## Results

| | ITER, law | ITER, profiles | Stellaris, law | Stellaris, profiles |
|---|---|---|---|---|
| confinement | IPB98(y,2) | critical gradients, 3.6 keV at $x=0.9$ from the [edge barrier](edge-barrier.md), factor 1.4 | ISS04, error 0.37 | electron-heated W7-X |
| density [$10^{20}$ m⁻³], heating [MW] of the design | 1.0, 50 | 1.0, 50 | 4.21, 14.8 | 4.21, 14.8 |
| $P_{\rm fus}$, central [MW] | 536 | 270 | 8530, or 1280 with feedback | no burn |
| $P_{\rm fus}$, median and 68 % [MW] | 511 (251 to 810) | 279 (122 to 549) | 6880 (0 to 11300) | 0 |
| gain of the design (10, 183), design point | 52 % | 20 % | 63 % | 3 % |
| the same, best point | 64 % | | 41 % | |
| least heating for the start [MW] | 26 | | 21 | |

- An earlier estimate gave 31 and 69 % for ITER, 39 and 17 % for Stellaris, at the best heating.
- ITER, profiles: with 4.5 keV and 20 % assumed at $x=0.9$ the median is 393 MW and the probability 32 %. The barrier height is the largest error.
- Stellaris, profiles: the helium of its own burn leaves a fuel share of 0.83, where the earlier estimate assumed 0.92. The burn then needs 0.5 to 0.6 of the turbulent
  transport of W7-X instead of 0.81.
- The best point of Stellaris has to keep the wall below 4 MW/m². At the design point the hot state has 8530 MW, which it cannot use.
- ITER, best point: Greenwald density and H-mode threshold hold it. An error of the confinement of 22 % changes $1/Q$ by 0.08, every other input by less than 0.015.
- A stellarator with half the radius of Stellaris (6.4 m) at 9 T and 50 MW has a gain of 1.6 with ISS04, and reaches 1.1 in the median (0.2 to 13).

## Open points

- The two routes differ most in Stellaris. The turbulent transport of a stellarator reactor decides, not the balance.
- The error of the edge barrier comes from four discharges, and the barrier does not follow the density of the map.
- Start and derivatives of the best point exist for confinement laws only.
- The full text of the Stellaris paper was not accessible. Its operating map is not compared.

## Sources

1. ITER Physics Basis, chapter 2, preprint JET-P(98)17
2. Sakasai et al., IAEA-CN-69/EX5/5 (1998)
3. ITER-FEAT design progress report, June 2000, Table 2.2-1 and Fig. 2.2-3, [archived copy](https://web.archive.org/web/2005/http://fire.pppl.gov/iterfeat_desprog.pdf)
4. arXiv:2610.11080, Table 1
5. JET-P(98)65, section 3.2.3
6. Keilhacker et al., JET-P(98)36, Table II

All equations are derived here or cited. No code was read for them.
