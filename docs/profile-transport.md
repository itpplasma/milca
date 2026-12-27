# Steady profiles of temperature and density

Which profiles of $T_e$, $T_i$ and $n_e$ balance the sources of a tokamak or stellarator with nested flux surfaces?

## Equations

$\rho=\sqrt s$, $s$ the normalised toroidal flux, $V(\rho)$ the enclosed volume, $'=d/d\rho$, $\langle\cdot\rangle$ the surface average,
$r=\sqrt{V/(2\pi^2R)}$, $q$ the safety factor, $\hat s=\rho q'/q$. For $a=e,i$

$$\frac{1}{V'}\frac{d}{d\rho}\Big[V'\langle|\nabla\rho|^2\rangle\,n_a\sum_k\chi_a^k\,(-T_a')+\tfrac52T_a\Gamma_a\Big]=P_a,\qquad
\frac{1}{V'}\frac{d\Gamma}{d\rho}=S. \tag{P1}$$

| Dropped from the moment equations | Reason |
|---|---|
| $\partial_t$ | steady state |
| variation of $n$, $T$ in the surface | parallel transport is faster than radial transport |
| viscous heating, work of the radial electric field | $\rho_*^2$ and Mach number squared |
| banana orbits as wide as the gradient length | local transport, fails near the axis |

$n_i=\nu n_e$ with one impurity from $Z_{\rm eff}$. The edge temperatures are given. The density is given, or follows from $S$ with
$\Gamma=-V'\langle|\nabla\rho|^2\rangle(Dn'+\dots)$. With given density a pinch holds it and $\Gamma=0$.

$$P_e=P_e^{\rm ext}+P_\alpha(1-f)+P_\Omega-P_{ei}-P_{\rm br}-P_{\rm line},\qquad P_i=P_i^{\rm ext}+P_\alpha f+P_{ei}, \tag{P2}$$

$$P_{ei}=3n_e(T_e-T_i)\frac{m_e}{\tau_e}\sum_j\frac{n_jZ_j^2}{n_em_j},\quad P_\alpha=n_Dn_T\langle\sigma v\rangle E_\alpha,\quad
f=\frac1x\int_0^x\frac{dy}{1+y^{3/2}},\ x=\frac{E_\alpha}{40\,T_e}. \tag{P3}$$

$\langle\sigma v\rangle$ is the fit of Bosch and Hale, $P_{\rm br}=5.35\cdot10^{-37}Z_{\rm eff}n_e^2\sqrt{T_e/{\rm keV}}$ W/m³. $P_\Omega$ uses the
conductivity of Redl et al. without collisions.

## Fluxes

The heat flux is a sum of terms. Each is one generated kernel for the face between two nodes, with its derivatives.

$$\chi_i^{\rm ITG}=q^{\nu}\,\frac{\sqrt{m_i}\,T_i^{3/2}}{e^2B^2R}\Big[\chi_s\Big(\frac R{L_{Ti}}-\kappa_i\Big)_++\chi_0\Big],\qquad
\kappa_i=\frac43\Big(1+\frac{T_i}{T_e}\Big)\Big(1+\frac{2\hat s}q\Big), \tag{P4}$$

$$\chi_e=\tfrac12\chi_i^{\rm ITG}(\chi_0=0)+q^{\nu}\,\frac{\sqrt{m_i}\,T_e^{3/2}}{e^2B^2R}\Big[\chi_{s,e}\Big(\frac R{L_{Te}}-\kappa_e\Big)_++\chi_0\Big]. \tag{P5}$$

| Coefficient | Value | Published range | Source |
|---|---|---|---|
| $\nu$ | 3/2 | | [1], [2] |
| $\chi_s+\chi_{s,e}$, split as 1.2 and 0.95 | middle of the logarithm | 0.3 to 4.5 and 0.15 to 6 | [1] |
| $\kappa_e$ | 5 | 3 to 8 | [1], 4 in ASDEX Upgrade [2] |
| $\chi_0$ | 0.14 | factor 2 | [1], Fig. 9 |
| $\kappa_i$ | (P4) | 30 % | formula of Guo and Romanelli as in [3] |

Collisional terms are the closed laws of the [tables](../doc/user/quantities/neoclassical.md): Chang and Hinton for the ions of an axisymmetric
field, taken as published in secondary sources, and for a ripple $\epsilon_{\rm eff}$ the interpolation

$$\frac1\chi=\frac1{\chi_{1/\nu}}+\frac1{\chi_{\sqrt\nu}},\qquad \chi_{1/\nu}\propto\epsilon_{\rm eff}^{3/2}\frac{T^2\tau}{B^2R^2},\qquad
\chi_{\sqrt\nu}\propto\Big(\frac{b_{10}}{\epsilon}\Big)^2\frac{T^2\epsilon^{3/2}}{\sqrt{\tau BR}\,E_r^{3/2}},\qquad E_r=c_E\frac{T_i}{ea}. \tag{P6}$$

They are the fast form and not a second neoclassical model.

**Drift-kinetic heat flux** (`kinetic_radii`, `src/import/profile_kinetic.f90`). The [local drift-kinetic equation](bootstrap-current.md#drift-kinetics) of any
nested equilibrium, with its ambipolar electric field, replaces (P6). At a few radii $\rho_k$ its conducted heat gives the factor

$$c_a(\rho_k)=\frac{V'\langle(\mathbf Q_a-\tfrac52T_a\mathbf\Gamma_a)\cdot\nabla\rho\rangle}{Q_a^{\rm closed}}, \tag{P8}$$

linear in $\rho$ between them, with which the closed flux enters (P1). With given density a pinch holds it and
$\tfrac52T_a\Gamma_a$ drops. Otherwise the drift-kinetic particle flux enters as a flow proportional to the density,

$$\Gamma=-V'\langle|\nabla\rho|^2\rangle(Dn'+\dots)+V'\,\frac{\langle\mathbf\Gamma_e\cdot\nabla\rho\rangle}{n_e}\Big|_{\rm kin}n_e, \tag{P9}$$

whose speed over $r$ is linear in $\rho$ between the radii. State, factors and speeds are computed in turn until $\ln T$ and $\ln n$ change by less than `kinetic_tolerance`. At the fixed point the drift-kinetic flux itself balances the sources,
whatever the closed law. The closed law only sets the speed: a change of $T$ enters the next factor with the error of its scaling, which made the
change fall by 4 to 6 per step in the test. The derivatives hold the factors fixed. Impurities enter through the closed law alone.

## Solver

Unknowns are $\ln T_e,\ln T_i,\ln n_e$ at the nodes $\rho_k=\rho_{\rm edge}k/n$. The flux of each face between two nodes enters both cells with
opposite signs. The gradient that conducts is $\Delta T/\Delta\rho$ and the one in the threshold $\Delta\ln T/\Delta\rho$, which makes (L1) and
(L2) exact on any grid. Newton steps in pseudo time with the exact Jacobian take 9 to 12 steps and 3 ms for 100 cells. The maximum
$(x)_+$ is rounded over 0.05 in $R/L_T$.

With the residual $F(u,p)=0$, $du/dp=-F_u^{-1}F_p$ for 17 inputs $p$ on the same factorisation, and the adjoint gives the gradient in the heating
of every node.

## Limits

| Test `profile_transport_*` | Reference | Deviation |
|---|---|---|
| `parabola` (L1) | $T=T_a+Pa^2(1-\rho^2)/(4n\chi c)$, $c=(1+\kappa^{-2})/2$ | 2e-15 |
| `threshold` (L2), $\chi_s=10^6$ | $T_e=T_a\,e^{\kappa_ea(1-\rho)/R}$ | 1e-6, falls as $1/\chi_s$ |
| `threshold`, ions at uniform $T_e$ | $y/(1+y)\propto e^{-\kappa a\rho/R}$, $y=T_i/T_e$ | 2e-4 |
| `neoclassical` | banana limit, collisional limit $1.6\,q^2\rho_i^2/\tau_i$ | 0.8 %, 1.5 % |
| `exchange` | $\ln(T_e/T_i)\propto1/P_{ei}$, rate of the NRL formulary | 4e-7, 2e-4 |
| `sources`, flat profiles | power balance in 0-D, ion share by quadrature | 1e-6 |
| `balance`, all terms | integrated source equals edge flux, for heat and particles | 1e-13 |
| `derivatives` | central differences, adjoint against tangent | 4e-7, 7e-13 |
| `order` | second order | ratio 3.98 |
| `geometry` | cylinder, turning ellipses with two periods | 6e-3 (current), 2e-7 |
| `neoclassical_chart_steady` (P8), (P9) | drift-kinetic heat with the enthalpy of the particles equals the power deposited inside | 1e-3 |
| the same | diffusion and drift-kinetic flux equal the particles born inside | 1e-3 |

## Collisional laws against drift kinetics

Full linearised collision operator, 3 keV, $B=2$ T, $R=3$ m, $r=0.35$ m, $n$ from $2\cdot10^{18}$ to $2\cdot10^{21}$ m$^{-3}$ in the tokamak and to $2\cdot10^{20}$
in the stellarator with $\epsilon_{\rm eff}=8.4$ %, $eaE_r/T=0.5$ and 2.

| Closed over kinetic | Median | Range |
|---|---|---|
| tokamak, $\chi_i$ | 0.94 | 0.86 to 1.02 |
| stellarator, $\chi_e$ | 0.77 | 0.70 to 1.11 |
| stellarator, $\chi_i$ | 1.00 | 0.56 to 2.17 |

40 to 60 Legendre polynomials change $\chi_e$ in the stellarator by up to 34 % and $\chi_i$ by up to 13 %. Without electric field the
kinetic values are not converged. Tests `profile_transport_kinetic_*`.

[W7-X](../examples/profile-transport/w7x-kinetic.nml) at 3.5 MW with (P8) at three radii and the electric field of equal fluxes, 15 × 15 × 40 points without a resolution study:

| | Closed laws | Drift kinetics |
|---|---|---|
| ion collisional flux near $\rho=0.45$ | 0.29 MW | 0.05 MW |
| $T_e(0)$, $T_i(0)$ | 1.62, 1.18 keV | 1.66, 1.23 keV |
| time, 8 threads | below 1 s | 6 min |

The closed ion flux is 0.22 MW from the axisymmetric law of a tokamak and 0.07 MW from the ripple. The first alone exceeds the drift-kinetic
flux 4.8 times, so it does not hold in this optimised field. Central temperatures rise by 2 and 4 %, inside the model band of 11 and 16 %.

With a source of $10^{19}$ s$^{-1}$ inside $\rho=0.3$ and $D=0.1$ m²/s instead of the given density, (P9) makes the profile hollow,
$n(0)/n(0.9)=0.77$. The closed ripple law gives 0.82. $D$ is assumed, not measured.

## Benchmarks

[Scripts](../benchmarks/profile-transport/README.md).

| Case | This model | Reference |
|---|---|---|
| TORAX [3], same law, 30 MW | $T_e,T_i$ over TORAX | median 1.000, range 0.998 to 1.005 |
| TORAX, burning, 192.1 MW | 192.4 MW | median 0.998, range 0.995 to 1.003 |
| ITER, $T=4.5$ keV assumed at $\rho=0.9$ | 412 MW, factor 1.7 | 430 MW, 35 to 2123, [chain](../examples/plasma-chain/iter-burn.nml) with IPB98(y,2) |
| Stellaris, 268 MW net, (P7), $T=1$ keV assumed at $\rho=0.95$ | 370 MJ | 533 MJ of the design, which assumes ISS04 |

## Measurements

No coefficient was fitted to the data below.

| Data | Quantity | Model over measurement: median | Range |
|---|---|---|---|
| 7 discharges of AUG, DIII-D, JET, JT-60U, TFTR [4], [5] | $T_e$ at $\rho=0.4$, given $T$ at 0.8 | 0.97 | 0.57 to 1.06 |
| 6 of them | $T_i$ | 1.10 | 0.34 to 1.95 |
| 28 points of JET L-mode [6], $\rho=0.64$ | $R/L_{Ti}$ at measured flux | 0.89 to 1.00 | 0.81 to 1.05 |
| 19 points, $\rho=0.33$, low rotation | | 1.40 | 1.14 to 1.76 |
| 11 points, $\rho=0.33$, high rotation | | 0.73 | 0.62 to 0.84 |
| 3 plasmas of W7-X [7] | $T_e(0)$, $T_i(0)$ | 0.46, 0.54 | 0.46 to 0.64, 0.53 to 0.62 |

- The edge value at $\rho=0.8$ ties the profile to the measurement, so the ratio of the temperatures understates the error of the gradient.
- $T_i$ of the hot-ion plasma JET 40542 is a factor 3 too low. In the TFTR supershot it is a factor 2 too high, because $\kappa_i$ grows with $T_i/T_e$.
- The root mean square of the logarithm is 0.25 for $T_e$ and 0.58 for $T_i$. The published ranges of the coefficients alone give 0.15 to 0.26,
  so the program states the measured scatter next to them.

**Stellarators.** Transport of electron-heated W7-X plasmas is described in [7] by

$$\chi_i=\frac{\sqrt{m_i}\,T_i^{3/2}}{e^2B^2a},\qquad\chi_e=0.7\ {\rm m^2/s}. \tag{P7}$$

| W7-X, measured values from [7] | $T_e$ (P4), (P7), measured [keV] | $T_i$ (P4), (P7), measured [keV] |
|---|---|---|
| helium, 1.2 MW | 0.83, 1.15, 1.3 | 0.65, 0.77, 1.2 |
| helium, 3.9 MW | 1.37, 3.61, 3.0 | 0.90, 1.24, 1.7 |
| hydrogen, 3.9 MW | 1.52, 3.46, 3.3 | 0.99, 1.30, 1.6 |

(P7) was chosen in [7] to describe these plasmas, so its agreement is no independent test. Both laws reproduce the weak rise of $T_i$ at 3.3 times the
power, by 38 % and 61 % against 42 %.

## Contradicting evidence

- At $\rho=0.33$ in JET $R/L_{Ti}$ is 3.4 to 4.0 at low and 6.0 to 8.7 at high rotation at similar flux [6]. (P4) contains neither rotation nor
  electromagnetic stabilisation.
- In W7-X the normalised ion gradient at $r/a=0.3$ falls while the flux rises [7]. No law of the form (P4) at constant $T_e/T_i$ does that.
- After pellets W7-X exceeds 3 keV [7], with density gradients that (P4) and (P7) ignore.

## Open points

- Heat pulses: no openly tabulated data were found, the electron stiffness is tested only through steady profiles.
- Thresholds with density gradient and collisionality, rotation and electromagnetic effects.
- A stellarator law with a threshold, and measured profiles instead of central values.
- Pedestal, so that the edge value need not be given.
- Particle flux of the drift-kinetic solver in the density equation, derivatives through its factors.

## References

1. Garbet et al., Plasma Phys. Control. Fusion 46, B557 (2004), doi:10.1088/0741-3335/46/12B/045
2. Doyle et al., Nucl. Fusion 47, S18 (2007), doi:10.1088/0029-5515/47/6/S02
3. TORAX v2.0.0, https://github.com/google-deepmind/torax, `critical_gradient.py`. The original, Guo and Romanelli, Phys. Fluids B 5, 520 (1993), was not read.
4. International Multi-Tokamak Profile Database, public release 1998. Its paper, Nucl. Fusion 40, 1955 (2000), doi:10.1088/0029-5515/40/12/302, is cited as its terms ask
5. Public release 2008, likewise Roach et al., Nucl. Fusion 48, 125001 (2008), doi:10.1088/0029-5515/48/12/125001
6. Citrin et al., Nucl. Fusion 54, 023008 (2014), doi:10.1088/0029-5515/54/2/023008
7. Beurskens et al., Nucl. Fusion 61, 116072 (2021), doi:10.1088/1741-4326/ac1653
