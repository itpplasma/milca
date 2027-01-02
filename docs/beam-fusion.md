# Fusion of beam ions

How many reactions do the fast ions of a neutral beam add while they slow down, and how does that change the power and the profiles?

## Equations

An ion of isotope $b$, mass $m_b$ and energy $E_0$ at birth slows down as in [(6) to (8)](neutral-beams.md#slowing-down) until it has the mean energy of the plasma,

$$\frac{dv}{dt}=-\frac{v^3+v_c^3}{\tau_sv^2},\qquad \tfrac12m_bv_1^2=\tfrac32T_i,\qquad E_c=\tfrac12m_bv_c^2. \tag{1}$$

It then counts as thermal. In ions $j$ of temperature $T_i$ with $u_j=\sqrt{2T_i/m_j}$, cross section $\sigma_k$ of reaction $k$ and relative speed $v_r$

$$\langle\sigma_kv_r\rangle(v)=\frac{1}{\sqrt\pi\,u_jv}\int_0^\infty\sigma_kv_r^2\Big[e^{-(v_r-v)^2/u_j^2}-e^{-(v_r+v)^2/u_j^2}\Big]dv_r. \tag{2}$$

One ion gives $n_j\tau_sy_k$ reactions and is fast for the time $\tau_sy_0$,

$$y_k=\int_{v_1}^{v_0}\frac{v^2\langle\sigma_kv_r\rangle}{v^3+v_c^3}\,dv,\qquad y_0=\frac13\ln\frac{v_0^3+v_c^3}{v_1^3+v_c^3}. \tag{3}$$

With $S_b$ births per volume and time, $n_b=S_b\tau_{s}y_0$ of the ions of isotope $b$ are fast. $n_f x_j$ is the whole density of isotope $j$, $f$ the
fuel ions per electron, $p_k$ the pairs of [(F2)](fuel-mixture.md). Reaction $k$ of the isotopes $a$ and $b$ runs at the rate

$$R_k=\epsilon_k(n_fx_a-n_a)(n_fx_b-n_b)\langle\sigma v\rangle_k+S_a\tau_{s,a}y_{k,a}(n_fx_b-n_b)+S_b\tau_{s,b}y_{k,b}(n_fx_a-n_a), \tag{4}$$

$$R_k=f^2n_e^2p_k\langle\sigma v\rangle_k+fL_k+C_k, \tag{5}$$

$\epsilon_k=\frac12$ for D-D, where $a=b$ and the last term of (4) is missing, otherwise 1. $L_k$ and $C_k$ do not depend on $f$.
Two populations of fast ions, isotropic in velocity and with the densities $F_a\propto v^2/(v^3+v_{c,a}^3)$ in speed, react with

$$\langle\sigma_kv_r\rangle_{ab}=\int\!\!\int F_aF_b\,\frac{1}{2vv'}\int_{|v-v'|}^{v+v'}\sigma_kv_r^2\,dv_r\,dv\,dv'. \tag{6}$$

| Term | In the balance | Size |
|---|---|---|
| fast with thermal ions, thermal pairs that are missing | yes, with all derivatives | (4) |
| fast ions among themselves | no, printed from (6) | 12 % of the D-T reactions in the [example](../examples/profile-transport/tftr-beams.nml) with 24 MW in the size of TFTR |
| tritons and helium-3 of D-D while they slow down | no, printed from (3) | 1 % of the D-D rate in the same plasma |
| energy $E_0$ of every ion to electrons and ions with the share $G$ of [(10)](neutral-beams.md#slowing-down) | yes | |

`src/core/beam_fusion.f90`. 20 Gauss-Hermite nodes for (2), 16 Gauss-Legendre nodes for (3).

## Use

`profile_transport` takes up to two beams of H, D or T with three energies each ([input](../doc/user/mhd/profile-transport.md)). Births are Gaussian in $\rho$. Power and energy of the
beams are two of its 24 inputs with derivatives, the power held when the energy changes. The program prints the part of the beam ions in each reaction and stops if more ions of an
isotope are fast than there are.

`operating_map` takes one beam power and energy with a share for each isotope and each of the three energies as [(O6)](operating-map.md). Power and energy of the beam have errors and
derivatives like every other input. Helium ash is left out of the friction, which lowers the reactions of the beam ions by 1.3 % at 4 % ash. The ions among themselves are not printed there.

The [ledger](power-ledger.md) holds the beam power, thermal and beam-target reactions and the injected ions. The power is what the ions receive in the plasma, without shine-through. The energy of
the fast ions in the plasma is not calculated, so the ledger has no total or diamagnetic energy.

Cost: 10 µs per reaction, energy and radius. A plasma with six beam components and 100 radii takes 0.13 s in 12 Newton steps.

## Verification

Test `beam_fusion`, all four reactions and every choice of the fast isotope. $\sigma_k$ itself is compared with its tables in [fuel mixtures](fuel-mixture.md#verification).

| Case | Reference | Deviation |
|---|---|---|
| (2), 40 to 1000 keV, $T_i$ 1, 5, 20 keV | sum over speed and angle of the target ions | 6e-6, D-T 1e-6, 6e-5, 1e-3 |
| (2) averaged over a Maxwellian of the same temperature | $\langle\sigma v\rangle$ from $\sigma_k$ | 1e-12 |
| (3), one ion | Runge-Kutta path in time with the reactions along it | 5e-4, step 4e-3 $\tau_s$ |
| time to slow down | the same path | 3e-6 |
| (3) | 400 000 random pairs with the plasma | 0.03 to 0.3 %, below 4 standard errors |
| (6) | 400 000 random pairs of fast ions | 0.05 to 0.15 %, below 4 standard errors |
| (5), D and T fast at once in H, D, T, He-3 | (4) by hand | 1e-12 |
| $E_c$ with the Coulomb logarithms of (1) | $14.8\,T_eA_b(\sum_in_iZ_i^2\ln\Lambda_i/(n_eA_i\ln\Lambda_e))^{2/3}$ of Stix [5], three digits | 2e-3 |
| $\tau_s$ | $m_b/m_e$ times the electron collision time of the NRL formulary [4], three digits | 2e-4 |
| derivatives of (3) | central differences | 1e-8 |

`profile_transport_derivatives` compares all 24 inputs with differences (6e-8), and `fuel_mixture` the heat and the ledger of a beam. `fuel_mixture` also compares both programs:

| `operating_map` with D and T beams at full and half energy, peaked profiles | Reference | Deviation |
|---|---|---|
| reactions of each channel, those of the beam ions | `profile_transport` with 400 cells | 2e-4, 2e-4, **verified** |
| the same with 4 % ash | | 2e-3, 1.3 % |
| derivatives of heating, fusion power and neutrons | central differences | 1e-8 |
| ledger | 0 | 1e-15 |

## Comparison with open codes and a published calculation

[Script, versions and table](../benchmarks/beam-fusion/README.md).

| Case | Reference | MILCA over reference |
|---|---|---|
| $Q_b=17.59\,{\rm MeV}\,n_T\tau_sy/E_0$ of deuterons in cold tritium, $T_e$ 2 to 50 keV, 125 to 500 keV | figure of Jassby [1], read to 0.02 | 0.94 to 0.99 |
| the same at 100 keV, where $d\ln Q_b/d\ln E_0=2.4$ | | 0.93 to 0.95 |
| $y/y_0$ of D in D and T, and of T in D, warm fuel of 5 to 20 keV, 50 to 400 keV, same $E_c$ and fit of $\sigma$, 36 cases | DRESS [8], random pairs | 0.9990 to 1.0002, standard errors 1e-4 to 5e-4, **verified** |
| $y/y_0$ of D and T in cold fuel with the same $E_c$ and $\sigma$, 50 to 500 keV | PROCESS with its cross section replaced | 0.9998 to 1.0008, **verified** |
| the same with its own cross section, the fit of Duane (1972) | PROCESS | 0.97 to 1.08 |
| reactions per ion, each with its own $\sigma$, $\tau_s$ and $E_c$ | PROCESS | 0.98 to 1.20 |
| the same with $T_i=T_e=5$ to 20 keV, deuterons of 100 and 200 keV | PROCESS, cold target only | 1.22 to 1.33, 0.92 to 0.99 |
| tritons of 100 and 200 keV | | 1.96 to 3.06, 1.03 to 1.06 |

- All three solve (1) and (3). They differ in the cross section and the Coulomb logarithms. Jassby does not state his, so these deviations stay **undecided**.
- The coefficients of the cross section of PROCESS, which the code calls untraced, are those of Duane's D-T fit in the NRL formulary [4].
- PROCESS puts $\ln\Lambda_i/\ln\Lambda_e$ in $E_c$ outside of the power 2/3, which (1) does not. Its $E_c$ is 7 % higher for $\ln\Lambda_e=17$.
- The warm rows differ from PROCESS by the cross section too. The thermal motion of the target alone, as the ratio of the warm and cold rows of MILCA at 5 to 20 keV, raises the reactions of ions of 100 keV by 12 to 18 %
  for deuterons and by a factor of 1.8 to 2.7 for tritons. At 200 keV it changes them by +2 to -9 %.

## Comparison with discharges

**JET 42976**, hot ions with 22.3 MW of tritium beams of 155 keV and deuterium beams of 78 keV, `operating_map` with the central temperatures and the thermal energy of [6] given (test `operating_map`).

| Quantity | Calculated | Published |
|---|---|---|
| D-T fusion power | 14.1 ± 2.1 MW | 14.2 ± 1.1 MW, measured |
| thermal share | 0.59 ± 0.08 | 0.61 ± 0.05, TRANSP with the measured neutrons |

The errors come from ten inputs changed one at a time, each printed by the test. The thermal energy and the mixture of D and T are results of the same TRANSP run, so the two sides are not independent there.
A particle analyser gave 0.59 for the share of tritium where TRANSP has 0.49. The test takes 0.50 and changes it to 0.57, which lowers the power by 2 % and keeps the thermal share within 0.01.
Both are states at one time: the plasma still gains 10.3 MW [6], while (4) takes the beam ions as steady.
The source gives no shares of the half and third beam energy, so they are left out. 30 % of the power in them lowers the fusion power by 3 % and raises the thermal share to 0.64. Without beams the same plasma has
11.9 MW of thermal reactions, because the fast ions are then counted as thermal. This explains the earlier deviation of 37 % from the thermal power.

**TFTR 66887**, deuterium in deuterium, and the D-T discharge that TRANSP predicted from it, both with 24.4 MW of 105 keV [2]. Densities of thermal and fast ions and temperatures are read from the figures
([table and program](../benchmarks/beam-fusion/README.md)), so this tests the distribution of the fast ions in energy and the reactivities, not where they are born. The shares of the
three energies are not published. They are chosen so that the fast ions have the energy of Table I.

| Neutrons [10¹⁶ s⁻¹] | thermal | beam-target | beam-beam | total | measured |
|---|---|---|---|---|---|
| D-D, MILCA | 0.256 | 1.33 | 0.73 | 2.31 | 2.77 ± 0.42 |
| TRANSP | 0.28 | 1.41 | 0.77 | 2.42 | |
| all power at the full energy, then 50:30:20 at the full, half and third energy [7] | 0.256 | 1.46, 1.08 | 0.81, 0.57 | 2.53, 1.91 | |
| D-T, MILCA | 21.6 | 122 | 45 | 189 | not performed |
| TRANSP | 22 | 122 | 46 | 192 | |

- Each part agrees with TRANSP within 9 % in D-D and 2 % in D-T. The sum lies 1.1 standard errors below the measurement, as that of TRANSP lies 0.8 below.
- The shares 50:30:20, the only ones in the sources read, give 1.91, two standard errors below the measurement. The result depends on the energy of the fast ions of TRANSP more than on anything in (1) to (6).
- The fast ions of TRANSP need 26 to 28 MW of births here, more than was injected, because Figure 7 of [2] has longer times to slow down. Its caption calls the curves classical estimates with local
  parameters and says that TRANSP uses Monte Carlo methods instead. They test (1), not the distribution of TRANSP. Time until $\frac32T_i$ here over the curves of Figure 7(a), read to 0.005 s (alpha particles 0.01 s),
  for the D-T case:

| $x$ | D, T, alpha | D, T, alpha with $\ln\Lambda_i=\ln\Lambda_e$ | D/T here | D/T in the figure |
|---|---|---|---|---|
| 0.02 | 0.72, 0.87, 0.87 | 0.90, 1.11, 0.97 | 1.12 | 1.37 |
| 0.2 | 0.73, 0.85, 0.88 | 0.91, 1.07, 0.97 | 1.10 | 1.30 |
| 0.5 | 0.79, 0.82, 0.92 | 0.95, 1.02, 0.99 | 0.99 | 1.06 |
| 0.7 | 0.91, 0.95, 0.99 | 1.07, 1.14, 1.06 | 0.91 | 0.97 |
| 0.9 | 0.91, 0.95, 0.90 | 1.03, 1.10, 0.96 | 0.84 | 0.90 |

- With one Coulomb logarithm for electrons and ions the alpha particles agree within 6 %, with $\ln\Lambda_i=22.7$ and $\ln\Lambda_e=17.3$ as here they are up to 13 % faster. One logarithm also lowers the births here by
  about a fifth, below the injected power. The ions of the beam meet other ions at a smaller impact parameter than electrons, so the larger $\ln\Lambda_i$ stays.
- D and T of the figure contradict each other near the axis. For equal energies at birth and at the end (1) gives $t_D/t_T\le\sqrt{m_T/m_D}=1.22$ for every temperature, density and logarithm, and the figure has 1.37 ± 0.08 at $x=0.02$ and
  1.30 ± 0.07 at 0.2. The paper does not say which input of the two curves differs.

## Limits

- Ions stay on their surface and are not lost. Orbits and charge exchange lower the rate.
- No diffusion in energy: no ion gets faster than at birth, and it joins the plasma at $\frac32T_i$ at once. TRANSP uses the same rule in its Monte Carlo option. For TFTR 66887 a more careful treatment did not change the neutrons much [2].
- The same source finds 35 % more neutrons when ions neutralised by charge exchange are not caught again, which shows how much the position of the fast ions matters.
- The births have no direction and the plasma does not rotate. Rotation with the beam lowers the relative speed.
- Fast ions count as thermal ions in the pressure, the conduction and the friction.

## Sources

1. D. L. Jassby, [MATT-1115](https://www.osti.gov/servlets/purl/4218945) (1975), (1) and Fig. 1
2. R. V. Budny, Nucl. Fusion 34, 1247 (1994), TFTR 66887
3. H.-S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992)
4. NRL Plasma Formulary (2018), pages 37 and 45
5. T. H. Stix, Plasma Phys. 14, 367 (1972)
6. M. Keilhacker et al., JET-P(98)36, Table II
7. PPPL-2318 (1986), deuterium beams of 70 to 80 kV of TFTR
8. J. Eriksson et al., Comput. Phys. Commun. 199, 40 (2016), DRESS, [pydress 1.0](https://pypi.org/project/pydress/1.0/), MIT
