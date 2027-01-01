# Account of power, particles and reactions

Where does the launched power go, and which loss power, confinement time, gain or mean density does a number refer to?

The programs of [the table below](#programs) write their results as one ledger (`src/core/power_ledger.f90`). A quantity that exists in several conventions has one entry per convention.
The quotient or difference of two unlike entries stops with both definitions, and so does `loss_reduced` with another share \(\lambda\) of the line radiation.

## Balances

| Balance | Sources | Losses |
|---|---|---|
| external | `p_beam`, `p_electron_cyclotron`, `p_ion_cyclotron`, `p_other` | `p_shine`, `p_missed`, `p_unabsorbed`, `p_fast_born`, `p_direct` |
| fast | `p_fast_born`, `p_charged` | `p_prompt`, `p_collisional`, `p_exchange`, `p_fast_lost`, `p_to_electrons`, `p_to_ions`, `p_thermalised`, `p_fast_heat`, `dw_fast` |
| thermal | `p_direct`, `p_ohmic`, `p_to_electrons`, `p_to_ions`, `p_thermalised`, `p_fast_heat` | `p_bremsstrahlung`, `p_line`, `p_synchrotron`, `p_radiated`, `p_atoms`, `p_transport`, `dw_thermal` |
| fusion | `p_charged`, `p_neutron` | `p_fusion` |
| charged, neutron | rate times energy of each reaction | `p_charged`, `p_neutron` |
| ions H, D, T, He-3, He-4 | fuelled, injected, born | burnt, lost, rate of change |
| born, burnt | reactions times nuclei per reaction | born, burnt |

Each balance is a row \(r_k\) with entries ±1 or the energy per reaction. With the ledger \(x\)

$$
d_k=r_k\cdot x,\qquad \epsilon_k=\frac{2\,d_k}{\sum_i|r_{ki}x_i|},\qquad \text{closed if }|\epsilon_k|\le10^{-12}. \tag{1}
$$

| Verdict | Meaning |
|---|---|
| closed, violated | all terms known |
| open | a term is unknown, its name is printed |
| trivial | a term was calculated as the remainder of this balance, so that it tests nothing. The next balance with that term is a test again |

A value is given, calculated, a remainder, neglected (zero, because the model lacks it), contained or unknown.
Contained: only the sum is known, which `p_radiated`, `p_fast_lost`, `p_fast_heat`, `w_total` and `dw_total` hold. What treats a part unlike its sum is then
unknown, `loss_reduced` for radiation that is not split.

| Reaction | Energy [MeV] | Neutron [MeV] |
|---|---|---|
| D(t,n)⁴He | 17.59 | 14.07 |
| D(d,n)³He | 3.269 | 2.449 |
| D(d,p)T | 4.033 | |
| ³He(d,p)⁴He | 18.353 | |

The energies follow from the atomic masses. Only the D-T neutron has the customary 14.07 MeV of the other modules and of most codes: energy and momentum of two bodies at rest
give 14.03 MeV, hence 3.56 and not 3.52 MeV for the alpha particle. Every alpha power with this value is 1.2 % low.

The rates are kept apart for thermal, beam-target and beam-beam pairs.

## Programs

| Program | Balances that test it | Left to the remainder or not known |
|---|---|---|
| `operating_map`: design with the highest heating, best point, calculated profiles | thermal; ⁴He lost from content and residence time against its reactions | fuel ions fuelled and lost |
| `profile_transport` | thermal: heat carried by the gradients at the boundary against all sources inside; fast: heat of the charged products against their reactions | split of radiation and alpha heat, particles |
| `neutral_beam` | fast: heat to electrons and ions summed over the shells against launched power less shine-through | orbit and charge exchange losses are neglected, thermal balance |
| `ec_heating` | external: heat summed over the shells plus what the rays leave, the wall and the upper hybrid layer take against launched power | thermal balance |

The boundary \(\rho\) of the account is part of it. `profile_transport` solves inside of a boundary condition, mostly \(\rho=0.9\), and its \(W\) and \(P\) are those inside. They do
not compare with values of the whole plasma, and such a quotient stops.

`ledger_compare FILE [OTHER [TOLERANCE]]` reads the ledgers out of the output of any two programs and prints the common entries side by side. It stops
if the boundaries differ or both state, for example, a confinement time but none of the same definition. A violated balance is
reported and does not stop it.

## Conventions

\(P_L\) launched without ohmic, \(P_A\) absorbed = \(P_L\) less shine-through, missed and unabsorbed power, \(P_\Omega\) ohmic, \(P_c\) charged products at birth,
\(P_h\) heat to the thermal plasma, \(P_{cx}\) charge exchange of fast ions, \(\dot W=\dot W_{th}+\dot W_f\).

| Loss power | Definition | Used by |
|---|---|---|
| `loss_thermal` | \(P_h-\dot W_{th}\), radiation not subtracted | ITPA database, IPB98(y,2), ITPA20 [1, 2] |
| `loss_reduced` | the same \(-P_{br}-P_{syn}-\lambda P_{line}\), \(\lambda=1/3\) | ITER design [3], \(\lambda\) from its 86 MW |
| `p_transport` | through the separatrix, all radiation of the core subtracted | loads of the divertor |
| `loss_confined` | \(P_A+P_\Omega+P_c-\dot W\) | all losses of a plasma, lost fast ions too, W7-X [8] |
| `loss_input` | \(P_L+P_\Omega-\dot W\) | TFTR [4] |
| `loss_diamagnetic` | \(P_A+P_\Omega+P_c-P_{cx}-\dot W_{dia}\) | JET [5] |
| `loss_absorbed` | \(P_A+P_\Omega+P_c\) | ISS95, ISS04 [6] |

By the fast balance \(P_h-\dot W_{th}=P_A+P_\Omega+P_c-\dot W\) − lost fast ions, the form in which the ITPA database states it.
The sources of ISS04 read here say "absorbed power" and do not mention \(\dot W\).

| Confinement time | Energy | over |
|---|---|---|
| `tau_thermal` | \(W_{th}\) | `loss_thermal` |
| `tau_reduced` | \(W_{th}\) | `loss_reduced` |
| `tau_input` | \(W_{th}+W_f\) | `loss_input` |
| `tau_absorbed` | \(W_{dia}\) | `loss_absorbed` |
| `tau_diamagnetic` | \(W_{dia}\) | `loss_diamagnetic` |
| `tau_confined` | \(W_{dia}\) | `loss_confined` |

| Gain | \(P_{fus}\) over | Name in the source |
|---|---|---|
| `gain_auxiliary` | \(P_L\) | \(Q\) of ITER [3], \(Q_{sci}\) [7] |
| `gain_input` | \(P_L+P_\Omega\) | \(Q_{in}\) of JET [5] |
| `gain_absorbed` | \(P_A\) | \(Q_{fuel}\) [7] |
| `gain_steady` | \(P_A+P_\Omega-\dot W\) | \(Q^P_{tot}\) of JET [5] |
| `gain_thermal` | thermal reactions over `loss_thermal` less the heat of their products | \(Q^P_{th}\) of JET [5] |

| Quantity | Entries |
|---|---|
| electron density | mean over \(\rho\), mean over a chord, mean over the volume, axis |
| minor radius | from the volume, from the toroidal flux, half of the width |
| elongation | \(V/(2\pi^2Ra^2)\) of IPB98, height over width. ITPA20 was fitted with the area, [`confinement-laws`](confinement-laws.md#elongation-of-itpa20) |
| \(\iota\) at 2/3 of the minor radius | field of the coils, equilibrium with pressure and current |
| confinement factor | over IPB98(y,2) with `tau_thermal`, over the same law with `tau_reduced`, over ISS95, over ISS04, and the mean \(f_{ren}\) of a configuration over ISS95, normalised to W7-AS with limiter [6] |

**From one convention to another.** With a law \(\tau\propto P^{-\alpha}\) the factor \(H=\tau/\tau_{law}\) of the same plasma changes by (`factor_ratio`)

$$
\frac{H_2}{H_1}=\frac{\tau_2}{\tau_1}\left(\frac{P_2}{P_1}\right)^{\alpha},\qquad \text{same energy:}\quad \frac{H_2}{H_1}=\left(\frac{P_1}{P_2}\right)^{1-\alpha}. \tag{2}
$$

| Plasma | Convention 1 | \(H_1\) | Convention 2 | \(H_2\) |
|---|---|---|---|---|
| ITER, 400 MW [3], \(\alpha=0.69\) | radiation subtracted, 86 MW | 1.04, printed 1.0 | as in the database behind the law, 121 MW | 0.94 |
| ITER, `iter-published.nml` | radiation subtracted | 1, assumed | as in the database | 0.91 |
| W7-X 20241204.072 [8] | over ISS04 | 1.04, printed 1.04 | over ISS95 | 1.73 |

- The unit factor of the ITER design means 10 % less confinement than the mean of the database, whose loss power keeps the radiation. `operating_map` follows the design,
  so its unit factor is 10 % pessimistic against the database.
- The factor of ISS04 has two meanings. In its derivation \(f\) is the mean of a group over ISS95, divided by that of W7-AS with limiter, and the law then describes \(\tau=f\,\tau_{ISS04}\) [6].
  W7-X papers print \(\tau/\tau_{ISS04}\) of a single state under the same name [8].
- W7-X subtracts \(\dot W\) in the loss power [8]. Whether its ISS04 reference takes the same power is not stated. In a steady state it does not matter.
- There is no conversion without the plasma: between laws with other inputs the ratio depends on density, field and size.

A derived entry \(q=(a\cdot x)/(b\cdot x)\) has the derivative \(dq=(a-q\,b)\cdot dx/(b\cdot x)\) (`change`). A given value of such an entry, for example a published gain, is not overwritten. Derived entries and their changes take 20 µs together.

## Checks

`test_power_ledger`. The values in the sources carry two or three digits. The tolerance is the sum of \(|\partial q/\partial x_i|\) times half of the last digit of every input, plus half of
the last digit of the result.

| Discharge | Quantity | Ledger | Printed | Tolerance |
|---|---|---|---|---|
| JET 42976 [5] | `loss_thermal` [MW] | 13.22 | 13.2 | 0.21 |
| | `tau_thermal` [s] | 0.908 | 0.90 | 0.019 |
| | `gain_input` | 0.553 | 0.55 | 0.008 |
| | `gain_thermal` | 0.70 | 0.69 | 0.19, error of the source |
| | fusion power of 5.0·10¹⁸ neutrons/s [MW] | 14.09 | 14.2 | 0.19 |
| | alpha power of the same [MW] | 2.82 | 2.83 | 0.03 |
| JET 42746, 42940 [5] | `tau_diamagnetic` [s] | 1.16, 0.77 | 1.1, 0.8 | 0.26, 0.14 |
| TFTR 68522, 76778, 80539, 83546 [4] | `tau_input` [s] | 0.185, 0.243, 0.172, 0.329 | 0.19, 0.24, 0.18, 0.34 | 0.011, 0.012, 0.009, 0.022 |
| ITER, 400 MW [3] | `loss_thermal`, `loss_reduced` [MW] | 121, 86.3 | 121, 86 | 0, 0.5 |
| | `tau_reduced` [s] | 3.74 | 3.7 | 0.15 |

`test_operating_map`, balances of the programs as \(|\epsilon_k|\) of (1):

| Case | Thermal | ⁴He | Bound |
|---|---|---|---|
| hand-calculated plasma, 0-D | 1·10⁻¹⁶ | 3·10⁻¹⁶ | 10⁻¹² |
| ITER, 0-D | 5·10⁻¹⁷ | 3·10⁻¹⁶ | 10⁻¹² |
| ITER, calculated profiles | 2·10⁻¹⁶ | 2·10⁻¹⁶ | 10⁻¹² |
| ITER inside of \(\rho=0.9\), transport solver | 1·10⁻¹³ | | 10⁻⁷ |

ITER at 10²⁰ m⁻³ and 50 MW, once 0-D and once with calculated profiles, which share the confinement time `tau_reduced`, the ratio of the temperatures and the fitted shape:

| 0-D over 1-D | `loss_thermal` | `loss_reduced` | `tau_thermal` | `p_transport` | `density_volume` |
|---|---|---|---|---|---|
| | 0.988 | 0.987 | 0.999 | 0.985 | 1.005 |

- The density differs by 0.5 % because the 1-D route takes a straight line between \(\rho=0.9\) and the separatrix.

`test_confinement_factor`:

| Quantity | Calculated | Printed | Tolerance |
|---|---|---|---|
| ITER: factor over IPB98(y,2), radiation subtracted | 1.045 | 1.0 [3] | 0.05 |
| W7-X 20241204.072: 1.8 MJ over 7.0 MW [ms] | 257 | 260 ± 15 [8] | 26 |
| W7-X: factor over ISS04 from 260 and 251 ms | 1.036 | 1.04 [8] | 0.005 |

- The density of the W7-X plasma is not printed. The 251 ms of ISS04 need 1.23·10²⁰ m⁻³ with 2.5 T assumed.
- Table II of [8] gives 1.2 MJ and 180 ms next to 5.5 MW for the standard configuration. Their quotient is 218 ms. The power in this table is the one that holds the density
  steady, which need not be that of the discharge, so these rows are no test.
  The 3.5 MW of waves of 20241204.072 come from the same column. Its 257 ms show that the definition fits, they do not confirm the power.
- The factor over ISS04 is the quotient of two printed times, so 1.036 tests the definition and not the law.
- The definition changes a number more than its error. JET 42976 has a gain of 0.55 over the input and 0.95 ± 0.17 over the losses. ITER has 3.7 s with and 2.7 s without radiation subtracted.
- Table II of [5] prints \(P_{DT}/P_{abs}=0.60\) next to \(P_{DT}=14.2\) and \(P_{abs}=21.9\) MW, whose quotient is 0.65. The printed value follows with the whole heat to the thermal plasma, 23.5 MW with the alpha particles.
- The table of TFTR does not print the ohmic power. 0 to 1 MW is assumed and enters the tolerance. At 80539 the deviation uses 90 % of it.
- JET 42746 is a weak test: leaving out the shine-through also stays within the tolerance. At 42940 it does not.
- \(P_\Omega\) and rotation: [5] counts the energy of rotation apart. The ledger has no entry for it, so its \(Q^P_{tot}\) is not recomputed.

## Against cfspopcon

The open code cfspopcon solves IPB98(y,2) for the whole heating power, radiation not subtracted. It gets the density, temperature and composition of one state of `operating_map`: ITER with
flat profiles, 1.02·10²⁰ m⁻³, 9.33 keV, 81 MW of external and ohmic heating
([script and input](../benchmarks/power-ledger/README.md)).

| Quantity | MILCA | cfspopcon | Ratio − 1 | Cause |
|---|---|---|---|---|
| `p_fusion` [MW] | 312.64 | 312.82 | −6·10⁻⁴ | 17.6 instead of 17.59 MeV |
| `p_charged` [MW] | 62.564 | 62.564 | 2·10⁻¹⁶ | same fit of the reactivity |
| `p_bremsstrahlung` [MW] | 23.61 | 24.22 | −2.5·10⁻² | radiation at ions of cfspopcon, see below |

| With the factor | `loss_thermal` [MW] | external heating [MW] | `gain_input` |
|---|---|---|---|
| MILCA | 143.56 | 80.00 | 3.860 |
| cfspopcon, `factor_ipb98` = 0.913 | 143.56 | 80.00 | 3.862 |
| cfspopcon, `factor_ipb98_reduced` = 1 | 107.05 | 43.49 | 7.03 |

- With the factor converted by (2) the codes agree to 2·10⁻⁶ in the heating. With the unconverted factor of 1 the same plasma seems to need half of the heating and has 1.8 times the gain.
- Bremsstrahlung: cfspopcon follows Stott, Plasma Phys. Control. Fusion 47, 1305 (2005), where the radiation at ions grows by \(1+2T/mc^2\), 3.7 % at this temperature. The fit of
  Svensson in MILCA has \(1+1.78(T/mc^2)^{1.34}\), 0.8 %, and agrees with the rate from the cross sections within 0.2 % between 1.25 and 20 keV (`model_pairs_radiation`). With this term replaced, 1·10⁻³ remain.
- Shared: the law, the fit of the reactivity, the composition. The comparison tests the balance and the conversion, not confinement.
- The \(Q\) of cfspopcon is `gain_input`, with the ohmic power in the denominator, and not the \(Q\) of the ITER design.

## Sources

1. Verdoolaege et al., Nucl. Fusion 61, 076006 (2021), [text](https://pure.mpg.de/rest/items/item_3325255_5/component/file_3357083/content): shine-through, charge exchange and orbit losses subtracted, radiation not
2. [Manual of the ITPA profile database](https://web.archive.org/web/2015/http://tokamak-profiledb.ccfe.ac.uk/DOCS/PDBMAN/pdbman.html)
3. ITER-FEAT design progress report, June 2000, Table 2.2-1, [archived copy](https://web.archive.org/web/2005/http://fire.pppl.gov/iterfeat_desprog.pdf)
4. Hawryluk, [PPPL-3234](https://bp-pub.pppl.gov/pub_report/1997/PPPL-3234.pdf) (1997), Table IV
5. Keilhacker et al., JET-P(98)36, Tables II and III, [archived copy](https://web.archive.org/web/2020/http://www.euro-fusionscipub.org/wp-content/uploads/2014/11/JETP98036.pdf)
6. Dinklage et al., Fusion Sci. Technol. 51, 1 (2007), [preprint](https://pure.mpg.de/rest/items/item_2142852_1/component/file_2142851/content)
7. Wurzel and Hsu, Phys. Plasmas 29, 062103 (2022), [arXiv:2105.10954](https://arxiv.org/abs/2105.10954), (14) and (15)
8. Bannmann et al., Phys. Rev. E 114, 015201 (2026), Tables I and II, [text](https://www.osti.gov/servlets/purl/3388789)

No code was read for the module.
