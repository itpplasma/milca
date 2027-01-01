# Fuel mixtures

How much power, which neutrons and which ash does a plasma with any mixture of H, D, T and He-3 produce?

## Equations

$a_j$ amounts of H, D, T and He-3 in any common unit, $x_j=a_j/\sum_ka_k$ their shares of the fuel ions, $Z_j$, $A_j$ charge and mass,
$\overline{g}=\sum_jx_jg_j$, $n_e$ electron density, $h$ and $c$ helium-4 and impurity ions per electron, $Z$ the charge of the impurity. Charge neutrality gives the fuel ions per electron

$$f=\frac{1-2h-Zc}{\overline Z},\qquad Z_{\rm eff}=f\,\overline{Z^2}+4h+Z^2c,\qquad \sum_i\frac{n_iZ_i^2}{n_eA_i}=f\,\overline{Z^2/A}+\frac{4h}{4.0026}+\frac{Z^2c}{A_Z}. \tag{F1}$$

| $k$ | Reaction | Pairs $p_k$ | $E_k$ [keV] | Charged products [keV] |
|---|---|---|---|---|
| 1 | D + T → He-4 + n | $x_Dx_T$ | 17590 | 3520 |
| 2 | D + D → He-3 + n | $x_D^2/2$ | 3269 | 820 |
| 3 | D + D → T + p | $x_D^2/2$ | 4033 | 1011, 3022 |
| 4 | D + He-3 → He-4 + p | $x_Dx_{He3}$ | 18353 | 3712, 14641 |

$$R_k=f^2n_e^2\,p_k\,\langle\sigma v\rangle_k(T_i),\qquad P_{\rm fus}=\sum_kR_kE_k,\qquad \text{births of He-4}=R_1+R_4. \tag{F2}$$

$\langle\sigma v\rangle_k$ and the cross sections are the fits of Bosch and Hale [1]. All charged products heat the plasma, each with its own critical energy in the profiles [(P3)](profile-transport.md),
where $h$ is an input. The [operating map](operating-map.md) takes $h$ from (O2) with the births of (F2).

Only ratios of $a_j$ count, so the derivatives obey $\sum_j\partial/\partial\ln a_j=0$.

| Assumed or dropped | Size |
|---|---|
| same mixture at all radii | fuelling by pellets and by gas mixes differently, not estimated |
| $f_\alpha$ of the alpha particle for all charged products | protons of 3 and 14.6 MeV have wider orbits, so D-D and D-He3 heating is an upper bound |
| further reactions of tritons and He-3 from D-D while they slow down | at most one D-T reaction per triton |
| T-T, T-He3, He3-He3 | not fitted in [1] |
| alpha particle of 3520 keV as in the tables | 1.2 % below the 3561 keV of two bodies with the nuclear masses |

## Programs

Without amounts both programs hold equal parts of D and T with reaction 1 alone.

| Program | Input |
|---|---|
| `operating_map` | `given_value` of `hydrogen_amount`, `deuterium_amount`, `tritium_amount`, `helium3_amount`. `ion_mass` of the confinement law must agree within 0.05 |
| `profile_transport` | `model%amount = H, D, T, He-3`, `model%helium` for $h$. `model%zeff` counts the helium |

Both print the reactions of each channel, the power of the neutrons and the ledger, with derivatives in the amounts. 2000 best points take half as much
time again with given amounts as without.

## Verification

Test `fuel_mixture`.

| Case | Reference | Deviation |
|---|---|---|
| $\langle\sigma v\rangle_k$, 2 to 50 keV | Table VIII of [1], four digits | 3e-4 |
| $\sigma_k$, 30 to 300 keV | Table V of [1], four digits | 2e-4 |
| average of $\sigma_k$ over a Maxwellian, 5 to 50 keV | $\langle\sigma v\rangle_k$, another fit to the same data | 0.8, 1.1, 1.9, 3.3 % for $k=1$ to 4, errors of the fits 2.1 to 4.5 % |
| jump between both fits of reaction 4 at 900 keV | 3.4 % from the two deviations printed in [1] | 3e-4 |
| $E_k$ and charged products | two bodies with the nuclear masses of CODATA 2018 | 1 keV, the alpha particle of D-T 41 keV |
| 0-D balance of H, D, T, He-3, ash and an impurity: $h$, $f$, $Z_{\rm eff}$, $W$, powers, rates | hand calculation with Table VIII | 2e-5 to 2e-4 |
| the same plasma in the profile solver | 0-D balance | 2e-7 |
| D and T in equal parts | map without amounts and D-D by hand | 1.5e-7 of the fusion power |
| balances of charged particles, neutrons and nuclei in the [ledger](power-ledger.md) of both programs | 0 | 1e-12 |
| derivatives in the amounts | central differences | 1e-8 |

## Comparison with open codes

[Script, versions and table](../benchmarks/fuel-mixture/README.md), 3 to 80 keV.

| Quantity | Code | MILCA over code |
|---|---|---|
| $\langle\sigma v\rangle_k$ | PROCESS, cfspopcon, same fits | 1.0000 |
| $\langle\sigma v\rangle_k$ | cfspopcon, fits of Hively (1977) to older data | 0.96 to 1.10 |
| power of D-T, D-He3 | PROCESS | 1.0000 |
| power of both D-D branches | cfspopcon | 1.0003 |
| power of D-D to n, to p | PROCESS | 0.93, 1.09 at 20 keV |

Codes with the same fits check the coefficients and nothing else. The older fits lie outside of the error stated in [1] for D-T (3 %) at 3 to 10 keV and for
D-D (6 %) at 3 and 80 keV.
PROCESS weights the rate of each D-D branch with the branching ratio again, where identical nuclei need $1/2$. With $1/2$ it agrees to 1e-4.

## Limits

- Measured neutron rates contain beam-target reactions. They are compared for [JET and TFTR](beam-fusion.md#comparison-with-discharges).
- D-He3 stays within its fit from 0.5 to 190 keV, the others from 0.2 to 100 keV.
- The fits differ from a newer evaluation by up to 3.0 % for D-T, 6.7 % for D-D and 7.5 % for D-He3 ([comparison](nuclear-reactions.md#accuracy-of-the-reactivities)).

## Sources

1. H.-S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992), Tables IV to VIII
2. L. M. Hively, Nucl. Fusion 17, 873 (1977), as coded in cfspopcon
