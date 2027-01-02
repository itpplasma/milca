# Neutral beams

Where are the atoms of a neutral beam ionised in a tokamak or stellarator, how much crosses the plasma, and which heating, pressure,
current and torque do the slowing-down ions give?

## Attenuation

Atoms of energy $E$ and mass number $A_b$ fly along a straight line, $l$ the length on it. $n_e$ and $T_e$ are the density and temperature of
the electrons, $\sigma$ the effective stopping cross section. The part $N$ of the atoms that is left follows

$$\frac{dN}{dl} = -n_e\sigma N,\qquad N(l) = \exp\Big(-\int_0^l n_e\sigma\,dl'\Big),\qquad f_{st} = N(L), \tag{1}$$

with the shine-through $f_{st}$ after the path $L$ in the plasma. A line that leaves the plasma on the inside of the torus can meet it a second time. With `wall_file` every passage in front of the
wall counts. Without it the column of the torus is taken to stand there and only the first one counts. $\sigma$ is the fit of Suzuki et al. [1] with
$\varepsilon = \ln(E/A_b)$ in keV, $N_{19} = n_e/10^{19}\,\mathrm m^{-3}$ and $U = \ln T_e$ in keV:

$$\sigma_H = \frac{A_1}{E/A_b}(1 + A_2\varepsilon + A_3\varepsilon^2)\big\{1 + [1 - e^{-A_4N_{19}}]^{A_5}(A_6 + A_7\varepsilon + A_8\varepsilon^2)\big\}
(1 + A_9U + A_{10}U^2)\,10^{-20}\,\mathrm m^2, \tag{2}$$

$$\sigma = \sigma_H\big[1 + (Z_{\rm eff} - 1)S_Z\big],\qquad S_Z = \sum_{i=1}^3\sum_{j=1}^2\sum_{k=1}^2 B_{ijk}\,\varepsilon^{i-1}(\ln N_{19})^{j-1}U^{k-1}. \tag{3}$$

- $Z_{\rm eff}$ is the effective charge, from hydrogen ions and one impurity: He, Be, B, C, N, O or Fe. $A$ is linear in the mass of the hydrogen ions.
- The paper has one set of coefficients below and one above 100 keV per mass number. They differ by 2 % there. A smooth blend over 90 to 110 keV replaces the jump.
- Beyond the range of the fit in $n_e$ and $T_e$ the value at its end is used.
- The paper prints the same column of $B$ for Li and Be below 100 keV. Li is left out.

With $\xi = v\cdot B/(vB)$ of the line and the radius of tangency $R_t$, which is constant on a straight line, the births in a shell of the flux
label $\rho$ and their moments are

$$S_k = \frac{P_b}{E}\int_{\rho\in k}\{1,\ \xi,\ P_2(\xi),\ R_t\}\,(-dN),\qquad P_2 = \tfrac12(3\xi^2 - 1), \tag{4}$$

summed over the energies $E$, $E/2$, $E/3$ with their shares of the power $P_b$ and over the lines of a Gaussian beam. $\rho$ is the root of
the normalised toroidal flux of any nested equilibrium. The sum over the shells and $f_{st}$ is 1 to rounding.

$$\frac{dN}{dp} = -N\int_0^l\frac{\partial(n_e\sigma)}{\partial p}\,dl' \tag{5}$$

gives the derivatives in the inputs $p$: factors of $n_e$ and $T_e$, $Z_{\rm eff}$, $E$ and a factor of $\sigma$.

## Slowing down

The ions have the charge $Z_b = 1$, mass $m_b$, speed $v$ and $v_0$ at birth. $m_e$, $m_i$, $n_i$, $Z_i$ are the masses of electrons and ions and the density and charge of the ions,
$\ln\Lambda_e$ and $\ln\Lambda_i$ the Coulomb logarithms. For $v_{ti}\ll v\ll v_{te}$, the thermal speeds of ions and electrons,

$$\frac{dv}{dt} = -\frac{v^3 + v_c^3}{\tau_sv^2},\qquad
\tau_s = \frac{3(2\pi)^{3/2}\varepsilon_0^2m_bT_e^{3/2}}{\sqrt{m_e}\,Z_b^2e^4n_e\ln\Lambda_e}, \tag{6}$$

$$v_c^3 = \frac{3\sqrt\pi}{4}\Big(\frac{2T_e}{m_e}\Big)^{3/2}m_e\sum_i\frac{n_iZ_i^2\ln\Lambda_i}{m_in_e\ln\Lambda_e},\qquad x = \frac{v_0}{v_c}, \tag{7}$$

$$\ln\Lambda_i = \ln\frac{\sqrt{\varepsilon_0T_e/(n_ee^2)}}{\max\big(Z_bZ_ie^2/(4\pi\varepsilon_0m_rv_0^2),\ \hbar/(2m_rv_0)\big)},\qquad m_r = \frac{m_bm_i}{m_b + m_i}, \tag{8}$$

$$\frac{dP_l}{dt} = -\frac{l(l+1)}{2}\,\kappa\,\frac{v_c^3}{\tau_sv^3}\,P_l,\qquad
\kappa = \frac{\sum_in_iZ_i^2\ln\Lambda_i}{m_b\sum_in_iZ_i^2\ln\Lambda_i/m_i}. \tag{9}$$

The mean Legendre polynomials $P_l$ of the pitch decay by scattering at the ions. One ion gives the ions of the plasma the share

$$G = \frac{2}{x^2}\int_0^x\frac{y\,dy}{1+y^3}
= \frac{2}{x^2}\Big[\frac16\ln\frac{1-x+x^2}{(1+x)^2} + \frac{1}{\sqrt3}\Big(\arctan\frac{2x-1}{\sqrt3} + \frac\pi6\Big)\Big] \tag{10}$$

of its energy and rests after $\tau_s\ln(1+x^3)/3$. With $y = v/v_0$ and $D = y^3(1+x^3)/(1+x^3y^3)$ the moments over its life are

$$J = \int_0^1\frac{x^3y^3}{1+x^3y^3}D^{\kappa/3}dy, \tag{11}$$

$$K = \int_0^1\frac{x^3y^4}{1+x^3y^3}D^{\kappa}dy. \tag{12}$$

Per shell, with the moments $S^{(0)}, S^{(1)}, S^{(2)}$ of (4), volume $V$, parallel and perpendicular pressure $p_\parallel$, $p_\perp$:

$$P_e = S^{(0)}E(1-G),\qquad P_i = S^{(0)}EG, \tag{13}$$

$$W_0 = \tfrac12P_e\tau_s,\qquad W_2 = S^{(2)}E\tau_sK, \tag{14}$$

$$p_\parallel V = \tfrac23W_0 + \tfrac43W_2,\qquad p_\perp V = \tfrac23W_0 - \tfrac23W_2, \tag{15}$$

$$j_fV = Z_be\,v_0\tau_sJ\,S^{(1)},\qquad j = j_f\Big[1 - \frac{Z_b}{Z_{\rm eff}}(1 - L_{31})\Big], \tag{16}$$

$$I_k = \frac{j}{\langle B^2\rangle^{1/2}}\,\Delta\Phi_k,\qquad \text{torque} = m_bv_0\,S^{(R_t)}. \tag{17}$$

$j_f$ is the parallel current density of the fast ions and $j$ that with the electrons, which follow the ions unless they are trapped [2]. $L_{31}$ is the
coefficient of the [bootstrap current](bootstrap-current.md) with its trapped fraction and collisionality. $\Delta\Phi_k$ is the toroidal flux in the shell.
The torque is given in axisymmetric fields. A stellarator damps the flow by its viscosity.

The table `profiles_file` also holds the reactions of the beam ions with the hydrogen ions of the plasma, (3) of [beam fusion](beam-fusion.md#equations) for each energy. The target
density is what $Z_{\rm eff}$ and the density of the fast ions leave. `ion_mass` names the isotope, and a mean mass between two of them gives no reactions.

Dropped terms:

- Orbits, followed in [`alpha_orbits`](fast-ions.md#orbits) from the births of this program: an ion here slows down on the surface of its birth and keeps its pitch apart from (9). Losses are missing. The program gives the share of ions born on trapped orbits
  and the current without them.
- Charge exchange of the fast ions with neutrals of the edge, also there.
- Diffusion in energy and the temperature of the ions: an ion ends with $\tfrac32T$, which $P_i$ contains. The program counts it as an error of $P_i$.
- The order $v^2/v_{te}^2$ of the friction on electrons, $-\tfrac35v^2/v_{te}^2$: 1 % at 200 keV per deuteron and 3 keV.

## Analytical limits

Test program `test_neutral_beam`, proofs in `gen/gen_neutral_beam.f90`.

| Limit | Result | Error |
|---|---|---|
| uniform slab | $f_{st} = e^{-n_e\sigma L}$ for each energy, births from differences of exponentials | $10^{-6}$ and $10^{-4}$ in a torus of aspect ratio 100 |
| line through the hole of a torus, uniform plasma | both passages with the length from the geometry, one where the wall stands between them | $10^{-6}$ for the shine-through and its slope, $10^{-3}$ for the births of the second passage |
| steady distribution | $f = S\tau_s/[4\pi(v^3+v_c^3)]$ solves $\nabla_v\cdot(\dot vf) = 0$ | proved |
| (10) to (12) | motion of one ion by Runge-Kutta steps, 5 keV to 5 MeV | $10^{-6}$ |
| $Z_{\rm eff} = Z_b = 1$, no trapped electrons | $j = 0$, full shielding | $10^{-9}$ |
| all electrons trapped, no collisions | $L_{31} = 1$, $j = j_f$ | $10^{-12}$ |
| uniform field | $I = j_f\times$ area | $2\times10^{-3}$ at aspect ratio 100 |
| pressures | $p_\parallel - p_\perp = 2W_2/V$ in a uniform plasma | $2\times10^{-3}$ |
| conservation | $P_e + P_i + f_{st}P_b = P_b$, births, torque $= m_bv_0R_tP_b(1-f_{st})/E$ | $10^{-12}$ |
| derivatives | all outputs in all inputs against differences | $10^{-6}$ |
| reactions of D in T at 2 keV, 100 and 50 keV | integral over the energy with the cross section in the centre of mass | $10^{-3}$ |
| heat and reactions in each shell of a D-T plasma | beams of [`profile_transport`](beam-fusion.md) with the same births | $5\times10^{-5}$, 0.9 % with carbon at $Z_{\rm eff}=1.8$, whose own Coulomb logarithm `profile_transport` replaces by that of the fuel |
| symmetry | one plane against three dimensions, both handednesses, reversed field, a field period further | $10^{-7}$ |

## Comparison with the exact collision operator

The exact Fokker-Planck coefficients of a Maxwellian (`milca_rosenbluth_reference`) against (6) and (7), deuterons in deuterium at 3 keV:

| Energy in keV | Friction on electrons | Net loss to electrons | Net loss to ions |
|---|---|---|---|
| 50 | 0.998 | 0.908 | 1.000 |
| 100 | 0.995 | 0.950 | 1.000 |
| 200 | 0.989 | 0.967 | 1.000 |

The net loss to electrons is lower by the returned $3T_e/2E$, and the ion lives longer. Over its whole life until it has $\tfrac32T$, from the backward equation of the energy with
diffusion (`over_life` in `test/support/fast_ion_life.f90`), electrons receive $P_e$ of (13) and ions $P_i$ less $\tfrac32T$ per ion:

| $E$, $T$ in keV | Heat of electrons, ions over $E$ | (13) less $\tfrac32T$ from the ions, over that |
|---|---|---|
| 36, 3 | 0.131, 0.744 | 1.000, 1.000 |
| 75, 3 | 0.280, 0.660 | 1.004, 0.998 |
| 75, 0.5 | 0.742, 0.249 | 1.003, 0.992 |

## Comparison with BEAMS3D

BEAMS3D [3] (STELLOPT, MIT licence) follows particles and uses the same fit. Its benchmark: circular tokamak, $R = 10$ m, minor radius 1 m, hydrogen.
[Script and versions](../benchmarks/neutral-beams/README.md).

| Beam | $f_{st}$ in % MILCA | BEAMS3D | Births, MILCA over BEAMS3D for $\rho > 0.1$: median, scatter |
|---|---|---|---|
| radial, 60 keV | 33.6 | 34.0 | 1.04, 0.05 |
| radial, 30 keV | 17.3 | 17.3 | 1.01, 0.06 |
| radial, 20 keV | 10.5 | 10.9 | not published |
| tangential, 60 keV | 0.325 | 0.317 | 1.00, 0.05 |
| tangential, 30 keV | 0.010 | 0.006 | 1.00, 0.02 |

The scatter is that of the particles of BEAMS3D.

## Comparison with experiments

| Device | Quantity | Points | Measured over calculated | Grade |
|---|---|---|---|---|
| JT-60U tokamak [4] | $f_{st}$ of 0.05 to 0.5, 350 keV hydrogen, $n_eL = 0.7$ to $2.8\times10^{20}$ m⁻² | 8 | median 1.25, 0.99 to 1.55 | experiment, comparison |
| the same | $\ln f_{st}$, that is $\sigma$ | 8 | median 0.88, 0.77 to 1.01 | |
| W7-X stellarator [5] | $f_{st}$ = 10.7 % by calorimetry, 47 keV hydrogen | 1 discharge | 1.13 | weak |
| the same | $f_{st}$ = 6.8 % on average over a pulse, 54 keV | 1 discharge | 0.7 at the start, 1.5 at the end | weak |
| JT-60U [4] | driven current 220 kA at 330 keV, 4.5 keV | 1 discharge | 0.65 | weak |
| JT-60U [6] | driven current 1 MA at 84 % of the steady state, 360 keV, 10 keV | 1 discharge | 0.85 | weak |

- JT-60U shine-through: $Z_{\rm eff}$ of 1.3 to 2.2 is printed only as a range. The ratios are for 1.75. Five points lie between the values for 1.3 and 2.2, three up to 8 % above.
- W7-X: sources 7 and 8 with 11.3 and 7.6 % for the first discharge. The code FIDASIM gives 12.2 and 10.7 % without and with plasma outside of the last surface. The equilibrium is that of another
  discharge. The mean pitch of the births, 0.34 and 0.50, agrees with the published centres 0.3 and 0.5 [7].
- JT-60U current: minor radius, elongation, path and profile shapes are assumed, $Z_{\rm eff} = 3$. Other choices change the current by factors of 0.45 to 1.3. The codes of the authors
  give 270 kA for the first case, 1.2 times the measured current. For a third discharge they calculate 608 kA, MILCA 587 kA.
- TJ-II contradicts a model without charge exchange: up to 70 % of the available power is lost by it, and the measured currents of four beam configurations are
  0.3 to 0.95 of those calculated by the authors [8]. No public equilibrium was found, and the case was not run.
- DIII-D [9]: the attenuation constant $3.3\times10^{-20}$ m² at 75 keV deuterium is 0.7 of $\sigma$ for the full energy if the line density is that of the beam path.
  The report does not say so, and the value is not used.

No parameter was adjusted to these data. The error of $\sigma$ in the program is 15 %, the upper end of the accuracy of 10 to 15 % that Janev et al. [10] state for the atomic data.
It covers the median of JT-60U.

## Range of validity

| Assumption | Fails |
|---|---|
| (2), (3) | below 10 keV and above 10 MeV per mass number, more than one impurity |
| $v_0\ll v_{te}$ | 1 MeV beams at 5 keV: (6) is 3 % too fast at birth |
| births slow down on their surface | banana width comparable to the minor radius: small tokamaks, low current, trapped births |
| no losses | stellarators with unconfined trapped ions, high density of neutrals |
| steady state | pulses shorter than $\tau_s$ |
| classical collisions | instabilities driven by the beam, which cost up to 7 % of the current in one JT-60U discharge [6] |

## Open points

- Orbits and prompt losses from the drift orbits of MILCA, charge exchange with a neutral density.
- Derivatives in the position and direction of the beam and in the equilibrium.
- $L_{31}$ has an infinite slope in $Z_{\rm eff}$ at 1. That term of the derivative is left out there.

## References

Read in full or in the parts cited.

1. S. Suzuki et al., Plasma Physics and Controlled Fusion 40 (1998) 2097, [doi](https://doi.org/10.1088/0741-3335/40/12/009)
2. S. A. Lazerson et al., Nuclear Fusion 61 (2021) 096005, eq. 6, [doi](https://doi.org/10.1088/1741-4326/ac0771)
3. S. A. Lazerson et al., Nuclear Fusion 60 (2020) 076020, [doi](https://doi.org/10.1088/1741-4326/ab8e61)
4. O. Naito et al., Europhysics Conference Abstracts 22C (1998) 1182, [paper](https://info.fusion.ciemat.es/OCS/EPS1998/WEB/98ICPP_W/E020PR.PDF)
5. A. Spanier, master thesis, IPP report 2021-06, tables 4.6 and figure 4.14, [report](https://pure.mpg.de/pubman/item/item_3282133)
6. T. Oikawa et al., Nuclear Fusion 41 (2001) 1575, [doi](https://doi.org/10.1088/0029-5515/41/11/307), read as the conference paper of 2000
7. S. Äkäslompolo et al. (2019), [arXiv:1906.02434](https://arxiv.org/abs/1906.02434)
8. C. Mulas et al., Nuclear Fusion 63 (2023) 066026, [doi](https://doi.org/10.1088/1741-4326/acca92)
9. J. Riggs et al., report GA-A22150 (1995)
10. R. K. Janev, C. D. Boley and D. E. Post, Nuclear Fusion 29 (1989) 2125, [doi](https://doi.org/10.1088/0029-5515/29/12/006)
