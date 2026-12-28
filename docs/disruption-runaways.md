# Current quench and runaway electrons

After a thermal quench the plasma is cold and its resistance large. The current decays within milliseconds to tenths of a second and induces a
toroidal electric field that can turn part of the current into relativistic electrons. The model gives the quench time, the runaway current and
the loop voltage, with derivatives and error bars, on the surfaces of any nested equilibrium.

`current_quench` ([input](../doc/user/mhd/disruption-runaways.md)) is the program, `milca_runaway_rates` has the local laws and
`milca_current_quench` the radial equations.

## Equations

$s$ is the normalised toroidal flux, $S(s)$ the cross-section, $I$ the enclosed current, $j = dI/dS$ the current density, $j_r$ the part of
runaway electrons, $T$ the common temperature of electrons and ions, and $A = \int_0^t E\,dt$ the consumed poloidal flux over $2\pi R$. Ampère's
law with fixed surfaces and Ohm's law give

$$I(s, t) = I(s, 0) + c(s)\,\frac{\partial A}{\partial s}, \tag{1}$$

$$\frac{\partial A}{\partial t} = E = \frac{j - j_r}{\sigma(T)}, \tag{2}$$

$$\frac{\partial j_r}{\partial t} = \left(\Gamma(E, T) - \frac1{\tau_r}\right) j_r + e c\,(\dot n_\mathrm{D} + \dot n_\mathrm{T} + \dot n_\mathrm{C}), \tag{3}$$

$$\tfrac32 (n_e + n_H + n_Z)\,\frac{\partial T}{\partial t} = (j - j_r)E - n_e n_Z L_Z(T) + \frac{1}{S'}\frac{\partial}{\partial s}\left(\mu_0 c\,n_e\chi\,\frac{\partial T}{\partial s}\right). \tag{4}$$

$n_e = n_H + \langle Z\rangle n_Z$ for hydrogen and one impurity. $\sigma$ is the conductivity of Spitzer, $L_Z$ the radiated power per ion and
electron, $\Gamma$ the avalanche rate and $\dot n$ the sources by the Dreicer mechanism (D), tritium decay (T) and Compton scattering (C) of
electrons that move with the speed of light $c$. $\tau_r$ is their confinement time, infinite by default. The steps from the kinetic and fluid equations drop

- the inertia of the electrons in Ohm's law, $\nu_{ei}\tau_{CQ} \gg 1$,
- the trapped particles in $\sigma$, since the collision frequency at 5 eV is far above the bounce frequency,
- bremsstrahlung of hydrogen, below 1e-4 of the line radiation at 5 eV,
- the variation of $R$ and $B$ on a surface, of order $(a/R)^2$,
- the collisional heating of the plasma by runaway electrons.

**Surfaces.** $\psi$ is the toroidal flux over $2\pi$, $\rho = \sqrt s$, $S_{11}$ and $G$ the averages (C4) and (C2) of
[current diffusion](current-diffusion.md), $V' = dV/d\psi$. The transform changes by $\Delta\iota = R\,\partial_s A/\psi_s$ and the
enclosed current by $(2\pi/\mu_0)\,\psi_\rho S_{11}\Delta\iota$, so that

$$c(s) = \frac{2\pi R}{\mu_0}\left|\frac{\psi_\rho S_{11}}{\psi_s}\right|, \qquad \frac{dS}{ds} = \frac{2\pi|\psi_s|}{B}, \qquad
R^2 = \frac{|G|\,V'}{4\pi^2}, \qquad B^2 = \frac{4\pi^2|G|}{V'}. \tag{5}$$

The geometry enters only through these averages. Axisymmetric and quasi-symmetric fields need no separate code, field periods reduce the
domain of the averages. For ellipses of elongation $\kappa$

$$c = \frac{2\pi}{\mu_0}\left(\kappa + \frac1\kappa\right) s. \tag{6}$$

**Wall.** Between plasma and a conducting wall at $b$, $c$ stays constant in $\ln r$. The wall current $I_w$ closes the flux,
$\tau_w \dot A_b = L_o (I_0 - I) - A_b$, with $L_o = (\mu_0/2\pi)(\ln(8R/b) - 2)$ and $\tau_w = L_o/R_w$. $\tau_w \to \infty$ is the ideal wall $A_b = 0$.

**Heat loss.** $\chi = \chi_\perp + \chi_{st}$. $\chi_\perp$ is an input, 1 m^2/s by default, the value of the calculations [11] and [20] for ASDEX Upgrade. In a field that is
stochastic with $\delta B/B$ everywhere, electrons that stream over the length $L$ carry the energy flux of a Maxwellian without net current, and collisions limit it as in
Braginskii's conductivity:

$$\chi_{st} = \left(\frac{\delta B}{B}\right)^2\left(\frac1{\chi_f} + \frac1{\chi_c}\right)^{-1},\qquad \chi_f = \frac{2}{\sqrt\pi}\sqrt{\frac{2T}{m_e}}\,L,\qquad
\chi_c = 3.16\,\frac{T\tau_e}{m_e},\qquad L = \pi R. \tag{4a}$$

The surface average of $|\nabla s|^2$ is taken as that in $c$, exact up to $(a/R)^2$. $T = 1$ eV at the edge. (4a) holds for $\delta B/B$ below about 0.01, where the
field lines decorrelate within $L$. Calculations of thermal quenches use 0.0004 to 0.004 [21] and 0.0019 to 0.0032 [22], nonlinear MHD gives up to 0.01 [21]. The same field
removes the runaway electrons, see (7a).

**Avalanche.** Hesslow et al. [1], (14), within 20 % of kinetic calculations:

$$\Gamma = \frac{e}{m_e c \ln\Lambda_c}\,\frac{n_e + n_b}{n_e}\,\frac{E - E_\mathrm{eff}}{\sqrt{4 + \bar\nu_s(p_*)\bar\nu_D(p_*)}},\qquad
p_*^4 = \frac{\bar\nu_s(p_*)\,\bar\nu_D(p_*)}{(E/E_c)^2}. \tag{7}$$

$n_b$ is the density of bound electrons, $\bar\nu_s$ and $\bar\nu_D$ are the frequencies of friction and pitch-angle scattering with
partially screened nuclei [2], $E_c = n_e e^3\ln\Lambda_c/(4\pi\varepsilon_0^2 m_e c^2)$ the critical field of the free electrons [3] and $E_\mathrm{eff}$
the effective critical field with bound electrons, synchrotron radiation and bremsstrahlung [4], (23), (24). $\ln\Lambda_c = \ln\Lambda + \frac12\ln(m_ec^2/T)$.

Near the critical field (7) gives 0.3 to 0.4 of the growth of the [kinetic equation](runaway-kinetics.md#results). The model multiplies it for $x = E/E_\mathrm{eff} - 1 > 0$ by
$1 + 0.42\,x/(x^2 + 0.07^2)$, fitted to the kinetic equation, and is then within 0.79 to 1.38 of it.

**Dreicer mechanism.** The kinetic equation at the densities of the case gives the rate on 7 fields from 0.012 to 0.05 Dreicer fields, 30 temperatures from 1 to 300 eV and 3
mixtures. The model interpolates its ratio to the rate of Connor and Hastie [3], which holds for complete screening. The ratio is 0.3 to 0.0001 with impurities. The error is 40 %. The
bulk has to be steady, which takes some collision times at the critical momentum, microseconds at 5 eV.

**Other sources.** Tritium decays and Compton scattering above $p_*$ as in Vallhagen et al. [5], photon spectrum of [6].

**Radiation and charge.** Fits of Mavrin [8] in `milca_edge_cooling_rate`. The model blends their jumps between temperature ranges, up to 33 %, over
0.2 decades and continues them below 1 eV as power laws.

**Start.** The [kinetic equation](runaway-kinetics.md) of a cooling $T_0(s)\,e^{-t/\tau_{TQ}}$ at constant $j$ gives $j_r(s, 0)$ on six surfaces. The
impurity mixes in with the cooling. A second factor is the share that survives a stochastic field.

**Losses.** In a field that is stochastic with $\delta B/B$ everywhere, the slowest decay in a cylinder has

$$\tau_r = \frac{a^2}{x_1^2\,\pi c\,qR\,(\delta B/B)^2}. \tag{7a}$$

The orbit of a passing electron of momentum $p$ leaves its surface by

$$\delta_r = \frac{p}{eB}\,\frac Rr\sum_{m,n}\frac{m\,b_{mn}}{m\iota - n},\qquad \frac1B = \frac1{B_0}\Big(1 - \sum b_{mn}\cos(m\theta - n\varphi)\Big), \tag{7b}$$

which is $qp/(eB)$ in a tokamak and in quasi-axisymmetry and $p/(eB(N - \iota))$ in quasi-helical symmetry. Electrons closer to the edge than $\delta_r$ are lost. At 20 MeV
this is 8 cm for $q = 3$ in ASDEX Upgrade, 4 cm in ITER, 2 cm in HSX at 1 T. A layer of this width at the edge carries little of $j_r$, and the model leaves it out. The
guiding-centre code of MILCA follows relativistic electrons with the mass $\gamma m_e$, exact without electric potential (test `boozer_orbit_relativistic`, 0.4 %).

## Limits

1. *No runaway electrons, uniform $\sigma$, wall at $a$.* (1), (2) and (6) are $\mu_0\sigma\,\partial_t A = \frac{1+\kappa^{-2}}{2}\,\frac1r\partial_r r\partial_r A$, with the slowest solution
   $$I \propto \exp\left(-\frac{x_1^2\,(1 + \kappa^{-2})}{2\mu_0\sigma a^2}\,t\right),\qquad J_0(x_1) = 0,\ x_1 = 2.405. \tag{8}$$
2. *Complete screening.* $\bar\nu_s = 1$, $\bar\nu_D = 1 + Z$, $n_b = 0$, $E_\mathrm{eff} = E_c$ turn (7) into the rate of Rosenbluth and Putvinski [9], and with (2)
   $$\ln\frac{j_r}{j_r(0)} = \frac{e\,(A - E_c t)}{m_e c\ln\Lambda_c\sqrt{5 + Z}}. \tag{9}$$
3. *Largest gain.* $A$ is at most the flux of the whole current. For uniform $j$ and an ideal wall, on the axis,
   $$A_\mathrm{max} = \frac{\mu_0 I_0}{4\pi}\,\frac{2}{\kappa + 1/\kappa}\left(1 + 2\ln\frac ba\right),\qquad
   \ln G = \frac{I_0}{I_A}\,\frac{2}{\kappa + 1/\kappa}\,\frac{1 + 2\ln(b/a)}{\ln\Lambda_c\sqrt{5+Z}},\quad I_A = \frac{4\pi m_e c}{\mu_0 e} = 17\ \mathrm{kA}. \tag{10}$$
4. *Threshold.* $\Gamma < 0$ for $E < E_\mathrm{eff}$. A plateau of runaway electrons decays at $E \approx E_\mathrm{eff}$.
5. *Energy.* From (1) and (2), Joule heat, work on the runaway electrons and heat of the wall equal the loss of $\int I^2/(2c)\,ds + \frac12 L_o(I + I_w)^2$.

## Solution and derivatives

Finite volumes of equal size in $s$, time integration by TR-BDF2 with its embedded error estimate and Newton's method on a banded matrix. (1)
holds exactly in the discrete equations. Derivatives in 18 inputs come from the implicit function theorem at the solution of every stage, $p_*$
included. 50 cells take 0.4 s, the table of the Dreicer rate 4 to 10 s.

| Test `current_quench_*` | Reference | Deviation |
|---|---|---|
| `decay`, $\kappa = 1$ and 1.8, 80 cells | (8) with the resistivity of Braginskii | 5e-4 |
| `diffusion`, 100 cells | `milca_current_diffusion` on the chart of a cylinder | 6e-5 of $I_0$ |
| `gain` | (9), (10), factor 0.8 at $\kappa = 2$ | 2e-5, 1 %, exact |
| `energy` | limit 5, with wall | 2e-7 |
| `threshold`, $n_Z/n_H$ = 0.1, 1, 10 | direct minimum of the force balance (21), (22) of [4] | -0.2, 5, 9 % |
| `friction` | friction of the relativistic Beliaev-Budker operator of MILCA at 200 $m_ec$ | 3e-4 |
| `sources` | spectrum of the decay and Klein-Nishina cross-section by the midpoint rule | 1e-3 |
| `conduction` | decay of $T$ at constant $\chi$, both limits of (4a) | 1e-4, 2e-4, 1 % |
| `derivative` | differences with the same time steps, 72 derivatives | 6e-7 |
| `surfaces` | cylinder and its helically twisted 3D chart, one field period and the whole torus | 1e-6 |

## Comparison with other calculations

Cylinder of 6.2 m and 2 m, wall at 2.15 m, 5.3 T, 15 MA, 1e20 m^-3 of hydrogen and of the impurity.
[Scripts](../benchmarks/disruption-runaways/README.md).

| Impurity, temperature, start | Quench time [ms], DREAM / MILCA | Runaway current [MA], DREAM / MILCA |
|---|---|---|
| Ne, 5 eV, 1000 m^-3 | 9.95 / 9.77 | 7.58 / 7.60 |
| Ar, 5 eV, 1000 m^-3 | 8.58 / 8.59 | 7.31 / 7.39 |
| Ne, 5 eV, Connor and Hastie | 11.05 / 10.79 | 8.73 / 8.79 |
| Ne, from (4), 1000 m^-3 | 11.4 / 12.7 | 7.21 / 6.99 |
| Ar, from (4), 1000 m^-3 | 4.10 / 4.02 | 7.92 / 8.03 |
| Ne, from (4), tritium and Compton | 5.67 / 6.87 | 9.01 / 8.84 |

DREAM [10] uses the same laws (3), (7) with its own code and ADAS atomic data, without the threshold term. MILCA uses the rate of Connor and Hastie and no heat loss here. The currents differ by up to 4 %. The
quench times differ by 2 % at fixed temperature and by up to 23 % with (4), where the atomic data enter.

- Hesslow et al. [1], table 2, 15 MA at 5 eV: 7.0 MA with partial and 1.1 MA with complete screening. MILCA: 6.6 and 1.0 MA.
- Vallhagen et al. [5], case 1 and 4, tritium and Compton sources: 6.7 and 3.7 MA. MILCA: 8.8 and 6.1 MA.
  DREAM with the inputs above gives 9.0 MA for case 1. For case 4 (8e18 m^-3 of neon, 8e20 m^-3 of hydrogen) the
  solver of DREAM did not converge. The cause of the lower published values was not found.

## Comparison with experiments

[Data and script](../benchmarks/disruption-runaways/README.md), nothing adjusted.

| Quantity | Discharges | MILCA over measurement | Grade |
|---|---|---|---|
| quench time, argon, ASDEX Upgrade [11], wall time 3 to 10 ms | 4 | 0.61 to 1.55, median 0.81 at 5 ms | C |
| quench time, argon, JET [12], from 100 eV | 2 | 1.0 and 1.5 at 1 m^2/s, 0.5 to 1.5 up to 100 m^2/s | C |
| runaway current, JET, without losses | 2 | 1.1 and more than 6 | D |
| runaway current, ASDEX Upgrade, hot tail | 4 | 0 to 2.7 for thermal quenches of 30 to 200 us | D |
| onset field in the flat top over $E_c$, TEXTOR, FTU, DIII-D [13] | 7 | measured/MILCA median 11.1, 7.2 to 11.6 | contradicts (3) |

Runaway current of ASDEX Upgrade [kA], wall time 5 ms, for the time $\tau_{TQ}$ of the thermal quench, which is not measured, no losses:

| Discharge | no hot tail | 30 us | 60 us | 100 us | 200 us | measured |
|---|---|---|---|---|---|---|
| 33108 | 0 | 464 | 256 | 71 | 1 | 240 |
| 34183 | 11 | 577 | 449 | 392 | 442 | 240 |
| 35649 | 1 | 560 | 413 | 289 | 337 | 210 |
| 35650 | 1 | 537 | 352 | 309 | 374 | 220 |

- With the flux behind the wall the model gives 1.1 to 2 times the measured current at 60 us, 0.3 to 1.6 at 100 us. Losses of up to half of the runaway electrons would remove the excess.
- The Dreicer mechanism with bound electrons gives at most 11 kA without a hot tail, where the rate of complete screening gave up to 118 kA.
- The increase from 100 to 200 us is the Dreicer mechanism during the longer cooling at constant current.
- Insulander Bjoerk et al. [11] need losses, since their thermal quenches convert more current. The quench time and the losses cannot be separated by the current alone.
- Argon density of ASDEX Upgrade: 20 % of the injected atoms, the assumption of [11].
- The avalanche has 1.8 e-folds in ASDEX Upgrade. The start value of $j_r$ decides these discharges, and it comes from the hot tail, and they do not test (7).

JET from 100 eV, the temperature to which stochastic field lines cool a plasma before radiation takes over [11]. Runaway current without losses and with (7a) of the same field:

| Discharge | $\chi_\perp$ [m^2/s] | $\delta B/B$ | Quench time [ms] | Runaway current [kA], confined | with losses |
|---|---|---|---|---|---|
| 79423, measured | | | 31 | 600 | |
| | 1 | 0 | 45 | 683 | |
| | 10 | 0 | 44 | 630 | |
| | 100 | 0 | 26 | 971 | |
| | 1 | 3e-4 | 44 | 681 | 0.2 |
| | 1 | 1e-3 | 44 | 733 | 0.1 |
| | 1 | 3e-3 | 51 | 525 | 0.1 |
| 81928, measured | | | 58 | below 70 | |
| | 1 | 0 | 59 | 445 | |
| | 100 | 0 | 29 | 893 | |

- Radiation at 100 eV is below the ohmic heating, and heat conduction decides the quench. 79423 agrees within a factor of 1.5 in time and 1.6 in current for any $\chi_\perp$ from 1 to 100 m^2/s.
- A stochastic field of 3e-4 during the whole quench removes all runaway electrons. The 0.6 MA of 79423 require that the surfaces heal, so that $\chi_{st}$ is limited to the thermal quench.
- 81928 has the measured quench time at 1 m^2/s and 445 kA instead of less than 70 kA. Losses are missing, as in ASDEX Upgrade.
- From 5 eV the field starts above 0.05 Dreicer fields, where the model does not hold. It then gives 2.8 ms and 1.5 MA. The program warns.
- 1.5 times the argon quenches within 11 ms, below the balance the plasma reheats. The argon density is known to about this factor.

- The Dreicer mechanism alone delays the visible [onset](runaway-kinetics.md#results) to 5 to 10 $E_c$ at 0.7 to 1.5 keV.
- Whistler waves scatter runaway electrons and explain part of the onset field [14]. (3) without waves gives the upper limit of the runaway current.
- **Quench time of ASDEX Upgrade.** Computed over measured time from the start to $|dI/dt| < 25$ kA/ms, the rule of [11], wall at 0.55 m [22]:

| Time constant of the wall | 33108 | 34183 | 35649 | 35650 |
|---|---|---|---|---|
| ideal | 0.61 | 0.68 | 0.55 | 0.61 |
| 10 ms | 0.71 | 0.71 | 0.61 | 0.67 |
| 5 ms | 0.91 | 0.86 | 0.68 | 0.75 |
| 3 ms | 1.55 | 1.21 | 0.99 | 1.10 |

  The wall has a few milliseconds [22], as long as the quench, so that the poloidal flux outside of it takes part. An ideal wall was the main error of the model. The rule of the
  measurement gives 1.4 to 1.6 times the time from 80 to 20 % over 0.6. Half the argon raises the time by 1.2, twice the argon lowers it by 1.3, and 30 % in $L_Z$ change it by 10 %.
- The ITER case below has 0.6 ms per m^2 of cross-section, the lower edge of the tokamak database [15] is 1.67 ms/m^2.
- No published stellarator quench with runaway electrons was found.

## Results

ITER, 1e20 m^-3 each of hydrogen (half tritium) and neon, 5.3 T, Compton photons 1e18 m^-2 s^-1
([input](../examples/disruption/iter.nml)):

| | Value | Numerical | Input | Laws |
|---|---|---|---|---|
| quench time [ms] | 7.7 | 0.6 | 2.0 | 1.5 |
| runaway current [MA] | 8.8 | 0.004 | 0.3 | 0.8 |
| loop voltage [kV] | 4.8 | 0.2 | 0.6 | 0.6 |

The errors of the laws are 30 % in $L_Z$, 10 % in $\sigma$, 20 % in $\Gamma$, 10 % in $E_\mathrm{eff}$ and 40 % in the Dreicer rate. The computed quench times of ASDEX Upgrade are 0.6 to 1.6
of the measured ones, which the program prints with its result.

Heat loss with $\chi_\perp$ up to 10 m^2/s or $\delta B/B$ up to 0.01 changes both by less than 0.1 %, since the radiation at 5 eV is far larger, and the Dreicer mechanism adds nothing.
With the hot tail of a thermal quench from 20 keV within 1 ms the runaway current is 9.5 MA, as tritium and Compton scattering already saturate the avalanche.

**Stellarators.** The gain follows from the poloidal flux of the net current, not from the external transform. In precise quasi-axisymmetry with $R = 10$ m and
aspect ratio 6.5, complete screening gives 1.40 e-folds per MA, a circular tokamak of equal cross-section 2.54. The shaped cross-section raises $S_{11}$ and
lowers the flux per current, as $2/(\kappa + 1/\kappa)$ does in (10).

| Net current [MA] | 0.05 | 1 | 2 | 5 | 10 |
|---|---|---|---|---|---|
| e-folds, stellarator | 0.07 | 1.4 | 2.8 | 7.0 | 14 |

- At 5 MA and 1e19 m^-3 of neon ([input](../examples/disruption/stellarator.nml)) 148 A of runaway electrons remain, 139 kA in the circular tokamak.
- Ekmark et al. [16] obtain 140 A in a quasi-axisymmetric stellarator at 10 MA and 520 kA in a tokamak of equal volume with DREAM. MILCA at 10 MA and 1 eV:
  3.6 kA and 1.4 MA. The configurations are not the same. With a fast thermal quench they find conversion of most of the current above 1 MA by the hot tail.
- The model holds for stellarators with net current and nested surfaces, such as quasi-axisymmetric ones with bootstrap current. Without net current, as in
  W7-X or heliotrons, there is no current quench and the program stops.

**Hot tail of a stellarator.** The same quasi-axisymmetric stellarator, 1e19 m^-3 of neon, 15 keV on the axis, all electrons confined:

| Net current [MA] | $\tau_{TQ}$ [ms] | Runaway current, tritium and Compton only | with hot tail |
|---|---|---|---|
| 2 | 1 | | 0.15 kA, 27 kA for 0.67 ms |
| 5 | 1 | 0.15 kA | 280 kA |

Runaway current against quench time for ITER and this stellarator, with bands: [table](https://github.com/itpplasma/plasma-prediction/blob/main/results/runaways/quench.csv).
Runaway electrons therefore matter in quasi-axisymmetric reactors with some MA of bootstrap current and thermal quenches of about 1 ms. Ekmark et al. [16] set the limits at 5 MA,
20 eV after the quench and 2.8 ms, of which two are needed.

**Stellarators without net current.** The loop voltage is that of changing coil currents. A change of the poloidal flux of the coils by $2\pi\chi_0$ within $t$ gives

$$E = \frac{\chi_0}{Rt},\qquad \ln G \le \frac{e\,\chi_0}{m_ec R\ln\Lambda_c\sqrt{5 + Z}}. \tag{11}$$

- W7-X, $\chi_0/R$ = 0.06 T m: $\ln G \approx 1$, and $E < E_c$ for $n_{20}\,t > 0.7$ s. Runaway electrons need density below 1e19 m^-3 during a coil quench of seconds.
- A reactor with 0.5 T m: $\ln G \approx 8$ to 12, if the coils discharge at 1e19 m^-3 [17].
- Without plasma the friction is that of the neutral gas and the flux is the same. ATF [18] and HSX [19] saw runaway electrons in the ramps of the field, HSX none with a gas puff before.
- At constant coil currents and without current drive $E = 0$, and the model gives none.

## Range of validity

- $T$ from 1 to 1000 eV. Below 1 eV hydrogen recombines, which (4) lacks. This happens above about 1e21 m^-3 of hydrogen.
- With impurity radiation below ohmic heating a hot channel stays, and the quench time follows from $\chi$, which is not known to better than a decade.
- $E_\mathrm{eff}$ within 9 % up to ten impurity ions per hydrogen ion.
- Upper limit of the runaway current for a given start value and confinement time: no waves, fixed surfaces without vertical motion.

## Open points

- Duration of the thermal quench and stochastic losses in it, which are not measured in the discharges above.
- Recombination of hydrogen.
- $\delta B/B$ and its decay after the thermal quench, which decide the quench time of plasmas that radiate little and the loss of runaway electrons.

## References

1. Hesslow et al., Nucl. Fusion 59, 084004 (2019), [doi](https://doi.org/10.1088/1741-4326/ab26c2)
2. Hesslow et al., J. Plasma Phys. 84, 905840605 (2018), [doi](https://doi.org/10.1017/S0022377818001113)
3. Connor and Hastie, Nucl. Fusion 15, 415 (1975), [doi](https://doi.org/10.1088/0029-5515/15/3/007), formulas as given in [1] and [5]
4. Hesslow et al., Plasma Phys. Control. Fusion 60, 074010 (2018), [doi](https://doi.org/10.1088/1361-6587/aac33e)
5. Vallhagen et al., J. Plasma Phys. 86, 475860401 (2020), [doi](https://doi.org/10.1017/S0022377820000859)
6. Martin-Solis et al., Nucl. Fusion 57, 066025 (2017), [doi](https://doi.org/10.1088/1741-4326/aa6939), spectrum as given in [5]
7. Hesslow et al., J. Plasma Phys. 85, 475850601 (2019), [doi](https://doi.org/10.1017/S0022377819000874)
8. Mavrin, J. Fusion Energy 36, 161 (2017), [doi](https://doi.org/10.1007/s10894-017-0136-z), coefficients as in `milca_edge_cooling_rate`
9. Rosenbluth and Putvinski, Nucl. Fusion 37, 1355 (1997), [doi](https://doi.org/10.1088/0029-5515/37/10/I03), rate as given in [1]
10. Hoppe et al., Comput. Phys. Commun. 268, 108098 (2021), [doi](https://doi.org/10.1016/j.cpc.2021.108098), [code](https://github.com/chalmersplasmatheory/DREAM) (MIT)
11. Insulander Bjoerk et al., Plasma Phys. Control. Fusion 63, 085021 (2021), [doi](https://doi.org/10.1088/1361-6587/ac07b5)
12. Papp et al., Nucl. Fusion 53, 123017 (2013), [doi](https://doi.org/10.1088/0029-5515/53/12/123017)
13. Granetz et al., Phys. Plasmas 21, 072506 (2014), [doi](https://doi.org/10.1063/1.4886802)
14. Liu et al., Phys. Rev. Lett. 120, 265001 (2018), [doi](https://doi.org/10.1103/PhysRevLett.120.265001)
15. Eidietis et al., Nucl. Fusion 55, 063030 (2015), [doi](https://doi.org/10.1088/0029-5515/55/6/063030)
16. Ekmark et al., [arXiv:2607.29523](https://arxiv.org/abs/2607.29523)
17. Aleynikov et al., [arXiv:2509.15721](https://arxiv.org/abs/2509.15721)
18. England et al., Phys. Fluids B 3, 1671 (1991), [doi](https://doi.org/10.1063/1.859687), abstract
19. Geiger et al., Plasma Phys. Control. Fusion (2026), [doi](https://doi.org/10.1088/1361-6587/aec325)
20. Linder et al., [arXiv:2003.00725](https://arxiv.org/abs/2003.00725)
21. Svenningsson et al., Phys. Rev. Lett. 127, 035001 (2021), [arXiv:2104.03272](https://arxiv.org/abs/2104.03272)
22. Vallhagen et al., [arXiv:2506.12957](https://arxiv.org/abs/2506.12957)
