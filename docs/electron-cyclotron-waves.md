# Electron cyclotron waves

Where does a beam of electron cyclotron waves deposit its power in a tokamak or stellarator, and how much of it is absorbed in one pass and in all passes?

## Equations

A wave of angular frequency $\omega$ and vacuum wave number $k = \omega/c$ has the refractive index vector $N$ with the component
$N_\parallel$ along the magnetic field $B$ and $N_\perp$ across it. $n_e$, $T_e$, $m$ and $e$ are density, temperature, mass and charge
of the electrons, $\varepsilon_0$ the permittivity of vacuum and

$$X = \frac{n_e e^2}{\varepsilon_0 m\omega^2},\qquad Y = \frac{eB}{m\omega},\qquad p = N_\parallel^2,\qquad
\mu = \frac{mc^2}{T_e}.$$

**Rays.** The cold plasma has two modes, the ordinary (O) and the extraordinary (X) one, with the dispersion relation $D = 0$:

$$D_O = N^2 - 1 + X - \frac{2Xp}{1+p+\Delta},\qquad
D_X = N^2 - 1 + X + \frac{XY^2(1+p+\Delta)}{2(1-X-Y^2)},\qquad
\Delta^2 = (1-p)^2 + \frac{4p(1-X)}{Y^2}. \tag{W1}$$

$D$ is the Hamiltonian of the ray, $t$ its parameter in metres and $P$ its power:

$$\frac{dx}{dt} = \frac{\partial D}{\partial N},\qquad \frac{dN}{dt} = -\frac{\partial D}{\partial x},\qquad
\frac{d\ln P}{dt} = -2k\,\mathrm{Im}\,N_\perp^2. \tag{W2}$$

The position runs in $y = (\rho\cos\theta, \rho\sin\theta, \zeta)$ of the flux coordinates, $\rho$ the root of the normalised toroidal flux,
$\theta$ and $\zeta$ the poloidal and toroidal angle. This chart is regular on the axis and gives $\rho$ without a search.
$N$ stays Cartesian:

$$\frac{dy}{dt} = \Big(\frac{\partial x}{\partial y}\Big)^{-1}\frac{\partial D}{\partial N},\qquad
\frac{dN}{dt} = -\Big(\frac{\partial x}{\partial y}\Big)^{-T}\frac{\partial D}{\partial y}. \tag{W3}$$

At the edge the component of $N$ along the surface is continuous (Snell's law) and the normal one solves $D = 0$.

**Absorption.** $N_\perp^2$ is the complex root of the quadratic equation

$$\det\,(NN - N^2 + \varepsilon) = 0 \tag{W4}$$

at given $N_\parallel$ with the electric field closest to that of the cold wave. The dielectric tensor of a Maxwellian is

$$\varepsilon = 1 - \mu X\sum_n\Big\langle\frac{\Pi^*\Pi}{\gamma\,(\gamma - nY - N_\parallel u_\parallel + i0)}\Big\rangle,\qquad
\Pi = \Big(\frac{nY}{N_\perp}J_n,\ -iu_\perp J_n',\ u_\parallel J_n\Big),\qquad J_n = J_n\Big(\frac{N_\perp u_\perp}{Y}\Big), \tag{W5}$$

with the momentum $u$ over $mc$, $\gamma^2 = 1 + u^2$ and the Bessel functions $J_n$.

- Anti-Hermitian part: integral along the resonance $\gamma = nY + N_\parallel u_\parallel$, $n = 1$ to 3, of the relativistic
  Maxwellian. Four terms of the Bessel series.
- Hermitian part, $n = -3$ to 3, to the third power of $N_\perp^2/(Y^2\mu)$. It uses $\gamma \approx 1 + u^2/2$, which drops terms of the order
  $1/\mu$. The averages are the functions

$$F_q(z, a) = -i\int_0^\infty\frac{dt}{(1-it)^q}\exp\Big(izt - \frac{at^2}{1-it}\Big),\qquad
z = \mu(1 - nY),\quad a = \frac{\mu N_\parallel^2}{2}, \tag{W6}$$

$$aF_{q+2} = 1 - qF_{q+1} - (z-a)F_q,\qquad \partial_zF_q = F_q - F_{q-1},\qquad \partial_aF_q = F_{q-1} - 2F_q + F_{q+1}. \tag{W7}$$

**Deposition.** With the optical depth $\tau = 2k\int\mathrm{Im}\,N_\perp^2\,dt$ the power between two points of the ray is
$P(e^{-\tau_1} - e^{-\tau_2})$, sorted into shells of $\rho$. The sum over the shells is $P(1 - e^{-\tau})$ to rounding. A Gaussian beam is a set
of independent rays on rings.

## Analytical limits

$L$ is the scale length of density or field, $\alpha$ the angle to the density gradient. Each limit is a case of `test_ec_waves`.

| Limit | Result | Deviation in the test |
|---|---|---|
| vacuum | straight line, $\lvert dx/dt\rvert = 2$ | 1e-14 m |
| O mode, $X = x/L$, $N\perp B$ | $x = 2t\cos\alpha - t^2/L$, turning point $L\cos^2\alpha$, return at $2L\sin2\alpha$ | below 1e-9 m |
| cut-offs at $N_\parallel = 0$ | $X = 1$ (O), $X = 1 - Y$ (X from low density) | 2e-8 |
| slab | $N$ along the slab is constant, a ramp and a jump give the same normal $N$ | 1e-9 |
| any field | $D = 0$ along the ray | 1e-15 at tolerance 1e-9 |
| axisymmetric field | toroidal wave number $RN_\varphi$ is constant, $R$ the major radius | 1e-8 |
| tensor | exact Bessel functions, 20000 nodes | 1e-4 |

Perpendicular incidence on a resonance in a field $B\propto 1 + x/L$ at low $T_e$, with $\langle u_\parallel^2\rangle = 1/\mu$,
$\langle u_\perp^2\rangle = 2/\mu$ and $\langle u_\perp^4\rangle = 8/\mu^2$ in (W5) and $\int dx\,\delta(\gamma - nY) = L$:

$$\tau_{O1} = \frac{\pi}{2}\,\frac{kLX\sqrt{1-X}}{\mu},\qquad
\tau_{X2} = \frac{2\pi kLX}{\mu},\qquad
\tau_{O2} = \frac{2\pi kLX(1-X)^{3/2}}{\mu^2}. \tag{W8}$$

The number is the harmonic, $\tau_{X2}$ holds for $X\ll1$. The numerical values, extrapolated to $T_e = 0$, agree within 1.3e-4 for O1 and O2 and 6e-4 for X2 at $X = 10^{-3}$. With $L = R$ (W8) gives

$$\tau_{X2} = 3.71\,\frac{n_e[10^{19}\,\mathrm{m^{-3}}]\,T_e[\mathrm{keV}]\,R[\mathrm m]}{B[\mathrm T]},\qquad
\tau_{O2} = 7.3\times10^{-3}\,\frac{n_e\,T_e^2\,R}{B}\ \text{(same units)},$$

the coefficients of the [knowledge table](../doc/user/quantities/sources.md). The first one is equation (5) of [1].

## Several passes

What one pass leaves crosses the vacuum, hits the wall and returns. `passes` above 1 follows it with a wall from a file or at a distance from the
plasma.

**Polarisation.** In the limit of low density the fields of both modes are orthogonal. With $d$ the direction of the wave, $b$ that of the field,
$\vartheta$ the angle between them, $e_2\parallel b\times d$ and $e_1 = e_2\times d$

$$E_O\propto e_1 - i\kappa e_2,\qquad E_X\propto e_2 - i\kappa e_1,\qquad
\kappa = \frac{\cos\vartheta}{\tfrac12Y\sin^2\vartheta + \sqrt{\tfrac14Y^2\sin^4\vartheta + \cos^2\vartheta}}. \tag{W9}$$

A wave of the field $E$ that enters the plasma splits into both modes with the shares $|E_O^*\cdot E|^2$ and $|E_X^*\cdot E|^2$, whose sum is 1. Each
share runs as a ray of its own.

**Wall.** With the normal $n$, the cosine $c$ of incidence, the resistivity $\eta$, $s\perp d, n$ and $p = s\times d$ the reflected field is

$$E' = r_sE_s\,s + r_pE_p\,(p - 2(p\cdot n)n),\quad r_s = \frac{\zeta c - 1}{\zeta c + 1},\quad r_p = \frac{\zeta - c}{\zeta + c},\quad
\zeta = (1-i)\sqrt{\frac{\pi f\eta}{\mu_0c_0^2}}, \tag{W10}$$

and $1 - |E'|^2$ heats the wall. `wall_loss` takes a further fraction at each reflection, for ports and absorbers. Mirrors with a polarising
grating (`keep_mode`) return the mode that hit them.

**Background.** After the last pass and below the smallest power a branch ends. Its power joins waves that are isotropic and without polarisation. They share
between plasma and wall in the ratio of area times absorbed fraction,

$$\frac{P_{plasma}}{P_{wall}} = \frac{A_pa_p}{A_wa_w},\qquad a_w\approx\tfrac{16}{3}\,\mathrm{Re}\,\zeta\ \text{for a metal}. \tag{W11}$$

$a_p$ and its profile come from rays that start on the plasma by the cosine law. What reaches the upper hybrid layer has a share of its own and counts as
not absorbed, in the passes as in the background. The sum of absorption, wall and background is the launched power to
rounding.

| Check (`ec_passes_*`) | Result | Deviation |
|---|---|---|
| field of a mode | solves the wave equation with the electrons driven by $E$ | 1e-15 |
| mirror, normal incidence or $B$ along $n$ | keeps the mode | 1e-15 |
| mirror, $B$ in the mirror and in the plane of incidence | keeps the share $(1-\kappa^2)^2/(1+\kappa^2)^2$ | 1e-15 |
| metal | Fresnel's formulas with $n^2 = i/(\omega\varepsilon_0\eta)$ | $1/\lvert n\rvert^2$ |
| ray along the major radius | geometric series $a[(1-a)(1-w)]^{k-1}$ over six passes | 1e-8 |
| helical tube, two modes, metal and ports | sum of all powers 1 | below 1e-12 |
| background without refraction | mean length of a ray $4V/A$ | 0.1 % |
| background in an ideal wall, X mode from the side of the high field | plasma 0.909 and upper hybrid layer 0.091 take all | 1e-12, shells 4e-11 |
| background against a wall with random reflection, torus | share of the plasma 0.759 against 0.765 | 0.006, statistical error 0.007 each |
| derivatives through three passes | differences of whole runs | 4e-6 |

(W11) needs waves that spread over the torus before they are absorbed. Where a few reflections take most of the power and the plasma near the launcher
absorbs more or less than the average, more passes are needed instead of (W11). The phase between both modes is dropped, which is right where they leave the plasma
at different places. Scattering at rough surfaces is not in (W10).

## Reduced system of a tokamak

The conserved $RN_\varphi$ removes one of nine equations. The rate (W5) takes nearly all of the time and stays the same, so
the program keeps one system for tokamaks and stellarators and the tests use the conservation as a check. The volumes of the shells use one field period.
One period and the whole torus agree within 1e-9 m³.

## Errors

| Error | Size | Origin |
|---|---|---|
| integration | 1e-5 in $\tau$ at tolerance 1e-7 | two tolerances and two numbers of rings, in the output |
| input | from exact derivatives | errors of density, temperature, field and angles, in the output |
| absorption rate | 0.04 % at 0.17 to 0.5 keV, 1 % up to 10 keV, 4 to 10 % at 20 keV | 14 roots of the exact relativistic dispersion relation |
| width | factor 1.3 to 2.7, median 2.0 | DIII-D measurements below |
| field next to the axis | 1 % | VMEC files for $\rho<0.1$, W7-X |

Derivatives of absorbed fraction, mean of $\rho$ and $\rho^2$ and $\tau$ with respect to position and direction of the launcher, frequency,
density, temperature and field follow from the tangent of (W3) at fixed steps. They agree with differences within 2e-5.

## Comparison with other codes

[Script and commits](../benchmarks/electron-cyclotron-waves/README.md). One ray, the same VMEC file, raytrax [2] with converged tolerances:

| Case | $\tau$ MILCA | $\tau$ raytrax | Mean $\rho$ MILCA | Mean $\rho$ raytrax | Distance of the rays |
|---|---|---|---|---|---|
| W7-X X2, 0.5 keV | 1.335 | 1.308 | 0.118 | 0.118 | 0.01 mm |
| W7-X O1 (70 GHz), 0.5 keV | 0.593 | 0.594 | 0.136 | 0.136 | 0.02 mm |
| W7-X O2, 2 keV | 0.914 | 0.948 | 0.167 | 0.169 | 0.06 mm |
| W7-X O2, 5 keV | 1.962 | 2.096 | 0.198 | 0.200 | 0.06 mm |
| tokamak O1, 1 keV | 3.786 | 3.799 | 0.752 | 0.751 | 3.0 mm |
| tokamak X2, 0.5 keV | 0.880 | 0.872 | 0.741 | 0.741 | 0.4 mm |

- The W7-X file has too few modes of $\lambda$. MILCA completes them from $J^s=0$ ([radial current](stability-flux-coordinates.md)), raytrax
  takes them as they are. With $\lambda$ of the file MILCA gives 1.310, 0.590, 0.920 and 1.971 in the order of the table, so the field explains the 2 % at X2.
- O2: raytrax lies 7 % above MILCA at 5 keV. At the conditions of the W7-X case the exact dispersion relation gives rates 0.2 to 1 % above MILCA and 2 to 5 % below
  raytrax. raytrax combines the hot polarisation with the energy flux of the cold wave.
- TRAVIS [3] on W7-X O2, 5 keV: $\tau = 2.048$, 4.4 % above MILCA, absorbed 0.871 against 0.859. The rays agree within 0.5 mm. The equilibrium behind
  the reference differs by up to 0.01 in $\rho$ and 0.4 % in $B$, so this difference is not resolved into its causes.
- Three passes in W7-X, every branch of `ec_heating` started again in raytrax from its entry into the plasma: O2 2.3 to 2.4 % above MILCA in all
  three passes, X2 opaque in both. raytrax has neither a wall nor a split into modes, so these parts are checked only by the tests above.
- The codes of the ITER comparison [4] differ by 0.015 in $\rho$ between weakly and fully relativistic resonances. Their driven currents are compared in [driven current](electron-cyclotron-current.md#comparison-with-other-codes).

## Comparison with experiments

| Device | Quantity | Points | Measured over calculated | Grade |
|---|---|---|---|---|
| DIII-D tokamak [5] | width of the deposition from modulated heating, ray tracing by the authors | 5 discharges | median 2.0, 1.3 to 2.7, rising with the density fluctuations at the edge from 3 to 12 units | experiment, comparison |
| T-10 tokamak [1] | absorbed fraction X2, $n_e = 1.1$ to $2.3\times10^{19}$ m⁻³, 2.4 T | 5 | median 0.72, 0.34 to 0.75 | contradicts |
| TJ-II stellarator [1] | absorbed fraction X2, $n_e = 0.3$ to $0.9\times10^{19}$ m⁻³, 1 T | 6 | median 0.50, 0.25 to 0.83 | contradicts |
| W7-AS stellarator [6] | absorbed fraction O2 at $1.8\times10^{20}$ m⁻³, 0.4 keV: 0.16 in all passes | 1 | 1.6 against the first pass, 0.10 | weak |
| W7-X stellarator [9] | O2 absorbed in three passes, $1.5\times10^{20}$ m⁻³, 2.2 keV: 0.70 to 0.80 | 1 | 0.85 to 0.98 with a smooth wall, 0.74 to 0.85 with the mode kept | undecided, calculation above |
| | the same after pellets, above $1.2\times10^{20}$ m⁻³, 2.9 keV: 0.90 | 1 | 0.93 to 1.04 with a smooth wall, 0.92 with the mode kept | undecided |
| W7-X stellarator [7] | O2 transmission 0.34 at 1.5 keV | 1 | transmission 0.5 | contradicts |
| TCV tokamak [8] | absorbed X3 power 1.0, linear ray tracing by the authors 0.5 | 1 | 2 | contradicts |

- DIII-D: ray tracing misses the scattering at density fluctuations of the edge. The program prints the width with the factors 1.3, 2.0 and 2.7.
- T-10 and TJ-II: the absorbed power is inferred with a transport model, not from the transmitted wave. The calculation needs
  a temperature, which the paper gives as 1 and 2 keV (T-10) and 1 keV (TJ-II). It gives 0.93 to 1. The program prints this contradiction in the range of density concerned.
- W7-X: the same beam transmits 0.37 at 0.35 keV, where the calculated absorption is 0.09. Refraction and the coupling to the horn are part of the signal, so it is no test of
  the absorption alone. For 7 keV and $4\times10^{19}$ m⁻³ the authors calculate at least 0.70, MILCA 0.75.
- W7-X in three passes: the measured values come from three probes of the stray radiation and have no stated error. Shapes of the profiles and the density after the pellets
  are not given. Over three shapes the calculation gives 0.81 to 0.83 with a smooth wall and 0.94 to 0.95 with the mode kept at 2.2 keV, and 0.87 to 0.97 and 0.97 to 0.98 at
  2.9 keV. One beam of 30 mm and a wall at 0.15 m with 2 % loss stand for the beams of nine gyrotrons and the real tiles. A decision needs the measured profiles and the
  shape of the tiles.
- TCV: the authors explain the excess by suprathermal electrons. X3 is in the rate (W5), but was not compared here.
- One value from one discharge is weak evidence. T-10, TJ-II and W7-AS were calculated in circular tori of their major radius and field.

No parameter was adjusted to these data.

## Range of validity

| Assumption | Fails |
|---|---|
| geometric optics, independent rays | next to a focus of the size of the wavelength, at the cut-off, for steep edges |
| smooth density | beams through edge turbulence: width above |
| cold dispersion for the path | next to the upper hybrid resonance, where the ray stops with a message |
| Maxwellian electrons | high power density, suprathermal electrons |
| $T_e$ below 20 keV | Hermitian part of (W5) |

## Open points

- [Driven current](electron-cyclotron-current.md) after several passes and of the Bernstein wave.
- Diffraction. The [conversion at the cut-off](cyclotron-wave-conversion.md) averages over the plane waves of the beam, the absorption does not. It is not combined with several passes.
- Broadening by edge turbulence from measured fluctuations instead of the DIII-D range.

## References

Read in full or in the parts cited.

1. Y. N. Dnestrovskij et al., JETP Letters 118 (2023) 255, [doi](https://doi.org/10.1134/S0021364023602282)
2. D. Straub et al., Raytrax, [arXiv:2612.26254](https://arxiv.org/abs/2612.26254)
3. N. B. Marushchenko et al., Computer Physics Communications 185 (2014) 165, [doi](https://doi.org/10.1016/j.cpc.2013.09.002)
4. R. Prater et al., Nuclear Fusion 48 (2008) 035006, [doi](https://doi.org/10.1088/0029-5515/48/3/035006)
5. M. W. Brookman et al., Physics of Plasmas 28 (2021) 042507, [doi](https://doi.org/10.1063/1.5140992)
6. Stellarator News 38 (1995), [arXiv:plasm-ph/9503001](https://arxiv.org/abs/plasm-ph/9503001)
7. S. Marsen et al., 43rd EPS Conference on Plasma Physics (2016) P4.002
8. G. Arnoux et al., Plasma Physics and Controlled Fusion 47 (2005) 295, [doi](https://doi.org/10.1088/0741-3335/47/2/007)
9. R. C. Wolf et al., Plasma Physics and Controlled Fusion 61 (2019) 014037, [doi](https://doi.org/10.1088/1361-6587/aaeab2)
