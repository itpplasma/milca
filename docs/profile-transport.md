# Steady profiles of temperature and density

Which profiles of $T_e$, $T_i$ and $n_e$ balance the sources of a tokamak or stellarator with nested flux surfaces?

## Equations

$\rho=\sqrt s$, $s$ the normalised toroidal flux, $V(\rho)$ the enclosed volume, $'=d/d\rho$, $\langle\cdot\rangle$ the surface average,
$r=\sqrt{V/(2\pi^2R)}$, $q$ the safety factor, $\hat s=\rho q'/q$. For $a=e,i$

$$\frac{1}{V'}\frac{d}{d\rho}\Big[V'\langle|\nabla\rho|^2\rangle\,n_a\sum_k\chi_a^k\,(-T_a')+\tfrac52T_a\Gamma_a\Big]=P_a,\qquad
\frac{1}{V'}\frac{d\Gamma}{d\rho}=S. \tag{P1}$$

| Dropped from the moment equations | Reason |
|---|---|
| $\partial_t$ | steady state, kept in [profiles in time](profile-evolution.md) |
| variation of $n$, $T$ in the surface | parallel transport is faster than radial transport |
| viscous heating, work of the radial electric field | $\rho_*^2$ and Mach number squared |
| banana orbits as wide as the gradient length | local transport, fails near the axis |

$n_i=\nu n_e$ with one impurity from $Z_{\rm eff}$. The edge temperatures are given. The density is given, or follows from $S$ with
$\Gamma=-V'\langle|\nabla\rho|^2\rangle(Dn'+\dots)$. With given density a pinch holds it and $\Gamma=0$.

$$P_e=P_e^{\rm ext}+P_\alpha(1-f)+P_\Omega-P_{ei}-P_{\rm br}-P_{\rm line},\qquad P_i=P_i^{\rm ext}+P_\alpha f+P_{ei}, \tag{P2}$$

$$P_{ei}=3n_e(T_e-T_i)\frac{m_e}{\tau_e}\sum_j\frac{n_jZ_j^2}{n_em_j},\quad P_\alpha=n_Dn_T\langle\sigma v\rangle E_\alpha,\quad
f=\frac1x\int_0^x\frac{dy}{1+y^{3/2}},\ x=\frac{E_\alpha}{E_c},\quad
\frac{E_c}{T_e}=\frac{m_\alpha}{m_e}\left[\frac{3\sqrt\pi}{4}\,\frac{\ln\Lambda_i}{\ln\Lambda_e}\sum_j\frac{m_en_jZ_j^2}{n_em_j}\right]^{2/3}. \tag{P3}$$

$E_c$ is the energy at which electrons and ions slow an alpha particle equally, 40 to 44 $T_e$ for deuterium and tritium up to $Z_{\rm eff}=2$. $\ln\Lambda_e$ and $\ln\Lambda_i$ are the
Coulomb logarithms of the alpha particle with electrons and with the main ions, the second of [(8)](neutral-beams.md#slowing-down). Against the friction on Maxwellian electrons the share $f$ is up to 2 % high,
because $v_\alpha$ reaches 0.3 thermal speeds of the electrons at 5 keV (`model_pairs_alpha`). The fuel counts as deuterium and tritium in equal parts in the sum over $j$, or as the
[mixture](fuel-mixture.md) of `model%amount` with all four reactions, whose charged products slow down with their own $E_c$.
Ions of neutral beams add their energy, their number with a calculated density and their [reactions with the plasma](beam-fusion.md).

$\langle\sigma v\rangle$ is the fit of Bosch and Hale. The bremsstrahlung at ions and between electrons, with $\theta=T_e/(m_ec^2)$, is the fit of Svensson (1982) as (2) of [arXiv:2304.01476](https://arxiv.org/abs/2304.01476):

$$P_{\rm br}=5.35\cdot10^{-37}\,n_e^2\sqrt{\frac{T_e}{\rm keV}}\left[Z_{\rm eff}(1+1.78\,\theta^{1.34})+2.12\,\theta(1+1.1\,\theta+\theta^2-1.25\,\theta^{2.5})\right]\ \frac{\rm W}{\rm m^3}$$

$P_\Omega$ uses the conductivity of Redl et al. without collisions.

## Fluxes

The heat flux is a sum of terms. Each is one generated kernel for the face between two nodes, with its derivatives.

$$\chi_i^{\rm ITG}=q^{\nu}\,\frac{\sqrt{m_i}\,T_i^{3/2}}{e^2B^2R}\Big[\chi_s\Big(\frac R{L_{Ti}}-\kappa_i\Big)_++\chi_0\Big],\qquad
\kappa_i=\frac43\Big(1+\frac{T_i}{T_e}\Big)\Big(1+\frac{2\hat s}q\Big), \tag{P4}$$

with $\hat s=0$ where the shear is negative unless `model%limit_reversed` is set.

$$\chi_e=\tfrac12\chi_i^{\rm ITG}(\chi_0=0)+q^{\nu}\,\frac{\sqrt{m_i}\,T_e^{3/2}}{e^2B^2R}\Big[\chi_{s,e}\Big(\frac R{L_{Te}}-\kappa_e\Big)_++\chi_0\Big]. \tag{P5}$$

| Coefficient | Value | Published range | Source |
|---|---|---|---|
| $\nu$ | 3/2 | | [1], [2] |
| $\chi_s+\chi_{s,e}$, split as 1.2 and 0.95 | middle of the logarithm | 0.3 to 4.5 and 0.15 to 6 | [1] |
| $\kappa_e$ | 5 | 3 to 8 | [1], 4 in ASDEX Upgrade [2] |
| $\chi_0$ | 0.14 | factor 2 | [1], Fig. 9 |
| $\kappa_i$ | (P4) | 30 % | formula of Guo and Romanelli as in [3] |

<a id="stellarator-turbulence"></a>**Stellarator turbulence** (`line_turbulence = T` with an `equilibrium`, `src/mhd/itg_lines.f90`). (P4) and the second term of (P5) are fits to
tokamaks. On a stellarator two fits to nonlinear gyrokinetic runs in stellarators replace them. With $a$ the minor radius, $x=a\rho$,
$g_T=-d\ln T_i/d\rho$, $g_n=-d\ln n/d\rho$ and $B_r$ the toroidal flux over $\pi a^2$

$$\frac{\langle\mathbf Q_i\cdot\nabla x\rangle}{\langle|\nabla x|\rangle}=0.857\,f_Q^{0.756}\,g_T\Big(g_T-0.277f_s^{-1.697}\frac{1+T_i/T_e}2-1.10\,g_n\Big)_+\,
\frac{n\sqrt{m_i}\,T_i^{5/2}}{(eB_ra)^2}, \tag{P10}$$

$$f_Q=\Big\langle\big[H(\text{curvature})+0.2\big]\frac{|\nabla x|^3B_r}B\Big\rangle_l,\qquad
f_s=\Big\langle\big[H(\nabla B)+0.4\big]|\nabla x|\sqrt{\frac{B_r}B}\Big\rangle_l. \tag{P11}$$

$H=1$ where the named drift is destabilising, otherwise 0, $\langle\cdot\rangle_l$ is the mean over the arc length $24\pi a$ of a field line. Threshold and flux are
means over the four symmetric lines through $\theta=0,\pi$ and $\varphi=0$, half a period. The factor $(1+T_i/T_e)/2$ is that of (P4) and not part of the fit, whose runs
have $T_i=T_e$. For the electron scale, with $g_e=-d\ln T_e/d\rho$ and $g_n\ge0.1$ [9]

$$\frac{\langle\mathbf Q_e\cdot\nabla x\rangle}{\langle|\nabla x|\rangle}=c_0\,g_e^{p_1}\Big(\frac{g_e}{g_n}-1\Big)_+^{p_2}\Big(Z_{\rm eff}\frac{T_e}{T_i}\Big)^{p_3}\,\frac{n\sqrt{m_e}\,T_e^{5/2}}{(eB_ra)^2},\quad
\begin{aligned}c_0&=0.43-1.27\rho+2.47\rho^2\\p_1&=2.80+0.55\rho-2.53\rho^2\\p_2&=1.04+0.17\rho,\ p_3=0.76\rho-1.83\end{aligned} \tag{P12}$$

| Fit | Runs | Error |
|---|---|---|
| (P10) [8] | 100 705 field lines, Boltzmann electrons, $T_i=T_e$, half of the equilibria fitted | other half: factor 1.9 (one standard deviation), 79 % within 2, stability right in 93 % |
| (P12) [9] | $0.1\le\rho\le0.8$ of one W7-X field, adiabatic ions, held at $\rho=0.8$ outside | 11 to 18 % at given radius |

- The definition of $Q$ over $\langle|\nabla x|\rangle$ is that of the code of [8]. For [9] it is assumed.
- $\chi_e=\chi_i/2$ from the ion scale stays as in (P5). It is a tokamak value.
- The runs behind (P10) have $g_n>-0.5$. Where the density rises outwards more steeply, (P10) raises the flux and [nonlinear runs](scaling-laws.md#axis-of-lhd) lower it. `model%line_density = 0` leaves the term out.
- (P10) does not hold in tokamaks: in the Cyclone case it gives 2.3 to 2.7 and nonlinear runs 7.2 [11]. They keep (P4).

<a id="modes"></a>**Turbulence from linear modes** (`mode_radii = K`, `src/import/profile_turbulence.f90`). The modes of a field line with kinetic electrons, collisions and
the impurity give the fluxes of all species ([rule and its errors](gyrokinetics.md#turbulent-fluxes), [another one in stellarators](gyrokinetics.md#stellarator-flux-rule)) and replace (P4), (P5), (P7), (P10) and (P12) in tokamaks and
stellarators. No threshold is prescribed. The unknowns are $\mathbf g=-d\ln(n,T_i,T_e)/d\rho$ at $K$ faces $\rho_k=\rho_{\rm edge}(k-\frac12)/K$, linear in $\rho$ between
them and down to zero on the axis. They fix the profiles, and with these the flux that the sources leave to the turbulence:

$$\mathbf y(\mathbf g_k)=\mathbf N_k(\mathbf g_1,\dots,\mathbf g_K),\qquad
\frac{(Q_e-\frac52T_e\Gamma,\;Q_i-\frac52T_i\Gamma_i,\;\Gamma)}{V'}=\frac{n\sqrt{m_i}\,T_e^{3/2}}{e^2B_r^2a^3}\,(T_e,T_e,1)\cdot\mathbf y. \tag{P13}$$

- $\mathbf N$ is the integral of (P2) minus the collisional fluxes, from the profile solver with prescribed gradients in 3 ms.
- Newton steps solve (P13) at all faces together. $\partial\mathbf N/\partial\mathbf g$ contains the exchange between electrons and ions and the $\alpha$ power, $\partial\mathbf y/\partial\mathbf g$
  and $\partial\mathbf y/\partial\ln(T_e,T_i,n)$ come from finite steps along followed modes. A gradient changes by at most a quarter, or 0.25, per step. A step has to reduce the difference and is halved otherwise.
- Following modes from the last gradients costs a small part of a new search, so the gradient of a stable surface rises until modes appear.
- Where a mode appears, $\mathbf y$ can jump across the demand. The state then stays at this gradient, enclosed by the last refused step.
- A search for further modes checks the last state.
- Faces, finite steps, wave numbers and nodes of the contour are tasks that share all threads. A profile with four faces takes about three minutes in W7-X and two in HSX on 32 cores, 9 to 13 in LHD on 64.
- A line of a stellarator has 16 points per field period, or 8 where these are more than 100 per turn, as in heliotrons with ten and more equal wells per turn.
  Heat of the fastest mode at six $k_y$ and $k_x=0$, summed over $\ln k_y$, against 32 points per period:

  | Line | $\rho$ | 8 points, ions / electrons | 16 points |
  |---|---|---|---|
  | LHD, axis at 3.60 m | 0.34 | 0.1 / 0.3 % | 0.1 / 0.2 % |
  | | 0.56 | 0.5 / 2.7 % | 0.2 / 0.9 % |
  | | 0.79 | -0.1 / 5.0 % | 0.3 / 0.3 % |
  | LHD, axis at 3.90 m | 0.56 | -1.0 / -2.7 % | 0.4 / 0.1 % |
  | | 0.79 | 2.7 / 2.1 % | 0.8 / 0.0 % |
  | ATF | 0.34 | -4.5 / -2.5 % | 3.4 / 3.5 % |
  | | 0.79 | 1.8 / 1.9 % | 0.6 / 0.5 % |
  | W7-X, which keeps 16 | 0.56 | -3.2 / -2.5 % | 0.6 / 1.9 % |
  | | 0.79 | -6.8 / -4.5 % | -0.8 / -1.1 % |

  The flux of all modes in LHD at 3.60 m and $\rho=0.56$ changes from 16 to 8 points by 0.7 % (ions) and 0.9 % (electrons), at a third of the processor time.
- With given density the modes carry the total heat flux, $\mathbf y_k$ without $-\frac52T\Gamma$, because the particle flux that holds this density is unknown.
- The same modes carry [tungsten](impurity-transport.md#density-and-radiation).
- Magnetic fluctuations take part with $\beta$ of the state. The line of an ellipse has the pressure gradient of the state and the shift that it causes,

$$\frac{dR_0}{dr}=-\frac rR\,\frac{4}{3+\kappa^{-2}}\Big(\beta_p+\frac{l_i}2\Big),\quad \beta_p=\frac{2\mu_0(\langle p\rangle-p)}{B_p^2},\quad
l_i=\frac{\langle B_p^2\rangle}{B_p^2},\quad B_p=\frac{rB}{qR}, \tag{P15}$$

  exact to first order in $r/R$ for uniform $dp/d\psi$ and $I\,dI/d\psi$, with $\langle\cdot\rangle$ the mean over the volume inside. The line of an equilibrium stays that of the file.
- A measured toroidal rotation $\Omega$ (last column of the table) drives the modes through $dv_\parallel/dr$ and shears them. The fluxes at the ion scale are multiplied by [13]

$$\max\Big(0,\,1-\alpha_E\frac{\gamma_E}{\gamma_{\max}}\Big),\quad \gamma_E=\frac rq\Big|\frac{d\Omega}{dr}\Big|,\quad
\alpha_E=0.71\,\frac\kappa{1.5}\Big(\frac{R/a}3\Big)^{-0.6}, \tag{P16}$$

  $\gamma_{\max}$ the largest growth rate at $k_y\rho_i<1$. The part of $E\times B$ from the pressure gradient, Coriolis and centrifugal force are left out.
- $x=a\rho$ with $\pi a^2B_r$ the toroidal flux. The line starts on the outboard side at $\varphi=0$, three turns in a tokamak and two in a stellarator. Without an
  equilibrium it is that of an ellipse.
- $Q_e$ contains the flux at the [electron scale](gyrokinetics.md#turbulent-fluxes).
- The derivatives of the results use $\partial\mathbf y/\partial\mathbf g$ of the last step, linear in $\rho$ between the faces, at fixed $T_i/T_e$ and collisionality.

<a id="fast-ions"></a>**Fast ions** (`fast_ions`, a table of [`fast_ion_write`](fast-ions.md)) enter with their density $n_f$, pressure $p_f=(p_\parallel+2p_\perp)/3$
and power. They add their power to the heating and replace main ions,

$$n_i=\frac{n_e-Z_{\rm imp}n_{\rm imp}-Z_fn_f}{Z_i},\qquad
-\frac{d\ln n_i}{d\rho}=g_n+\frac{Z_fn_f}{Z_in_i}\Big(g_n+\frac{d\ln n_f}{d\rho}\Big), \tag{P17}$$

in all laws, also in the neoclassical flux of `tungsten`. `operating_map` and `steady_plasma` refuse the table. The program does not know where the table comes from: `beam_power` or the fusion power of the model for the same ions would count them twice. With `mode_radii` they are one more kinetic species, a Maxwellian of temperature $T_f=p_f/n_f$ with its own gradients, and $p_f$ joins $p$ in $\beta_p$ and
in the pressure gradient of (P15). Their turbulent heat flux is not part of the balance (P13) of the thermal plasma, and their profile stays as given.
At finite $\beta$ the [quasilinear rule does not hold](gyrokinetics.md#fast-ions) with fast ions. `mode_beta = 0` leaves the magnetic fluctuations out.

Collisional terms are the closed laws of the [tables](../doc/user/quantities/neoclassical.md): Chang and Hinton for the ions of an axisymmetric
field, taken as published in secondary sources, and for a ripple $\epsilon_{\rm eff}$ the interpolation

$$\frac1\chi=\frac1{\chi_{1/\nu}}+\frac1{\chi_{\sqrt\nu}},\qquad \chi_{1/\nu}\propto\epsilon_{\rm eff}^{3/2}\frac{T^2\tau}{B^2R^2},\qquad
\chi_{\sqrt\nu}\propto\Big(\frac{b_{10}}{\epsilon}\Big)^2\frac{T^2\epsilon^{3/2}}{\sqrt{\tau BR}\,E_r^{3/2}},\qquad E_r=c_E\frac{T_i}{ea}. \tag{P6}$$

They are the fast form and not a second neoclassical model. $\epsilon_{\rm eff}^{3/2}$ is uniform or, with `ripple_shape`, a polynomial in $\rho^2$: in
LHD it [grows outwards by up to 40 times](scaling-laws.md#axis-of-lhd).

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
| `local` (P13) | flux at the gradients of the solution, prescribed gradients at large $S$ | 3e-11, 8e-8 |
| `ripple` | electrons, $1/\nu$ regime, $\epsilon_{\rm eff}^{3/2}\propto S=1+8\rho^2$: $T(\rho)$ equals that of $S=1$ where $\int\rho\,d\rho/S$ up to the edge is the same | 4e-5, second order |
| `neoclassical` | banana limit, collisional limit $1.6\,q^2\rho_i^2/\tau_i$ | 0.8 %, 1.5 % |
| `exchange` | $\ln(T_e/T_i)\propto1/P_{ei}$, rate of the NRL formulary | 4e-7, 2e-4 |
| `sources`, flat profiles | power balance in 0-D, ion share by quadrature | 1e-6 |
| `balance`, all terms | integrated source equals edge flux, for heat and particles | 1e-13 |
| `derivatives` | central differences, adjoint against tangent | 4e-7, 7e-13 |
| `order` | second order | ratio 3.98 |
| `profile_fast_ions` (P17) | power, density, temperature and gradients of given profiles, neutrality of densities and gradients | 1e-4, gradients 1e-3, 1e-12 |
| the same | pressure gradient of the surfaces, sum over the species | 1e-4 |
| the same | shift of the surfaces by the pressure of the fast ions, exact to first order in $r/R$ | 2e-3 |
| `itg_lines_circular` (P11) | circular torus, $H(\cos\theta+\hat s\theta\sin\theta)$, 32 signs, shears and lines | 2e-3 |
| `itg_lines_faces` | the same at $\theta=0,\pi$ | 6e-4 |
| `itg_lines_fluxes` (P10), (P12) | threshold at large stiffness, electron heat of the sources | 5e-4, 2e-3 |
| `itg_lines_tangent` | central differences | 5e-9 |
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

[W7-X](../examples/profile-transport/w7x-kinetic.nml) at 3.5 MW with (P8) at three radii and the electric field of equal fluxes, 15 × 15 × 40 points:

| | Closed laws | Drift kinetics |
|---|---|---|
| ion collisional flux near $\rho=0.45$ | 0.29 MW | 0.05 MW |
| $T_e(0)$, $T_i(0)$ | 1.62, 1.18 keV | 1.66, 1.23 keV |
| time, 8 threads | below 1 s | 6 min |

- 21 × 21 × 60 and 27 × 27 × 60 points change the temperatures by less than 0.1 % and the ion collisional flux by 3 %.
- The parallel current on the three grids is -3740, -4090, -3850 T A/m² at $\rho=0.44$ and -2660, -2500, -2520 at 0.83. At 0.07 it is not converged: -35, -670, -1250.

The closed ion flux is 0.22 MW from the axisymmetric law of a tokamak and 0.07 MW from the ripple. The first alone exceeds the drift-kinetic
flux 4.8 times, so it does not hold in this optimised field. Central temperatures rise by 2 and 4 %, inside the model band of 11 and 16 %.

With a source of $10^{19}$ s$^{-1}$ inside $\rho=0.3$ and $D=0.1$ m²/s instead of the given density, (P9) makes the profile hollow,
$n(0)/n(0.9)=0.77$. The closed ripple law gives 0.82. $D$ is assumed, not measured.

## Benchmarks

[Scripts](../benchmarks/profile-transport/README.md).

| Case | This model | Reference |
|---|---|---|
| TORAX [3], same law, 30 MW | $T_e,T_i$ over TORAX | median 1.000, range 0.998 to 1.005 |
| TORAX, burning, 192.1 MW, bremsstrahlung in both $\propto Z_{\rm eff}\sqrt{T_e}$ | 192.4 MW | median 0.998, range 0.995 to 1.003 |
| ITER, $T=4.5$ keV assumed at $\rho=0.9$ | 412 MW, factor 1.7 | 358 MW, 52 to 1460, [chain](../examples/plasma-chain/iter-burn.nml) with IPB98(y,2) |
| (P10) in W7-X at $\rho=0.8$, $g_T=3$, $g_n=1$, bean and triangular line | 4.3, 4.3 | 6.6, 6.3 of the codes stella and GENE [10] |
| ITER [12], $T_i$ at $\rho=0.2$, 0.3, 0.4, 0.5, (P13), given density | 17.5, 15.2, 12.9, 11.0 keV | 17.5, 15.0, 12.9, 10.8 of global nonlinear gyrokinetics |
| the same, $T_e$ | 24.7, 20.4, 16.3, 12.8 keV | 24.0, 20.1, 16.4, 13.0 |
| the same with calculated density | $n_e(0)=1.34\cdot10^{20}$ m$^{-3}$ | 1.3 to $1.4\cdot10^{20}$ |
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
| 3 plasmas of W7-X [7], (P4), (P5) | $T_e(0)$, $T_i(0)$ | 0.48, 0.56 | 0.45 to 0.62, 0.55 to 0.64 |
| the same, (P10), (P12) | | 1.14, 0.81 | 1.04 to 1.27, 0.75 to 0.81 |
| the same, (P10), (P12) | $T_e$, $T_i$ at $\rho=0.6$ | 0.94, 0.86 | 0.80 to 1.02, 0.75 to 1.02 |

- The edge value at $\rho=0.8$ ties the profile to the measurement, so the ratio of the temperatures understates the error of the gradient.
- $T_i$ of the hot-ion plasma JET 40542 is a factor 3 too low. In the TFTR supershot it is a factor 2 too high, because $\kappa_i$ grows with $T_i/T_e$.
- The root mean square of the logarithm is 0.25 for $T_e$ and 0.58 for $T_i$. The published ranges of the coefficients alone give 0.15 to 0.26,
  so the program states the measured scatter next to them.

**Linear modes (P13)** in the same discharges, $K=4$, model over measurement at $\rho=0.2$, 0.4, 0.6. "Rotation" adds the shear of the electric drift and the parallel
flow of the measured toroidal rotation.

| Discharge | $T_e$, closed laws | $T_e$, modes | $T_e$, modes, rotation | $T_i$, closed laws | $T_i$, modes | $T_i$, modes, rotation |
|---|---|---|---|---|---|---|
| AUG 6136, H-mode | 0.76, 0.75, 0.86 | 1.12, 1.03, 1.04 | no data | not measured | not measured | no data |
| DIII-D 82188, H-mode | 1.03, 0.93, 0.90 | 1.19, 0.96, 0.96 | 1.28, 1.02, 0.98 | 1.07, 0.98, 0.95 | 1.08, 0.86, 0.85 | 1.16, 0.91, 0.88 |
| DIII-D 118446, hybrid | 1.10, 1.06, 1.00 | 1.37, 1.10, 0.96 | 1.28, 1.01, 0.88 | 0.69, 0.76, 0.89 | 0.84, 0.81, 0.91 | 0.86, 0.83, 0.89 |
| JET 40542, hot ions | 0.71, 0.57, 0.56 | 0.70, 0.46, 0.35 | 0.62, 0.49, 0.40 | 0.37, 0.34, 0.60 | 0.43, 0.35, 0.52 | 0.40, 0.34, 0.57 |
| JT-60U 21810, L-mode | 1.04, 1.05, 1.07 | 1.96, 1.56, 1.29 | no data | 1.34, 1.22, 1.09 | 1.12, 1.11, 1.09 | no data |
| TFTR 74897, H-mode | 0.93, 0.97, 0.98 | 0.97, 1.04, 1.13 | 1.01, 1.05, 1.14 | 0.99, 1.71, 1.40 | 0.88, 1.20, 1.06 | 0.91, 1.22, 1.07 |
| TFTR 102257, supershot | 1.05, 1.04, 1.07 | 1.28, 1.18, 1.15 | 1.29, 1.19, 1.16 | 1.54, 1.95, 1.42 | 1.24, 1.30, 1.18 | 1.28, 1.32, 1.19 |
| rms of the logarithm at 0.4 | 0.24 | 0.35 | 0.33 | 0.58 | 0.46 | 0.47 |
| without JET | 0.13 | 0.21 | 0.20 | 0.41 | 0.18 | 0.19 |

The last two lines take the modes without rotation where the rotation was not measured.

- The modes describe the ions better than the closed laws and the electrons worse. They have no prescribed threshold.
- JET with hot ions stays a factor of 2 to 3 too cold in all models. Its shear of the electric drift changes the temperatures by less than 12 %, fast ions by 18 % (next table).
- JT-60U gets the ions right within 12 % and the electrons up to a factor of 2 too hot.

**Fast ions of the beams** in the four discharges whose density and pressure of fast ions are in the database (`fast=1` of [profile_database.py](../benchmarks/profile-transport/profile_database.py)). Model over
measurement at $\rho=0.4$, magnetic fluctuations included, no rotation:

| Discharge | $T_e$ without, with fast ions | $T_i$ without, with fast ions |
|---|---|---|
| TFTR 74897, H-mode | 1.05, 1.10 | 1.22, 1.54 |
| TFTR 102257, supershot | 1.19, 1.24 | 1.32, 1.75 |
| DIII-D 118446, hybrid | 1.01, 1.00 | 0.83, 0.88 |
| JET 40542, hot ions | 0.49, 0.54 | 0.34, 0.40 |
| rms of the logarithm | 0.37, 0.33 | 0.57, 0.58 |

Fast ions heat the thermal ions in all four. This helps JET and DIII-D and makes TFTR worse, so that the error stays the same. They are not the reason why JET comes out cold: of its factor 2.9 they
take 1.2. Without magnetic fluctuations TFTR 74897 has 1.04 and 1.38 with fast ions. The [rule](gyrokinetics.md#field-line-integral) understates their effect at finite $\beta$.

**Cause of the error of the electrons.** Fluxes at the measured gradients against the power balance, at $r/a$ = 0.3 to 0.8 of these seven discharges and of two of DIII-D
([channel_fluxes.py](../benchmarks/turbulent-flux/channel_fluxes.py)), with rotation and magnetic fluctuations. TGLF with its saturation rule SAT2, another linear solver and another rule
fitted to other runs, gets the same plasmas. No coefficient of either model was fitted to these discharges.

| | electrons | ions |
|---|---|---|
| surfaces with a flux above 0.05 of the balance in both models | 41 of 54 | 42 of 54 |
| rms of the logarithm, (P13) over balance | 2.37 | 2.46 |
| TGLF over balance | 2.45 | 2.43 |
| (P13) over TGLF | 0.95 | 1.19 |
| correlation of the two deviations from the balance | 0.92 | 0.88 |
| (P13) over TGLF, median | 0.85 | 0.78 |
| median of $d\ln q/d\ln(a/L_T)$, both gradients together | 4.7 | 5.1 |
| median change of both gradients that gives the balance | 23 % | 33 % |

- The deviation from the measurement is shared. JT-60U, where the electrons are too hot, has 0.08 and 0.19 of the heat of electrons and ions with (P13), 0.07 and 0.18 with TGLF. JET 40542 has 42 and 44 times
  the heat of the electrons. The cause is therefore not the saturation rule or the linear solver of MILCA. It lies in what both models share: the measured gradients and the power
  balance, or the local quasilinear description.
- Turbulence at the electron scale is not the cause. TGLF contains it, and it carries 9 % of its electron heat in the median. At JT-60U it is 28 and 51 % at $r/a$ = 0.6 and 0.5, which still leaves a factor of 17.
- A flux at a measured gradient is no sharp test, since an error of a fifth of the gradients changes it by a factor of 2.5. Turned around, the temperature gradients are off by a quarter to a third.
- SAT1 and SAT3 of TGLF give correlations of 0.87 to 0.91.
- Open: whether the gradients or the quasilinear description are wrong in JT-60U. A nonlinear run at its gradients decides it.

**Stellarators.** Transport of electron-heated W7-X plasmas is described in [7] by

$$\chi_i=\frac{\sqrt{m_i}\,T_i^{3/2}}{e^2B^2a},\qquad\chi_e=0.7\ {\rm m^2/s}. \tag{P7}$$

| W7-X, keV | $T_e$: (P4) | (P7) | (P10) | measured [7] | $T_i$: (P4) | (P7) | (P10) | measured |
|---|---|---|---|---|---|---|---|---|
| helium, 1.2 MW | 0.80 | 1.03 | 1.5 ± 0.4 | 1.3 | 0.67 | 0.80 | 0.97 ± 0.18 | 1.2 |
| helium, 3.9 MW | 1.34 | 3.23 | 3.8 ± 1.3 | 3.0 | 0.93 | 1.31 | 1.27 ± 0.23 | 1.7 |
| hydrogen, 3.9 MW | 1.57 | 3.53 | 3.4 ± 1.0 | 3.3 | 1.02 | 1.37 | 1.29 ± 0.25 | 1.6 |

- (P7) was chosen in [7] to describe these plasmas, so its agreement is no independent test. (P10) and (P12) contain no measurement.
- (P10) and (P12) take the lines of the standard configuration without pressure. The equilibrium of another plasma with $\beta=4.5$ %, whose drift by the
  gradient of $B$ almost vanishes, gives $T_e(0)$ higher by 0.2 to 0.4 keV.
- Stored energy at 3.9 MW: 0.49 MJ in helium and 0.53 MJ in hydrogen with (P10), 0.52 ± 0.04 MJ measured.
- Density and absorbed power are the profiles in Figs. 3 and 7 of [7]. They matter: a flat density of $7.5\cdot10^{19}$ m$^{-3}$ lowers $T_e(0)$ at 3.9 MW to 2.1 and
  1.9 keV and the energy to 0.41 and 0.48 MJ, and heating within a Gaussian of width 0.15 raises $T_e(0)$ to 1.8 keV at 1.2 MW and 4.4 and 3.8 keV at 3.9 MW.
- (P13) with the lines of the scaled standard configuration at 4 radii gives $T_e(0)=4.4\pm1.3$ keV, $T_i(0)=1.59\pm0.33$ keV and 0.69 ± 0.19 MJ in the
  hydrogen plasma, measured 3.3 keV, 1.6 keV and 0.52 ± 0.04 MJ. The electrons are too hot at both measured radii, 1.04 keV at $\rho=0.6$ against 0.8 keV.
  In helium at 1.2 MW it gives 1.8 ± 0.4 and 1.3 ± 0.2 keV, measured 1.3 and 1.2 keV, and 0.71 keV at $\rho=0.6$ against 0.48 keV for the electrons.
- (P10) with (P12) gives a $T_e(0)$ too high by 4 to 27 % and a $T_i(0)$ too low by 19 to 25 % in all three plasmas.

**ITER from the edge barrier inwards.** (P13) with calculated density, 50 MW of external heating, the pressure of electrons and ions at $\rho=0.9$ from the
[edge barrier](edge-barrier.md):

| Pressure, kPa | 67 | 89 | 117 | 130 |
|---|---|---|---|---|
| Fusion power, MW | 159 | 253 | 413 | 495 |

89 kPa is the calculated barrier, with an error of a factor 1.4 against measured ones. With $P\propto p^{1.7}$ from the table and the error 0.4 of the logarithm
of the power from the modes, taken as large as that of the temperatures above,

$$\sigma^2=(1.7\ln1.4)^2+0.4^2=0.70^2,\qquad P(Q\ge10)=1-\Phi\Big(\frac{\ln(500/253)}{0.70}\Big)=0.16. \tag{P14}$$

## Contradicting evidence

- At $\rho=0.33$ in JET $R/L_{Ti}$ is 3.4 to 4.0 at low and 6.0 to 8.7 at high rotation at similar flux [6]. (P4) contains neither rotation nor
  electromagnetic stabilisation.
- In W7-X the normalised ion gradient at $r/a=0.3$ falls while the flux rises [7]. No law of the form (P4) at constant $T_e/T_i$ does that.
- After pellets W7-X exceeds 3 keV [7], with density gradients that (P4) and (P7) ignore.

## Open points

- Heat pulses: no openly tabulated data were found, the electron stiffness is tested only through steady profiles.
- (P4): thresholds with density gradient and collisionality, rotation and electromagnetic effects.
- (P13): fast ions at finite $\beta$, a second line in stellarators.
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
8. Landreman et al., J. Plasma Phys. 91, E120 (2025), doi:10.1017/S0022377825100536, data doi:10.5281/zenodo.14867777 (CC BY 4.0). Fit: [script](../benchmarks/profile-transport/stellarator_itg.py)
9. Farcaş et al., arXiv:2511.04567, Eqs. (1) and (B1)
10. González-Jerez et al., arXiv:2107.06060, test 5, converted to $v_{th}=\sqrt{T/m}$
11. Mandell et al., arXiv:2209.06731, Table 1
12. GENE-Tango with electromagnetic fluctuations, arXiv:2511.03336, Fig. 7, read by [script](../benchmarks/profile-transport/iter_gene.py)
13. Kinsey et al., Transport Task Force meeting 2007, [poster](https://fusion.gat.com/conferences/ttf/files/poster/core/Kinsey-TTF07_pos.pdf), nonlinear GYRO runs with $1\le\kappa\le2$, $2\le R/a\le5$
