# Transport of impurities

Radial flux of trace and other impurities in tokamaks, quasi-symmetric and other stellarators from one
equation and turbulent flux from linear modes, density of tungsten in a steady plasma, its radiation and dilution.

| Field | Solver of the local drift-kinetic equation | Time per surface and state |
|---|---|---|
| axisymmetric, quasi-symmetric (one angle) | `moment_transport_scaled`, the fast form below | 0.1 ms |
| other (two angles) | `surface_transport` ([drift-kinetics.md](drift-kinetics.md)) | 0.5 min on 6 cores |

Both have the same drives and units, so that `milca_impurity_transport` treats their matrices alike.

## Equation

For species \(a\) at speed \(v\), with the pitch \(\xi=v_\parallel/v\), the relative change \(h\) of the
Maxwellian, the monoenergetic operator \(V\) (streaming, mirror force, electric drift) and the Lorentz
operator \(L\),

\[ V h + \nu L h = s\,A + \xi\,r, \qquad r = \nu h_1 + C_1[h_1]. \tag{1} \]

\(\nu\) is the rate of deflection, \(s A\) the radial drift times the gradients, \(h_1\) the part of \(h\)
proportional to \(\xi\) and \(C_1\) the full linearised collision operator on it, which conserves the
momentum of all species together. All other Legendre degrees keep pitch-angle scattering alone.

Continuity at each speed fixes the form of the flow, with \(b=B/B_0\),

\[ h_1 = c\,b + d\,g, \qquad b^2\nabla_\parallel (g/b) = -\frac{2}{b}\,\nabla_d b, \qquad \langle b g\rangle=0,
\tag{2} \]

where \(\nabla_d b\) is the derivative of \(b\) along the radial drift. The responses to the three drives
\(s\), \(\xi b\), \(\xi g\) therefore close (1). They depend on the surface, \(\nu/v\) and
\(\omega/v\) alone, with the electric drift \(\omega=E_r/\psi'\), and are tabulated once. The unknowns
\(c, d\) of all species and speeds follow from one small linear system.

The table holds the combinations that vanish or are constant in a symmetric field. The part
\(L''\) of the radial response that is left after the Pfirsch-Schlueter and the viscous flux are taken out is
zero there. It is the only part through which \(E_r\) moves particles.

## Density and radiation

With the main ions of density \(n_i\), one temperature \(T_i\) and the electric field, (1) gives per surface

\[ \langle\Gamma_z\cdot\nabla\rho\rangle = -D_{nc}\,n_z' + V_{nc}\,n_z, \qquad
V_{nc} = V_n\frac{n_i'}{n_i} + V_T\frac{T_i'}{T_i} + V_E\frac{Z e\,\Phi'}{T_i}, \qquad ' = d/d\rho, \tag{5} \]

for the mean charge \(Z(T_e)\) in coronal equilibrium. Turbulence enters as a diffusivity \(D_t\) [m²/s] and a speed
\(V_t\) [m/s] at the faces of the grid (`impurity_flow`). Without a source the density of the impurity is

\[ \frac{n_z'}{n_z} = \frac{V' V_{nc} + A\,r' V_t}{V' D_{nc} + A\,D_t}, \qquad A = V'\langle|\nabla\rho|^2\rangle, \tag{6} \]

with the volume \(V(\rho)\) and the local minor radius \(r(\rho)\).

**Turbulent coefficients** (`impurity_turbulence`). The impurity is a trace of density \(10^{-10}n_e\) at the ion temperature in the
[modes of a field line](gyrokinetics.md#turbulent-fluxes) that also carry the heat. With \(K\) the factor of (P13) in
[profile-transport.md](profile-transport.md#modes) for the particle flux over \(n\), times `line_stiffness`, and the fluxes \(F\) per
trace density by the drift of the ballooned field (convection), \(-n_z'/n_z\) (diffusion) and \(-T_i'/T_i\) (thermodiffusion),

\[ A\,D_t = V'K\,F_n, \qquad A\,r'V_t = V'K\left(F_c - F_T\,\frac{T_i'}{T_i}\right). \tag{7} \]

`mode_radii` gives (7) at its radii, linear in between, in tokamaks and stellarators. Otherwise \(D_t\) is uniform and \(V_t\propto\rho\).

**Feedback on the plasma.** At each node [`profile_transport`](profile-transport.md) takes from \(c=n_z/n_e\)

\[ p_{rad} = n_e^2\,c\,L_W(T_e), \qquad \frac{\delta n_i}{n_e} = -\frac{cZ}{Z_i}, \qquad \delta Z_{\rm eff} = cZ(Z-Z_i), \tag{8} \]

with \(dL_W/dT_e\) in the Newton step, at fixed \(c\) and \(Z\). \(L_W\) contains the bremsstrahlung at tungsten, so \(cZ^2\) does not count in the
bremsstrahlung of the other ions. Density and profiles alternate until both settle. With modes the inner loop uses
their linear law, and new modes follow only after it. \(L_W\) and \(Z\) are
the fits of [Mavrin (2018)](https://doi.org/10.1080/10420150.2018.1462361). They lie within 4 % and 0.8 % of
[Pütterich et al. (2010)](https://doi.org/10.1088/0029-5515/50/2/025012), Table 2.

`impurity_confinement` gives the slowest decay time of the same operator, the confinement time after laser blow-off.

## Limits

A heavy collisional impurity of charge \(Z\) in ions of charge 1 has

\[ \Gamma_z = -D\left[n_z' - Z n_z\left(\frac{n_i'}{n_i}-\frac{1}{2}\frac{T'}{T}\right)\right], \qquad
D = \frac{m_z\nu_s T}{(Z e)^2}\,\frac{(Gq)^2}{(B_0\psi')^2}
\left[\langle g^2\rangle + \frac{\langle |\nabla\psi|^2/b^2\rangle}{(Gq)^2}\right], \tag{3} \]

\[ m_z\nu_s = \frac{4\sqrt{2\pi}}{3}\, n_i\left(\frac{Z e^2}{4\pi\varepsilon_0}\right)^2
\frac{\sqrt{m_i}\,\ln\Lambda}{T^{3/2}}. \tag{4} \]

\(G\) is the covariant toroidal field, \(\nu_s\) the drag rate. The second term in the bracket of (3) is the
classical flux. \(D\) does not depend on \(Z\), so the sum over the charge states needs the mean charge only.

| Field | Flux by \(E_r\) |
|---|---|
| axisymmetric, quasi-symmetric | zero, because \(L''=0\) and collisions conserve momentum |
| other | along \(Z e E_r\): inward for \(E_r<0\) (ion root), outward for \(E_r>0\) (electron root) |

## Results

**Largest tungsten density.** Tungsten without source. Numbers: density over \(n_e\) at the edge of the model. ITER with 50 MW of external heating and
\(\rho=0.9\) as edge has the turbulent flux (7) of the modes at four radii (`mode_radii = 4`). The range is the flux divided and multiplied by 1.5 (`line_stiffness`),
the error of its amplitude.

| ITER ([inputs](profile-transport.md)) | (7), 4.5 keV at the edge | 0.67 to 1.5 times the flux | 3.6 keV at the edge | uniform \(D_t=1\) m²/s, \(V_t=0,-1,1\) m/s |
|---|---|---|---|---|
| two thirds of the power without tungsten cross the edge | \(3.2\times10^{-5}\) | 3.5 to \(2.7\times10^{-5}\) | \(2.4\times10^{-5}\) | 4.0, 2.7, \(5.5\times10^{-5}\) |
| one third | \(6.2\times10^{-5}\) | 7.1 to \(5.3\times10^{-5}\) | \(4.8\times10^{-5}\) | 7.6, 5.1, \(11\times10^{-5}\) |
| none, extrapolated | \(9.6\times10^{-5}\) | 11 to \(8.0\times10^{-5}\) | \(7.3\times10^{-5}\) | 10, 6.8, \(14\times10^{-5}\) |

- The columns with modes were calculated while the bremsstrahlung at tungsten still counted twice, in \(L_W\) and in that of \(Z_{\rm eff}\). The uniform column rose by up to 3 % at two
  thirds and one third when it was counted once, so the same is expected there.
- \(n_W/n_e\) falls by 6 % inside of the edge and is 2.3 times the edge value on the axis.
- Fusion power stays within 3 % between 2 and \(8\times10^{-5}\) (348 to 357 MW). \(T_e(0)\) falls from 30.9 to 27.4 keV, \(T_i(0)\) rises from 17.8 to 18.6 keV.
- Stellaris, 268 MW after its own radiation, uniform \(D_t=0.7\) m²/s, \(V_t=0,-0.5,0.5\) m/s: tungsten radiates all of it at 3.4, 2.6 and
  \(4.2\times10^{-5}\), without dilution.
- Stellaris with modes on the same terms: 198 MW cross the edge at \(n_W/n_e=10^{-5}\) and 110 MW at \(2\times10^{-5}\) there, none at 3.2\(\times10^{-5}\), extrapolated.
  The turbulent flux times 0.29 and 3.5 changes the first value to 198 and 195 MW, because tungsten stays nearly as flat as the density.
- Fajardo et al. (IAEA Fusion Energy Conference 2025, preprint IAEA-CN-316-2857) find Q > 10 in ITER up to
  \(5\times10^{-5}\) at the top of the pedestal with gyrofluid turbulence.
- Without turbulence screening empties the core of ITER: (3) at a flat density gives \(n_z\propto T^{-Z/2}\).
- With fusion instead of fixed heating Stellaris has a second, thermally unstable burning state, in which radiation raises the
  temperature. `centre` selects the state.

## Checks

`ctest -R 'dk_moment|impurity_transport|gk_turbulent_flux|profile_transport_impurity'`, deuterium with a trace of tungsten:

| Check | Reference | Result |
|---|---|---|
| \(D\), ion density gradient, temperature screening at 1 keV, \(10^{21}\) m⁻³ | (3): 1, 1, \(-1/2\) | 0.995, 0.995, \(-0.506\) |
| flux of tungsten by \(E_r\) over the flux by gradients, axisymmetric and helical | 0 | below \(10^{-3}\) |
| net charge flux over the sum of the magnitudes, axisymmetric and helical | 0 | 0.3 %, 0.1 % |
| Onsager symmetry without field symmetry | 0 | \(3\times10^{-4}\) |
| ion flux at 10 keV, \(10^{20}\) m⁻³, tokamak and rippled field | `surface_transport` | 0.96 to 1.00 |
| tungsten flux by gradients of the ions, same cases | `surface_transport` | 0.97 to 1.02 |
| turbulent flux (7) of a trace of the main ions | electron flux of the profile solver | equal to 5 digits |
| turbulent flux per density of tungsten at \(10^{-6}n_e\) | the same at \(10^{-10}n_e\) | \(1\times10^{-4}\) |
| profiles with carbon by (8) | carbon in `zeff` and `cooling` | \(6\times10^{-15}\) |

**SFINCS.** Trace of W⁴⁰⁺ in W7-X at mid volume, 1.5 keV, \(5\times10^{19}\) m⁻³, potential \(\varphi s\),
\(\langle\Gamma\cdot\nabla\rho\rangle/n\) with 15 x 21 angles and 32 Legendre degrees in both codes
([recipe](../benchmarks/neoclassical-surfaces/README.md)):

| \(\varphi\) [kV] | \(D\) [10⁻³ s⁻¹] SFINCS | `surface_transport` | fast form | \(V\) [s⁻¹] SFINCS | `surface_transport` | fast form |
|---|---|---|---|---|---|---|
| 0 | 5.43 | 5.33 | 5.46 | -0.374 | -0.380 | -0.259 |
| 1 | 2.744 | 2.737 | 4.26 | -0.1104 | -0.1111 | -0.1994 |
| 3 | 2.133 | 2.129 | 2.84 | -0.1771 | -0.1780 | -0.2504 |
| 6 | 1.970 | 1.970 | 2.00 | -0.4141 | -0.4189 | -0.3829 |
| classical part | 20.45 | 20.12 | | -1.099 | -1.119 | |

**Published W7-X case.** Coefficients of [Langenberg et al. (2020)](https://doi.org/10.1063/5.0004462), Fig. 4, with
profiles and field read from their Fig. 1 ([script](../benchmarks/impurity-transport/README.md)), pure hydrogen,
\(\Gamma=-D\,n_z'+v\,n_z\) in m²/s and m/s:

| \(\rho\) | Impurity | \(D\) [10⁻³] MILCA | SFINCS | DKES | \(v\) MILCA | SFINCS | DKES |
|---|---|---|---|---|---|---|---|
| 0.2 | Si¹²⁺ | 4.57 | 6.24 | 5.56 | 0.20 | 0.24 | 0.21 |
| 0.3 | Si¹²⁺ | 4.50 | 6.06 | 5.38 | 0.29 | 0.34 | 0.27 |
| 0.4 | Si¹²⁺ | 4.41 | 5.83 | 5.24 | 0.34 | 0.41 | 0.33 |
| 0.5 | Si¹²⁺ | 4.35 | 5.64 | 5.30 | 0.37 | 0.45 | 0.38 |
| 0.7 | Si¹²⁺ | 3.64 | 4.59 | 3.92 | -0.010 | -0.006 | -0.029 |
| 0.8 | Si¹²⁺ | 3.45 | 4.45 | 3.89 | -0.025 | -0.021 | -0.057 |
| 0.9 | Si¹²⁺ | 3.18 | 4.18 | 3.86 | -0.013 | -0.005 | -0.047 |
| 0.2 | W⁴⁴⁺ | 2.50 | 3.69 | 3.09 | 0.13 | 0.10 | 0.099 |
| 0.3 | W⁴⁴⁺ | 2.49 | 3.69 | 3.12 | 0.18 | 0.16 | 0.17 |
| 0.4 | W⁴⁴⁺ | 2.45 | 3.64 | 3.12 | 0.21 | 0.19 | 0.23 |
| 0.5 | W⁴⁴⁺ | 2.40 | 3.58 | 3.08 | 0.20 | 0.21 | 0.24 |
| 0.7 | W⁴⁴⁺ | 2.38 | 3.55 | 3.00 | 0.012 | 0.027 | -0.017 |
| 0.8 | W⁴⁴⁺ | 2.29 | 3.47 | 2.98 | 0.029 | 0.054 | -0.005 |
| 0.9 | W⁴⁴⁺ | 2.28 | 3.47 | 3.07 | 0.093 | 0.15 | 0.10 |

- Where SFINCS gives \(|v|>0.1\) m/s, \(v\) has its sign and lies within 2 to 23 % of it, for tungsten at \(\rho=0.9\) 40 %.
- \(D\) is 21 to 27 % below SFINCS for silicon and 32 to 34 % for tungsten. SFINCS uses one Coulomb logarithm for all pairs,
  about 17.9 here against 15.7 (Si) and 14.4 (W), which gives 12 % and 20 %. The rest is open. The paper does not state the
  effective charge. With equal inputs both codes agree within 2 % (table above).

**Measured confinement time.** The published \(D\) and \(v\) of DKES alone give 9.6 s for silicon and 3.6 s for
tungsten in `impurity_confinement`, 16.2 s and 3.0 s in the STRAHL runs of the paper, which treat the edge differently.
The measured time of about 0.07 to 0.08 s needs an added uniform \(D_t\approx0.6\) m²/s. The time then changes by at most
3 % from silicon to tungsten. Turbulence sets the impurity transport of this plasma, and the neoclassical flux is not tested
by the measurement.

**Turbulent confinement time in W7-X.** (7) at the measured profiles of the same paper, turbulence alone, amplitude of the
[rule](gyrokinetics.md#stellarator-flux-rule) without adjustment:

| | Si | Fe | W |
|---|---|---|---|
| (7) | 65 ms | 63 ms | 63 ms |
| measured | 70 to 80 ms | | |

| \(\rho\) | 0.24 | 0.41 | 0.58 | 0.74 | 0.91 |
|---|---|---|---|---|---|
| Heat of the modes [MW] | 0.39 | 3.5 | 6.5 | 4.0 | 0.47 |
| \(D_t\) of silicon [m²/s] | 0.53 | 2.0 | 2.5 | 1.0 | 0.23 |

- The paper does not state the heating. In a steady plasma without radiation the heat would not fall from 6.5 to 0.47 MW towards the edge, so the gradients or the modes are
  off there.
- The small change from silicon to tungsten agrees with the measurement, which finds at most a weak dependence on the charge.

**Boron in ASDEX Upgrade.** Gradient \(R/L_{nB}\) without flux at half radius, 29 discharge phases of
[Casson et al. (2013)](https://doi.org/10.1088/0029-5515/53/6/063026), means over groups of the gradient \(u'\) of the toroidal rotation.
GKW: their quasilinear runs without the flux driven by \(u'\). (7) contains the drive by \(u'\), no Coriolis force.

| \(u'\) | Phases | Measured | (7) | GKW | rms, (7) to measured | rms, GKW to measured |
|---|---|---|---|---|---|---|
| below 1.2 | 9 | 1.91 | 1.64 | 0.97 | 0.48 | 0.95 |
| 1.2 to 2 | 12 | 0.15 | -0.11 | 0.76 | 0.41 | 0.87 |
| above 2 | 8 | -0.58 | -1.06 | 0.51 | 0.75 | 1.58 |
| all | 29 | 0.49 | 0.17 | 0.75 | 0.54 | 1.13 |

- Nothing was fitted. The correlation with the measurement is 0.94, that of GKW 0.63. Without the drive by \(u'\) (7) has an rms of 1.8 and a correlation of 0.2.
- At \(u'<1.2\) (7) gives the mean but not the order of the phases, correlation 0.2.
- (7) lies too low on average by 0.32 and most at strong rotation, by 0.5. GKW has the Coriolis drift and the measured shape, (7) concentric ellipses.
- The result does not depend on the direction of the rotation (mean difference 0.004). The collision rate is \(0.1\,c_s/a\) for all phases.

## Errors

**Fast form without symmetry.** The impurity density on the surface relaxes to a Maxwellian by collisions, while (1)
treats every speed alone. This matters once the electric drift outruns the parallel diffusion,

\[ S = \frac{\omega\,\nu_s m_z}{\kappa^2 T} \gtrsim 0.3, \qquad \kappa = \iota B_0/(G+\iota I). \tag{9} \]

Tungsten flux by the ion density gradient over `surface_transport`, ripple 4 %, eight \(\omega\) per decade:

| \(T\) [keV] | \(S\) | ratio |
|---|---|---|
| 10 | 0 to 0.22 | 0.99 to 1.05 |
| 3 | 0 to 0.09 | 1.07 to 1.09 |
| 3 | 0.29 | 1.13 |
| 3 | 0.59 | 1.36 |
| 3 | 1.2 | 2.2 |
| 3 | 2.3 | 4.9 |

Main ions stay within 2 % throughout. In W7-X (SFINCS table above) the fast form is up to 1.8 times off, also without electric
field, where it overestimates the ion fluxes by 17 to 27 %. A field with two angles therefore takes `surface_transport`.

**Table.** Two \(\omega\) per decade cost 10 to 20 %, eight below 2 %.

**Speed grid.** Tungsten slows down deuterium that is as slow as itself. Five elements refined towards zero
(edges 0, 0.2, 0.7, 1.6, 3, 5) leave 0.1 % net charge flux, five equal ones 31 %.

**Rational surfaces.** (2) has no solution if the grid holds a harmonic that is constant along the field.
The status is then `MOMENT_SINGULAR`.

**Composition.** The impurity collides with the main ions and itself. Light impurities add drag in proportion to their
share in \(\sum n Z^2\), 40 % at an effective charge of 1.7, which raises \(D_{nc}\) and \(V_{nc}\) alike.

**Coupling with modes.** The solver settles in 6 Newton steps up to the density where the radiation exceeds the heating. Beyond it there is no steady state and the
program says that the fluxes did not settle.

**Variation on the surface.** A toroidal rotation \(\Omega\) and a potential \(\Phi_1\) vary \(n_z\) poloidally. For a
density \(\propto 1+\delta\cos\theta\) and \(B\propto 1-\epsilon\cos\theta\) the geometric factor
\(\langle n_z/B^2\rangle-\langle B^2/n_z\rangle^{-1}\) of
[Casson et al. (2015)](https://doi.org/10.1088/0741-3335/57/1/014031) rises by

\[ \left(1+\frac{\delta}{2\epsilon}\right)^2, \qquad \frac{\delta}{2\epsilon}=\frac{m_z\Omega^2R^2}{2T}
\quad\text{for rotation alone}, \tag{10} \]

which multiplies \(D_{nc}\) and the part of \(V_{nc}\) by the density gradient. It is not contained. `surface_transport` takes
a prescribed \(\Phi_1\).

## Cost

| Step | Time |
|---|---|
| table, axisymmetric surface | 0.02 s |
| table, 17 x 13 angles, 40 Legendre degrees, 1230 points, 6 cores | 16 s |
| `moment_transport` | 0.14 s |
| `moment_transport_scaled`, species of one temperature | 0.1 ms |
| `surface_transport` for comparison, axisymmetric and 17 x 13 angles | 5 s, 40 s |
