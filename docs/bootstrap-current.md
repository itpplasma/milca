# Bootstrap current in the nested equilibrium

Question: which toroidal current does a plasma with given density and temperatures
drive, and which equilibrium carries it?

Use: [nested 3D equilibrium](../doc/user/nested-equilibrium.md#bootstrap-current).
Code: `src/mhd/bootstrap_current.f90` (formula), `src/import/neoclassical_chart.f90` (drift kinetics).

## Model

In Boozer angles \(\theta,\varphi\), with \(2\pi\psi\) the toroidal flux,
\(\iota\) the rotational transform and \(2\pi I/\mu_0\) the enclosed toroidal current,

$$
B=\nabla\psi\times\nabla\theta+\iota\nabla\varphi\times\nabla\psi
=K\nabla\psi+I(\psi)\nabla\theta+G(\psi)\nabla\varphi. \tag{1}
$$

\(|B|\) depends on \(\psi\) and \(\theta-N\varphi\) only: \(N=0\) for a tokamak or a
quasi-axisymmetric field, \(N=\) `helicity` \(\cdot\) `nfp` for a quasi-helical one.
The drift-kinetic equation then equals that of a tokamak with
\(\iota\to\iota-N\) and \(G\to G+NI\), so the tokamak formula of Redl et al. [1]
holds [2, (A1)]:

$$
\langle j\cdot B\rangle=-\frac{G+NI}{\iota-N}\Big[L_{31}(p_e+p_i)\frac{d\ln n_e}{d\psi}
+p_e(L_{31}+L_{32})\frac{d\ln T_e}{d\psi}
+p_i(L_{31}+L_{34}\alpha)\frac{d\ln T_i}{d\psi}\Big]. \tag{2}
$$

\(n_e\), \(T\), \(p\): density, temperature, pressure of electrons \(e\) and of one ion
species \(i\) with charge \(Z\) and \(n_i=n_e/Z\). Where [fast ions](steady-plasma.md#beams) or impurities make \(x=n_i/n_e\) depend on the radius,
\((p_e+p_i)\,d\ln n_e/d\psi\) becomes \((dp_e/d\psi+dp_i/d\psi)\) at fixed temperatures, which adds \(n_eT_i\,dx/d\psi\), and \(n_e/Z\) in (5) becomes \(n_i\). \(\langle\cdot\rangle\): flux-surface
average. \(L_{31},L_{32},L_{34},\alpha\) are the fits (A2) to (A11) of [2]. Their
arguments are \(Z\), the trapped fraction \(f_t\) and the collisionalities
\(\nu_{*e},\nu_{*i}\):

$$
f_t=1-\frac34\langle B^2\rangle\int_0^{1/B_{\max}}
\frac{\lambda\,d\lambda}{\langle\sqrt{1-\lambda B}\rangle},\qquad
\nu_{*}\propto\Big|\frac{G+\iota I}{\iota-N}\Big|\Big\langle\frac1B\Big\rangle
\epsilon^{-3/2},\qquad
\epsilon=\frac{B_{\max}-B_{\min}}{B_{\max}+B_{\min}}. \tag{3}
$$

Prefactors and Coulomb logarithms: (A13) to (A16) of [2].

Hydrogen with impurities: \(Z\) is the effective charge, \(p_i\) and its gradients are sums over all ions. In \(\nu_{*i}\propto n_iZ^4\) the product becomes
\(\sum_bn_bZ_b^2=n_eZ_{\rm eff}\), since a hydrogen ion collides with all ions. This is the charge of Koh et al. [5] for hydrogen. \(n_iZ_{\rm eff}^4\), as
(A14) of [2] reads, is meant for one kind of ions and gives 6 times the collisions at \(Z_{\rm eff}=2.5\). The current of the case with carbon [below](#several-kinds-of-ions) is then
35 % instead of 10.5 % above the drift-kinetic one.

## Drift kinetics

Without symmetry no formula for \(\langle j\cdot B\rangle\) holds. The current and the fluxes then follow from the
[local drift-kinetic equation](drift-kinetics.md) of electrons and ions with the full linearised collision operator,

$$
\Big(v_\parallel\frac{B}{|B|}+v_E\Big)\cdot\nabla f_1+\dot\xi\,\frac{\partial f_1}{\partial\xi}-C(f_1)
=-v_d\cdot\nabla\psi\,\frac{\partial f_M}{\partial\psi},\qquad
\langle j\cdot B\rangle=\sum_a q_a\Big\langle B\int v_\parallel f_{1a}\,d^3v\Big\rangle. \tag{4}
$$

\(f_1\): deviation from the Maxwellian \(f_M\), whose \(\psi\) derivative is taken at fixed total energy, \(\xi=v_\parallel/v\),
\(v_d\): magnetic drift, \(v_E\): electric drift with \(B^2\to\langle B^2\rangle\), \(C\): collisions, \(q_a\): charge
of species \(a\).

- Input is any chart of nested surfaces: a map of the solver in memory or a VMEC file. Its Boozer angles may have either
  handedness.
- If \(|B|\) deviates from \(|B|(\theta-N\varphi)\) by less than `symmetry` = 2 % of its variation (root mean square),
  (4) is solved in one angle as a tokamak with \(\iota-N\) and \(G+NI\).
- Without symmetry the current depends on \(d\Phi/d\psi\) of the potential \(\Phi\). It is given or follows from
  \(\sum_a q_a\langle\Gamma_a\cdot\nabla\psi\rangle=0\). A scan with pitch-angle scattering finds the stable root and secant
  steps with the full operator reduce the net current to 0.1 % of the sum of both fluxes. In a field with broken helical
  symmetry the ion flux at the root of pitch-angle scattering is 2.2 times the electron flux, so the second step is needed.
- Several kinds of ions, each with charge, mass, density and temperature: `options%ion_charge`, `ion_mass`, `ion_density`, `ion_temperature` of
  `neoclassical_surfaces`, up to 12. Their charge has to be that of the electrons within 0.1 %, otherwise the program stops.
- In the equilibrium (4) is solved at a few radii. Between them \(\langle j\cdot B\rangle\) over

  $$
  f_t\Big|\frac{G}{\iota\,d\psi/ds}\Big|\Big[(T_e+T_i/Z)\Big|\frac{dn_e}{ds}\Big|+n_e\Big|\frac{dT_e}{ds}\Big|
  +\frac{n_e}{Z}\Big|\frac{dT_i}{ds}\Big|\Big] \tag{5}
  $$

  is a polynomial in \(\sqrt s\). `neoclassical_change` is the largest change of the current if one radius is left out.

## Enclosed current

The surface average of \(\mu_0\,j\cdot B=B\cdot\nabla\times B\) with (1) and of
\(\nabla p=j\times B\) give

$$
\mu_0\langle j\cdot B\rangle=\frac{\langle B^2\rangle}{G+\iota I}
\Big(G\frac{dI}{d\psi}-I\frac{dG}{d\psi}\Big),\qquad
\frac{dG}{d\psi}+\iota\frac{dI}{d\psi}=-\mu_0\frac{dp}{d\psi}
\frac{G+\iota I}{\langle B^2\rangle}. \tag{6}
$$

Elimination of \(dG/d\psi\):

$$
\frac{dI}{d\psi}+\frac{\mu_0}{\langle B^2\rangle}\frac{dp}{d\psi}I
=\frac{\mu_0\langle j\cdot B\rangle}{\langle B^2\rangle},\qquad I(0)=0. \tag{7}
$$

(7) is linear, so the current (2) or (4) adds to a driven current.

## Discretisation

- (3) uses the angular grid of the solver at its radial points and the full
  \(|B|\), with its symmetry-breaking part. With
  \(\lambda=(1-x^2)/B_{\max}\) the integrand of \(f_t\) is smooth, 48 Gauss points.
- (7) is integrated with an integrating factor and the polynomial through the
  radial points of each element.
- The equilibrium is solved with \(I(\psi)\) prescribed, (2) or (4) and (7) are evaluated
  on it, and both steps repeat until \(I\) changes by less than
  `current_tolerance` of its maximum. The first current comes from the start map
  and the input `iota`.

## Numerical errors

`neoclassical_surfaces` prints an error in front of its table. `neoclassical_gradient`, `dk_ambipolar_profile` and
`dk_energy_table` print theirs by the same rule (`coarser_resolution`): twice the sum of the changes with two thirds of the
points on the surface, two thirds of the polynomials in \(\xi\) and one Gauss point or element less in speed, each on its own, since
together they may cancel. While the polynomials do not resolve the layer at the trapped orbits, the error falls with
the inverse of their number, and the change is half of it. The estimate is no bound. It leaves out the equilibrium, the
harmonics of the Boozer angles and the models. A field taken as symmetric loses the fluxes of its asymmetry, which
the program says and the error does not hold. It costs about as much as the solution again or twice that, `errors = F`
skips it. For `neoclassical_gradient` it is the time of its derivatives three times over on the coarser grids.

## Results

Reference: equilibria at volume-averaged beta 2.5 % with
\(n_e=n_0(1-s^5)\), \(T_e=T_i=T_0(1-s)\) of Landreman et al. [2] and the
drift-kinetic solutions (SFINCS) published with them [3]. Quasi-axisymmetric (QA):
\(n_0=2.38\cdot10^{20}\) m⁻³, \(T_0=9.45\) keV. Quasi-helical (QH):
\(n_0=2.2\cdot10^{20}\) m⁻³, \(T_0=10\) keV.

\(-\langle j\cdot B\rangle\) in 10⁶ T A/m² on the published fields:

| s | QA, SFINCS | QA, MILCA drift-kinetic | QA, formula (2) | QH, SFINCS | QH, MILCA drift-kinetic | QH, formula (2) |
| --- | --- | --- | --- | --- | --- | --- |
| 0.1 | 1.763 | 1.691 | 1.692 | 0.589 | 0.559 | 0.579 |
| 0.3 | 2.198 | 2.140 | 2.252 | 0.869 | 0.841 | 0.850 |
| 0.5 | 2.473 | 2.416 | 2.508 | 1.184 | 1.171 | 1.176 |
| 0.7 | 2.284 | 2.232 | 2.235 | 1.434 | 1.432 | 1.459 |
| 0.9 | 0.712 | 0.675 | 0.656 | 0.870 | 0.851 | 0.853 |

- The drift-kinetic columns differ by up to 5.2 %, the formula differs from SFINCS
  by up to 7.9 %.
- Self-consistent QA: 2.770 MA with 8 × 8 and 2.775 MA with 10 × 10 Fourier modes,
  published 2.721 MA. The published \(\langle j\cdot B\rangle\) lies 2 to 3.3 %
  below (2) on its own field.

| s | I, MILCA (MA) | I, published (MA) | ι, MILCA | ι, published |
| --- | --- | --- | --- | --- |
| 0.3 | 0.804 | 0.780 | 0.4196 | 0.4125 |
| 0.5 | 1.533 | 1.497 | 0.4651 | 0.4582 |
| 0.7 | 2.269 | 2.225 | 0.4862 | 0.4813 |
| 0.9 | 2.731 | 2.681 | 0.4648 | 0.4604 |

- Free boundary, tokamak with 50 kA driven and 311 A bootstrap current: axis at
  0.9486 m. The Newton solver with the sum of both currents prescribed: 0.9479 m.
- Self-consistent QH: no converged current. It is 1.27 MA with 8 × 8 and 1.34 MA with
  12 × 12 modes, published 1.21 MA, and the 10 × 10 solve stops at a folding map.
  The published \(|\iota|\) has its minimum 1.006 next to the resonance
  \(\iota=-1\) of the mode \((m,n)=(4,4)\). The current lowers \(|\iota|\) to 1.000,
  the resonant displacement grows and with it \(f_t\) and the current.

- Free boundary, QA with the public coils of Wechsung et al., scaled to a minor radius of 1.7 m, beta 0.95 %,
  \(n_0=10^{20}\) m⁻³, \(T_0=8\) keV: 1.371 MA, last change 7e-6, 6 × 6 Fourier modes.

### Comparison with SFINCS and NEO-2

Same surface \(s=0.5\), gradients, Coulomb logarithm 17 and trajectories. Inputs, resolutions and sources of the
equilibria: [benchmark](../benchmarks/neoclassical-surfaces/README.md). \(\Gamma\), \(Q\): \(\langle\cdot\cdot\nabla\sqrt s\rangle\) of
the particle flux and of the flux of kinetic energy.

| Case | Code, points \(\theta\times\varphi\times\xi\) | \(\langle j\cdot B\rangle\) (T A/m²) | \(\Gamma_e\) (m⁻³ s⁻¹) | \(\Gamma_i\) | \(Q_e\) (W/m³) | \(Q_i\) |
| --- | --- | --- | --- | --- | --- | --- |
| QA | MILCA, 31 × 15 × 100 | -2.449e6 | 4.400e17 | 9.860e17 | 1.142e3 | 2.060e4 |
| | MILCA, one angle | -2.450e6 | 4.340e17 | 4.350e17 | 1.116e3 | 1.825e4 |
| | SFINCS, 51 × 15 × 140 | -2.471e6 | 4.398e17 | 9.684e17 | 1.140e3 | 2.060e4 |
| QH | MILCA, 41 × 21 × 140 | -1.063e6 | 3.761e16 | 3.492e17 | 1.230e2 | 3.970e3 |
| | SFINCS, 61 × 41 × 160 | -1.059e6 | 3.735e16 | 3.485e17 | 1.223e2 | 3.960e3 |
| W7-X, 3 kV · s | MILCA, 35 × 35 × 100 | -4.532e4 | 4.311e18 | 1.078e19 | 5.578e3 | 1.330e4 |
| | SFINCS, 43 × 43 × 160 | -4.549e4 | 4.313e18 | 1.076e19 | 5.581e3 | 1.333e4 |
| W7-X, no field | MILCA, 43 × 43 × 100 | -3.292e4 | 3.508e18 | 3.630e20 | 4.774e3 | 4.750e5 |
| | SFINCS, 59 × 59 × 200 | -3.270e4 | 3.514e18 | 3.637e20 | 4.782e3 | 4.763e5 |

| Tokamak | \(\langle j\cdot B\rangle\) (T A/m²) |
| --- | --- |
| MILCA, 25 points, 60 polynomials | -9.401e5 |
| MILCA, 41 points, 120 polynomials | -9.370e5 |
| NEO-2, 6 and 8 Laguerre and Legendre functions | -9.369e5, -9.356e5 |

- Current: 0.9 % (QA), 0.4 % (QH), 0.4 % (W7-X with field), 0.7 % (W7-X without field), 0.15 % (tokamak).
- Last refinement, W7-X without field: MILCA changes by 0.2 % from 35 × 35 to 43 × 43 points, SFINCS by 0.6 % from
  51 × 51 to 59 × 59.
- Fluxes: within 0.7 %, but \(\Gamma_i\) of QA is 1.8 % above SFINCS. 0.5 % of it come from the
  [radial current of the file](stability-flux-coordinates.md#radial-current), which MILCA removes, the rest is open. The MILCA values
  of QA with one angle still contain this current.
- One angle: the current of the QA field agrees within 0.01 % with both angles in 2.7 s instead of 4 min. The ion flux of
  the remaining asymmetry is lost, so one angle gives 0.44 of the ion particle flux and 0.89 of the ion heat flux.
- W7-X, field from equal fluxes: \(d\Phi/d\sqrt s=5.79\) kV, \(\langle j\cdot B\rangle=-3.79\cdot10^4\) T A/m² at 43 × 43 points. Formula (2) for a
  tokamak gives \(-2.23\cdot10^6\), a factor of 59 too much.

## Tests

### Several kinds of ions

Deuterium with carbon, \(Z_{\rm eff}=2.5\), in the field \(|B|=1+0.1\cos\theta+0.03\sin2\theta\) of a tokamak with \(\iota=5.3\), \(T_e\approx1.1\) keV, \(T_i\approx1.6\) keV, Coulomb logarithms 17
(test `neoclassical_chart_ions`, which lists the plasma). SFINCS: 51 angles, 180 polynomials, 10 speeds, last change at most 0.3 %. MILCA changes by at most 0.5 % with 100 polynomials and 12 elements in speed.

| | \(\langle j\cdot B\rangle\) (T A/m²) | \(\Gamma_e\) (m⁻³ s⁻¹) | \(\Gamma_D\) | \(\Gamma_C\) |
| --- | --- | --- | --- | --- |
| SFINCS | 2.2611e4 | 7.3452e16 | 2.9715e17 | -3.6993e16 |
| MILCA, 31 × 60, over SFINCS | -0.38 % | -0.04 % | -0.52 % | 0.04 % |

Two halves of one kind of ions give the fluxes of the whole within 1.3e-7. The charge that the ions carry out is that of the electrons within 0.2 %.

`bootstrap_current_*`: (2) against simsopt, (3) against quadrature for
the solver's map and for any flux chart, the extrema of \(|B|\) between grid points, (7) against Ampère's law on the solved field, and the QA
equilibrium against the published profiles. `neoclassical_chart`: a helically symmetric field in one and in two angles
and in angles of both handednesses gives the current and the fluxes of the equivalent tokamak, formula (2) holds within
5 %, and without symmetry both fluxes agree at the electric field found. `neoclassical_surfaces`: the program from an
equilibrium file to SI units.

## Open

- Reference and resolution study for the free boundary of a stellarator with coils.
- Magnetic drift within the surface, variation of the potential on the surface, the change of speed and pitch by the
  electric field (all optional in SFINCS) and relativistic electrons (optional in NEO-2) are absent from (4).
- At low collisionality the number of Legendre polynomials grows. The pitch levels of NEO-2 adapt to the boundary layers.
- Next to a low-order rational surface or the axis the local equation (4) loses its validity. No error of this kind is
  estimated.

## References

1. A. Redl et al., Phys. Plasmas 28, 022502 (2021).
2. M. Landreman, S. Buller, M. Drevlak, Phys. Plasmas 29, 082501 (2022).
3. Data of [2], [doi:10.5281/zenodo.6810762](https://doi.org/10.5281/zenodo.6810762), CC BY 4.0.
4. R. Hager, C. S. Chang, Phys. Plasmas 23, 042503 (2016), (1) of [PPPL-5244](https://bp-pub.pppl.gov/pub_report/2016/PPPL-5244%20Report.pdf).
5. S. Koh et al., Phys. Plasmas 19, 072505 (2012), as quoted in [4].
