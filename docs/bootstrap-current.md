# Bootstrap current in the nested equilibrium

Question: which toroidal current does a plasma with given density and temperatures
drive in a quasi-symmetric field, and which equilibrium carries it?

Use: [nested 3D equilibrium](../doc/user/nested-equilibrium.md#bootstrap-current).
Code: `src/mhd/bootstrap_current.f90`.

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
species \(i\) with charge \(Z\) and \(n_i=n_e/Z\). \(\langle\cdot\rangle\): flux-surface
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

## Enclosed current

The surface average of \(\mu_0\,j\cdot B=B\cdot\nabla\times B\) with (1) and of
\(\nabla p=j\times B\) give

$$
\mu_0\langle j\cdot B\rangle=\frac{\langle B^2\rangle}{G+\iota I}
\Big(G\frac{dI}{d\psi}-I\frac{dG}{d\psi}\Big),\qquad
\frac{dG}{d\psi}+\iota\frac{dI}{d\psi}=-\mu_0\frac{dp}{d\psi}
\frac{G+\iota I}{\langle B^2\rangle}. \tag{4}
$$

Elimination of \(dG/d\psi\):

$$
\frac{dI}{d\psi}+\frac{\mu_0}{\langle B^2\rangle}\frac{dp}{d\psi}I
=\frac{\mu_0\langle j\cdot B\rangle}{\langle B^2\rangle},\qquad I(0)=0. \tag{5}
$$

(5) is linear, so the current (2) adds to a driven current.

## Discretisation

- (3) uses the angular grid of the solver at its radial points and the full
  \(|B|\), with its symmetry-breaking part. With
  \(\lambda=(1-x^2)/B_{\max}\) the integrand of \(f_t\) is smooth, 48 Gauss points.
- (5) is integrated with an integrating factor and the polynomial through the
  radial points of each element.
- The equilibrium is solved with \(I(\psi)\) prescribed, (2) and (5) are evaluated
  on it, and both steps repeat until \(I\) changes by less than
  `current_tolerance` of its maximum. The first current comes from the start map
  and the input `iota`.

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

## Tests

`bootstrap_current_*`: (2) against simsopt, (3) against quadrature for
the solver's map and for any flux chart, the extrema of \(|B|\) between grid points, (5) against Ampère's law on the solved field, and the QA
equilibrium against the published profiles.

## Open

- Reference and resolution study for the free boundary of a stellarator with coils.
- Fields without quasi-symmetry, which need the drift-kinetic current in the loop.

## References

1. A. Redl et al., Phys. Plasmas 28, 022502 (2021).
2. M. Landreman, S. Buller, M. Drevlak, Phys. Plasmas 29, 082501 (2022).
3. Data of [2], [doi:10.5281/zenodo.6810762](https://doi.org/10.5281/zenodo.6810762), CC BY 4.0.
