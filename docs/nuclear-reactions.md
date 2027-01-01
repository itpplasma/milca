# Nuclear reactions

Fusion reactions enter MILCA at every level from few-body nuclear theory to
reaction-rate kernels for the plasma distributions MILCA computes. The
[proton-proton](pp-fusion.md) and [pionless EFT](pp-fusion-eft.md)
calculations are the first instances.

## Hierarchy

**N0. Few-body nuclear theory.** Bound and scattering states of the compound
systems of light-ion fusion (D-T, D-³He, D-D) from nucleon-nucleon and
three-nucleon interactions of chiral or pionless effective field theory, by
few-body methods (Faddeev-Yakubovsky, hyperspherical harmonics, the no-core
shell model with continuum). QCD enters only through the low-energy constants
of these theories. A lattice-QCD calculation of these cross sections is out of
reach and not planned. p-¹¹B, with twelve nucleons and a three-alpha final
state, is beyond few-body exactness and enters at N1 and N2.

**N1. Potential and cluster models.** Two-body potentials with Coulomb
distortion, as in the pp calculation, and cluster models such as three-alpha
descriptions of ¹²C states for p-¹¹B.

**N2. R-matrix.** Resonance parameters fitted to measured cross sections
(Descouvemont and Baye 2010) give the astrophysical S factor S(E) with its
uncertainty.

**N3. S factor and Gamow factor.** σ(E) = S(E)/E · exp(-(E_G/E)^½), with E
the centre-of-mass energy and E_G the Gamow energy, and the Maxwellian
reactivity, checked against Bosch and Hale (1992) for D-T, D-³He and D-D, and
against Nevins and Swain (2000) and Sikora and Weller (2016) for p-¹¹B.
`test_fusion_reactivity` evaluates D-T from Bosch and Hale and p-¹¹B from Wang
et al. (2026).

**N4. Rate kernels for non-Maxwellian plasmas.** Reaction rates and product
spectra for beam-target, anisotropic and fast-ion-tail distributions, and
birth spectra of alphas and of the three alphas of p-¹¹B as kinetic sources.
`test_fusion_beam_target` covers beams on Maxwellian targets. Plasma screening
of the reaction (Salpeter 1954) connects to the
[quantum plasma](quantum-plasma.md) branch.

**N5. Nuclear elastic scattering.** Large-angle nuclear scattering of MeV ions
as a collision operator next to the Coulomb operator. Its weight in fast-ion
slowing down depends on fuel and temperature and is computed, not assumed. It
grows with the ion temperatures of advanced fuels.

## Accuracy of the reactivities

MILCA takes the fits of Bosch and Hale for D-T, D-D and D-³He. For D-T they lie up to 3.0 % above a newer evaluation and 2.5 ± 0.9 % above the
measured cross sections, for D-D and D-³He up to 6.7 and 7.5 % below the newer evaluation. These differences lie within the errors of both sides. Bosch and Hale state
3, 6 and 10 % for the reactivities of D-T, D-D and D-³He and 2, 5 and 10 % for the cross sections below 1 MeV. Test `fusion_rates`, [data and sources](../benchmarks/fusion-rates/README.md).

$$\langle\sigma v\rangle=\sqrt{\frac{8}{\pi m}}\,T^{-3/2}\!\int_0^\infty\! S\,e^{-E/T-B/\sqrt E}\,dE
\;\to\; \sqrt{\frac{8}{\pi m}}\,T^{-3/2}\,S\,E_0\sqrt{\frac{4\pi}{\tau}}\,e^{-\tau}\Big(1+\frac{5}{12\tau}-\frac{35}{288\tau^2}+\frac{665}{10368\tau^3}+\dots\Big),\quad
\tau=3\Big(\frac{B^2}{4T}\Big)^{1/3}\!,\; E_0=\frac{\tau T}{3}$$

for a constant $S$, $B$ the square root of the Gamow energy. A tangent $S+S'(E-E_0)$ adds $\tfrac{35}{36}S'T$ to the bracket times $S$.

| Limit | Deviation |
|---|---|
| average with constant $S$, $\tau$ = 19 to 68, against the series with five terms | 1e-7 at $\tau=19$, the size of the sixth term |
| order of the rest after two terms | $\tau^{-2}$ |
| slope $d\ln\langle\sigma v\rangle/d\ln T$ of the fit at 0.2 keV (D-³He 0.5 keV) against the tangent | 1e-3 |
| value there, two separate fits | D-T 1.2, D-D 2.0 and 2.6, D-³He -1.3 % |

Newer evaluation: R matrix (D-T, D-³He) or few-body theory (D-D), fitted to the measurements with their scale errors by Bayesian statistics. Differences of the
reactivity of MILCA in %:

| $T$ [keV] | D-T | D-D n | D-D p | D-³He |
|---|---|---|---|---|
| 2 | 2.2 | 2.8 | 3.6 | -1.3 |
| 5 | 2.8 | 1.2 | 2.0 | -1.3 |
| 10 | 1.6 | -0.4 | 0.1 | -2.5 |
| 20 | 1.1 | -2.5 | -2.5 | -6.6 |
| 50 | 2.4 | -4.9 | -5.8 | -3.3 |
| largest, 1 to 90 keV | 3.0 | -5.4 | -6.7 | -7.5 |
| error of the evaluation | 0.2 to 0.5 | 1.1 | 1.1 | 1.1 to 1.6 |

The evaluation of D-T ends at 50 keV. D-D and D-³He are tabulated at 2.15, 5.17, 10.3, 21.5 and 51.7 keV.

Measured S factors, mean of $S_{\rm fit}/S_{\rm measured}-1$ in %. The error holds scale, energy scale and scatter:

| Reaction | Experiments | Mean | Lowest and highest experiment |
|---|---|---|---|
| D-T | 4 | 2.5 ± 0.9 | 1.2 ± 2.0 (Arnold 1953), 7.8 ± 4.3 (Kobzev 1966) |
| D-D n | 5 | -1.4 ± 1.7 | -7.1 ± 3.4 (Greife 1995), 10.5 ± 6.5 (Krauss 1987) |
| D-D p | 5 | -0.1 ± 1.8 | -5.4 ± 2.7 (Leonard 2006), 11.5 ± 6.4 (Krauss 1987) |
| D-³He | 6 | -1.5 ± 1.8 | -6.9 ± 8.0 (Krauss 1987), 3.2 ± 4.5 (Geist 1999) |

- The fusion power of a D-T plasma at 8 to 20 keV is 1 to 2 % too high if the newer evaluation is right. The fits stay, because their stated 3 % covers this.
- D-D at 50 to 320 keV: the experiments of 1995 and 2006 lie above the fit by 4 to 7 %, that of 1990 below 60 keV agrees with it. The evaluation weighs
  all of them.
- Points where electrons of the target lower the barrier by more than 2 % are left out: below 8 keV for D-T and D-D, below 52 keV for D-³He.
- Shared: the older measurements were known to both evaluations. Only Greife 1995, Leonard 2006, Geist 1999 and Aliotta 2001 are newer than the fits.
- Brown 1987 (3.5 %) is a fifth D-T experiment, but its scale is that of Jarmie 1984, so it does not enter the mean.
- Open: which level of D-T is right. The fit comes from an R matrix with the scattering data of all channels of ⁵He, not from the D-T data alone. A later fit with free
  scales also raises Jarmie 1984 and Brown 1987, by 1.7 and 2.5 % (Brown and Hale 2014, as quoted by de Souza et al.). The newer evaluation leaves Jarmie 1984 as measured.
  Thermal D-T neutrons would have to be measured to 1 % to decide it in a plasma.

## Order

After the first radiation slice (ROADMAP P1g): N3 and N4 for D-T, D-³He and
p-¹¹B with published S factors, so that the p-¹¹B power balance of
[QED and radiation](qed-radiation.md) uses MILCA's own rate kernels. Then N2,
N5, the extension of N1 from pp to D-T, and N0.

## Sources

- E. E. Salpeter, Aust. J. Phys. 7, 373 (1954).
- H.-S. Bosch and G. M. Hale, Nucl. Fusion 32, 611 (1992).
- W. M. Nevins and R. Swain, Nucl. Fusion 40, 865 (2000).
- P. Descouvemont and D. Baye, Rep. Prog. Phys. 73, 036301 (2010).
- M. H. Sikora and H. R. Weller, J. Fusion Energy 35, 538 (2016).
- R. S. de Souza et al., Phys. Rev. C 99, 014619 (2019) and Astrophys. J. 872, 75 (2019).
- À. Gómez Iñesta, C. Iliadis and A. Coc, Astrophys. J. 849, 134 (2017).
- Wang, Li, Wu and Cui, arXiv:2601.00241 (2026).
