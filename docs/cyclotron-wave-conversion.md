# Conversion of cyclotron waves above the cut-off density

How much of a beam in the O mode passes the cut-off of a dense plasma as slow X mode and electron Bernstein wave? The program `ec_conversion`
([use](../doc/user/mhd/electron-cyclotron-conversion.md)) solves Maxwell's equations in a layered plasma without geometric optics.

## Equations

Lengths are in units of $1/k_0$, fields vary as $\exp(iN_yy+iN_zz-i\omega t)$, $X=(\omega_p/\omega)^2$, $Y=\omega_c/\omega$. The plasma depends on $x$ only.

**Cold plasma.** The tangential fields obey $F' = iM(x)F$ with four components. With the two waves that enter and the two that leave the plasma in vacuum as a
basis, $F = (a, b)$, $b = Sa$ and

$$S' = i\,(M_{21} + M_{22}S - SM_{11} - SM_{12}S). \tag{C1}$$

$S$ starts at the dense end from the waves that decay or leave there. $1-|S a|^2$ is the converted power. At the upper hybrid resonance $\varepsilon_{xx}=0$ the path of (C1)
runs through complex $x$ on the side that weak collisions select. The resonance then takes its power without a collision frequency as input.

**Warm plasma.** The first order in the Larmor radius, with $\mu=mc^2/T_e$,

$$\varepsilon_{xx} = 1-\frac{X}{1-Y^2} + aN_x^2,\qquad a = -\frac{3X}{\mu(1-Y^2)(1-4Y^2)}, \tag{C2}$$

removes the resonance and lets the Bernstein wave leave. Spectral elements on the real axis solve it, independent of (C1).

**Long gradient** [1], $L$ the scale length of the density at $X=1$:

$$T = \exp\Big\{-\pi k_0L\sqrt{Y/2}\,\big[2(1+Y)(N_{opt}-N_z)^2+N_y^2\big]\Big\},\qquad N_{opt}^2 = \frac{Y}{1+Y}. \tag{C3}$$

**Beam.** A Gaussian beam is the mean over its plane waves with the polarisation of its centre.

**Rough cut-off** [2]. Density fluctuations $\tilde n/n$ with the correlation length $\lambda_y$ tilt the layer. The tangent of the tilt is normal with the
deviation $s = L\,(\tilde n/n)/\lambda_y$, and the conversion is the mean over the tilts.

**Bernstein wave** behind the upper hybrid layer, `bernstein = .true.` in [`ec_heating`](../doc/user/mhd/electron-cyclotron-heating.md). It is nearly electrostatic. With
$u=2T_e/(mc^2)$, $b=N_\perp^2u/(2Y^2)$, $\zeta_n=(1-nY)/(|N_\parallel|\sqrt u)$, $\Gamma_n=e^{-b}I_n(b)$ and the dispersion function $Z$,

$$D = N^2+\frac{2X}{u}\Big[1+\zeta_0\sum_n\Gamma_n(b)Z(\zeta_n)\Big] = 0. \tag{C4}$$

The rays follow $\dot x=-\partial_N\mathrm{Re}D$, $\dot N=\partial_x\mathrm{Re}D$, and the optical depth grows with $2k_0\,\mathrm{Im}D$.

**Damping.** Next to the resonance the electrons that take energy gain mass and fall behind. With $\theta=T_e/(mc^2)$ and the resonance $\gamma=nY+N_\parallel u_\parallel$

$$\mathrm{Im}D = \frac{\pi X}{2\theta^2K_2(1/\theta)}\sum_n\int\gamma^2J_n^2\Big(\frac{N_\perp u_\perp}{Y}\Big)e^{-\gamma/\theta}\,du_\parallel,\qquad u_\perp^2=\gamma^2-1-u_\parallel^2\ge0. \tag{C5}$$

Im of (C4) is 76 times as large at $Y=0.95$, $N_\parallel=0.35$, $N_\perp=55$, 1 keV. Re of (C4) has no relativistic mass either and diverges at $Y=1$, $N_\parallel=0$. A ray ends at
$1-Y=2\theta$ and leaves its power there, which fixes the place to about $2\theta R$.

**Way inside of the layer.** From the cut-off the wave runs inwards to where the two cold roots meet, turns and runs out to the upper hybrid resonance. Its phase is stationary, so that it moves
along the layer by

$$\Delta = -\frac{\partial}{\partial N_t}\int N_x\,dx \tag{C6}$$

over this path, for a linear density and the field at the cut-off. This is $0.5\,L$ along the field at $Y=0.75$ and the optimal angle.

Steps of `ec_heating` for each ray:

1. The O mode ray ends at its largest density. From there the program goes along the gradient to $X=1$ and takes $L$, $Y$, $N_y$ and $N_z$.
2. The conversion is (C3) for $k_0L\ge20$ and the full wave below, in both cases the mean over the plane waves of the beam around the ray.
3. The Bernstein ray starts at $X=1.05\,(1-Y^2)$, further along the layer by (C6), with the same index along and across the field in the layer and the group velocity inwards.
4. Its power enters the same shells as that of the O mode. What is reflected at the cut-off leaves.

## Checks

| Test `ec_slab_*` | Independent solution | Difference |
|---|---|---|
| `fresnel` | jump of the density without field | 1e-8 |
| `airy` | linear density, reflection with phase | 3e-9 |
| `budden` | $\lvert S\rvert^2=(1-e^{-\pi\beta})^2$ for $\beta=0.2$, 0.5 | 1.4e-4, 9e-4, falls with the length of the layer |
| `mjolhus` | (C3) at $k_0L=20$, 60, 180, optimum and beside it | 0.015, 0.008, 0.005 |
| `beam` | closed mean of (C3) over the beam | 1e-5 |
| `wkb` | collisional loss along the reflected ray, $\tfrac83\,\tfrac{\nu}{\omega}k_0L(1-N_y^2)^{3/2}$, $N_y=0$ and 0.5 | 5e-4 of 0.12 and 0.08 |
| `rough` | closed mean of (C3) over small tilts | 6e-4 |
| `reciprocity` | reversed field and index give the transposed $S$, sheared field | 1e-15 |
| `collisions` | limit of weak collisions against the complex path | 3e-7 |
| `warm` | (C2) against (C1), $\mu=500$, 2000, 8000 | 1e-3, 2.4e-4, 7e-5, falls as $1/\mu$ |
| `warm` | power of the Bernstein wave against the missing reflection | 1e-12 |
| `ec_conversion_turned` | field at 30° to $z$ against the same layer with the field along $z$ | 1e-6 |

| Test `ec_bernstein_*` | Independent solution | Difference |
|---|---|---|
| `dispersion` | (C4) as the integral over the past time of the orbits, $Y=0.52$ to 0.97, $b$ up to 5.6 | 7e-13 |
| `dispersion` | first order in $b$, the term (C2) | falls as $b^2$ |
| `derivative` | differences of (C4) | 4e-8 |
| `relativistic` | (C5) as the integral over the past time of relativistic orbits, without harmonics, 1 to 5 keV | 3e-8 |
| `relativistic` | Im of (C4) for a cold plasma | 1.1 %, 0.28 %, falls as $\sqrt{T_e}$ |
| `layer` | (C6) by Hamilton's equations of the cold polynomial through the turning point | 1.2e-4 |
| `slab` | quadrature of the local root across a slab with gradients of density, field and temperature, $\tau=4.8$ | 1e-6 |
| `torus` | $RN_\varphi$ constant | 2e-9 |
| `torus` | $D=0$ along the ray | 4e-9 |
| `torus` | start twice as far behind the resonance, mean $\rho$ | 2e-5 |
| `launch` | conversion of a ray against the full wave of its slab, jump at $k_0L=20$ | 1e-8, 0.004 |
| `full` | phase of the full wave behind the resonance against the root of its own medium, $\mu=2\times10^4$, $8\times10^4$ | 0.7 % |
| `full` | the same root against (C4) | 4.4 %, 2.2 %, falls with $T_e$ |

## Other codes

[Scripts and points](../benchmarks/electron-cyclotron-waves/README.md#conversion-at-the-cut-off). Converted fraction of a plane wave, $Y=0.85$, $\nu/\omega=0.02$:

| $k_0L$ | $N_y$ | $N_z$ | Meep, extrapolated in the cell size | `ec_conversion` |
|---|---|---|---|---|
| 5 | 0 | 0.678 | 0.967 ± 0.001 | 0.967 |
| 5 | 0.1 | 0.678 | 0.877 ± 0.001 | 0.876 |
| 5 | -0.1 | 0.678 | 0.886 ± 0.001 | 0.886 |
| 5 | 0 | 0.728 | 0.892 ± 0.001 | 0.891 |
| 10 | 0 | 0.628 | 0.875 ± 0.001 | 0.875 |
| 10 | 0.1 | 0.678 | 0.842 ± 0.001 | 0.842 |

The published benchmark [3] of a beam with a waist of 4 wavelengths has six codes. Root mean square of the difference in the reflected fraction, 0.05 to 0.35:

| Code | Points | Difference | |
|---|---|---|---|
| IPF-FDMC | 8 | 0.013 | |
| EMIT-2D | 8 | 0.024 | 0.07 at $k_0L=2$, at most 0.011 above |
| FFW | 2 | 0.009 | |
| ERMES, $\nu=10^9$ s⁻¹ | 12 | 0.015 | 0.001 for $k_0L\ge15$, up to 0.03 at 3 to 5 |
| CUWA-2D, CUWA-3D | 12, 5 | 0.11, 0.09 | above all others from $k_0L=7$ |

At $k_0L=2$ and 3 the codes differ among themselves by 0.06 and 0.05 without CUWA, so the benchmark does not decide there. For long gradients the gap between ERMES and the codes in time is the
collision frequency that ERMES needs: `ec_conversion` gives the same difference between runs without and with it.

### Rays of the Bernstein wave

GENRAY [4] with the same file, profiles and launcher ([script](../benchmarks/electron-cyclotron-waves/README.md#bernstein-wave)): analytic tokamak of 1 m and 0.25 m, 0.6 T, 18 GHz,
10¹⁹ m⁻³, 1 keV. GENRAY follows the slow X wave through the upper hybrid layer with the hot electromagnetic tensor, MILCA jumps over the layer with (C6). Centre of the absorbed power with
relativistic damping in both:

| Toroidal, poloidal angle | | Converted | $R$ [m] | $Z$ [m] | $\rho$ | $N_\parallel$ |
|---|---|---|---|---|---|---|
| -33°, 8° | MILCA | 0.985 | 0.9883 | 0.0438 | 0.109 | 0.450 |
| | GENRAY | 0.985 | 0.9886 | 0.0439 | 0.101 | 0.449 |
| -35°, 5° | MILCA | 0.772 | 0.9763 | 0.0430 | 0.125 | 0.384 |
| | GENRAY | 0.770 | 0.9761 | 0.0430 | 0.124 | 0.380 |
| -30°, 5° | MILCA | 0.346 | 0.9763 | 0.0419 | 0.123 | 0.381 |
| | GENRAY | 0.354 | 0.9753 | 0.0417 | 0.123 | 0.373 |
| -35°, 10° | MILCA | 0.783 | 0.9967 | 0.0446 | 0.105 | 0.496 |
| | GENRAY | 0.842 | 0.9932 | 0.0446 | 0.099 | 0.475 |

- Place: at most 0.0035 m, 1.4 % of the minor radius. The rays lie at most 0.006 m apart. The step of GENRAY changes its own place by 0.002 m and its $N_\parallel$ by 0.012.
- Conversion: both use (C3). GENRAY takes it where the ray turns, at $X=0.88$ for -35°, 10°, MILCA at the cut-off. The place and $N_\parallel$ differ most at this angle. That the jump of GENRAY from there is the cause is likely and not shown.
- Without (C6) the rays lie 0.03 to 0.04 m apart. On the rays of GENRAY, damping with Im of (C4) instead of the relativistic one lowers $N_\parallel$ of the absorbed power by 0.06 to 0.08.
- Im of (C4) agrees within 0.7 % with the full electromagnetic hot dispersion relation (Stix), which the script solves along the ray.

## Experiments

W7-AS at 70 GHz, optimum measured at 47° from the field, $\lambda_y$ = 2 cm [2]:

| $k_0L$ | $\tilde n/n$ | Calculated | Measured | |
|---|---|---|---|---|
| 10 | 0.25 | 0.93 | above 0.7 | compatible |
| 60 | 0.02 | 0.90 | above 0.7 | compatible |
| 60 | 0.20 | 0.21 | low or no heating | compatible |
| 30 | 0.20 | 0.52 | low or no heating | undecided |

The review gives bounds and no errors, and not the divergence of the beam, which is left out and lowers the calculated values. This is no quantitative validation. That needs the
measured gradient, fluctuation and antenna pattern of one discharge. Not compared: TJ-II (28 GHz, measured maximum 2° from the prediction), whose window depends on the curvature of the
layer, and MAST (60.5 GHz, window of 2°), for which the review states no gradient.

## Where geometric optics holds

| Region | Method |
|---|---|
| $\lvert N_x\rvert k_0L\gg1$ | rays. Their loss up to the cut-off and back agrees within 5e-4 at $k_0L=50$ (`wkb`) |
| cut-off, $k_0L\ge20$ | (C3), error below 0.015 |
| cut-off, $k_0L<20$ | `ec_conversion` |
| upper hybrid layer | flat layer, (C2) as a check |
| behind it | rays of (C4) |

## Open points

- Curvature of the layer. TJ-II shows that it sets the poloidal window.
- Current of the Bernstein wave. The program prints the mean $N_\parallel$ of the absorbed power, which gives its direction only.
- $Y<1/2$ at the cut-off, such as 140 GHz at 2.5 T in W7-X: the wave starts on the other side of the resonance. The program counts these rays and does not follow them.
- Re of (C4) is not relativistic, which moves a ray within a few $\theta$ of the resonance. Collisions, which damp the wave at the upper hybrid layer of a cold edge, are left out.
- Measured deposition of the Bernstein wave. The equilibria of TJ-II and W7-AS behind the published rays are not public.
- Derivatives of the profile in the input. They exist for the O and X mode only.
- (C2) is the first order in the Larmor radius. It fails where $N_x^2\gtrsim\mu Y^2$ and at $Y=1/2$.
- Decay into other waves at high power.

## References

1. E. Mjølhus, Journal of Plasma Physics 31 (1984) 7. Formula read in [2]
2. H. P. Laqua, Electron Bernstein wave heating and diagnostic, review, [MPG.PuRe 2142830](https://pure.mpg.de/pubman/item/item_2142830)
3. R. Otin et al., [arXiv:2509.26357](https://arxiv.org/abs/2509.26357), figure 9
4. A. P. Smirnov, R. W. Harvey, GENRAY, [compxco/genray](https://github.com/compxco/genray), GPL-3.0 or later, commit ee443d1, run only
