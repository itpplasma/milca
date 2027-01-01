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
| upper hybrid layer | (C2), a ray stops there |

## Open points

- Curvature of the layer. TJ-II shows that it sets the poloidal window.
- The Bernstein wave after the conversion: its rays, absorption and current.
- (C2) is the first order in the Larmor radius. It fails where $N_x^2\gtrsim\mu Y^2$ and at $Y=1/2$.
- Decay into other waves at high power.

## References

1. E. Mjølhus, Journal of Plasma Physics 31 (1984) 7. Formula read in [2]
2. H. P. Laqua, Electron Bernstein wave heating and diagnostic, review, [MPG.PuRe 2142830](https://pure.mpg.de/pubman/item/item_2142830)
3. R. Otin et al., [arXiv:2509.26357](https://arxiv.org/abs/2509.26357), figure 9
