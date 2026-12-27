# Scaling laws over many devices

A quantity such as the energy confinement time \(\tau\) follows from the parameters of a device by a law whose
coefficients come from measurements on many devices. The result needed for a new device is the value and its error, and
this error is dominated by the differences between devices, not by the number of discharges.

## Model

Row \(k\) of device \(g\) has the logarithm \(y_k=\ln\tau_k\) and the logarithms \(x_k\) of the inputs,

$$
y_k=b_0+b\cdot(x_k-\bar x)+u_{g}+v_g\cdot(x_k-\bar x_g)+e_k . \tag{1}
$$

| Symbol | Meaning |
|---|---|
| \(\bar x,\ \bar x_g\) | mean over all rows, over the rows of device \(g\) |
| \(b_0,\ b\) | level and exponents of the common law |
| \(u_g\) | deviation of the level of device \(g\), variance \(\sigma_u^2\) |
| \(v_{g}\) | deviation of the trends inside device \(g\), one variance per input |
| \(e_k\) | scatter of the rows, variance \(\sigma^2\) |

Without \(v_g\) the many rows of one device fix the exponents of the common law, and the error of a device outside the fit
grows from 0.21 to 0.31 on the data below. The variances maximise the restricted likelihood

$$
-2\ln L=\sum_g\ln|V_g|+\ln|A|+\ln|CA^{-1}C^T|+\sum_g r_g^TV_g^{-1}r_g,\qquad A=\sum_g Z_g^TV_g^{-1}Z_g , \tag{2}
$$

with the covariance \(V_g\) of the rows of device \(g\), the columns \(Z_g=(1,\,x_k-\bar x)\), the residual \(r_g\) and
the constraint \(C\,b=d\) below. Its gradient is exact, and the minimiser starts from three points because (2) can have several
maxima. A device outside the fit has the variance

$$
\sigma_{\text{new}}^2=z^T\,\mathrm{cov}(b_0,b)\,z+\sigma_u^2,\qquad z=(1,\,x-\bar x). \tag{3}
$$

## Physical constraint

If transport follows from the plasma equations, \(\tau B=F(\rho_*,\beta,\nu_*,\text{geometry},q)\) with the normalised
gyroradius \(\rho_*\propto T^{1/2}/BR\), the pressure ratio \(\beta\propto nT/B^2\) and the collisionality
\(\nu_*\propto nR/T^2\) (density \(n\), temperature \(T\), field \(B\), size \(R\)). Every change of
\((n,T,B,R)\) that keeps the arguments of \(F\) leaves \(\tau B\) unchanged. With the current \(I\propto BR\) at fixed
\(q\) and the power \(P\propto nTR^3/\tau\) each such change is one linear equation for the exponents:

| `free` | \(F\) does not depend on | changes of \((\ln n,\ln T,\ln B,\ln R)\) |
|---|---|---|
| 0 | | \((-2,-\tfrac12,-\tfrac54,1)\) |
| 1 | \(\nu_*\) | also \((0,2,1,0)\) |
| 2 | \(\nu_*,\beta\) | also \((1,0,0,0)\) |

The first row is \(4b_R-8b_n-b_I-3b_P-5b_B=5\), equation (3) of [Verdoolaege et al.
2021](https://doi.org/10.1088/1741-4326/abdb91).

## Tokamaks in H-mode

Standard set STD5 of the [ITPA database](https://osf.io/drwcq) (CC-BY 4.0): 6228 rows, 4471 discharges, 18 labels of
devices, where JET and ASDEX Upgrade each appear once per wall material. `free = 0`.

| Exponent of | this fit | [ITPA20](https://doi.org/10.1088/1741-4326/abdb91) | IPB98(y,2) |
|---|---|---|---|
| current | 1.00 ± 0.10 | 0.98 ± 0.19 | 0.93 |
| field | 0.22 ± 0.10 | 0.22 ± 0.18 | 0.15 |
| density | 0.30 ± 0.07 | 0.24 ± 0.11 | 0.41 |
| power | −0.68 ± 0.04 | −0.669 ± 0.059 | −0.69 |
| major radius | 1.87 ± 0.12 | 1.71 ± 0.32 | 1.97 |
| 1 + triangularity | 0.60 ± 0.27 | 0.36 ± 0.39 | |
| elongation | 0.47 ± 0.28 | 0.80 ± 0.38 | 0.78 |
| inverse aspect ratio | 0.42 ± 0.21 | 0.35 ± 0.66 | 0.58 |
| ion mass | 0.37 ± 0.08 | 0.20 ± 0.17 | 0.19 |

- Scatter of the rows 13 %, of the level between devices 19 %.
- Each device predicted from the others: rms of all rows 0.213 in \(\ln\tau\). A [least-squares fit with the same
  constraint](https://github.com/lsalcedo100/FusionFlux) gives 0.211 for the 13 labels with at least 30 rows.
- The deviation of a device from its prediction is 1.10 of the predicted error in the rms. 14 of 18 lie within one
  standard deviation, 17 within two. TCV with 11 rows lies 3.2 below.
- The published laws give 0.199 (IPB98(y,2)) and 0.181 (ITPA20) on the same rows. Their fits contain most of these devices.
- ITER at 15 MA and 87 MW: 4.1 s, one standard deviation from 3.2 to 5.3 s. ITPA20 gives 3.07 ± 0.46 s.
- `free = 1` gives the same error on left-out devices (0.213), `free = 2` a larger one (0.252).

Rows of one discharge count as independent, which makes the error of the trends inside a device too small. The inputs carry no
measurement error.

## Trends inside and between devices

A trend over all devices can differ from the trend inside each of them (Simpson's paradox). The confinement time rises as
\(P^{0.67}\) over all rows of the tokamak set, but falls as \(P^{-0.65\pm0.03}\) inside the devices with the other inputs held fixed.
The law has -0.68 ± 0.04. All other exponents agree within one standard deviation too, except the size, which hardly varies inside a
device and rests on the comparison of devices alone. A law whose exponents fail this test is not used for a new device.

## Stellarators

The database behind ISS95 and ISS04 is not public. Two open papers hold its points as vector graphics, measured time against
law: [Dinklage et al. 2007](https://doi.org/10.13182/fst07-a1281) with 2202 points of nine devices and [Stroth et al.
2021](https://doi.org/10.1088/1741-4326/abbc4a) with W7-X and ASDEX Upgrade. They give the error of a law per device, not new
exponents, because only the product of the inputs is known.

| Device | points | measured/ISS95 | scatter of ln | used for the ISS95 fit |
|---|---|---|---|---|
| ATF, CHS, Heliotron E | 545 | 0.70, 0.69, 0.68 | 0.23, 0.17, 0.22 | yes |
| W7-A, W7-AS | 586 | 1.11, 1.40 | 0.26, 0.32 | yes |
| Heliotron J | 54 | 0.84 | 0.41 | no |
| HSX | 539 | 0.73 | 0.37 | no |
| LHD | 162 | 1.22 | 0.24 | no |
| TJ-II | 316 | 0.40 | 0.17 | no |
| W7-X | 109 | 1.17 | 0.07 | no |

- The level varies between the ten devices by 0.37 in \(\ln\tau\). The five devices outside of the fit deviate by 0.45 in the rms,
  a factor of 1.6. Left-out tokamaks deviate by 0.21.
- The 20 % quoted for ISS04 hold with a factor fitted to each configuration. Without it W7-X lies 28 % below ISS04.
- These W7-X plasmas are fuelled by gas. With a density peaked by neutral beams W7-X reached 0.82 to 1.16 of ISS04 in 2024 and
  2025 ([Bannmann et al. 2026](https://doi.org/10.1103/q59k-8m26)). A prediction has to state the kind of plasma.
- The effective ripple \(\epsilon\) does not replace the factor. The points of six devices in [Yamada et al.
  2004](https://www.osti.gov/etdeweb/servlets/purl/20633172) give \(0.21\,\epsilon^{-0.46}\), but the exponent inside the devices is
  -0.29 (LHD), -0.21 (CHS) and 0.41 (Heliotron E). W7-X with \(\epsilon=0.009\) gets 1.5 to 2.7 times its measured confinement.
- The L-mode of ASDEX Upgrade lies at 1.12 times ISS95, inside the range of the stellarators.
- HSX plasmas hold fast electrons, and ISS04 left them out of its fit.

## Program

`scaling_law INPUT` prints the law, the table of left-out devices, published laws on the same rows and predictions. Any table
with one row per measurement serves as data. The data and inputs of the case above are in the [prediction
project](prediction-roadmap.md#repositories).

```fortran
&data file = 'STD5.csv', device = 'TOK', output = 'TAUTH', free = 0,
      inputs = 'IP', 'BT', 'NEL', 'PLTH', 'RGEO', 'DELTA1', 'KAPPAA', 'EPS', 'MEFF',
      roles = 'current', 'field', 'density', 'power', 'size' /
&published name = 'IPB98(y,2)', factor = 0.0562, exponents = 0.93, 0.15, 0.41, -0.69, 1.97, 0, 0.78, 0.58, 0.19 /
&point label = 'ITER, 15 MA', values = 15, 5.3, 10.3, 87, 6.2, 1.48, 1.7, 0.32, 2.5 /
```

`test/test_scaling_law.f90` checks the variances against the closed estimate of a balanced design, the fit against a solve
with the full covariance matrix of all rows, and the constraint against confinement times built from dimensionless numbers.
