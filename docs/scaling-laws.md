# Scaling laws over many devices

[Lesson with calculations by hand](scaling-laws-course.md), [the law in the browser](https://itpplasma.github.io/milca/page/apps/scaling-laws/index.html).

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
- The published laws give 0.196 (IPB98(y,2), with its elongation from the volume) and 0.181 (ITPA20) on the same rows. Their fits contain most of these devices.
- Each published law against each device: [confinement laws](confinement-laws.md).
- ITER at 15 MA and 87 MW: 4.1 s, one standard deviation from 3.2 to 5.3 s. ITPA20 gives 3.07 ± 0.46 s.
- `free = 1` gives the same error on left-out devices (0.213), `free = 2` a larger one (0.252).

Rows of one discharge count as independent here, which makes the error of the trends inside a device too small, and the inputs carry
no measurement error. The [posterior distribution](#posterior-distribution) removes both limits.

## Posterior distribution

For ITER at 15 MA the hierarchical law gives 4.1 s, with 68 % between 3.1 and 5.5 s. Its intervals hold 13 of 16 left-out devices at 68 % and
15 of 16 at 95 %. Errors in the inputs do not improve the prediction and stay off by default. Student errors describe the rows better, with 5.3 degrees of freedom, and the devices left out slightly worse, so they stay off as well.

The namelist `&hierarchy` of `scaling_law` adds levels above and below the device, priors, and the full distribution of all parameters.
Row \(k\) of discharge \(d\) has with the groups \(g_l\) of the levels \(l\) = class, device, configuration

$$
y_k=z_k\cdot b+\sum_l r_{lk}\cdot(s_l\circ\eta_{lg_l})+t\,\zeta_d+e_k,\qquad r_{lk}=(1,\,x_k-\bar x_{lg_l}),\quad z_k=(1,\,x_k-\bar x). \tag{4}
$$

| Symbol | Meaning | Prior, natural logarithms |
|---|---|---|
| \(b=c+Mw\) | level and exponents, \(Cb=d\) holds exactly for every \(w\) | normal: level 0 ± 5, exponents 0 ± 1.5 before the constraint |
| \(s_l\) | standard deviations between the groups of a level, of the level and, if asked, of each exponent | half-t, 3 degrees of freedom, scale 0.5 |
| \(t,\ \sigma\) | scatter of discharges and rows | the same |
| \(\eta,\ \zeta\) | deviations in units of \(s_l,\ t\) | normal, 0 ± 1 |
| \(\nu\) | degrees of freedom of Student errors | \(1+e^u\), \(u\) = 2 ± 1 |

Groups with few rows are drawn towards the mean of their level, those with many follow their own data.

| Route | What it does | Cost for 6228 rows, 16 devices, 13 standard deviations |
|---|---|---|
| fast (default) | \(w,\eta,\zeta\) integrated exactly, maximum over \(\ln(s,t,\sigma)\), importance sampling from a Student distribution about it | 1.5 s on 24 threads, 16 s with all devices left out |
| sample | No-U-Turn sampler on the same density, \(w\) and \(\eta\) drawn afterwards. Student errors: the same by turns with the weights of the discharges | 9 min with all devices left out, Student errors 18 min on 8 threads |

Both give ln of the marginal likelihood with its error. The fast route stops with an error if the importance weights are too uneven (\(\hat k\ge0.7\)), the sampler if
a step diverges, split \(\hat R\ge1.01\), or fewer than 400 draws are effective. In the sampler each \(\eta\) is replaced by \(\eta\sqrt{1+is^2}\) with the information \(i\) of the data on
\(s\eta\). It then has about the same width at every \(s\), which removes the divergent steps of \(\eta\) itself.

The [protocol](../benchmarks/scaling-engine/protocol.md) with data, priors, split and criteria was fixed before the first result. All results, other programs and
inputs are in the [benchmark](../benchmarks/scaling-engine/README.md).

### Tokamaks in H-mode with all levels

JET and ASDEX Upgrade are one device each with two walls as configurations. Conventional and spherical tokamaks are two classes.

| Quantity | median | 95 % interval |
|---|---|---|
| exponent of the current | 0.96 | 0.70 to 1.20 |
| power | -0.68 | -0.78 to -0.59 |
| major radius | 1.96 | 1.67 to 2.27 |
| scatter between classes | 0.32 | 0.02 to 1.4, 0.71 of the width of the prior: two classes hardly determine it |
| devices | 0.10 | 0.01 to 0.26 |
| configurations | 0.15 | 0.07 to 0.27 |
| discharges, rows | 0.105, 0.078 | 0.101 to 0.109, 0.075 to 0.081 |

| ITER, 15 MA, 87 MW | median | 68 % | 95 % |
|---|---|---|---|
| new device of the conventional class | 4.1 s | 3.1 to 5.5 | 2.3 to 7.5 |
| new device of an unknown class | 4.6 s | 2.7 to 8.5 | 1.2 to 24 |

The second row depends on the prior of the scatter between classes: with half its scale the 95 % interval is 1.8 to 14 s, with twice the scale 0.6 to 57 s.
The first row changes by less than 3 %.

### Errors in the inputs

With \(\tau=W/P\) a too large \(P\) makes \(\tau\) too small, and the fitted exponent of \(P\) tends to -1. For true inputs with the covariance \(T\) inside a group and
errors with the covariance \(S\), the plain fit gives

$$
b_\text{fit}=(T+S_{xx})^{-1}(T\,b+S_{xy}). \tag{5}
$$

The posterior takes \(S\) per device, with \(S_{PP}=\sigma_P^2\), \(S_{P\tau}=-\sigma_P^2\), \(S_{\tau\tau}=\sigma_W^2+\sigma_P^2\), and integrates over the true inputs with \(T=\mathrm{cov}(x)-S\), cut at zero.
Equation (5) turns a true -0.60 into -0.68 in the test, and the posterior returns -0.60 within 0.006. \(T\) is estimated from the rows of each group and has no
error of its own: with 8 rows per group the scatter of the rows comes out with too narrow an interval (58 % instead of 68 %), with 128 rows all intervals are right within 3 %.

Published errors are averages over the database (loss power 12 %, energy 14.7 %, density 5 %) and do not tell which part changes from row to row. The share of
these variances that does is scanned:

| Share | exponent of \(P\) | ln marginal likelihood | score of left-out devices |
|---|---|---|---|
| 0 | -0.68 | 4129.6 | 0.03 ± 0.20 |
| 0.1 | -0.67 | 4128.3 | 0.05 ± 0.19 |
| 0.25 | -0.64 | 4119.2 | -0.02 |
| 0.5 | -0.60 | 3936.8 | -0.02 |
| 1 | -0.59 | 3374.8 | -0.07 |

The rows of one discharge scatter by only 8 % in \(\tau\). The data therefore exclude that most of the published error is noise from row to row. The rest is common to a discharge or a
device and sits in \(\zeta\) and \(\eta\), where it cannot be told from true differences. If all of it were noise, the power exponent would be weaker by 0.09.

### Student errors

All rows of a discharge share one weight \(\lambda_d\), so that a whole discharge can be an outlier: \(\zeta_d\) and its \(e_k\) have the variances \(t^2/\lambda_d\) and \(\sigma^2/\lambda_d\),
\(\lambda_d\sim\chi^2_\nu/\nu\). Given the weights all errors are normal and the density with \(w,\eta,\zeta\) integrated out holds. The sampler therefore takes turns: \(\nu\) with the weights integrated out
(slice sampling), the weights, a No-U-Turn step for \(\ln(s,t,\sigma)\), and the other parameters from their normal distribution.

| | normal errors | Student errors |
|---|---|---|
| degrees of freedom | | 5.3 (4.6 to 6.2) |
| scatter of discharges, rows | 0.105, 0.078 | 0.091, 0.058 |
| exponent of the current | 0.96 (0.71 to 1.20) | 1.01 (0.75 to 1.26) |
| power | -0.68 (-0.78 to -0.59) | -0.69 (-0.78 to -0.59) |
| major radius | 1.96 (1.66 to 2.27) | 1.91 (1.60 to 2.24) |
| ITER, conventional class | 4.1 s (2.3 to 7.5) | 4.2 s (2.2 to 7.9) |
| score of left-out devices | 0.03 ± 0.20 | -0.01 ± 0.18 |
| inside 68 %, 95 % | 13, 15 of 16 | 12, 15 |

The errors do have heavy tails. They belong to single discharges, and a new device is uncertain by the scatter between devices, which hardly changes. The score falls by 0.037 ± 0.019,
so normal errors stay the default. 16000 draws, no divergent step, \(\hat R\le1.002\), at least 3500 of them effective. Sampling all
parameters together, as before, is not reliable on this set: chains stay in one place for long, one of three runs ended with \(\hat R\) = 1.006 and the others with 1.012 and 1.27.

### Averages over laws

Laws are compared by ln of the density they give to the mean \(\ln\tau\) of a left-out device (score). Stacking maximises the score of the mixture. Pseudo-weights are the mean of
\(\exp(\sum_g\)score) over reweighted devices.

| Law | score | minus the first | stacking | pseudo | ln marginal likelihood |
|---|---|---|---|---|---|
| `free = 0` | 0.03 | | 0 | 0.02 | 4129.6 |
| no constraint | 0.00 | -0.03 ± 0.04 | 0 | 0.01 | 4127.1 |
| `free = 1` | -0.01 | -0.04 ± 0.06 | 0 | 0.01 | 4132.7 |
| `free = 2` | 0.11 | 0.08 ± 0.05 | 0 | 0.04 | 4129.2 |
| `free = 0` without shape and ion mass | -0.10 | -0.14 ± 0.18 | 0.04 | 0.04 | 4127.2 |
| exponents of IPB98(y,2) | 0.32 | 0.29 ± 0.10 | 0.96 | 0.84 | 4146.7 |
| exponents of ITPA20 | 0.12 | 0.09 ± 0.13 | 0 | 0.04 | 4145.7 |
| stacked, weights without the device | 0.30 | 0.27 ± 0.09 | | | |

- No fitted law gains two standard errors over `free = 0`, which stays the default.
- IPB98(y,2) was fitted to nine of these devices ([table 1](https://doi.org/10.1088/1741-4326/abdb91), DB2.8). Its gain comes from them: 0.49 ± 0.12 there,
  0.04 ± 0.10 on the seven it had not seen (COMPASS, MAST, NSTX, START, TCV, TdeV, TFTR). ITPA20 was fitted to all 16. Neither becomes the default.
- The marginal likelihood and the score order the laws differently. With half or twice the prior scales the order by score stays. The marginal likelihoods move by up to 5.
- Averaging gives nothing beyond the best single law here.

### Outside of the set

T-10, TEXTOR and TUMAN-3M are in no fit. They are small, and most of their plasmas are no ELMy H-modes, so the law is used outside of its range.

| Plasma | measured, ms | predicted, 95 % | inside |
|---|---|---|---|
| T-10, H-mode | 20.6 | 28.3 (17.5 to 47.6) | yes |
| T-10, L-mode | 16.3 | 25.9 (15.8 to 44.2) | yes |
| T-10, Ohmic | 20.8 | 47.2 (28.9 to 81.5) | no |
| TEXTOR, Ohmic | 46.2 | 91.1 (57.4 to 149) | no |
| TEXTOR, improved L-mode with radiating edge | 48.4 | 41.8 (26.1 to 67.1) | yes |
| TUMAN-3M, H-mode | 13.0 | 9.6 (5.5 to 17.1) | yes |

Both H-modes are inside. Ohmic plasmas have half the predicted time: the law does not hold for them.

For the ten [stellarators](#stellarators) the exponent of ISS95 itself is 1.03 (0.89 to 1.18). Of the left-out devices 8 of 10 lie inside 68 % and 9 of 10 inside 95 %. TJ-II is the one outside.

### Checks

The fits, the marginal likelihood and the weights come from [FortInfer](https://github.com/lazy-fortran/fortinfer), with the tests `hierarchy`, `weights` and `process` there.

| Check | Agreement |
|---|---|
| density against the full covariance matrix of all rows | 1e-13 |
| gradients against differences | 1e-9 |
| density of all parameters = marginal times conditional density | 7e-13 |
| limit of wide priors against the restricted likelihood (2), exponents | 2e-9 |
| Gaussian process against [scikit-learn](https://scikit-learn.org) on twelve rows: marginal likelihood, mean, variance | 4e-10, 1e-10, 5e-12 |
| the same with all levels and discharges against [SciPy](https://scipy.org) with the covariance of 240 rows: marginal likelihood, its gradient against differences | 6e-11, 3e-7 |
| process without features in NumPy, 666 rows, 16 devices left out ([script](../benchmarks/scaling-physics/process_rows.py)) | medians within 0.008, half widths within 0.011, score -0.112 and here -0.113 |
| the same with at most 500 features and ten times the draws in both programs, amplitude 0.3 and length 1 | medians and half widths within 0.005, ln density of each device within 0.024, score -0.087 and here -0.086 |
| Student errors, NumPyro with the weights of the discharges as parameters, 666 rows ([table](../benchmarks/scaling-engine/README.md#tokamak-set-with-numpyro)) | degrees of freedom 3.47, here 3.44, exponents within 0.004 |
| marginal likelihood against quadrature in two dimensions | 0.004, 1.2 of its error |
| new device by update: weights against the full covariance matrix of its rows | 2e-12 |
| the same, exponents against a fit of all data | within the error of the draws |
| both routes against each other, and the two samplers for Student errors | within the error of the draws |
| scatter of the mean of several rows of a new device, normal and Student errors, against its exact value | within the error of the draws |
| [lme4](https://doi.org/10.18637/jss.v067.i01) on STD5, restricted likelihood without constraint | all printed digits |
| [NumPyro](https://num.pyro.ai) with the [priors](#priors) ([table](../benchmarks/scaling-physics/README.md#numpyro)) | all seven cases within 0.12 of the standard deviation, ITER within 1.2 % |
| [NumPyro](https://num.pyro.ai) on the tokamak set ([table](../benchmarks/scaling-engine/README.md#tokamak-set-with-numpyro)) | exponents within 0.016, 0.05 of their standard deviation, ITER 4.08 s against 4.09 |
| NumPyro, synthetic law with errors in an input, every true input sampled | power -0.608, here -0.602, half width of 95 % 0.11 and 0.12 |
| [loo](https://mc-stan.org/loo), weights of seven laws | stacking equal in three digits, pseudo-weights within 0.002 |
| least squares with the published weights on STD5 against the print of [ITPA20](https://doi.org/10.1088/1741-4326/abdb91) | all nine exponents and the factor as printed, with the elongation from the area |

Parameters drawn from the prior and data drawn from the model give ranks of the true values that must be uniform ([Talts et al. 2018](https://arxiv.org/abs/1804.06788)).
Twelve synthetic devices in three classes:

| Errors | rows per device | cases | new device inside 68 % | 95 % | all parameters inside 68 % | 95 % | largest \(\chi^2\) of 20 bins (19 ± 6) |
|---|---|---|---|---|---|---|---|
| normal | 8 | 10000 | 0.686 ± 0.005 | 0.952 ± 0.002 | 0.675 to 0.690 | 0.943 to 0.952 | 32 |
| Student | 8 | 4000 | 0.683 ± 0.007 | 0.945 ± 0.003 | 0.669 to 0.686 | 0.945 to 0.954 | 20.0, mean of 40 groups (19 ± 1) |
| in the inputs | 8 | 4000 | 0.679 ± 0.007 | 0.941 ± 0.003 | scatter of rows 0.58 | 0.85 | 1668, scatter of rows |
| in the inputs | 32 | 3998 of 4000 | 0.683 ± 0.007 | 0.952 ± 0.003 | 0.664 to 0.690 | 0.935 to 0.953 | 95, scatter of rows |
| in the inputs | 128 | 4000 | 0.681 ± 0.007 | 0.954 ± 0.003 | 0.659 to 0.696 | 0.941 to 0.955 | 34, scatter of rows |

Cases missing in the third column failed the diagnosis and are not counted.

Methods: half-t priors [Gelman 2006](https://doi.org/10.1214/06-BA117A), No-U-Turn sampler [Hoffman and Gelman 2014](https://jmlr.org/papers/v15/hoffman14a.html) from
[fortinfer](https://github.com/lazy-fortran/fortinfer) (MIT), \(\hat R\) and effective size [Vehtari et al. 2021](https://doi.org/10.1214/20-BA1221), \(\hat k\) [Vehtari et al. 2024](https://jmlr.org/papers/v25/19-556.html),
bridge sampling [Meng and Wong 1996](https://www3.stat.sinica.edu.tw/statistica/j6n4/j6n43/j6n43.htm), stacking [Yao et al. 2018](https://doi.org/10.1214/17-BA1091).

### Limits

- Two classes do not determine the scatter between classes. A statement for a new kind of device rests on the prior.
- All 16 devices were used to develop the method, so leaving them out tests the method and not an untouched set.
- Scatter and errors of the inputs are equal for all discharges of a device. Errors of one device that are common to all its rows are part of \(\eta\).
- The weights of the stacked law for a left-out device use scores of the others whose fits had seen that device.

## Dimensionless variables

The exponents of the hierarchical law are also printed for \(\rho_*,\beta,\nu_*,q\), and what is known about them can enter as a prior. On the tokamak set only the
gyro-Bohm prior improves the prediction of left-out devices, by 0.038 ± 0.012 in the score, which is 4 % in the density. Published scans at constant \(\rho_*\) change ITER from
4.1 to 4.9 s without a better prediction. The program uses no such prior unless the input asks for it. Inputs, other programs and all tables: [benchmark](../benchmarks/scaling-physics/README.md).

### Conversion

With \(T\) from \(P\tau=3nTV\) every variable \(v=(\rho_*,\beta,\nu_*,q)\) is a power of the inputs \(x\) and of \(\tau\), \(\ln v=A\,x+a\ln\tau\) with \(a=(\tfrac12,1,-2,0)\):

$$
\rho_*\propto\frac{\sqrt{MT}}{\epsilon RB},\quad \beta\propto\frac{nT}{B^2},\quad \nu_*\propto\frac{nRq}{T^2\epsilon^{3/2}},\quad q\propto\frac{\epsilon^2RB\kappa}{I},\quad
T\propto\frac{\tau P}{nR^3\epsilon^2\kappa}. \tag{6}
$$

The law \(\ln(\tau B)=d\cdot\ln v+g\cdot x_\text{shape}+h\ln R\) contains \(\tau\) on both sides. Solved for \(\tau\), its engineering exponents \(b\) and \(u=(d,g,h)\) obey

$$
K(b)\,u=b+e_B,\qquad K=\big(A^T+b\,a^T,\;1_\text{shape},\;1_R\big),\qquad \frac{\partial u}{\partial b}=(1-a\cdot d)\,K^{-1}. \tag{7}
$$

- \(h=0\) is the similarity constraint of Kadomtsev. In the program \(h\) has the name `length`.
- \(1-a\cdot d>0\) is needed: otherwise more power would not change \(\tau\) by a finite amount.
- Covariances follow with the derivative (7) in both directions, intervals from converting every draw.

| Exponent of \(\tau B\), tokamak set | median | 95 % | IPB98(y,2) |
|---|---|---|---|
| \(\rho_*\) | -2.86 | -3.70 to -2.21 | -2.70 |
| \(\beta\) | -0.95 | -1.94 to -0.34 | -0.90 |
| \(\nu_*\) | -0.11 | -0.27 to 0.12 | -0.01 |
| \(q\) | -2.93 | -4.82 to -1.81 | -3.0 |

The derivative gives a standard deviation of 0.37 for \(\beta\). Half of the 68 % interval of the draws is 0.36, but the distribution is skewed: 1.0 below the median and 0.6 above it at 95 %.

### A fit in these variables is biased

\(\rho_*,\beta,\nu_*\) contain the measured \(\tau\). An error \(e\) of \(\ln\tau\) with the variance \(s^2\) enters both sides, and for true variables with the covariance \(T\) least squares gives

$$
d_\text{fit}=(T+s^2aa^T)^{-1}(T\,d+s^2a). \tag{8}
$$

| Synthetic law, 10 % scatter | \(\rho_*\) | \(\beta\) | \(\nu_*\) | \(q\) |
|---|---|---|---|---|
| true | -3 | 0 | -0.3 | -1.4 |
| least squares in \(\rho_*,\beta,\nu_*,q\) | -3.37 | 0.39 | -0.40 | -0.94 |
| equation (8) | -3.35 | 0.40 | -0.40 | -0.92 |
| fit in the inputs, converted by (7) | -3.02 | -0.01 | -0.30 | -1.43 |
| orthogonal distance regression with the covariance of all errors | -3.02 | -0.01 | -0.30 | -1.43 |

On the tokamak set with one level per device the two fits give \(\beta^{0.27}\) and \(\beta^{-1.83}\). The program therefore always fits in the inputs, where \(\tau\) stands on one side only, and converts.
Errors of \(P\) remain and are treated by [(5)](#errors-in-the-inputs).

### Priors

`&belief` states a mean and a width for one exponent, `&scan` a published value of one device. Scans of several devices are combined with a scatter between them (half-t, scale 0.5), and the mean with its error becomes
the prior, because devices differ by more than their errors: \(\beta^{0.03\pm0.11}\) in DIII-D, \(\beta^{-0.9}\) in ASDEX Upgrade. The result is \(\beta^{-0.37\pm0.24}\), \(\nu_*^{-0.59\pm0.11}\).
Every published value counts as one device here, also the three values of \(\beta\) in JET. With only the first of them the result is \(\beta^{-0.36\pm0.30}\).
Each statement is linear in \(b\) about the solution and iterated. The draws are then weighted with the exact statement. That moves the means by at most 0.17 of their errors, with 86 to 96 % of the draws effective.

| Prior | score | minus none | ln marginal likelihood | ITER, conventional class | 95 % |
|---|---|---|---|---|---|
| none (`free = 0`) | 0.031 | | 4129.6 | 4.1 s | 2.3 to 7.5 |
| `length` 0 ± 0.2 instead of exactly 0 | 0.033 | 0.002 ± 0.005 | 4129.6 | 4.1 | 2.3 to 7.5 |
| gyro-Bohm, \(\rho_*^{-3\pm0.3}\) | 0.070 | 0.038 ± 0.012 | 4133.0 | 4.3 | 2.5 to 7.3 |
| Bohm, \(\rho_*^{-2\pm0.3}\) | -0.025 | -0.056 ± 0.068 | 4131.0 | 3.2 | 1.7 to 5.4 |
| scans of \(\beta\) and \(\nu_*\) | 0.030 | -0.001 ± 0.127 | 4128.0 | 4.9 | 2.7 to 10.2 |
| scans and gyro-Bohm | 0.050 | 0.018 ± 0.129 | 4131.0 | 5.0 | 3.0 to 9.2 |
| scans with their scatter added to the error | 0.057 | 0.026 ± 0.034 | 4132.5 | 4.2 | 2.4 to 8.0 |
| the same and gyro-Bohm | 0.086 | 0.054 ± 0.035 | 4135.7 | 4.4 | 2.7 to 7.7 |

- Scans of a device do not count when this device is predicted. All laws have 12 or 13 of 16 devices inside 68 % and 15 inside 95 %.
- With half and twice the prior scales the gain of gyro-Bohm is 0.034 and 0.037 ± 0.012. It is 3.2 standard errors, with a probability of 0.006 by chance
  (Student distribution, 15 degrees of freedom), and of up to 0.045 for the largest of the seven comparisons made here.
  It meets the [criterion](../benchmarks/scaling-physics/protocol.md#criteria) for a default. It stays off because of this margin and because all 16 devices were known before.
- The marginal likelihood prefers Bohm to no prior and the score does not. The data leave both open: \(\rho_*^{-2}\) lies just outside of the 95 % interval.
- The data say \(\beta^{-0.95}\), scans in DIII-D and JET about 0. The difference is not one between devices: the rows of DIII-D and JET themselves give -1.0 and -1.2. In JET the published error of the power and the rate
  of the gas, which the scans hold and the database does not, explain it: with both, \(\beta^{-0.93}\) becomes \(\beta^{-0.18\pm0.06}\). In ASDEX Upgrade the same two turn -1.84 into -1.05 ± 0.23, next to -0.9 of
  its own scan. In DIII-D the error of the power alone gives -0.76, and the public table has no gas rate
  ([table](../benchmarks/scaling-physics/README.md#exponent-of-beta-inside-the-devices)). The correction takes the whole 12 % as independent between discharges, so it is the largest possible one.

Sources of (6): Kadomtsev, Sov. J. Plasma Phys. 1, 295 (1975), [Luce, Petty and Cordey 2008](https://doi.org/10.1088/0741-3335/50/4/043001). Conversion of a printed law: both terms of [McDonald et al.
2006](https://www-pub.iaea.org/MTCD/Meetings/FEC2006/ex_p3-5.pdf), equations (5) and (6), agree within the rounding of the print.

## Calculated mean with a discrepancy

A confinement time calculated from transport, without any coefficient fitted to confinement data, does not predict left-out tokamaks better than the power law: its score is lower, -0.51 ± 0.28 against 0.03. Corrections learned from
the other devices raise it by at most 0.15, although the best of them describes the known devices far better. The difference from the power law is 1.4 to 3.1 standard errors. The power law stays the default.

$$
\ln\tau=\ln\tau_\text{calc}(x)+c+\sum_j\theta_jS_j(x)+\delta(x)+\text{deviations of (4)},\qquad S_j=\frac{\partial\ln\tau_\text{calc}}{\partial\ln p_j}\,\sigma_j,\quad \theta_j\sim N(0,1). \tag{9}
$$

- \(\tau_\text{calc}\): steady profiles of [`profile_transport`](profile-transport.md) for each of the 6228 rows, collisional transport and critical-gradient laws for the turbulence. At \(\rho=0.9\) the
  temperature of an [edge barrier](edge-barrier.md) with \(\beta_N=8.12\,w^{3/4}\), \(w=0.076\,\beta_p^{1/2}\).
- \(p_j\): eleven inputs that no row holds, as the thresholds and stiffness of both turbulent laws, the pressure of the edge, \(Z_\text{eff}\), the share of the heat to the electrons and the width of the heating. Their errors \(\sigma_j\) are
  common to all devices. The pressure of the edge dominates: 0.4 in \(\ln\tau\) for its error of 0.5.
- \(\delta\): none, linear in \(\ln(\rho_*,\beta,\nu_*,q,\epsilon,\kappa)\) with exponents 0 ± 0.3, or a Gaussian process in them, whose amplitude and length are averaged over a grid with the marginal likelihood. These variables
  contain the calculated temperature, so \(\tau\) stands on one side only. The process is a sum of features (pivoted Cholesky factor of its covariance), zero far from the data, where its full amplitude becomes an error.

| Law | score | minus the power law | 68 %, 95 % | ln marginal likelihood | ITER, conventional class | 95 % |
|---|---|---|---|---|---|---|
| power law, `free = 0` | 0.03 ± 0.20 | | 13, 15 of 16 | 4129.6 | 4.1 s | 2.3 to 7.5 |
| calculated, only \(c\) fitted | -0.51 ± 0.28 | -0.54 ± 0.34 | 14, 14 | 4016.0 | 2.2 | 1.0 to 4.6 |
| with \(\theta\) | -0.45 ± 0.20 | -0.48 ± 0.27 | 13, 15 | 4144.8 | 2.1 | 1.0 to 4.4 |
| with \(\theta\) and linear \(\delta\) | -0.42 ± 0.17 | -0.45 ± 0.15 | 13, 14 | 4189.3 | 2.5 | 0.7 to 5.7 |
| with \(\theta\) and Gaussian process | -0.34 ± 0.24 | -0.37 ± 0.29 | 10, 15 | 4897.6 | 1.9 | 0.9 to 4.1 |

- Without the fit of \(c\), measured times are 0.83 of the calculated ones in the mean, rms 0.37 in \(\ln\tau\) over all rows. The devices lie between 0.3 (TFTR, 2 rows) and 1.4 (PBX-M, indented plasma).
  ITER gets 3.0 s, the power law with its data 4.1 s.
- The marginal likelihood prefers the Gaussian process to the power law by 768. It rates rows of known devices, of which it describes the trends, and says nothing about a new device.
  Its best amplitude and length, 0.3 and 1, lie at the edge of the grid that was fixed before. With amplitude 1 it is lower by at least 239. Amplitude 0.2 and length 0.5 raise it by another 285, and no shortest length was found.
  So short a process describes neighbouring rows, returns to the calculation half a standard deviation from them, and predicts a device left out no better: score -0.33 ± 0.24.
- The process is a sum of 58 to 712 features that leave 1 % of its variance at the rows. With 5 % the marginal likelihood is lower by up to 120, the score by 0.015, and the medians of the devices move by up to 0.05.
- Numerical error: 60 cells change \(\ln\tau\) against 240 by 2.0e-5 in the rms of the 6228 rows and by 2.9e-4 at most. 30 and 120 cells show second order. Differences between laws are 1000 times larger.
- Most of the loss of score comes from TFTR and PBX-M (without them it is 0.17 instead of 0.54), with the linear \(\delta\) from DIII-D instead. The power law fails for TCV, the calculation does not.
- The rows push some of the eleven inputs far out of their assumed errors: the density peaking by 3.7 ± 0.7 errors and the width of the heating by 3.0 ± 0.9 without \(\delta\). There \(\theta\) stands in for physics that
  the calculation lacks. It is not a measurement of these inputs.
- The linear \(\delta\) finds \(\beta^{-0.58\pm0.16}\) and \(q^{-1.00\pm0.13}\). The closed turbulent laws contain neither electromagnetic effects nor the strong dependence of measured confinement on the current.
- On synthetic devices with a known bias of the calculation the process recovers it inside the data, with a stated error of at most 0.042 of \(\ln\tau\) and true deviations of half the stated error, and returns to the calculation outside (`test/test_smooth_discrepancy.f90`).
- Cost: the calculation of all rows with derivatives takes 6 s on 16 threads, the Gaussian process with all left-out devices 5 min on 14. Its coefficients are common to all groups, so that their block of the normal
  equations needs the sums over all rows and not one matrix for each configuration. Designs whose marginal likelihood at the maximum is smaller by \(e^{-30}\) get no draws.
- EP5 had a Gaussian process about the power law and found no gain either.

### Other transport for the same plasmas

Two more models of the turbulence and another program agree largely with the closed laws on which devices are too low and too high (correlation 0.87 to 0.996). So most of the deviation belongs to what all of them share, the
given edge, the profiles of heat and density and the effects left out. The law of the turbulence changes single devices by up to 0.7 in \(\ln\tau\) (NSTX). Three rows of each of 16 tokamaks (TFTR has two), all inputs equal:

| Transport | rows | mean \(\ln\) measured/calculated | rms | scatter of the devices | correlation with the closed laws | score of devices left out minus IPB98(y,2) |
|---|---|---|---|---|---|---|
| closed laws | 47 | -0.22 | 0.49 | 0.39 | | -0.79 ± 0.37 |
| [linear gyrokinetic modes](profile-transport.md#modes) | 47 | -0.34 | 0.54 | 0.38 | 0.97 | -0.59 ± 0.32 |
| TORAX, Bohm and gyro-Bohm | 47 | -0.02 | 0.54 | 0.52 | 0.87 | -0.68 ± 0.31 |
| closed laws, 13 conventional tokamaks | 38 | -0.31 | 0.52 | 0.36 | | -0.79 ± 0.41 |
| linear gyrokinetic modes, the same | 38 | -0.45 | 0.58 | 0.31 | 0.98 | -0.60 ± 0.36 |
| TORAX, Bohm and gyro-Bohm, the same | 38 | -0.22 | 0.43 | 0.33 | 0.88 | -0.68 ± 0.35 |
| TORAX, QLKNN, the same | 38 | -0.28 | 0.54 | 0.39 | 0.996 | -0.85 ± 0.40 |

- On the 38 plasmas TORAX with QLKNN and the closed laws differ by 8 % in the rms, the modes and the closed laws by 16 %. Measurement and calculation differ by 50 %.
- Scatter and correlation are those of the means of the devices. IPB98(y,2), fitted to confinement, has rms 0.21 on the 47 rows.
- [TORAX](https://github.com/google-deepmind/torax) has its own equations, grid, collisional transport and exchange between electrons and ions. QLKNN is a fit to quasilinear gyrokinetic fluxes of conventional tokamaks. In MAST,
  NSTX and START its plasma still heats up after 30 confinement times, so it gives no steady state there.
- Error of TORAX: 50 against 100 cells 0.8 % in the rms, 1.4 % at most. Steps of a quarter of the length change QLKNN by 0.3 % and 1 %.
- The modes predict a device left out better than the closed laws, by 0.20 ± 0.08 in the score. They still lose against the fitted law, like every transport model here.
- TFTR (-1.2), JT-60U (-0.6) and ASDEX (-0.5) have lower measured times in all models, PBX-M and NSTX higher ones.

## Edge barrier and core

The confinement time of tokamaks does not tell which part of the energy sits in the edge barrier. A law with a term for each needs the energy of the edge measured in the same rows, and no public table holds it.
The public database has temperatures and densities on the axis and averaged over the volume, but none at the top of the barrier. The published heights of the [edge barrier](edge-barrier.md) belong to nine other plasmas.

$$
\ln\tau=\ln\big(e^{A}+e^{C}\big)+\text{deviations of (4)},\quad A=a_0+a\cdot(x-\bar x),\quad C=c_0+c\cdot(x-\bar x),\qquad \ln\tau_\text{edge}=A+\text{deviations}. \tag{10}
$$

Exchanging \(A\) and \(C\) changes nothing in the first equation. Without the second one only a prior tells the edge from the core. `src/empirical/two_term_law.f90` integrates the deviations exactly and samples the 20 coefficients and the standard deviations.

| Synthetic, 10 devices, 120 rows | error of an exponent of edge, core | sampler |
|---|---|---|
| \(\tau\) only | 0.65, 0.31 | chains stay in different maxima |
| \(\tau_\text{edge}\) in 40 rows too | 0.05, 0.09, truth recovered (\(\chi^2=3.6\) for 6 coefficients) | converged |

| Tokamak set | edge share of JET, 68 % | ITER | result |
|---|---|---|---|
| one term | | 4.0 s, 95 % 2.4 to 6.7 | converged |
| two terms, equal priors, exponents 0 ± 2 | 0.18 to 0.87 | 11 to 188 s (68 %) | several maxima, \(\hat R=1.5\), does not count. One term grows with \(R^{7}\) from a few per cent of the energy |
| edge with exponents ± 0.2 and height (± 0.5 in \(\ln\)) of the calculated [barrier](edge-barrier.md) | 0.82 to 0.91 | 7.7 s, 95 % 3.0 to 37 | converged, but the edge term takes over nearly the whole energy and its field exponent moves from 1.6 to 0.8, four errors of its prior |

- The third law does not describe the barrier. The calculated height holds 58 % of the energy at the mean of the rows, the fit gives it 97 %. It uses the edge term as the single power law and the core as a small correction.
- No gain on left-out devices: score -0.29 against 0.00 of one term, a difference of -0.29 ± 0.20 (4 chains of 4000 draws). 14 of its 16 fits are reliable. Without DIII-D or Alcator C-Mod one chain of four stays in another
  maximum (\(\hat R=1.53\)), which is the ambiguity of the two terms again. It does not change the result: with the best or the worst chain for both devices the difference is -0.26 or -0.30.
- What the data do determine is the sum: exponents of \(\tau\) in the middle of the data. What is needed: the pressure at the top of the barrier in the rows of the database. 40 such rows would do in the synthetic case.

## Trends inside and between devices

A trend over all devices can differ from the trend inside each of them (Simpson's paradox). In the tokamak set the confinement time rises as
\(P^{0.67\pm0.26}\) over all rows and falls as \(P^{-0.42\pm0.06}\) inside the devices. Larger devices have both more power and a longer confinement time.
With all other inputs held the trends agree: \(P^{-0.52\pm0.13}\) between and \(P^{-0.73\pm0.05}\) inside. A law whose exponents fail this test is not used for a new device.

`scaling_law` prints the slope over all rows, between the means of the devices and inside them, for each input alone and with all others held:

| Slope | Estimate | Error |
|---|---|---|
| all rows | least squares | each device left out once |
| between | least squares on the means of the devices | their scatter, devices - inputs - 1 degrees of freedom |
| inside | changes about the mean of each device, each with its own slope (restricted likelihood) | degrees of freedom from the share \(s_g\) of each device in the variance, \(1/\sum_gs_g^2-1\) |

| Verdict | Rule |
|---|---|
| conflict in size, in sign | between minus inside is unlike 0 at 5 % for all inputs together. Student's distribution with the smaller number of degrees of freedom |
| devices disagree | one input alone: two devices have slopes of opposite sign, each beyond its error at 5 %/devices |
| open | no conflict, but a difference as large as the larger of the two slopes would give no warning |
| agree | the rest |

| Case | between | inside | verdict |
|---|---|---|---|
| power alone, 16 tokamaks | 0.81 ± 0.14 | -0.42 ± 0.06 | conflict in sign |
| inverse aspect ratio alone | -0.76 ± 0.65 | 1.42 ± 0.70 | conflict in sign, devices disagree |
| power, all inputs held | -0.52 ± 0.13 | -0.73 ± 0.05 | agree |
| current, all inputs held | 0.29 ± 0.36 | 0.99 ± 0.16 | open, a difference below 1.7 would not be seen |
| field, density, size, shape, ion mass, all inputs held | | | open |
| ISS95, ten stellarators | 1.11 ± 0.09 | 0.99 ± 0.11 | agree |
| effective ripple, six stellarators | -0.48 ± 0.15 | -0.04 ± 0.22 | open, devices disagree: LHD -0.29 ± 0.02, Heliotron E 0.41 ± 0.10 |

16 devices hardly test nine exponents. With the inputs of this set a true difference of 1.2 in the exponent of the current is found in one case of ten.
Agreement and "open" are therefore no proof of equal exponents.

## Distance from the data

Each `&point` is compared with the means of the devices, so that a device with many rows counts once. In the nine inputs, and in \(\rho_*,\beta,\nu_*,q\) with shape and ion mass
at the predicted confinement time (the columns need the roles `aspect`, `elongation` and `mass`). The second set has one variable less: the absolute size, on which the plasma equations do not depend.

| Warning | Rule | False alarms |
|---|---|---|
| far | Hotelling's \(T^2=\frac{G}{G+1}(x-\bar x)^TS^{-1}(x-\bar x)\) with mean \(\bar x\) and covariance \(S\) of the \(G\) devices | 5 % |
| one input far | its own distance, and the distance from the value expected at the other inputs | 5 % each, shared by the inputs |
| no device near | distance to the nearest row larger than that of every device to the others. Finds a hole inside of the data and names the input | \(1/(G+1)\) |

The warning changes no number. The interval widens by the posterior alone, through the error of the exponents:

| Point | 68 % half width of \(\ln\tau\) | in the middle of the data | Warnings in the inputs | in dimensionless numbers |
|---|---|---|---|---|
| ITER, 15 MA | 0.29 | 0.21 | current 4.2 standard deviations, 2.9 times the largest | \(\nu_*\) -3.2 |
| [SPARC](https://doi.org/10.1017/S0022377820001257), 12.2 T | 0.26 | 0.21 | current 3.5, no device near | none |
| start of [EXL-50](https://doi.org/10.1088/1741-4326/ac71b6), mean of three discharges driven by waves, 0.08 MA, 4.5·10¹⁷ m⁻³, hydrogen assumed | 0.45 | 0.32 | far, density -8.4, 26 times below the smallest, ion mass -3.5 | far, \(\nu_*\) -4.3, \(q\) 3.9, \(\beta\) |
| [Stellaris](https://doi.org/10.1016/j.fusengdes.2025.114868) with ISS95 | 0.49 | 0.40 | far, ISS95 3.4, 4.5 times the largest | inputs not public |

SPARC lies outside of the data in its inputs and inside in its dimensionless numbers, as its [designers state](https://doi.org/10.1017/S0022377820001257).
Its predicted time is 0.87 s (0.67 to 1.13), printed with IPB98(y,2) is 0.77 s.

**The interval does not hold the error of the power law itself.** With the square of \(\ln I\) as one more input ITER has 0.80 s (0.38 to 1.63) instead of 4.1 s (3.1 to 5.5).
The marginal likelihood prefers the square by 42 in its logarithm, since the slopes inside the devices bend. On devices left out it is worse: score lower by 0.13 ± 0.10, and JET, the largest device,
lies 0.33 above the prediction instead of 0.05 below. The pure power law therefore stays the default. Its answer for ITER rests on the assumption that the law stays straight for another factor of three in the current.

A hole is also bridged without a wider interval. Without the five devices between 1.5 and 2.9 m the law gives ASDEX Upgrade 80 ms (63 to 101), measured are 85 ms.

## Coverage on left-out devices

| Stated | tokamaks inside | 95 % interval of the share | stellarators inside | 95 % interval of the share |
|---|---|---|---|---|
| 50 % | 10 of 16 | 0.35 to 0.85 | 6 of 10 | 0.26 to 0.88 |
| 68 % | 13 | 0.54 to 0.96 | 8 | 0.44 to 0.98 |
| 95 % | 15 | 0.70 to 0.998 | 9 | 0.55 to 0.997 |
| mean half width of 68 % | 0.25, a factor of 1.28 | | 0.41, a factor of 1.51 | |
| largest distance of the calibration curve, limit at 95 % | 0.17, 0.33 | | 0.19, 0.41 | |
| outside of 95 % | TCV, below | | TJ-II, below | |

- No stated probability is refuted. With so few devices a true coverage of 55 % would not be told from 68 %.
- TCV and TJ-II get no warning from their inputs. What makes them differ is not in the table of inputs.

Rates on synthetic data, all cases and other programs: [benchmark](../benchmarks/scaling-diagnosis/README.md).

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
- No [calculated factor](#configuration-factor) passes the test of trends either. The band without a factor is the result.
- The L-mode of ASDEX Upgrade lies at 1.12 times ISS95, inside the range of the stellarators.
- HSX plasmas hold fast electrons, and ISS04 left them out of its fit.
- The error 0.40 of ISS95 in the [tables](../knowledge/transport.nml) is the rms of these ten levels about the law. HSX is one of them, so its confinement time is no test of that error.
  The other nine give 0.40 as well, and HSX at -0.32 lies inside. This is the test without its own value.

### Configuration factor

Turbulence calculated from averages along the field lines does not explain the differences between stellarators: when the axis of LHD moves, the measured confinement falls by 0.62 in \(\ln\tau\), while the calculated one changes by 0.07 or, with linear gyrokinetic modes, rises by 0.24 ([cause](#axis-of-lhd)). A factor counts if one power of it describes the configurations inside a device and the
devices, brings W7-X closer and improves left-out devices ([protocol](../benchmarks/scaling-physics/protocol.md#4-configuration-factor-of-stellarators)). The candidate is the confinement time that
[`profile_transport`](profile-transport.md) calculates with the turbulence of [field lines](profile-transport.md#stellarator-turbulence) or of [linear gyrokinetic modes](profile-transport.md#modes) at four radii, over the law. LHD with its axis moved by a vertical field is the test inside a device: same coils, density and power.

| LHD, axis | measured/ISS04, \(\ln\) to 3.60 m | turbulence | turbulence and effective ripple | gyrokinetic modes |
|---|---|---|---|---|
| 3.60 m | 0 | 0 | 0 | 0 |
| 3.75 m | -0.32 ± 0.03 | 0.07 | 0.03 | 0.17 |
| 3.90 m | -0.62 ± 0.03 | 0.05 | -0.03 | 0.24 |

| Device | measured/ISS95, \(\ln\) | turbulence | turbulence and effective ripple | gyrokinetic modes |
|---|---|---|---|---|
| LHD, mean of the positions | 0.20 | -0.05 | -0.15 | -0.07 |
| W7-X | 0.16 | -0.15 | -0.15 | -0.10 |
| ATF | -0.36 | -0.07 | -0.07, ripple not included | -0.01 |
| HSX | -0.32 | -0.04 | -0.04 | -0.01 |

| Test | turbulence | turbulence and effective ripple | gyrokinetic modes |
|---|---|---|---|
| exponent inside LHD, 1 for a right calculation | -4.8 ± 0.4 | 1.9 ± 0.5 | -2.3 ± 0.1 |
| \(\chi^2\) of the three positions about it, one degree of freedom | 195 | 357 | 24 |
| exponent between the devices | -2.6 ± 3.7 | -4.8 ± 1.1 | -6.0 ± 1.3 |
| W7-X from the others, without factor 0.31 in \(\ln\) | -0.16 | 0.44 | 0.15 |
| gain in the score on left-out devices | -0.09 ± 0.33 | 0.00 ± 0.33 | -0.06 ± 0.55 |
| result | fails: no power describes LHD, wrong sign, no gain | fails: no power describes LHD, signs differ, no gain | fails: no power describes LHD, exponents differ, no gain |

- The exponents of the turbulence inside LHD and between the devices agree within their errors, and W7-X comes closer. By these two numbers alone the factor would pass, with the sign opposite to its meaning:
  the device with less calculated turbulence would confine worse. Four devices cannot exclude such a chance.
- Density, power and edge temperature change the calculated numbers inside LHD by at most 0.007. The edge temperature and the density profile are taken as equal in all positions, which is [not so in the experiment](#axis-of-lhd).
- The ripple counts with the \(1/\nu\) regime without the radial electric field, an upper limit. Fields: vacuum, LHD from its coils by VMEC++.
- Gyrokinetic modes: electromagnetic, kinetic electrons, collisions, fluxes by [(I9)](gyrokinetics.md#stellarator-flux-rule), one setting (3e19 m\(^{-3}\), 5 MW, 300 eV in LHD), no ripple. The confinement times are
  59.5, 65.9 and 69.7 ms in LHD from 3.60 to 3.90 m, 97.2 ms in W7-X, 23.9 ms in ATF and 4.78 ms in HSX. Inside LHD they miss the measured trend by 0.86 in \(\ln\tau\).
  The saturation rule and the other model errors leave 0.25 in each \(\ln\tau\), so 0.86 is 2.4 times the error of a difference even if they were independent between the positions. Two versions of the search for the modes
  differ by 0.002. Points along the line change the fluxes by [up to 5 %](profile-transport.md#modes), estimated as 0.02 in \(\ln\tau\)
  at most. In W7-X 8 instead of 16 points per period change them by up to 7 % and \(\ln\tau\) by 0.0004.
- So the field line at equal density and edge temperature does not hold the cause of the lower confinement of LHD with the axis further out. The next section shows it.

### Axis of LHD

Why does LHD confine worse with the axis further out? In three discharges with the same field (2.5 T) and nearly the same heating the profiles are published: [Tanaka et al. 2020](https://conferences.iaea.org/event/214/contributions/17531/),
Fig. 5, electron cyclotron heating of 3.4, 3.2 and 2.9 MW, mean density 1.15, 1.04 and 0.95e19 m\(^{-3}\). [`profile_transport`](profile-transport.md) takes the density, the heating and the temperatures at \(\rho=0.9\) from them, the effective
ripple from Fig. 4 as a function of the radius (at \(\rho=0.95\) 5, 22 and 41 % for 3.60, 3.75 and 3.90 m), and calculates the temperatures inside. Nothing is fitted. ISS04 expects a change of \(\ln\tau\) below 0.02 from density and power.

| Axis | \(\ln\tau\) to 3.60 m, measured | calculated | 100 eV at \(\rho=1\) instead | energy inside 0.9, \(\ln\)(calculated/measured) | \(T_e,T_i\) at \(\rho=0.5\) [keV], measured | calculated |
|---|---|---|---|---|---|---|
| 3.60 m | 0 | 0 | 0 | -0.04 | 3.38, 1.03 | 3.05, 0.94 |
| 3.75 m | -0.49 | -0.48 | -0.45 | 0.03 | 2.29, 0.77 | 2.42, 0.70 |
| 3.90 m | -0.85 | -0.83 | -0.70 | 0.05 | 1.80, 0.59 | 1.89, 0.59 |

The same with two other laws of turbulence, and the change of \(\ln\tau\) from 3.60 to 3.90 m by each input, averaged over all orders in which the inputs can be exchanged:

| Turbulence | all | field line | ripple | shape of \(n\) | level of \(n\) | heating | \(T\) at 0.9 |
|---|---|---|---|---|---|---|---|
| fits on [field lines](profile-transport.md#stellarator-turbulence) | -0.83 | -0.01 | -0.23 | -0.22 | -0.17 | 0.07 | -0.27 |
| without the density gradient of the ions | -0.80 | -0.01 | -0.22 | -0.19 | -0.17 | 0.07 | -0.27 |
| also without the electron scale | -0.72 | -0.01 | -0.31 | -0.11 | -0.17 | 0.07 | -0.19 |

- [Linear gyrokinetic modes](profile-transport.md#modes) instead of these laws, with the ripple of \(\rho=0.7\) at all radii: -0.39 at 3.75 m (four radii) and -0.59 at 3.90 m (three radii), measured -0.49 and -0.85. With the edge temperature of 3.60 m they give
  -0.22 and -0.38. With equal profiles and no ripple the same modes gave the [wrong sign](#configuration-factor), +0.17 and +0.24. The rest at 3.90 m, 0.26, is below the model error.
- So the field line at fixed profiles is not the cause. The ripple losses are, together with the lower density inside and the colder edge that the experiment shows with them. Half or twice the turbulence changes the total by at most 0.02.
- The comparison [above](#configuration-factor) took one density profile, one edge temperature and a uniform ripple for all positions, and a colder plasma, whose ripple losses fall with \(T^{7/2}/n\). There the same calculation gives -0.10. With the density shapes of the
  experiment at 3e19 m\(^{-3}\) and 5 MW it gives -0.25 and -0.35 (-0.08 and -0.20 without density gradient and electron scale) against -0.32 and -0.62 in the database. The profiles of those discharges are not published, so the rest of 0.27 is not
  assigned. It is below the model error of a difference, 0.35.
- Edge: with 100 eV at \(\rho=1\) in all positions \(T_e(0.9)\) is 0.79, 0.37 and 0.37 keV, measured 1.11, 0.62 and 0.37 keV. Without the electron scale it is 1.33, 1.04 and 0.87 keV. The colder edge is therefore partly calculated, and how much depends on the law.
- The density rises outwards at 3.75 and 3.90 m. Tanaka et al. attribute this to neoclassical thermodiffusion, which grows with the ripple. Here the density is an input, and this link is not calculated.
- **Zonal flows.** Nonlinear runs of [`gk_tube_turb`](gyrokinetics.md#flux-tube-stellarators) with Boltzmann electrons on the same lines as rule (I9), \(\rho=0.7\), one turn, 64 x 64 x 96 points, 8 x 8 velocities, \(t\) from 100 to 250, one initial state, ion heat flux
  \(\langle\mathbf Q\cdot\nabla x\rangle\):

  | Axis | \(a/L_T\), \(a/L_n\) | nonlinear | (I9) | (P10) | zonal over other \(\langle\phi^2\rangle\) |
  |---|---|---|---|---|---|
  | 3.60 m | 3, 0 | 6.0 ± 0.3 | 9.2 | 6.4 | 0.66 |
  | 3.90 m | 3, 0 | 7.6 ± 0.7 | 7.7 | 6.4 | 0.54 |
  | 3.60 m | 3, 1.2 | 4.1 ± 0.1 | 4.5 | 3.3 | 1.04 |
  | 3.90 m | 3, 1.2 | 7.8 ± 0.4 | 3.6 | 3.2 | 0.53 |
  | 3.90 m | 3, -1 | 3.8 ± 0.5 | 6.9 | 9.1 | 0.37 |
  | 3.90 m | 2, 0 | 2.0 ± 0.8 | 1.2 | 2.7 | 0.60 |
  | 3.90 m | 2, 1 | 2.4 ± 1.0 | 0.7 | 0.9 | 0.41 |
  | 3.90 m | 2, -1 | 0.002 | 0.3 | 4.4 | 0 |

  The zonal flows are weaker with the axis further out, as [Watanabe et al. 2008](https://doi.org/10.1103/PhysRevLett.100.195002) found, and the nonlinear flux exceeds the linear rule by 1.5 to 2.4 times more there. The profiles are stiff: 1.5 to 3 times the turbulence at 3.90 m
  lowers \(\ln\tau\) by 0.02 to 0.07. So zonal flows are a small part of the cause.
- (P10) does not hold where the density rises outwards: its runs have \(a/L_n>-0.5\), and it gives more flux there, the nonlinear runs less. The second and third line of the table leave its density term out.
- Errors: measured temperatures and densities about 10 to 15 %, reading of the figure 1 %, width of the heating assumed (0.12 in \(\rho\)). The ripple counts by the closed law (P6).

Scripts: [`lhd_curves.py`, `lhd_profiles.py`, `stellarator_tube.f90`](../benchmarks/scaling-physics/README.md).

## Program

`scaling_law INPUT` prints the law, the table of left-out devices, published laws on the same rows and predictions. Any table
with one row per measurement serves as data. The data and inputs of the case above are in the [prediction
project](prediction-roadmap.md#repositories).

```fortran
&data file = 'STD5.csv', device = 'TOK', output = 'TAUTH', free = 0,
      inputs = 'IP', 'BT', 'NEL', 'PLTH', 'RGEO', 'DELTA1', 'KAPPAA', 'EPS', 'MEFF',
      roles = 'current', 'field', 'density', 'power', 'size', '', 'elongation', 'aspect', 'mass' /
&published name = 'IPB98(y,2)', factor = 0.0562, exponents = 0.93, 0.15, 0.41, -0.69, 1.97, 0, 0.78, 0.58, 0.19 /
&point label = 'ITER, 15 MA', values = 15, 5.3, 10.3, 87, 6.2, 1.48, 1.7, 0.32, 2.5 /
```

`test/test_scaling_diagnosis.f90` checks the warnings on cases built for each, on good cases and by their rate on synthetic devices, the distances against ratios of
determinants, and the difference between the trends against the posterior.
The test `random_effects` of FortInfer checks the variances against the closed estimate of a balanced design, the fit against a solve
with the full covariance matrix of all rows. `test/test_scaling_law.f90` checks the constraint against confinement times built from dimensionless numbers.

The [posterior distribution](#posterior-distribution) needs one more namelist. Several `&law` are compared and averaged.

```fortran
&hierarchy class = 'CLASS', configuration = 'TOK', discharge = 'DISCHARGE', slopes = F, T, F, method = 'fast' /
&law name = 'free = 0', free = 0 /
&law name = 'IPB98(y,2)', exponents = 0.93, 0.15, 0.41, -0.69, 1.97, 0, 0.78, 0.58, 0.19 /
```

[Priors on dimensionless exponents](#priors) need the roles of all nine inputs and name the laws that use them:

```fortran
&belief exponent = 'rho', mean = -3, width = 0.3, laws = 'gyro-bohm' /
&scan device = 'JET', exponent = 'nu', value = -0.35, error = 0.04, laws = 'scans' /
```

A [calculated mean](#calculated-mean-with-a-discrepancy) is a column of the table with its changes for the error of each uncertain input:

```fortran
&calculation column = 'TAUSIM', changes = 'S_LIMIT_I', 'S_EDGE', amplitudes = 0.1, 0.3, lengths = 1, 2, 4 /
&law name = 'calculated', calculated = T, uncertain = T, discrepancy = 'linear' /
```
