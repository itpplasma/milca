# Protocol of the Bayesian scaling laws

Fixed before the first posterior was computed. Later changes are listed at the end with their reason.

## Data and levels

Standard set STD5 of the [ITPA database](https://osf.io/drwcq) (CC-BY 4.0, SHA-256 `67601c2d...b9ac5b`), nine inputs, constraint
`free = 0`, as in [the restricted likelihood fit](../../docs/scaling-laws.md#tokamaks-in-h-mode).

| Level | Groups | Deviations |
|---|---|---|
| class | conventional; spherical (MAST, NSTX, START) | level |
| device | 16: ASDEX Upgrade and JET join their two walls | level, nine exponents |
| configuration | the 18 labels of the set | level |
| discharge | device and number | level |

## Priors, natural logarithms

| Parameter | Prior |
|---|---|
| level at the mean of the inputs | normal, 0 ± 5 |
| exponents, before the constraint is applied | normal, 0 ± 1.5 |
| standard deviations between classes, devices, configurations | half-t, 3 degrees of freedom, scale 0.5 |
| standard deviations of the exponents between devices | half-t, 3, 0.5 |
| standard deviations of discharges and rows | half-t, 3, 0.5 |
| degrees of freedom of Student errors | 1 + exp(t), t normal, 2 ± 1 |

Sensitivity: all scales times 1/2 and 2, half-normal instead of half-t, standard deviation of the exponents times 2.

## Split

Each of the 16 devices is left out once with all its configurations. All of them have been used to develop the restricted likelihood
fit, so this tests the method and not an untouched set. Three devices of the full database are in no fit: T-10, TEXTOR and TUMAN-3M.
They are not standard ELMy H-modes. They are predicted once, at the end, as a test outside of the regime.

## Criteria

1. A chain counts only without divergent steps, with split R-hat below 1.01 and bulk and tail effective sample sizes above 400. Other
   results are not reported.
2. Predicted quantity: mean of ln tau over the rows of the left-out device. Score: mean logarithm of its predictive density. Coverage of
   the central 68 and 95 % intervals with the exact binomial interval for 16 devices.
3. An extension (Student errors, errors in the inputs, more levels, averages over laws) becomes the default only if its score
   exceeds that of the plain hierarchical law by more than two standard errors of the paired difference.
4. A level whose posterior has the width of its prior is reported as not identified.

## Laws compared

Free exponents; constraint `free` = 0, 1, 2; the same without triangularity, elongation and ion mass; exponents held at IPB98(y,2)
and at ITPA20 with a fitted level. The two published laws have seen nearly all of these devices and are marked as such.

## Measurement errors

Averages over STD5 of the database, [Verdoolaege et al. 2021](https://doi.org/10.1088/1741-4326/abdb91): 19 % for the confinement time, 12 %
for the loss power. With tau = W/P and independent W and P the energy has 14.7 % and the covariance of ln tau and ln P is
-0.0144. Others from [Kaye et al. 2006](https://doi.org/10.1088/0741-3335/48/5A/S44): current 1.3 %, field 1.5 %, density 5 %, major radius 1.3 %, inverse aspect ratio 3.2 %. Ion mass: 0.2
absolute. None is published for the shape. These numbers hold statistical and possibly systematic parts. Only the part
that changes between rows of one device acts as noise here, so its variance is scanned as a share 0, 1/4, 1/2, 1 of the published one.

## Changes after the first result

| Change | Reason |
|---|---|
| share 0.1 of the measurement errors added | the data exclude 0.25 |
| exponents that also differ between configurations (`cases/slopes.nml`) added | the scatter between configurations is as large as that between devices |
| the sampler for normal errors runs on the density with deviations integrated out, the deviations are drawn afterwards | same posterior, 21 gradients per draw |
| the sampler for Student errors scales each deviation with the information of the data | 566 divergent steps without, same posterior |
| Student errors: the weights of the discharges are drawn, all else as for normal errors given the weights | the joint density gave \(\hat R\) of 1.006, 1.012 and 1.27 in three runs, same posterior |
| 16000 draws for Student errors | effective size of the degrees of freedom |
| "plain hierarchical law" of criterion 3: `cases/plain.nml`, devices as the only level | was not defined |
| ten stellarators against ISS95 added, with the priors above | second set of published measurements |
| IPB98(y,2) has seen nine of the 16 devices, not nearly all. Its score is also given on the other seven | found by the check of the result |
| NumPyro with the deviations integrated out (`numpyro_marginal.py`) added | the version with all deviations diverges |
| NumPyro with Student errors on at most 60 rows per device, the weights as parameters | on all rows with all deviations it had 497 divergent steps in hours |

No prior, split or criterion was changed.
