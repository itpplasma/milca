# Protocol of physics in the scaling laws

Fixed before the first result. Later changes are listed at the end with their reason. Data, levels, priors of the standard deviations, the 16 left-out
tokamaks and the criteria of reliability are those of the [engine](../scaling-engine/protocol.md). Its case `hierarchy` (`free = 0`) is the reference.

## Criteria

1. Score: mean ln of the density that a law gives to the mean \(\ln\tau\) of a device left out. An extension becomes the default only if it gains more
   than two standard errors of the paired difference over the reference. Everything else is reported as no gain.
2. Coverage of the 68 and 95 % intervals with its exact binomial interval for 16 devices. Ln of the marginal likelihood beside it, with half and twice the scales.
3. Any information from a device (its rows, its scans) is removed when this device is predicted.
4. All 16 devices were used before, by the engine and by the published laws and scans. The test is one of the method, not of an untouched set.

## 1. Priors on the exponents

Variables of Kadomtsev with \(T\) from \(W=\tau P\): \(\rho_*\propto(MT)^{1/2}/(\epsilon RB)\), \(\beta\propto nT/B^2\), \(\nu_*\propto nRq/(T^2\epsilon^{3/2})\),
\(q\propto\epsilon^2RB\kappa/I\), \(T\propto\tau P/(nR^3\epsilon^2\kappa)\).

| Case | Prior, one standard deviation |
|---|---|
| `soft` | no exact constraint: \(\tau B\) changes by 0 ± 0.2 in \(\ln\) per unit of \(\ln R\) at fixed \(\rho_*,\beta,\nu_*,q\) |
| `gyro-bohm` | exponent of \(\rho_*\) -3 ± 0.3 |
| `bohm` | -2 ± 0.3 |
| `scans` | exponents of \(\beta\) and \(\nu_*\) from published scans, below |
| `scans-gyro-bohm` | both |

Scans at otherwise fixed dimensionless variables. \(\omega\tau\propto\beta^{x_\beta}\nu_*^{x_\nu}\):

| Device | \(x_\beta\) | \(x_\nu\) |
|---|---|---|
| DIII-D | 0.03 ± 0.11 | -0.35 and -0.56, taken as -0.455 ± 0.105 |
| JET, carbon wall | -0.01 ± 0.11 | -0.35 ± 0.04 |
| JET, metal wall | 0.1 ± 0.4 and -1.2 ± 0.6 | -0.6 ± 0.1 |
| JT-60U | -0.6 | -0.35 |
| ASDEX Upgrade | -0.9 | |
| Alcator C-Mod | | -0.75 |
| MAST | | -0.82 ± 0.1 |
| NSTX | | -0.8 to -1.2, taken as -1.0 ± 0.2 |

Values without a printed error get ± 0.15. Sources: text of [Frassinetti et al. 2016](https://www.osti.gov/servlets/purl/1820862) and
[2017](https://www.osti.gov/servlets/purl/1820863), which quote the original papers, and of [Petty et al. 1998](https://doi.org/10.1088/0029-5515/38/8/306) for \(x_\beta\) of DIII-D. The
mean over devices and the scatter between them (half-t, 3 degrees of freedom, scale 0.5) are fitted, and the mean with its error is the prior of the common
exponent. Variant `scans-wide`: with the scatter added to the error.

## 2. Two terms

\(W=W_{\rm edge}+W_{\rm core}\), each a power law with level and exponents of its own, levels of both between devices. The public tokamak set holds no measured
energy of the edge barrier, so only the sum is observed. Question: which combinations do the data determine? Reported: width of each posterior over that of its
prior. Synthetic data with a known edge term, with and without its measurement, test the answer. Printed law: [McDonald et al.
2006](https://www-pub.iaea.org/MTCD/Meetings/FEC2006/ex_p3-5.pdf) equation (5), with its own dimensionless form (6) as check of the conversion.

## 3. Calculated mean with a discrepancy

\(\ln\tau=\ln\tau_{\rm sim}(x)+c+\sum_j\theta_jS_j(x)+\delta(x)+\) deviations of the levels as in the engine.

- \(\tau_{\rm sim}\): `profile_transport` with the closed critical-gradient laws for every row, with linear gyrokinetic modes for three rows of each device. No
  coefficient is fitted to confinement data.
- Inputs not in the database are set once for all devices: \(Z_{\rm eff}=2\) of carbon, half of the heat to the electrons, width of the heating 0.4, density
  \(\propto1-0.3\rho^2\), edge at \(\rho=0.9\) with the temperature of the pressure limit of an edge barrier.
- \(S_j=\partial\ln\tau_{\rm sim}/\partial\ln p_j\), prior of \(\theta_j\) normal with the published or assumed error of \(p_j\), common to all devices.
- \(\delta\): none; linear in \(\ln\) of \(\rho_*,\beta,\nu_*,q,\epsilon,\kappa\), each 0 ± 0.3; or a Gaussian process in them with amplitude 0.1, 0.3 and length 1, 2, 4 standard
  deviations of the data, averaged with the marginal likelihood. The temperature in these variables is the calculated one, so that
  the measured \(\tau\) is not on both sides.
- Far from the data the Gaussian process is zero with its full amplitude as error.

Cases: physics alone (only \(c\) fitted), with \(\theta\), with linear \(\delta\), with the Gaussian process.

## 4. Configuration factor of stellarators

A candidate passes only if all hold, in this order:

1. The exponent inside the devices agrees with that between them within two standard errors, and has the same sign in every device with more than one configuration.
2. W7-X, in no fit, lies inside the 95 % interval and closer than without the factor.
3. Gain over no factor on left-out devices by criterion 1.

Candidates: effective ripple (known to fail), and measures of the turbulence threshold and flux computed from equilibria where public ones exist.

## Changes after the first result

- NumPyro samples with a target acceptance of 0.99 instead of 0.95, because 1 and 10 of 6000 steps diverged.
- MAST: the original, [Valovic et al. 2011](https://doi.org/10.1088/0029-5515/51/7/073045), prints \(\nu_*^{-0.82\pm0.1}\) in its abstract, as in the table. The ± 0.01 quoted in 2016 is a misprint there. With 0.01 the
  mean of \(x_\nu\) over the devices would be -0.60 instead of -0.59.
- DIII-D: the abstract of [Petty et al. 1998](https://doi.org/10.1088/0029-5515/38/8/306) prints \(\beta^{0.03\pm0.11}\) in H-mode, as in the table, and \(\beta^{-0.05\pm0.10}\) in L-mode.
- The fit in variables that contain \(\tau\) was added as a demonstration. No prior, law or criterion depends on it.
- Features of the Gaussian process stop when they leave 1 % of its variance, which enters the error, or at 2000 of them. Before the density was computed faster it was 5 % and 500, which lowered the marginal likelihood by up to 120
  and changed the score of left-out devices by 0.015.
- Rows calculated with gyrokinetic modes keep the changes \(S_j\) of the closed laws.
- TORAX on the same rows was added to separate the law of the turbulence from the settings. It enters no criterion. QLKNN is not evaluated in MAST, NSTX and START, where its plasma is not steady after 30 confinement times.
- The grid of the Gaussian process was extended to amplitude 1 and length 0.5 as a test. The results are those of the grid above.
