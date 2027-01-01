# Protocol of the diagnosis of scaling laws

Fixed before any result of the detectors was computed. Later changes are listed at the end with their reason. Known before: the results in
[docs/scaling-laws.md](../../docs/scaling-laws.md), with the trend in the power over all rows and inside the tokamaks, and the slopes
in the ripple of six stellarators. These two cases are therefore examples and no blind tests. The rates on synthetic data are the test.

All quantities are natural logarithms. A device counts once, whatever the number of its rows.

## Trends

| Slope | Estimate | Error |
|---|---|---|
| all rows | least squares | each device left out once (jackknife) |
| between devices | least squares on the means of the devices | residual scatter, devices - inputs - 1 degrees of freedom |
| inside devices | rows minus the mean of their device, an own slope of each device with a common variance (restricted likelihood) | covariance of that fit, degrees of freedom from the share of each device in it |

Each is computed twice: for one input alone, as in a plot, and with all other inputs held.

| Verdict | Rule |
|---|---|
| conflict in size | between minus inside differs from 0 at 5 % for the whole fit, 5 %/inputs for each input (Welch, changed below) |
| conflict in sign | the same, and the slopes have opposite signs |
| open | no conflict, but a difference as large as the larger of both slopes would not be seen at 5 % (sharpened below) |
| devices disagree | one input alone: slopes of two devices have opposite signs, each at 5 %/devices |
| agree | the rest |

Criterion: on data from the law of the posterior with equal slopes inside and between, at most 5 % of the fits warn, within the 95 % binomial interval of the rate.

## Distance from the data

| Warning | Rule | False alarms |
|---|---|---|
| far | Hotelling's \(T^2\) of the point against the means of the devices | 5 % |
| variable | distance in one input against the means of the devices, 5 %/inputs each | at most 5 % |
| combination | distance in one input given all others, 5 %/inputs each | at most 5 % |
| isolated | distance to the nearest row of any device, each input in units of its scatter between devices, larger than the same distance of every device to the others | 1/(devices + 1) |

Twice: engineering inputs, and \(\rho_*,\beta,\nu_*,q\) with the dimensionless inputs, for a point with the confinement time of the law. The interval of the
prediction comes from the posterior alone. Nothing is multiplied to it.

Cases, chosen before: ITER, SPARC, a stellarator reactor, the start of a spherical tokamak, and as good cases the mean plasma of each
device predicted from the others, and a hole made by removing the rows between two devices.

## Coverage

Each device is predicted from the others as in the [engine](../scaling-engine/protocol.md). Central intervals of 50, 68 and 95 %, exact binomial interval.
Calibration curve: share of devices below each quantile against the stated one, with the Kolmogorov band of 95 %. Sharpness: mean half width of 68 %.
Warning if a stated coverage lies outside of its binomial interval, or the curve leaves the band. Devices outside of 95 % are named.

Extra test: a law with a squared term in the input in which ITER lies farthest, same priors. It asks whether the interval for ITER
depends on the assumption of a pure power law. It becomes the default only by the rule of the engine, two standard errors on left-out devices.

## Changes after the first result

| Change | Reason |
|---|---|
| the smaller number of degrees of freedom instead of that of Welch in the trends | 6 to 7 % false warnings for 8 devices and 5 inputs, above the criterion. At most 4 % now. No verdict of the cases changed |
| "open" uses the same 5 %/inputs as the warning | with 5 % for each input an agreement was printed where no difference of that size could give a warning. The current of the tokamaks, all inputs held, turns from "agree" to "open". No warning changed |
| the square of the current breaks the similarity constraint, which is kept for the linear exponents | the constraint has no form for one squared input |
