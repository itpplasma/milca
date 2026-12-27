# Best next measurement for a prediction

A prediction of a device that does not exist rests on uncertain laws and inputs. Among the measurements that can be made
today, or in another device, one narrows it most per euro.

## Equations

The prediction $y$ is a function of independent errors $e_i$ with standard deviations $\sigma_i$, such as the fusion power, or $y=1$ if a gain is reached and
$y=0$ otherwise. A candidate measures the logarithm

$$
m=\sum_i s_i e_i+\sigma\varepsilon,\qquad \varepsilon\sim N(0,1). \tag{1}
$$

The expected variance of $y$ after it, over all its possible outcomes, and the narrowing are

$$
V'=\mathrm E_m\,\mathrm{Var}(y\,|\,m),\qquad G=1-\sqrt{V'/V}. \tag{2}
$$

**Linear prediction.** With $y=\sum_i a_ie_i$ the variance after the measurement does not depend on its outcome,

$$
V'=V-\frac{\left(\sum_i a_is_i\sigma_i^2\right)^2}{\sum_i s_i^2\sigma_i^2+\sigma^2}. \tag{3}
$$

This is the estimate of the [error budget](model-budget.md), whose program ranks the measurements of a chain.

**Any prediction.** Samples $e^{(k)}$ give $y_k$ and $m_k$. The outcome $m_k+\sigma\varepsilon_k$ weighs every other sample $j$ with its likelihood

$$
w_{jk}\propto\exp\left[-\frac{(m_j-m_k-\sigma\varepsilon_k)^2}{2\sigma^2}\right],\qquad \sum_{j\ne k}w_{jk}=1, \tag{4}
$$

$$
V'=\frac1N\sum_k\frac{\sum_j w_{jk}(y_j-\bar y_k)^2}{1-\sum_jw_{jk}^2},\qquad \bar y_k=\sum_jw_{jk}y_j. \tag{5}
$$

The probability of an event after outcome $k$ is $\bar y_k$. An outcome with less than two effective samples, $\sum_jw_{jk}^2\ge1/2$, keeps the variance $V$.

**Measurement in another device.** Its own [chain](../doc/user/quantities/index.md) gives the sensitivities $s'_i$ of the measured quantity. Only laws and
assumed values that both devices use carry over, with the share $c$ of their variance that both have in common,

$$
s_i=\sqrt c\,s'_i,\qquad \sigma^2=\sigma_{\rm exp}^2+\sum_{i\,\rm shared}(1-c)\,s_i'^2\sigma_i^2+\sum_{i\,\rm not\ shared}s_i'^2\sigma_i^2. \tag{6}
$$

The [cost](cost-model.md) is work times the price of a day plus money, middle values without AI, from the tables in `knowledge/costs`.

Equations (1) to (6) hold for tokamaks, quasi-symmetric and other stellarators. They differ in the laws of the chain only. A tokamak and a
stellarator share few of them.

## Program

[`operating_map`](operating-map.md#program) ranks the groups `candidate_measurement` of its case for the probability of the design gain, with (4) to (6):

```fortran
&candidate_measurement label = 'confinement in W7-X', quantity = 'confinement_time',
    device = 'w7x.nml', error = 0.05, common = 0.4, evidence = 'experiment days' /
```

`device` is the case of the measuring device, blank for the predicted one. `evidence` is a kind of `knowledge/costs/evidence_cost.csv`, or `cost` and `months` give
the price. Inputs of the transport solver, such as `ion threshold`, are candidates of the route with calculated profiles.
`model_budget` uses (3) for any chain and prints the cost of a measurement with an `evidence`.

The six candidates of Stellaris with 2000 samples add less than 0.5 s to the 8 s of the whole map.

## Verification

CTest `next_measurement`, 4000 samples, bounds of five standard errors:

| Case | Exact |
|---|---|
| linear, common law and own error of the other device | (3), also by the error budget to $10^{-14}$ |
| event $e>0$ with $\sigma=\sigma_e$ | $V'=1/6$, $\mathrm E\,\bar y^2=1/3$ |
| event $\lvert e\rvert<0.674\,\sigma_e$, not correlated with $m$ | $V'\to0$ for $\sigma\to0$, a linear estimate sees no gain |
| measurement of another quantity | $V'=V=1/4$ |
| precision beyond the number of samples | $V'=V$ |

An event is the strongly nonlinear limit of an ignition, a step in the confinement time.

## Validation on published tokamaks

The ITPA database STD5 holds 6228 published time slices of 16 tokamaks. The [confinement law](scaling-laws.md) is fitted to eight of them, drawn at random, and
predicts another one. The method ranks the remaining seven by the narrowing (3), without their confinement times. The measured mean of
each then corrects the prediction. 16 predicted devices with 20 draws each give 320 cases:

| Next device | rms error of $\ln\tau$ |
|---|---|
| none | 0.264 |
| largest expected narrowing | 0.226 |
| any of the seven, on average | 0.253 |
| best in hindsight | 0.183 |

- The choice beats the average device for 15 of 16 predicted tokamaks. The exception is Alcator C-Mod.
- The squared change of a prediction by a measurement is 1.16 times the promised reduction of its variance. It is 1 if all errors are stated correctly.
- History: from ASDEX, PDX, PBX-M, JFT-2M and DIII-D, the prediction of JET misses by 27 %. The method chooses JT-60U, which corrects the miss to 5 %, the best of ten candidates.
- The prediction of JT-60U from the same five misses by 49 %. Expected errors after START, JET and COMPASS are 0.156, 0.160 and 0.164, a tie. JET was
  the decisive one with a remaining miss of 29 %, START leaves 41 % and COMPASS 56 %.

`benchmark_next_device STD5.csv` repeats this in 14 s ([source](../benchmarks/next-measurement/next_device.f90), [data](https://osf.io/drwcq), CC-BY 4.0).
The misses are differences of $\ln\tau$.

## Results

Narrowing of the probability that ITER reaches a gain of 10 and Stellaris its design gain of 183:

| Prediction | Candidate | $G$ [%] | probability after it, 68 % range [%] | cost [M€] | $G$ per M€ [%] |
|---|---|---|---|---|---|
| ITER, law | stored energy in ITER at 15 MA | 37 | 8 to 99 | 1700 | 0.02 |
| | new similarity scan in JET | 21 | 28 to 95 | 1.1 | 20 |
| | archived plasma of JET with tritium | 13 | 38 to 88 | 0.04 | 300 |
| ITER, profiles | threshold of the ion turbulence by gyrokinetic runs | 11 | 8 to 61 | 0.08 | 140 |
| | edge barrier in present devices | 7 | 15 to 50 | 1.1 | 7 |
| Stellaris, law | confinement in a device of half its size at 9 T | 10 | 15 to 66 | 1700 | 0.006 |
| | confinement in W7-X | 4 | 26 to 57 | 1.1 | 4 |
| | density limit in W7-X | 4 | 27 to 55 | 1.1 | 3 |
| Stellaris, profiles | ion turbulence in the intermediate device | 3 | 0 to 7 | 1700 | 0.002 |
| | ion turbulence by gyrokinetic runs | 2 | 0 to 7 | 0.08 | 30 |

- Archived discharges and gyrokinetic runs come first per euro. The intermediate device narrows Stellaris
  most, at more than a thousand times the cost of a campaign in W7-X.
- JET no longer operates. The similarity scan stands for a present device with the same law.
- The common shares $c$ of 0.4 to 0.8 are assumptions and matter. The intermediate device narrows Stellaris by 6 % with $c=0.5$ and by 13 % with
  $c=1$, a similarity scan ITER by 11 % with $c=0.4$ and by 35 % with $c=1$.
- With calculated profiles Stellaris reaches its gain in 3 % of the samples, so no single measurement moves this much.

## Open points

- The database could give the common share of two devices as a function of their distance in dimensionless parameters.
- The candidates are ranked one at a time. Two measurements of the same law gain less than the sum.
- No stellarator database with the inputs of each discharge is public, so the validation covers tokamaks only.
