# Lesson: can a law from old devices predict a new one?

The [page in the browser](https://itpplasma.github.io/milca/page/apps/scaling-laws/index.html) shows the measurements and does the large fits.
Equations and sources: [scaling laws](scaling-laws.md).

The energy confinement time \(\tau\) is the energy of the plasma divided by the heating power that replaces its loss. Calculations of it for a new device are still uncertain (section 6), so new devices are planned with a power law,
\(\tau = C\,I^{a}B^{b}n^{c}P^{d}R^{e}\dots\), fitted to the measurements of all devices.

## 1. One set of data, two trends

Three invented tokamaks with two discharges each:

| Tokamak | radius \(R\) [m] | \(P\) [MW] | \(\tau\) [ms] |
|---|---|---|---|
| A | 0.5 | 1, 4 | 40, 20 |
| B | 1 | 4, 16 | 80, 40 |
| C | 2 | 16, 64 | 160, 80 |

An exponent is a slope of logarithms, \(\ln(\tau_2/\tau_1)/\ln(P_2/P_1)\).

1. Inside A: \(\ln(20/40)/\ln(4/1)=-0.5\). B and C give the same.
2. Between the tokamaks: the geometric means are 2, 8, 32 MW and 28.3, 56.6, 113 ms. The exponent is \(\ln 2/\ln 4=+0.5\).
3. A straight line through all six points has +0.23. It describes neither.

What happens if B is heated with 64 MW? The line between the tokamaks says 160 ms, the trend inside B says 20 ms. The first is wrong by a factor of 8, because B does not grow when it is heated.
This is Simpson's paradox: the size drives both the power and the confinement time.

**Cure.** Put the size into the law. Inside the tokamaks \(\tau\sim P^{-0.5}\). Between them \(P\sim R^2\) and \(\tau\sim R\), so \(\tau\sim R^eP^{-0.5}\) needs \(e-1=1\), \(e=2\).
The law \(\tau=160\,\mathrm{ms}\,R^2P^{-1/2}\) gives all six points.

**In the browser.** Choose *power*. Sixteen real tokamaks give \(P^{0.81\pm0.14}\) between and \(P^{-0.42\pm0.06}\) inside. With the other eight inputs held the two are \(-0.52\pm0.13\) and \(-0.73\pm0.05\).

Is that the same? The difference is 0.21 and its error \(\sqrt{0.13^2+0.05^2}=0.14\), 1.5 errors. Yes, within the errors.

**Question.** Which input has a law that the data cannot check? *Any for which the page says that it cannot tell, for example the density with the other inputs held.*

## 2. A cause that is missing in the table

The stellarators have a candidate for a missing cause, the ripple \(\varepsilon\) of their field. Means of six devices, \(\tau\) over the law ISS04:

| | W7-AS | LHD | CHS | Heliotron E | Heliotron J | TJ-II |
|---|---|---|---|---|---|---|
| \(\varepsilon\) | 0.035 | 0.098 | 0.189 | 0.207 | 0.238 | 0.265 |
| \(\tau/\tau_{\rm ISS04}\) | 0.91 | 0.69 | 0.43 | 0.42 | 0.55 | 0.26 |

1. The line through the means is \(0.50\,(\varepsilon/0.143)^{-0.48}\).
2. W7-X has 0.009, which gives \(0.50\cdot(0.009/0.143)^{-0.48}=1.9\). [Measured](https://doi.org/10.1088/1741-4326/abbc4a) is 0.72.
3. Inside LHD the exponent is \(-0.29\pm0.02\), inside Heliotron E \(+0.41\pm0.10\).

The devices contradict each other, and W7-X has a ripple four times below the smallest in the table. Each of the two is a reason not to trust the line. Small ripple is good for W7-X, but it is not the only difference between six devices.

## 3. How wide is the interval?

Two independent errors add as squares in \(\ln\tau\):

- Each tokamak differs from the law by something that no input describes, 0.18.
- The exponents have errors, which grow with the distance from the data. For ITER they give 0.21, in the middle of the data 0.05.

ITER: \(\sqrt{0.18^2+0.21^2}=0.28\), a factor of \(e^{0.28}=1.32\). The law gives 4.2 s, the 68 % interval is \(4.2/1.32=3.2\) to \(4.2\cdot1.32=5.5\) s.
More discharges in old tokamaks do not help: the first error belongs to the tokamak, not to the measurement.

## 4. Is the interval honest?

Hide one tokamak, fit the others, predict the hidden one. If the 68 % are true, each of 16 tokamaks lies inside with probability 0.68:

- expected \(16\cdot0.68=10.9\), standard deviation \(\sqrt{16\cdot0.68\cdot0.32}=1.9\), so 9 to 13
- found 12, and 15 of 16 inside 95 %

The interval passes. It would pass with a true probability of 0.55 as well: \(16\cdot0.55=8.8\pm2.0\), and 12 is only 1.6 standard deviations away. Sixteen devices do not test an interval sharply.

One fails, TCV, with a measured time 40 % below the prediction. Nothing among its inputs warns of it.

## 5. How far is the new device?

The means of the plasma current of the 16 tokamaks have the centre 0.54 MA (mean of \(\ln I\): -0.62) and the standard deviation 0.77 in \(\ln I\). ITER has 15 MA:

\[\frac{\ln 15+0.62}{0.77\sqrt{1+1/16}}=4.2\]

The root accounts for the error of the centre, which comes from 16 tokamaks only. By chance one of a thousand lies so far away. The largest measured current is 5.1 MA.

Distance in metres or ampere is not all. Two plasmas with equal gyroradius, pressure, collision rate (all over the size or field) and shape obey the same equations. SPARC lies outside of the tokamaks in current and field,
and inside in these dimensionless numbers. ITER has fewer collisions than any of the tokamaks' means.

**Design one.** Start from ASDEX Upgrade in the browser.

1. Raise only the current. At which value does the first warning come? *About 1.8 MA. The current is then higher than tokamaks with the same size and field have it, long before it is large by itself.*
2. Is the plasma with this current possible? *Half the edge safety factor is left. Use the [limits of a discharge](https://itpplasma.github.io/milca/page/apps/tokamak-limits/index.html) for the answer. The law knows nothing of limits.*
3. Find a plasma with \(\tau>1\) s and as few warnings as possible. What did you have to enlarge, and which warning is left?

## 6. What no interval contains

- The law could bend. With the square of \(\ln I\) as one more term ITER gets 0.8 s (0.4 to 1.6) instead of 4.1 s (3.1 to 5.5). Hidden tokamaks are predicted worse with this term, so it is not used. Inside the data both are possible.
- A new effect could appear. In none of the tokamaks did the heat of the fusion reactions dominate.
- A more detailed calculation moves the answer without making it more certain. ITER gets 511 MW (251 to 810) with the law and 279 MW (122 to 549) with [calculated profiles](operating-map.md#results).
  The stellarator Stellaris gets 6880 MW (0 to 11300) and no burn. The turbulent heat flux of a new stellarator shape is [known to a factor of 1.9](gyrokinetics.md#stellarator-flux-rule).

## With the program

```sh
scaling_law tokamaks.nml      # data and input: benchmarks/scaling-diagnosis
```

It prints the same tables with the full calculation, which also separates conventional from spherical tokamaks and averages over the unknown scatter. ITER then has 4.1 s (3.1 to 5.5), and 13 of 16 hidden tokamaks lie inside 68 %.
