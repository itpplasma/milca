# Physics in the scaling laws against other programs and left-out devices

Results and equations: [docs/scaling-laws.md](../../docs/scaling-laws.md#dimensionless-variables). Priors, split and criteria were fixed [before the first result](protocol.md).
`groups.csv` comes from [`prepare.py`](../scaling-engine/prepare.py) of the engine, whose case `hierarchy` is the reference.

```sh
ninja -C BUILD scaling_law; cp groups.csv cases/*.nml WORK; cd WORK
BUILD/scaling_law priors.nml             # six laws, 5 min on 24 threads. priors-half, priors-double, scans-wide likewise
python -I spurious.py groups.csv         # fits in variables that contain the confinement time, needs SciPy
python -I numpyro_priors.py groups.csv gyro-bohm numpyro.csv        # 10 min on 24 threads, or scans-gyro-bohm

ninja -C BUILD benchmark_transport_mean
BUILD/benchmark_transport_mean groups.csv calculated.csv            # confinement time of every row, 6 s on 16 threads
BUILD/scaling_law calculated.nml         # 2.3 h on 48 threads, without the Gaussian process minutes

D=../configurations/data; python ../configurations/fetch.py lhd w7x atf hsx         # then equilibria with VMEC++, here in benchmarks/scaling-physics
for r in 3.60 3.75 3.90; do python configurations/lhd_axis.py $D/lhd/coils.lhd EQ $r 0.55; done
python configurations/boundary.py w7x $D/w7x/input.W7-X_standard_configuration EQ
python configurations/boundary.py atf $D/atf/ATF_output.h5 EQ 1.9
python configurations/boundary.py hsx $D/hsx/HSX_output.h5 EQ
python configurations/factor.py BUILD/profile_transport EQ       # 11 s on 16 threads
```

| Data | Source | Licence |
|---|---|---|
| `groups.csv` | [ITPA H-mode database](https://osf.io/drwcq), standard set DB5 | CC-BY 4.0 |
| scans of \(\beta\) and \(\nu_*\) | numbers quoted in the text of Frassinetti et al. [2016](https://www.osti.gov/servlets/purl/1820862) and [2017](https://www.osti.gov/servlets/purl/1820863), and [Luce et al. 1998](https://doi.org/10.1088/0029-5515/38/8/306) | facts, listed in the [protocol](protocol.md) |
| measured/ISS04 and effective ripple of LHD | markers in the vector graphics of [Yamada et al. 2004](https://www.osti.gov/etdeweb/servlets/purl/20633172), 119 points read with an error of 0.5 to 3.5 % and not copied here, means in `configurations/factor.py` | facts |
| coils and boundary of LHD | [FOCUS](https://github.com/PrincetonUniversity/FOCUS) e4bb49b0, `examples/lhd` | GPL-3.0, downloaded only |
| W7-X, ATF, HSX | [list](../../docs/public-configurations.md) | downloaded only |

| Other program | Version | Licence | Compared |
|---|---|---|---|
| NumPyro, JAX | 0.23.0, 0.12.2 | Apache 2.0 | posterior with priors on \(\rho_*,\beta,\nu_*\), the energy balance solved in each step |
| SciPy (ODRPACK) | | BSD | regression with errors in all variables |
| VMEC++ | 0.9.5 | MIT | equilibria of stellarators |

## Priors with half and twice the scales

Score of left-out devices, minus that without prior:

| Prior | half | as stated | twice |
|---|---|---|---|
| `length` 0 ± 0.2 | 0.000 ± 0.004 | 0.002 ± 0.005 | 0.001 ± 0.004 |
| gyro-Bohm | 0.034 ± 0.012 | 0.038 ± 0.012 | 0.037 ± 0.012 |
| Bohm | -0.052 ± 0.067 | -0.056 ± 0.068 | -0.057 ± 0.070 |
| scans | -0.009 ± 0.145 | -0.001 ± 0.127 | -0.002 ± 0.115 |
| scans and gyro-Bohm | 0.006 ± 0.149 | 0.018 ± 0.129 | 0.027 ± 0.116 |
| ln marginal likelihood, gyro-Bohm minus none | 3.4 | 3.4 | 3.4 |

Stacking all six gives less than no prior: -0.045 ± 0.058.

## NumPyro

The program takes each statement on \(\rho_*,\beta,\nu_*\) as linear in the engineering exponents and weights the draws afterwards. NumPyro uses the exact statement. 6000 draws, no divergent step,
\(\hat R\le1.003\), at least 1769 effective draws. Before the weights:

| Median | NumPyro, gyro-Bohm | here | NumPyro, scans and gyro-Bohm | here |
|---|---|---|---|---|
| exponent of \(\rho_*\) | -2.925 (-3.391 to -2.503) | -2.933 (-3.453 to -2.512) | -2.921 (-3.380 to -2.518) | -2.938 (-3.431 to -2.548) |
| \(\beta\) | -0.925 (-1.809 to -0.344) | -0.953 (-1.939 to -0.342) | -0.574 (-0.924 to -0.251) | -0.589 (-1.013 to -0.272) |
| \(\nu_*\) | -0.108 | -0.103 | -0.256 | -0.255 |
| \(q\) | -2.95 | -3.02 | -2.28 | -2.31 |
| ITER, conventional class | 4.23 s (2.54 to 7.17) | 4.26 (2.52 to 7.31) | 4.96 s (2.89 to 9.22) | 5.01 (2.96 to 9.23) |

The largest difference is 0.08 of the standard deviation, as large as the change that the program prints for the weights (0.08 to 0.17). With a target acceptance of 0.95 the first runs had 1 and 10 divergent
steps. They do not count by the protocol, and the acceptance was raised to 0.99.

The medians of ITER differ by 0.006 in \(\ln\tau\). Their standard errors are 0.005 here (4000 independent draws) and 0.004 in NumPyro (6154 effective draws), from 1.25 times the standard deviation 0.25 over the root of the number.

## Calculated confinement time against each device

Mean of \(\ln\)(measured/calculated), no fit, and the change for one error of the pressure of the edge:

| Device | rows | mean | scatter | edge |
|---|---|---|---|---|
| ASDEX | 431 | -0.46 | 0.23 | 0.41 |
| ASDEX Upgrade | 2144 | -0.18 | 0.32 | 0.40 |
| Alcator C-Mod | 45 | -0.28 | 0.12 | 0.40 |
| COMPASS | 15 | -0.63 | 0.27 | 0.36 |
| DIII-D | 388 | -0.09 | 0.34 | 0.40 |
| JET | 2628 | -0.18 | 0.28 | 0.38 |
| JFT-2M | 69 | -0.04 | 0.16 | 0.39 |
| JT-60U | 100 | -0.59 | 0.28 | 0.44 |
| MAST | 39 | 0.16 | 0.13 | 0.25 |
| NSTX | 185 | 0.32 | 0.16 | 0.22 |
| PBX-M | 59 | 0.36 | 0.22 | 0.42 |
| PDX | 97 | -0.37 | 0.23 | 0.40 |
| START | 8 | 0.26 | 0.04 | 0.21 |
| TCV | 11 | -0.41 | 0.27 | 0.44 |
| TdeV | 7 | -0.43 | 0.05 | 0.45 |
| TFTR | 2 | -1.21 | 0.00 | 0.37 |
