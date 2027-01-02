# Physics in the scaling laws against other programs and left-out devices

Results and equations: [docs/scaling-laws.md](../../docs/scaling-laws.md#dimensionless-variables). Priors, split and criteria were fixed [before the first result](protocol.md).
`groups.csv` comes from [`prepare.py`](../scaling-engine/prepare.py) of the engine, whose case `hierarchy` is the reference.

```sh
ninja -C BUILD scaling_law; cp groups.csv cases/*.nml WORK; cd WORK
BUILD/scaling_law priors.nml             # six laws, 5 min on 24 threads. priors-half, priors-double, scans-wide likewise
python -I spurious.py groups.csv         # fits in variables that contain the confinement time, needs SciPy
python -I numpyro_priors.py groups.csv gyro-bohm numpyro.csv        # 10 min on 24 threads, or soft, bohm, scans, scans-gyro-bohm, scans-wide, scans-wide-gyro-bohm
python -I beta_inside.py groups.csv DB5.2.3.csv         # exponent of beta inside DIII-D, JET and ASDEX Upgrade

ninja -C BUILD benchmark_transport_mean
BUILD/benchmark_transport_mean groups.csv calculated.csv            # confinement time of every row, 6 s on 16 threads
BUILD/benchmark_transport_mean groups.csv fine.csv 0 0 240          # the same with 240 cells
BUILD/benchmark_transport_mean groups.csv modes.csv 4 3             # gyrokinetic modes at 4 radii for 3 rows per device, 6 h on 32 threads, 0 3 with closed laws
python -I torax_rows.py closed.csv torax.csv qlknn 0 1 50 4         # TORAX on these rows, 20 min, or bohm_gyrobohm
BUILD/scaling_law calculated.nml         # 5 min on 32 threads
python -I process_rows.py calculated.csv full 60        # the process left without features, 6 min on 32 threads, writes calculated-60.csv

D=../configurations/data; python ../configurations/fetch.py lhd w7x atf hsx         # then equilibria with VMEC++, here in benchmarks/scaling-physics
for r in 3.60 3.75 3.90; do python configurations/lhd_axis.py $D/lhd/coils.lhd EQ $r 0.55; done
python configurations/boundary.py w7x $D/w7x/input.W7-X_standard_configuration EQ
python configurations/boundary.py atf $D/atf/ATF_output.h5 EQ 1.9
python configurations/boundary.py hsx $D/hsx/HSX_output.h5 EQ
python configurations/factor.py BUILD/profile_transport EQ       # 11 s on 16 threads
python configurations/factor.py BUILD/profile_transport EQ MODES # inputs with gyrokinetic modes, for each of the six
( cd MODES; BUILD/profile_transport modes-NAME.nml > stell-NAME.txt )      # 2 to 15 min on 32 to 64 threads, then factor.py again
python configurations/lhd_points.py PAPER.pdf      # measured levels of LHD in factor.py, needs PyMuPDF
python configurations/lhd_curves.py TANAKA.pdf PROFILES.csv        # measured profiles of LHD, needs pdfimages and Pillow
python configurations/lhd_profiles.py BUILD/profile_transport EQ PROFILES.csv WORK         # against the calculation, causes of the difference, 4 min on 32 threads
python configurations/lhd_profiles.py BUILD/profile_transport EQ PROFILES.csv WORK modes   # inputs with gyrokinetic modes, then again
BUILD/benchmark_stellarator_tube EQ/wout_3.60.nc 0.7 0 1 96 3 0 t3.60      # line and linear rule, then gk_tube_turb with line = 't3.60.csv', 2 to 4 min on one card

ninja -C BUILD benchmark_two_terms
OMP_NUM_THREADS=16,4 OMP_MAX_ACTIVE_LEVELS=2 BUILD/benchmark_two_terms groups.csv      # edge barrier and core
```

| Data | Source | Licence |
|---|---|---|
| `groups.csv` | [ITPA H-mode database](https://osf.io/drwcq), standard set DB5 | CC-BY 4.0 |
| scans of \(\beta\) and \(\nu_*\) | numbers quoted in the text of Frassinetti et al. [2016](https://www.osti.gov/servlets/purl/1820862) and [2017](https://www.osti.gov/servlets/purl/1820863), and [Petty et al. 1998](https://doi.org/10.1088/0029-5515/38/8/306) | facts, listed in the [protocol](protocol.md) |
| measured/ISS04 and effective ripple of LHD | markers in the vector graphics of [Yamada et al. 2004](https://www.osti.gov/etdeweb/servlets/purl/20633172), 119 points read by `configurations/lhd_points.py` with an error of 0.5 to 3.5 % and not copied here, means in `configurations/factor.py` | facts |
| profiles, heating and effective ripple of LHD at three positions of the axis | [Tanaka et al. 2020](https://conferences.iaea.org/event/214/contributions/17531/), Figs. 4 and 5, read by `configurations/lhd_curves.py` and not copied here | facts |
| coils and boundary of LHD | [FOCUS](https://github.com/PrincetonUniversity/FOCUS) e4bb49b0, `examples/lhd` | GPL-3.0, downloaded only |
| W7-X, ATF, HSX | [list](../../docs/public-configurations.md) | downloaded only |

| Other program | Version | Licence | Compared |
|---|---|---|---|
| NumPyro, JAX | 0.23.0, 0.12.2 | Apache 2.0 | posterior with priors on \(\rho_*,\beta,\nu_*\), the energy balance solved in each step |
| SciPy (ODRPACK) | | BSD | regression with errors in all variables |
| VMEC++ | 0.9.5 | MIT | equilibria of stellarators |
| [TORAX](https://github.com/google-deepmind/torax) with fusion_surrogates (QLKNN 7/11) | 2.0.0 | Apache 2.0 | confinement time of the same rows |
| [scikit-learn](https://scikit-learn.org) | 1.10.0 | BSD | Gaussian process, `test/test_smooth_discrepancy.f90` |
| [SciPy](https://scipy.org) | 1.18.1 | BSD | Gaussian process with all levels, the same test and `process_rows.py` |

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

The other priors, 6000 draws, no divergent step, \(\hat R\le1.008\), at least 770 effective draws. NumPyro first, here second:

| Median | `soft` | `bohm` | `scans` | `scans-wide` | `scans-wide` and gyro-Bohm |
|---|---|---|---|---|---|
| exponent of \(\rho_*\) | -2.887, -2.899 | -2.405, -2.400 | -2.871, -2.895 | -2.842, -2.846 | -2.915, -2.928 |
| \(\beta\) | -0.877, -0.918 | -1.026, -1.052 | -0.575, -0.596 | -0.772, -0.790 | -0.766, -0.797 |
| \(\nu_*\) | -0.120, -0.115 | -0.097, -0.092 | -0.255, -0.256 | -0.150, -0.146 | -0.150, -0.146 |
| \(q\) | -2.83, -2.91 | -2.70, -2.76 | -2.24, -2.28 | -2.64, -2.68 | -2.68, -2.73 |
| ITER, conventional class | 4.07 s, 4.08 | 3.19, 3.17 | 4.82, 4.87 | 4.25, 4.24 | 4.40, 4.42 |

The largest difference is 0.12 of the standard deviation (\(\beta\)), again with the sign and size of the change by the weights (up to 0.17).

The medians of ITER differ by 0.006 in \(\ln\tau\). Their standard errors are 0.005 here (4000 independent draws) and 0.004 in NumPyro (6154 effective draws), from 1.25 times the standard deviation 0.25 over the root of the number.

## Exponent of beta inside the devices

`beta_inside.py`: least squares in the rows of one device with one level per wall and divertor, 68 % from 1000 draws of the discharges. The exponents of current, field, density and power
determine those of \(\rho_*,\beta,\nu_*,q\). Corrected for the published error of the power of 12 % as in [equation (5)](../../docs/scaling-laws.md#errors-in-the-inputs), and with the rate of the gas as one more
input in the rows that hold it. The scans are those of the [protocol](protocol.md).

| Device | rows | scans | rows alone | error of the power | gas rate held | both |
|---|---|---|---|---|---|---|
| DIII-D | 388 | 0.03 ± 0.11 | -1.03 (-1.40 to -0.82) | -0.76 (-1.04 to -0.58) | no data | |
| JET | 2628 | -0.01 ± 0.11, 0.1 ± 0.4, -1.2 ± 0.6 | -1.20 (-1.28 to -1.11) | -0.85 (-0.92 to -0.78) | | |
| JET, rows with the gas rate | 1627 | | -0.93 (-1.03 to -0.85) | -0.54 (-0.61 to -0.48) | -0.51 (-0.60 to -0.44) | -0.18 (-0.24 to -0.12) |
| ASDEX Upgrade | 2144 | -0.9 | -2.36 (-2.56 to -2.14) | -1.73 (-1.90 to -1.52) | | |
| ASDEX Upgrade, rows with the gas rate | 1302 | | -1.84 (-2.07 to -1.60) | -1.12 (-1.30 to -0.91) | -1.78 (-2.04 to -1.49) | -1.05 (-1.24 to -0.79) |

## Calculated confinement time against each device

Mean of \(\ln\)(measured/calculated), no fit, and the change for one error of the pressure of the edge. On the right the means with the transport of TORAX
(`torax_rows.py`), for equal inputs:

| Device | rows | mean | scatter | edge | TORAX, Bohm and gyro-Bohm | TORAX, QLKNN |
|---|---|---|---|---|---|---|
| ASDEX | 431 | -0.46 | 0.23 | 0.41 | -0.63 | -0.48 |
| ASDEX Upgrade | 2144 | -0.18 | 0.32 | 0.40 | -0.05 | -0.14 |
| Alcator C-Mod | 45 | -0.28 | 0.12 | 0.40 | 0.00 | -0.22 |
| COMPASS | 15 | -0.63 | 0.27 | 0.36 | -0.39 | -0.66 |
| DIII-D | 388 | -0.09 | 0.34 | 0.40 | 0.13 | -0.09 |
| JET | 2628 | -0.18 | 0.28 | 0.38 | -0.06 | -0.10 |
| JFT-2M | 69 | -0.04 | 0.16 | 0.39 | -0.14 | 0.03 |
| JT-60U | 100 | -0.59 | 0.28 | 0.44 | -0.50 | -0.57 |
| MAST | 39 | 0.16 | 0.13 | 0.25 | 0.68 | not steady |
| NSTX | 185 | 0.32 | 0.16 | 0.22 | 1.01 | not steady |
| PBX-M | 59 | 0.36 | 0.22 | 0.42 | 0.40 | 0.44 |
| PDX | 97 | -0.37 | 0.23 | 0.40 | -0.54 | -0.39 |
| START | 8 | 0.26 | 0.04 | 0.21 | 0.72 | not steady |
| TCV | 11 | -0.41 | 0.27 | 0.44 | -0.23 | -0.34 |
| TdeV | 7 | -0.43 | 0.05 | 0.45 | -0.38 | -0.48 |
| TFTR | 2 | -1.21 | 0.00 | 0.37 | -0.88 | -1.24 |

On the 13 conventional tokamaks (5996 rows) the rms is 0.37 with the closed laws, 0.41 with QLKNN and 0.32 with Bohm and gyro-Bohm. QLKNN and the closed laws differ by 0.14 in the rms. In 24 of these rows QLKNN changes the energy
by more than 1 % over the last two of 30 confinement times, by 7 % at most.
