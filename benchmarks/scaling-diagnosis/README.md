# Warnings of scaling laws: rates, cases and other programs

Results in context: [docs/scaling-laws.md](../../docs/scaling-laws.md#trends-inside-and-between-devices). Rules and cases were fixed [before the first result](protocol.md).

```sh
ninja -C BUILD scaling_law                                    # cmake with -DMILCA_BUILD_EXTRAS=ON
python -I ../scaling-engine/prepare.py STD5.csv WORK/groups.csv
python -I ../scaling-engine/stellarators.py points.csv WORK/stellarators.csv
python -I tables.py WORK/groups.csv ripple-source.csv WORK; python -I thin.py WORK/groups.csv WORK/thin.txt
cp cases/*.nml WORK; cd WORK
for c in tokamaks stellarators ripple hole curved; do BUILD/scaling_law $c.nml; done     # 24 s for the longest on 24 threads
rates 4000 1; rates 1000 2 thin.txt                           # rates.f90 linked to milca_empirical, 2 min on 24 threads
Rscript trends.R ripple.csv DEVICE FACTOR RIPPLE              # lme4
python -I distance.py groups.csv DEVICE IP=15 BT=5.3 NEL=10.3 PLTH=87 RGEO=6.2 DELTA1=1.48 KAPPAA=1.7 EPS=0.32 MEFF=2.5
```

Data: [STD5](https://osf.io/drwcq) (CC-BY 4.0), markers in the figures of [Dinklage et al. 2007](https://doi.org/10.13182/fst07-a1281), [Stroth et al. 2021](https://doi.org/10.1088/1741-4326/abbc4a)
and [Yamada et al. 2004](https://www.osti.gov/etdeweb/servlets/purl/20633172) (reading error 0.5 to 3.5 %), not copied here.

## Rates on synthetic devices

Share of data sets with a warning. 4000 sets per line, error at most 0.004 at 5 %. Exponents of 0.5, scatter between devices 0.2, of rows 0.13. The exponents of a device scatter by the number in the fourth
column. "Difference" is added to the exponent of the first input inside the devices.

| devices | inputs | rows per device | scatter of exponents | trends, no difference | difference 0.3 | 0.6 | 1.2 | far | one input | at given others | no device near (stated) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 1 | 8 | 0 | 0.020 | 0.63 | 0.98 | 1.00 | 0.048 | 0.048 | | 0.092 (0.111) |
| 8 | 1 | 8 | 0.3 | 0.035 | 0.37 | 0.90 | 1.00 | | | | |
| 8 | 1 | 64 | 0.3 | 0.030 | 0.43 | 0.95 | 1.00 | 0.051 | 0.051 | | 0.088 |
| 8 | 3 | 8 | 0.3 | 0.010 | 0.05 | 0.28 | 0.87 | 0.049 | 0.043 | 0.031 | 0.096 |
| 8 | 5 | 8 | 0.3 | 0.001 | 0.00 | 0.01 | 0.07 | 0.054 | 0.039 | 0.029 | 0.096 |
| 16 | 1 | 8 | 0.3 | 0.041 | 0.77 | 1.00 | 1.00 | 0.047 | 0.047 | | 0.047 (0.059) |
| 16 | 3 | 8 | 0.3 | 0.034 | 0.38 | 0.95 | 1.00 | 0.048 | 0.040 | 0.038 | 0.049 |
| 16 | 5 | 8 | 0.3 | 0.019 | 0.19 | 0.82 | 1.00 | 0.049 | 0.039 | 0.038 | 0.053 |
| 16 | 9, inputs of the tokamak set | thinned to 473 | 0 | 0.014 | 0.01 | 0.02 | 0.10 | | | | |
| 16 | 9, the same | 473 | 0.3 | 0.018 | 0.02 | 0.03 | 0.10 | | | | |

- No warning is raised more often than stated. At least one of the four warnings about the distance appears for 7 to 15 % of good points.
- With nine inputs and 16 devices the trend warning is nearly blind.

## Good and bad cases on data

| Case | Expected | Result |
|---|---|---|
| mean plasma of each of 16 tokamaks from the others | 0.8 far, 0.8 in one input, 0.8 in a combination, 1 without a near device | 2 (Alcator C-Mod, JFT-2M), 2, 1, 1 (C-Mod) |
| ASDEX Upgrade without the devices between 1.5 and 2.9 m | hole | no warning: nine inputs of 11 devices are so sparse that every device is alone. The synthetic hole in the test is found |
| ripple for W7-X | far | far, 3.3 standard deviations, 3.9 times below all rows. Predicted 1.39 (0.87 to 2.23) of ISS04, measured 0.72 (0.59 to 0.89, 108 plasmas of Stroth et al.) |

## Other programs

| Number | Here | Other |
|---|---|---|
| ripple: all, between, inside, scatter | -0.506 ± 0.162, -0.478 ± 0.151, -0.037 ± 0.217, 0.369 | R 4, lme4 2.1.0: all digits equal |
| 16 tokamaks, nine inputs held and each alone | 18 lines of the table in `scaling_law` | the same: all digits equal |
| ISS95, ten stellarators | 1.108 ± 0.056, 1.110 ± 0.091, 0.988 ± 0.105, 0.324 | the same: all digits equal |
| ITER: \(T^2\), probability | 40.0, 0.17 | SciPy 1.18.1: 40.0, 0.17 |
| ITER: current alone | 4.193 | statsmodels 0.15.0: 4.193 |
| SPARC at 8 and 12.2 T: ratios of \(\rho_*,\beta,\nu_*\) | 1.31, 0.83, 0.89 | printed 1.33, 0.83, 0.83, whose rounding allows 8, 14, 26 % |

lme4 (GPL) is run only. SciPy and statsmodels have BSD licences.
