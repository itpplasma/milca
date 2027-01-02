# Bayesian scaling laws against other programs and left-out devices

Results: [docs/scaling-laws.md](../../docs/scaling-laws.md#posterior-distribution). Data, priors, split and criteria were fixed
[before the first result](protocol.md).

```sh
ninja -C BUILD scaling_law
python -I prepare.py STD5.csv WORK/groups.csv; cp STD5.csv cases/*.nml WORK; cd WORK
BUILD/scaling_law hierarchy.nml          # 16 s on 24 threads, the other cases likewise
BUILD/scaling_law laws.nml > laws.txt    # 7 laws, 2 min
Rscript weights.R laws.txt               # weights by loo
Rscript reml.R STD5.csv                  # restricted likelihood by lme4
python -I itpa20.py STD5.csv DB5.2.3.csv # printed least squares of ITPA20, elongation from the area or the volume
python -I errors_in_inputs.py data errors.csv; BUILD/scaling_law errors-synthetic.nml
python -I errors_in_inputs.py fit errors.csv
python -I numpyro_marginal.py groups.csv numpyro.csv            # 4 min on 24 threads
python -I numpyro_posterior.py groups.csv student student.csv   # every deviation sampled, 1 h on 12 threads, no accepted result
python -I numpyro_posterior.py groups.csv student-t student.csv # discharges integrated out, needs SciPy
python -I outside.py DB5.2.3.csv STD5.csv       # points for devices outside of the set
python -I stellarators.py points.csv stellarators.csv; BUILD/scaling_law stellarators.nml
```

`calibration.f90` is linked to the library `milca_empirical`: `calibration CASES {normal|student|errors} SEED ROWS`, 4000 cases with normal errors in
a few minutes on 24 threads, with Student errors 20 s per case on two.

| Data | Source | Licence |
|---|---|---|
| `STD5.csv`, `DB5.2.3.csv` | [ITPA H-mode database](https://osf.io/drwcq), addresses in the scripts | CC-BY 4.0 |
| `points.csv` | markers in the figures of [Dinklage et al. 2007](https://doi.org/10.13182/fst07-a1281) and [Stroth et al. 2021](https://doi.org/10.1088/1741-4326/abbc4a), reading error 0.5 and 3.5 % | not copied here |

| Other program | Version | Licence | Compared |
|---|---|---|---|
| NumPyro, JAX | 0.23.0, 0.12.2 | Apache 2.0 | posterior of the tokamak set, and of a known law with every true input as a parameter |
| lme4 | 2.1.0 | GPL, run only | restricted likelihood |
| loo | 2.10.1 | GPL, run only | weights of laws |

| Case | Question |
|---|---|
| `hierarchy`, `sampled` | all levels, fast route and sampler |
| `plain` | devices as the only level |
| `slopes` | exponents that differ between configurations too |
| `student` | heavy tails |
| `errors-10` to `errors-100`, `errors-synthetic` | share of the published variances that changes from row to row, known law |
| `prior-*`, `laws-prior-*` | half and twice the scales, half-normal, wider exponents |
| `laws` | weights of seven laws |
| `stellarators` | ten stellarators against ISS95 |

## Change with the priors and levels

| Case | score of left-out devices | inside 68 % | inside 95 % | ITER, conventional class | 95 % | ln marginal likelihood |
|---|---|---|---|---|---|---|
| `hierarchy` | 0.031 ± 0.195 | 13 of 16 | 15 of 16 | 4.09 s | 2.26 to 7.46 | 4129.6 |
| `sampled` | 0.032 ± 0.198 | 13 | 15 | 4.08 | 2.24 to 7.49 | 4129.4 |
| `plain` | 0.016 ± 0.225 | 12 | 15 | 4.13 | 2.21 to 7.68 | 3247.2 |
| `student` | -0.006 ± 0.182 | 12 | 15 | 4.18 | 2.24 to 7.91 | |
| `prior-half` | 0.045 ± 0.208 | 13 | 15 | 4.08 | 2.28 to 7.30 | 4125.6 |
| `prior-double` | 0.023 ± 0.187 | 13 | 15 | 4.08 | 2.23 to 7.60 | 4129.3 |
| `prior-normal` | 0.010 ± 0.189 | 12 | 15 | 4.06 | 2.18 to 7.50 | 4114.4 |
| `prior-exponent` | 0.030 ± 0.197 | 13 | 15 | 4.12 | 2.29 to 7.55 | 4125.1 |

`slopes`, with exponents that also differ between configurations, needs the sampler, because the fast route refuses it (\(\hat k=1.0\)). All devices:
power exponent -0.683 (-0.773 to -0.585) against -0.684, no divergent step, \(\hat R\) 1.005, at least 547 effective draws. Its left-out devices are not computed yet.

## Tokamak set with NumPyro

`numpyro_marginal.py` integrates level, exponents and deviations out, as MILCA does, and lets NumPyro sample the 14 standard deviations: 6000 draws, none divergent,
\(\hat R\le1.002\), at least 4900 effective draws. Its density equals that of the written-out covariance matrix of all 6228 rows in all 13 digits compared.

| Median (95 %) | NumPyro | `sampled` | `hierarchy` |
|---|---|---|---|
| exponent of the current | 0.963 (0.720 to 1.204) | 0.960 (0.708 to 1.204) | 0.959 (0.714 to 1.202) |
| power | -0.684 (-0.774 to -0.588) | -0.685 (-0.778 to -0.584) | -0.684 (-0.779 to -0.586) |
| major radius | 1.960 (1.653 to 2.261) | 1.964 (1.662 to 2.276) | 1.960 (1.664 to 2.269) |
| scatter between classes | 0.303 | 0.311 | 0.319 |
| devices | 0.102 | 0.101 | 0.104 |
| configurations | 0.149 | 0.152 | 0.151 |
| ITER, conventional class | 4.08 s (2.26 to 7.49) | 4.08 (2.24 to 7.49) | 4.09 (2.26 to 7.46) |

The medians of all nine exponents agree within 0.016, which is 0.05 of their standard deviation. The two programs share data, priors and equation, no code.

`numpyro_posterior.py` samples every deviation instead. Its first version, with all of them in units of their standard deviation, had 273 divergent steps of 6000 and
\(\hat R\) up to 1.03 and does not count by the protocol. The script now samples the exponents of the devices directly. With Student errors 497 of its 16000 steps diverge,
\(\hat R\) reaches 1.024 and only 265 draws are effective, so it does not count either. Its medians are near those of `student` all the same: degrees of freedom 5.29 against 5.30, power -0.691 against -0.689,
scatter of discharges 0.0906 and 0.091, of rows 0.0577 and 0.058, every exponent within 0.15 of its standard deviation. The case `student-t` removes the weights and the deviations of the discharges by
their exact integral, which the script checks by quadrature.

## Coverage

With 16 devices the exact 95 % interval of a coverage of 13 of 16 is 0.54 to 0.96, of 15 of 16 0.70 to 0.998. All cases agree with the stated probabilities, and none
improves the score by more than its error. The levels of configurations and discharges raise the marginal likelihood by 880 but not the
prediction of a new device, because they describe differences inside the devices.
