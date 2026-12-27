# Electron cyclotron waves against codes and experiments

[Equations and discussion](../../docs/electron-cyclotron-waves.md). $\tau$ is the optical depth, $\rho$ the root of the normalised toroidal flux.

```sh
git clone https://github.com/proximafusion/raytrax && git -C raytrax checkout 3532422897dd81a2f9894865ede300109bcc8586
uv run --no-project --with ./raytrax python -I compare.py ./raytrax ec_heating work
uv run --no-project --with ./raytrax python -I validate.py ec_heating work/wout_w7x.nc work
uv run --no-project --with ./raytrax python -I trubnikov.py raytrax
```

| Code | Source | Licence |
|---|---|---|
| raytrax | commit above | MIT |
| TRAVIS | reference file in the tests of raytrax, `integration_tests/data/travis_w7x_reference.json` | MIT with raytrax |
| VMEC++ | dependency of raytrax, makes the equilibria | MIT |

## Codes

One ray on the same VMEC file. W7-X: input of raytrax, 2.52 T, launcher and angles of its TRAVIS test. Tokamak: $R_0 = 6.2$ m,
$a = 2$ m, elongation 1.7, 5.3 T for O1 and 2.65 T for X2, 170 GHz from above.

| Case | Code | $\tau$ | Absorbed | Mean $\rho$ | Width (rms) |
|---|---|---|---|---|---|
| W7-X O2, 5 keV | MILCA | 1.971 | 0.861 | 0.198 | 0.095 |
| | raytrax | 2.096 | 0.877 | 0.200 | 0.097 |
| | TRAVIS | 2.048 | 0.871 | 0.202 | 0.096 |
| W7-X O2, 2 keV | MILCA | 0.920 | 0.602 | 0.167 | 0.064 |
| | raytrax | 0.948 | 0.613 | 0.169 | 0.066 |
| W7-X X2, 0.5 keV | MILCA | 1.310 | 0.730 | 0.119 | 0.026 |
| | raytrax | 1.308 | 0.730 | 0.118 | 0.026 |
| W7-X O1, 0.5 keV | MILCA | 0.590 | 0.446 | 0.136 | 0.040 |
| | raytrax | 0.594 | 0.448 | 0.136 | 0.040 |
| W7-X X2, 5 keV | MILCA | 51.7 | 1.000 | 0.261 | 0.054 |
| | raytrax | stops at 6.9 | 0.999 | 0.252 | 0.057 |
| tokamak O1, 25 keV | MILCA | 130 | 1.000 | 0.778 | 0.004 |
| | raytrax | stops at 6.9 | 0.999 | 0.777 | 0.005 |
| tokamak O1, 1 keV | MILCA | 3.786 | 0.977 | 0.752 | 0.006 |
| | raytrax | 3.799 | 0.978 | 0.751 | 0.006 |
| tokamak X2, 0.5 keV | MILCA | 0.880 | 0.585 | 0.741 | 0.004 |
| | raytrax | 0.872 | 0.582 | 0.741 | 0.004 |

Temperatures are central values. The TRAVIS reference was made with another equilibrium: $\rho$ differs by up to 0.01 and $B$ by up to 0.4 % along the ray.

## Exact dispersion relation

$\mathrm{Im}\,N_\perp^2$ over the exact value from `trubnikov.py`, which needs neither the expansion in the Larmor radius nor low temperature. The MILCA column is the
test `ec_waves_relativistic`.

| Mode | $X$ | $Y$ | $N_\parallel$ | $T_e$ in keV | MILCA | raytrax |
|---|---|---|---|---|---|---|
| O2 | 0.3085 | 0.505 | 0.264 | 0.5 | 1.000 | 1.035 |
| O2 | 0.3085 | 0.505 | 0.264 | 2 | 0.998 | 1.016 |
| O2 | 0.3085 | 0.505 | 0.264 | 5 | 0.997 | 1.028 |
| O2 | 0.3085 | 0.515 | 0.264 | 5 | 0.990 | 1.053 |
| O2 | 0.3085 | 0.505 | 0.264 | 10 | 1.008 | 1.058 |
| X2 | 0.0123 | 0.507 | 0.250 | 0.4 | 1.000 | 1.033 |
| X2 | 0.0123 | 0.509 | 0.250 | 0.4 | 1.000 | 1.025 |
| X2 | 0.0098 | 0.4995 | 0.240 | 0.17 | 1.000 | 0.971 |
| X2 | 0.0098 | 0.5015 | 0.245 | 0.17 | 1.000 | 1.006 |
| X2 | 0.15 | 0.505 | 0.264 | 5 | 0.999 | 0.845 |
| X2 | 0.15 | 0.520 | 0.264 | 10 | 0.998 | 0.885 |
| O1 | 0.20 | 0.970 | 0.300 | 5 | 0.994 | 0.958 |
| O1 | 0.20 | 0.970 | 0.300 | 20 | 1.035 | 0.979 |
| O1 | 0.20 | 0.920 | 0.400 | 20 | 1.096 | 1.065 |

## Experiments

| File | Source | Reading |
|---|---|---|
| `published/diii-d.csv` | [Brookman et al. 2021](https://doi.org/10.1063/1.5140992), table I, CC BY 4.0 | half of the last digit |
| `published/t10`, `published/tj2` | [Dnestrovskij et al. 2023](https://doi.org/10.1134/S0021364023602282), figures 2 and 3, CC BY 4.0 | 0.007 and 0.003 in $n_e/10^{19}$ m⁻³, 0.0025 in the fraction |
| in `validate.py` | [Stellarator News 38](https://arxiv.org/abs/plasm-ph/9503001), text: 110 of 700 kW absorbed on W7-AS | |
| in `validate.py` | Marsen et al., EPS 2016 P4.002, figure 4a: height of the pulses at 0.030 and 0.062 s on W7-X | 0.05 in the transmission |

The figure points come from `python -m figure_data digitize published/t10/spec.json` with the open access paper from the DOI page saved
as `dnestrovskij2023.pdf` beside the specification. The publisher may stamp a download, so that its checksum differs from the record.

`compare.py` and `validate.py` take a minute. `validate.py` prints measured over calculated values, collected in the
[comparison with experiments](../../docs/electron-cyclotron-waves.md#comparison-with-experiments).
