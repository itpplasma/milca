# Electron cyclotron waves against codes and experiments

[Equations and discussion](../../docs/electron-cyclotron-waves.md). $\tau$ is the optical depth, $\rho$ the root of the normalised toroidal flux.

```sh
git clone https://github.com/proximafusion/raytrax && git -C raytrax checkout 3532422897dd81a2f9894865ede300109bcc8586
uv run --no-project --with ./raytrax python -I compare.py ./raytrax ec_heating work
uv run --no-project --with ./raytrax python -I validate.py ec_heating work/wout_w7x.nc work
uv run --no-project --with ./raytrax python -I trubnikov.py raytrax
uv run --no-project --with ./raytrax python -I passes.py ec_heating work --codes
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
| W7-X O2, 5 keV | MILCA | 1.962 | 0.859 | 0.198 | 0.095 |
| | raytrax | 2.096 | 0.877 | 0.200 | 0.097 |
| | TRAVIS | 2.048 | 0.871 | 0.202 | 0.096 |
| W7-X O2, 2 keV | MILCA | 0.914 | 0.599 | 0.167 | 0.064 |
| | raytrax | 0.948 | 0.613 | 0.169 | 0.066 |
| W7-X X2, 0.5 keV | MILCA | 1.335 | 0.737 | 0.118 | 0.025 |
| | raytrax | 1.308 | 0.730 | 0.118 | 0.026 |
| W7-X O1, 0.5 keV | MILCA | 0.593 | 0.447 | 0.136 | 0.039 |
| | raytrax | 0.594 | 0.448 | 0.136 | 0.040 |
| W7-X X2, 5 keV | MILCA | 51.4 | 1.000 | 0.260 | 0.054 |
| | raytrax | stops at 6.9 | 0.999 | 0.252 | 0.057 |
| tokamak O1, 25 keV | MILCA | 130 | 1.000 | 0.778 | 0.004 |
| | raytrax | stops at 6.9 | 0.999 | 0.777 | 0.005 |
| tokamak O1, 1 keV | MILCA | 3.786 | 0.977 | 0.752 | 0.006 |
| | raytrax | 3.799 | 0.978 | 0.751 | 0.006 |
| tokamak X2, 0.5 keV | MILCA | 0.880 | 0.585 | 0.741 | 0.004 |
| | raytrax | 0.872 | 0.582 | 0.741 | 0.004 |

Temperatures are central values. The TRAVIS reference was made with another equilibrium: $\rho$ differs by up to 0.01 and $B$ by up to 0.4 % along the ray.

MILCA completes the truncated $\lambda$ of the W7-X file, raytrax takes it from the file. With $\lambda$ of the file MILCA gives $\tau$ = 1.971, 0.920, 1.310, 0.590 and 51.7.

## Several passes

`passes.py`. O2 on W7-X, 140 GHz, wall at 0.15 m with 2 % loss per reflection, beam of 30 mm. The measurement is Wolf et al. 2019, section 4, discharge 20171115.039,
with three probes of the stray radiation. Profile shapes are assumed.

| State | Profiles | $\tau$ of the central ray | Passes 1, 2, 3, mode kept | Sum, mode kept | Sum, smooth wall | Measured |
|---|---|---|---|---|---|---|
| $1.5\times10^{20}$ m⁻³, 2.2 keV | flat density | 0.980 | 0.624, 0.245, 0.079 | 0.948 | 0.813 | 0.70 to 0.80 |
| | peaked density | 1.015 | 0.636, 0.229, 0.079 | 0.944 | 0.821 | |
| | peaked density, broad temperature | 1.043 | 0.646, 0.226, 0.076 | 0.948 | 0.826 | |
| $1.2\times10^{20}$ m⁻³, 2.9 keV | flat density | 1.383 | 0.748, 0.193, 0.041 | 0.982 | 0.897 | 0.90 |
| | peaked density | 1.399 | 0.752, 0.185, 0.043 | 0.979 | 0.965 | |
| | peaked density, broad temperature | 1.447 | 0.764, 0.178, 0.040 | 0.982 | 0.969 | |
| $1.5\times10^{20}$ m⁻³, 2.9 keV | flat density | 1.256 | 0.714, 0.211, 0.050 | 0.975 | 0.874 | 0.90 |
| | peaked density | 1.309 | 0.729, 0.195, 0.050 | 0.974 | 0.869 | |
| | peaked density, broad temperature | 1.353 | 0.740, 0.189, 0.047 | 0.976 | 0.878 | |

Every branch at $0.5\times10^{20}$ m⁻³ and 1.5 keV, smooth wall, started in raytrax from the same point and direction:

| Pass | Mode | Power before | $\tau$ MILCA | $\tau$ raytrax |
|---|---|---|---|---|
| 1 | O | 1.0000 | 0.5275 | 0.5400 |
| 2 | O | 0.2740 | 0.5662 | 0.5799 |
| 3 | O | 0.0661 | 0.5720 | 0.5850 |
| 2 | X | 0.3146 | 29.8 | stops at 6.9 |
| 3 | X | 0.0890 | 28.7 | stops at 6.9 |

## Conversion at the cut-off

```sh
micromamba create -n meep -c conda-forge pymeep
micromamba run -n meep python -I meep_slab.py 0.02 100 200 400 > meep.csv
python -I conversion.py ec_conversion meep.csv
```

Meep 1.37.0 (GPL-2.0 or later, run only): plane O mode on a linear density, field 0.85 of the resonance, collisions $0.02\,\omega$. The staircase of the
medium gives first order in the cell size. The runs take half an hour.

| k0 L | N_y | N_z | Meep, cells per wave length 100, 200, 400 | extrapolated | its change from the coarser pair | ec_conversion | difference |
|---|---|---|---|---|---|---|---|
| 5 | 0 | 0.677834 | 0.9792, 0.9739, 0.9706 | 0.9673 | 0.0014 | 0.9669 | -0.0003 |
| 5 | 0.1 | 0.677834 | 0.8970, 0.8876, 0.8822 | 0.8769 | 0.0014 | 0.8763 | -0.0005 |
| 5 | -0.1 | 0.677834 | 0.8905, 0.8887, 0.8873 | 0.8860 | 0.0008 | 0.8857 | -0.0002 |
| 5 | 0 | 0.727834 | 0.8988, 0.8952, 0.8934 | 0.8915 | 0.0002 | 0.8915 | -0.0000 |
| 10 | 0 | 0.627834 | 0.8566, 0.8663, 0.8707 | 0.8750 | 0.0011 | 0.8748 | -0.0002 |
| 10 | 0.1 | 0.677834 | 0.8306, 0.8369, 0.8396 | 0.8423 | 0.0010 | 0.8420 | -0.0002 |

Reflected fraction of a beam of 28 GHz with a waist of 4 wave lengths in the plane of incidence, 0.85 T, linear density (benchmark of
[arXiv:2509.26357](https://arxiv.org/abs/2509.26357), figure 9). `ox_slab_points.py` reads the points from the figure, one pixel is 0.0015.

| k0 L | ec_conversion, no collisions | with 1e9 /s | IPF-FDMC | EMIT-2D | FFW | ERMES | CUWA-2D | CUWA-3D |
|---|---|---|---|---|---|---|---|---|
| 2 | 0.219 | 0.219 | 0.198 | 0.152 |  | 0.210 | 0.345 | 0.356 |
| 2.5 | 0.146 | 0.145 |  |  | 0.151 |  |  |  |
| 3 | 0.101 | 0.100 | 0.078 | 0.106 |  | 0.128 | 0.212 | 0.171 |
| 4 | 0.078 | 0.074 |  |  |  | 0.106 | 0.123 | 0.087 |
| 5 | 0.070 | 0.067 |  | 0.066 |  | 0.092 | 0.118 |  |
| 6 | 0.051 | 0.050 |  | 0.040 |  | 0.059 | 0.135 |  |
| 7 | 0.045 | 0.043 | 0.042 |  |  | 0.048 | 0.151 | 0.127 |
| 8 | 0.052 | 0.048 | 0.059 |  |  | 0.049 | 0.158 |  |
| 9 | 0.057 | 0.053 | 0.067 |  |  | 0.055 | 0.164 |  |
| 10 | 0.061 | 0.056 | 0.070 | 0.063 |  | 0.055 | 0.174 | 0.160 |
| 15 | 0.086 | 0.076 |  | 0.088 |  | 0.076 | 0.185 |  |
| 20 | 0.110 | 0.094 | 0.118 | 0.110 |  | 0.094 | 0.252 |  |
| 25 | 0.132 | 0.109 | 0.140 | 0.134 | 0.119 | 0.108 | 0.286 |  |
| rms difference | | | 0.013 | 0.024 | 0.009 | 0.015 | 0.108 | 0.090 |

W7-AS at 70 GHz, from the text of the review of H. P. Laqua ([MPG.PuRe 2142830](https://pure.mpg.de/pubman/item/item_2142830)), plane wave:

| k0 L | Fluctuation | converted, smooth | rough | measured |
|---|---|---|---|---|
| 10 | 0.25 | 0.998 | 0.928 | above 0.7 |
| 60 | 0.02 | 1.000 | 0.905 | above 0.7 |
| 30 | 0.2 | 1.000 | 0.521 | low or none |
| 60 | 0.2 | 1.000 | 0.210 | low or none |

## Bernstein wave

```sh
git clone https://github.com/compxco/genray
make -f makefile_gfortran64 xgenray
python -I bernstein_genray.py ec_heating genray genray/xgenray work
```

GENRAY v12.1 (GPL-3.0 or later, commit ee443d1, run only), built with gfortran and empty routines in place of PGPLOT, which only draws. Its regression test 10 is the
base of the namelist. The script writes the analytic equilibrium and the input of both codes, and solves the electrostatic and the full electromagnetic dispersion relation at every point
of the GENRAY ray. Python needs numpy, scipy and netCDF4.

| Setting | MILCA | GENRAY | |
|---|---|---|---|
| equilibrium | G-EQDSK, 129 x 129, up to 0.99 of the poloidal flux | the same file, `psifactr = 0.99` | same |
| label of the profiles | root of the toroidal flux | `indexrho = 2` | same |
| density | 1e19 (1 - 0.98 rho^2) m^-3, 21 points | the same law, 101 points | same |
| electron temperature | 1000 (1 - 0.95 rho^2) eV, 21 points | the same law, 101 points | same |
| frequency, launcher | 18 GHz, R = 1.4 m, Z = 0 | same | same |
| rays | one | one, `na1 = 0` | same |
| dispersion of the Bernstein wave | electrostatic, all orders | hot electromagnetic tensor, `id = 6` | differs, 0.02 % in the index where the wave is absorbed |
| upper hybrid layer | flat, way along it by stationary phase | followed | differs |
| damping | relativistic | `iabsorp = 6`, relativistic. 4, not relativistic, is printed too | same |
| ions, collisions | none | none | same |

| Result at -33°, 8° | R [m] | Z [m] | rho | N_par |
|---|---|---|---|---|
| GENRAY, `iabsorp = 6`, step error 1e-5 | 0.9886 | 0.0439 | 0.1012 | 0.4486 |
| step error 1e-6 | 0.9862 | 0.0433 | 0.1032 | 0.4366 |
| analytic derivatives | 0.9880 | 0.0439 | 0.1019 | 0.4457 |

Two findings about GENRAY in this case, both left out of the comparison of the places:

- `iabsorp = 4` damps 16 to 27 times as fast as the root of both dispersion relations at the same points.
- At three of four angles the power after the conversion is the square of the conversion it reports, 0.593 for 0.770 at -35°, 5°.

## Driven current

```sh
cmake --build build --target ec_heating benchmark_drive_response
python -I current_iter.py build/ec_heating build/benchmark_drive_response genray genray/xgenray work
```

Two ITER cases of Prater et al. ([doi](https://doi.org/10.1088/0029-5515/48/3/035006)). Their input is part of the GENRAY repository (above) and is read from there. One ray in both codes. 3 minutes,
nearly all for GENRAY's adjoint solver.

| Setting | MILCA | GENRAY | |
|---|---|---|---|
| equilibrium | `equilib.dat_EC_ITER_Central_CD` (5.6 T), `g521022.01000` (5.3 T), 65 x 65, up to 0.99 of the poloidal flux | the same files | same |
| density, temperature, $Z_{eff}$ | 21 values of the GENRAY namelist over the root of the toroidal flux | the same, `indexrho = 2` | same |
| label next to the axis | root of the toroidal flux from the chart, 0.093 where the integral of $q$ over the flux gives 0.094 | 0.084 at the same place | differs, 1 % in the temperature |
| frequency, mode | 170 GHz, O | same | same |
| launcher, central case | R = 9.628 m, Z = 0.611 m, toroidal angle -12.3°, poloidal 0° | `betast = 90`, `alfast` | same |
| launcher, q = 3/2 | R = 6.485 m, Z = 4.110 m, direction of `betast = 146.075`, `alfast` | same | same |
| absorption | fully relativistic resonance, harmonics 1 to 3, hot polarisation | `iabsorp = 1` | differs, up to 12 % in the rate |
| harmonics that drive current | 1 to 3 | 1 | differs, 1 % in the centre |
| Coulomb logarithm | $31.3 - \ln(\sqrt{n_e}/T_e)$, SI and eV | $24 - \ln(\sqrt{n_e}/T_e)$, cm⁻³ and eV | differs, removed in the second column |
| response | Legendre degrees 1, 3, 5 | `lmax_chi = 21`, 400 x 400 points, 52 surfaces | same equation |

| Case | Code | I [kA/MW] | with the logarithm of MILCA | $\rho$ | R [m] | Z [m] | B [T] |
|---|---|---|---|---|---|---|---|
| centre | MILCA | 24.07 | | 0.096 | 6.212 | 0.601 | 5.806 |
| | GENRAY, Lin-Liu | 12.98 | 12.70 | 0.091 | 6.208 | 0.601 | 5.810 |
| | Lin-Liu, momentum conserved | 25.49 | 24.95 | | | | |
| | adjoint | 25.81 | 25.26 | | | | |
| | CQL3D, published | 24.0 | | | | | |
| q = 3/2 | MILCA | -8.86 | | 0.648 | 5.816 | 2.713 | 5.733 |
| | GENRAY, Lin-Liu | -8.98 | -8.78 | 0.652 | 5.815 | 2.714 | 5.733 |
| | Lin-Liu, momentum conserved | -9.25 | -9.03 | | | | |
| | adjoint | -8.69 | -8.49 | | | | |
| | CQL3D, published | 8.82, from the profile 8.92 | | 0.646 | | | |

Places are means over the absorbed power. The published values have no sign.

| Function $g$ of GENRAY's adjoint solver over that of MILCA, 36 electrons | Bmax/Bmin | smallest | largest |
|---|---|---|---|
| centre | 1.028 | 0.9963 | 0.9989 |
| q = 3/2 | 1.375 | 1.0000 | 1.0027 |

With `nmax_chi = 800` GENRAY returns NaN for the second case.

## Current of the Bernstein wave

```sh
python -I current_bernstein.py ec_heating genray genray/xgenray work
```

Equilibrium, profiles and settings of the [Bernstein wave](#bernstein-wave) above, `iabsorp = 6`, $Z_{eff} = 1$. Harmonics -1 to 4 in MILCA, 0 to 2 in GENRAY's adjoint solver, Coulomb logarithms as under
[driven current](#driven-current). Current in kA per absorbed MW, GENRAY's with the Coulomb logarithm of MILCA.

| Angles | Code | I/P | $\rho$ | $N_\parallel$ |
|---|---|---|---|---|
| -33°, 8° | MILCA | -229.3 | 0.109 | 0.450 |
| | GENRAY, adjoint | -242.0 | 0.101 | 0.449 |
| | GENRAY, Cohen and Lin-Liu | -236.6, -214.2 | | |
| -30°, 5° | MILCA | -211.9 | 0.123 | 0.381 |
| | GENRAY, adjoint | -220.3 | 0.123 | 0.373 |
| | GENRAY, Cohen and Lin-Liu | -218.9, -194.9 | | |
| -35°, 10° | MILCA | -237.1 | 0.105 | 0.496 |
| | GENRAY, adjoint | -246.4 | 0.099 | 0.475 |
| | GENRAY, Cohen and Lin-Liu | -239.9, -218.2 | | |

GENRAY's sums are taken over $\rho<0.5$. With `ieffic = 3` and 4 the total in its output also contains a current for the power that does not convert, 35 to 2700 kA per launched MW at $\rho\approx0.8$, where
its absorption is zero. With `ieffic = 6` this term is zero.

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
