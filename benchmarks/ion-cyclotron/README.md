# Ion cyclotron waves against AORSA

[Equations and discussion](../../docs/ion-cyclotron-waves.md). Both codes solve for the full wave of one toroidal mode in the poloidal plane, with Fourier modes and
the response at any Larmor radius.

```sh
git clone https://github.com/ORNL-Fusion/aorsa && git -C aorsa checkout 8cd6e41e
./build-aorsa.sh aorsa build "$LIBRARIES_OF_SCALAPACK"
AORSA=build/xaorsa2d TABLE=aorsa/test/DIIID-whistler/Ztable MILCA=ion_cyclotron RESULTS=results sbatch run.sbatch
python3 compare.py results/*
python3 profiles.py results/minority-96 results/second-96
```

| Code | Source | Licence |
|---|---|---|
| AORSA | commit above, with the changes in `build-aorsa.sh`: no plots, no NetCDF, collision rates of the input set for analytic profiles | MIT |

## Settings

`cases.py` writes the input of both codes from one table. Solov'ev tokamak with $R_0$ = 1.67 m, half width 0.5 m, elongation 1.3, 2.5 T, $q$ = 2.08 on the axis. Density
5e19 m⁻³ on the axis and 1e19 at the edge, both profiles linear in $\rho^2$.

| Case | Frequency, toroidal mode | Ions, share of the electron density | Temperature on the axis |
|---|---|---|---|
| minority | 38 MHz, 12 | D, 5 % H | 3 keV |
| second harmonic of H | 76 MHz, 12 | D, 10 % H | 6 keV |
| he3 | 25.4 MHz, 8 | D, 3 % ³He | 3 keV |
| three-ion | 25.4 MHz, 8 | H, 28 % D, 0.5 % ³He | 3 keV |
| three-ion-inner | as three-ion, antenna at $\rho$ = 0.75 instead of 0.95, its width 0.08 instead of 0.03, collisions 0.05 of ions and electrons | | |
| three-ion-small | as three-ion-inner, half the size, four times the density | | |

| Setting | AORSA | MILCA | |
|---|---|---|---|
| field | G-EQDSK file of the formula, 257 × 257 | formula | same to the interpolation |
| profiles | $(1-\psi)$ | 201 values, linear between them | same to 1e-5 |
| masses | multiples of 1.67e-27 kg | the same kg | same |
| box | edge + 0.01 m | wall + 1 % and half a cell | differs, both end in metal |
| wall | metal at $\psi=1$ | metal at $\rho=1$ | same |
| antenna | along the surface $\rho=0.95$, Gaussian in $\psi$ and $Z$, large $R$ | the same | same |
| toroidal mode | $n$ | $-n$ with reversed field and safety factor | same by reflection |
| harmonics | ions 4, electrons 2 | the same | same |
| collisions of the ions, in the response | 0.02 $\omega$ | the same | same |
| change of the gyrofrequency along the orbit (`nzfun`) | off | not available | same |
| wave number of the response | field | option `centred`, both | same with `centred=.false.` |
| tensor | real field, table of $Z$ | $Z$ by function | same |

Without collisions AORSA does not converge in these cases, because the resonance of waves across the field has no width. The rate is a setting of the comparison, not a property of
the plasma.

## Results

The power of AORSA is that of $\mathbf E\cdot\mathbf J$, as in MILCA. AORSA also prints the power of the kicks (`Wdot`). With `nwdot=0` it leaves out most pairs of waves and does not add up to
the power of the antenna, so it is not used.

Shares of the absorbed power with 64 × 64 and 96 × 96 modes, from `compare.py`:

| Case | Species | AORSA 64, 96 | MILCA, wave number of the field, 64, 96 | Difference at 96 | Last step of AORSA, MILCA | MILCA, mean wave number, 96 |
|---|---|---|---|---|---|---|
| minority | e | 0.0196, 0.0211 | 0.0195, 0.0199 | -0.0012 | +0.0015, +0.0004 | 0.0241 |
| minority | D | 0.3317, 0.3319 | 0.3317, 0.3313 | -0.0006 | +0.0002, -0.0004 | 0.3399 |
| minority | H | 0.6487, 0.6470 | 0.6488, 0.6488 | +0.0018 | -0.0017, +0.0000 | 0.6360 |
| second | e | 0.0307, 0.0313 | 0.0316, 0.0314 | +0.0001 | +0.0006, -0.0002 | 0.0410 |
| second | D | 0.4927, 0.4931 | 0.4898, 0.4905 | -0.0026 | +0.0004, +0.0007 | 0.4902 |
| second | H | 0.4767, 0.4756 | 0.4786, 0.4781 | +0.0025 | -0.0011, -0.0005 | 0.4688 |
| he3 | e | 0.0444, 0.0535 | 0.0436, 0.0459 | -0.0076 | +0.0091, +0.0023 | 0.0480 |
| he3 | D | 0.5839, 0.5741 | 0.5854, 0.5751 | +0.0010 | -0.0098, -0.0103 | 0.5758 |
| he3 | He3 | 0.3717, 0.3724 | 0.3710, 0.3790 | +0.0066 | +0.0007, +0.0080 | 0.3762 |
| three-ion | e | 0.0158, 0.0241 | 0.0240, 0.0224 | -0.0017 | +0.0083, -0.0016 | 0.0286 |
| three-ion | H | 0.4583, 0.4441 | 0.4319, 0.4299 | -0.0142 | -0.0142, -0.0020 | 0.4291 |
| three-ion | D | 0.2171, 0.2118 | 0.2260, 0.2180 | +0.0062 | -0.0053, -0.0080 | 0.2155 |
| three-ion | He3 | 0.3087, 0.3200 | 0.3181, 0.3297 | +0.0097 | +0.0113, +0.0116 | 0.3268 |

- **Minority, second harmonic**: agreement within 0.3 % of the power. The last step of both codes is 0.2 % or less, so that for the second harmonic 0.25 % remains between H
  and D without a shown cause.
- **³He**: within 0.8 %, where both codes still move by 1 % between 64 and 96 modes.
- **Three ions**: differences up to 1.4 % of the power, as large as the last step of the codes, caused by the antenna next to the wall (next section).
- **Mean wave number instead of that of the field**: moves up to 1.3 % of the power, in most cases to the electrons, and does not vanish with more modes. It is an estimate of the error of a local
  response.

### Three ions away from the wall

AORSA sets the field to zero at the points beyond $\psi=1$, so that the metal begins at the nearest point. In the small case the distance between the box and the edge (`margin`) was
changed, which moves the points and no setting of the plasma. Largest change of a share between margins of 0.25 and 2 cm:

| Antenna | Modes | AORSA | MILCA, other numbers of modes, which move the metal by parts of a cell |
|---|---|---|---|
| $\rho$ = 0.95 | 48 | 0.031 | 0.002, 42 to 54 modes |
| $\rho$ = 0.75 | 48, margins 0.5 to 2 cm | 0.012 | 0.001, 44 to 52 modes |

A margin below one cell leaves no metal between the plasma and its periodic image and is a wrong setting. Margins of 1 and 2 cm still differ by 0.021 and 0.006. Shares with the antenna
at $\rho$ = 0.75 and a margin of 1 cm:

| Case | Species | Modes | AORSA | MILCA, wave number of the field | Difference |
|---|---|---|---|---|---|
| three-ion-small | e | 32, 48 | 0.0425, 0.0433 | 0.0436, 0.0438 | +0.0005 |
| three-ion-small | H | 32, 48 | 0.6087, 0.6100 | 0.6024, 0.6035 | -0.0065 |
| three-ion-small | D | 32, 48 | 0.2301, 0.2287 | 0.2329, 0.2311 | +0.0024 |
| three-ion-small | He3 | 32, 48 | 0.1187, 0.1179 | 0.1212, 0.1216 | +0.0037 |
| three-ion-inner | e | 48, 64 | 0.0089, 0.0068 | 0.0062, 0.0065 | -0.0003 |
| three-ion-inner | H | 48, 64 | 0.6327, 0.6275 | 0.6230, 0.6215 | -0.0060 |
| three-ion-inner | D | 48, 64 | 0.2457, 0.2383 | 0.2408, 0.2413 | +0.0030 |
| three-ion-inner | He3 | 48, 64 | 0.1127, 0.1273 | 0.1300, 0.1307 | +0.0034 |

The codes agree within 0.7 % of the power, as much as AORSA changes with its margin. From 48 to 64 modes MILCA moves by 0.0015 and AORSA by 0.0146, for H and ³He towards MILCA. Without
collisions of the electrons AORSA gives them a negative power at 64 modes in the small case with the antenna at the wall. On the same 32 cores the small case at 32 × 32 modes takes AORSA
25 s and MILCA 1 s, the other at 64 × 64 AORSA 190 s and MILCA 16 to 22 s. The response at the mean wave number, the default of MILCA, takes three times as long as that of the field: 4 s and 70 s.

Power inside of a surface over that of the wave with 96 × 96 modes, electrons, D and H, from `profiles.py`:

| Case | $\rho$ | AORSA | MILCA, wave number of the field |
|---|---|---|---|
| minority | 0.2 | 0.005, 0.099, 0.408 | 0.004, 0.097, 0.404 |
| minority | 0.4 | 0.012, 0.170, 0.534 | 0.012, 0.169, 0.539 |
| minority | 0.6 | 0.017, 0.234, 0.586 | 0.017, 0.233, 0.592 |
| minority | 0.8 | 0.018, 0.295, 0.622 | 0.018, 0.294, 0.630 |
| second | 0.2 | 0.009, 0.081, 0.256 | 0.009, 0.078, 0.259 |
| second | 0.4 | 0.019, 0.185, 0.347 | 0.018, 0.180, 0.351 |
| second | 0.6 | 0.026, 0.302, 0.403 | 0.026, 0.298, 0.409 |
| second | 0.8 | 0.029, 0.418, 0.446 | 0.030, 0.416, 0.454 |

- From $\rho$ = 0.2 outwards the difference is at most 0.9 % of the power, inside of it 1.9 %. AORSA sums over 48 surfaces by the trapezoidal rule and ends 0.6 and 0.5 % of the power below its
  own total for H, which is most of the difference outside.

The codes share the linear response of a Maxwellian, the form of the collisions and the Fourier series of the field. They do not share programs, tables or the discrete
equation: AORSA takes values at points, MILCA integrals with test functions.

A run with 96 × 96 modes on 32 cores takes MILCA 1.5 minutes with the wave number of the field, 4 to 5 with the mean one, and 12 GB. AORSA takes 9 to 12 minutes.
