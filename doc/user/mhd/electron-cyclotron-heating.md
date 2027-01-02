---
title: Electron cyclotron heating
---

`ec_heating` follows a beam of electron cyclotron waves through a tokamak or stellarator and gives the absorbed power and its
profile over the flux surfaces ([equations, limits and comparisons](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-waves.md)).
The equilibrium is a VMEC or G-EQDSK file. A run takes seconds.

```sh
nested_equilibrium --config stellarator.nml
ec_heating stellarator_heating.nml
```

The [examples](https://github.com/itpplasma/milca/tree/main/examples/heating) are a tokamak with the X mode and a stellarator with the O mode, both at the
second harmonic of the cyclotron frequency. The input is a namelist `&heating` in SI units:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC `wout` or G-EQDSK file, G-EQDSK to 0.99 of the poloidal flux | |
| `mode`, `frequency` | `'O'` or `'X'`, frequency in Hz | O |
| `launcher` | R in m, toroidal angle in degrees, Z in m of the start of the beam outside of the plasma | |
| `toroidal_angle`, `poloidal_angle` | direction in degrees: 0, 0 points to the torus axis, positive values to larger toroidal angle and upwards | 0, 0 |
| `radius`, `focus` | radius of the beam at the launcher at 1/e² of the central power and distance to its focus in m, 0 for one ray and for parallel rays | 0, 0 |
| `rings`, `spokes` | rays of the beam | 3, 8 |
| `density`, `temperature` | electrons in m^-3 and eV at equidistant rho from 0 to 1, rho the root of the normalised toroidal flux | |
| `axis_field` | field on the axis at toroidal angle 0 in T, 0 for that of the file | 0 |
| `power` | launched power in MW | 1 |
| `density_error`, `temperature_error`, `field_error`, `angle_error` | relative input errors, that of the angles in degrees | 0 |
| `shells`, `tolerance`, `ray` | shells of the profile, relative error of an integration step, file for the central ray, with `bernstein` that of the Bernstein wave | 50, 1e-7, none |

With `effective_charge`, the charge \(Z_\text{eff}\) as one value or at as many \(\rho\) as the density, the program adds the
[driven current](https://github.com/itpplasma/milca/blob/main/docs/electron-cyclotron-current.md) of one pass or, with `bernstein`, of the
Bernstein wave ([example](https://github.com/itpplasma/milca/blob/main/examples/heating/bernstein_current.nml), 22.8 kA of 1 MW). The
[example](https://github.com/itpplasma/milca/blob/main/examples/heating/tokamak_current.nml) prints

```text
driven current [kA]      -21.75325    1.84E-01    2.34E+00
```

with the numerical and the input error, and the current of every shell in kA as the fourth column of the profile. It is positive along increasing toroidal
angle. Reverse `toroidal_angle` to change its direction. The numbers hold where electrons bounce many times before they collide, so not at the edge.

With `passes` above 1 the beam returns from the wall:

| Entry | Meaning | Default |
|---|---|---|
| `passes` | largest number of passes | 1 |
| `wall_file` | wall as an OBJ file in m, or as harmonics `m n rbc zbs` | |
| `wall_distance` | distance of the wall from the plasma in m, without a file | 0 |
| `wall_points` | poloidal points and toroidal ones per field period of the wall | 96, 64 |
| `wall_resistivity`, `wall_loss` | resistivity in ohm m, further fraction lost per reflection | 0, 0 |
| `keep_mode` | the wall returns the mode that hits it | false |
| `purity` | launched fraction in `mode`, the rest is in the other mode | 1 |
| `smallest` | fraction of the launched power below which a branch joins the background | 1e-3 |
| `background_rays`, `branches` | rays of the isotropic background, file with every way through the plasma | 1000, none |

The [example](https://github.com/itpplasma/milca/blob/main/examples/heating/stellarator_passes.nml) prints

```text
# pass   absorbed    wall after it   (fractions of the launched power)
     1     0.82502     0.00396
     2     0.03150     0.00297
     3     0.08683     0.00038
left after the passes               0.04935
background: absorbed per crossing, error, per wall hit     0.22024     0.00947     0.02324
absorbed in all                     0.98680    3.71E-03    2.74E-03
wall in all                         0.01320
absorbed + wall + hybrid - 1      -2.22E-16
```

`absorbed in all` is followed by its numerical error and by the error from the relative errors of the input, at a fixed share of the plasma in the background.
The profile then contains all passes and the background. Power that reaches the upper hybrid resonance is printed in a line of its own and is not absorbed.

With `bernstein = .true.` an O mode beam on a plasma above the cut-off density converts into the electron Bernstein wave
([method](https://github.com/itpplasma/milca/blob/main/docs/cyclotron-wave-conversion.md)). The
[example](https://github.com/itpplasma/milca/blob/main/examples/heating/bernstein_heating.nml) prints

```text
#                              value   numerical
O mode absorbed            0.00000    0.00E+00
converted                  0.80024    6.59E-04
Bernstein absorbed         0.80024    6.59E-04
mean rho                   0.19305    2.73E-06
width in rho (rms)         0.02690    1.04E-03
N along B, absorbed       -0.39597    3.70E-04
left                       0.19976
```

and the same profile as below. The window of the angles is a few degrees wide, so scan both angles first. Rays need a field between 0.5 and 1 of the
resonance at the cut-off. Others are counted as without a Bernstein wave.

Output of one pass for the stellarator:

```text
#                              value   numerical       input       model
absorbed fraction          0.92894    3.07E-05    1.75E-02    3.74E-03
optical depth              2.65220    3.71E-06    2.47E-01    5.30E-02
mean rho                   0.19522    8.66E-06    1.92E-02
width in rho (rms)         0.08401    1.17E-05    9.57E-03
# width with the broadening by edge turbulence on DIII-D (low, median, high)  0.10921  0.16801  0.22681
```

The columns are the value and its errors from the numerical resolution, from the input and from the absorption model. Then follow the rays that
miss the plasma or are reflected and the power and power density of every shell.

Use the median broadened width for narrow deposition, for example to stabilise a magnetic island. Below \(1.2\times10^{19}\,B[\mathrm T]\) m^-3 the
T-10 tokamak and the TJ-II stellarator infer a smaller absorption of the X mode than calculated, and the program says so. Diffraction
is not calculated.
