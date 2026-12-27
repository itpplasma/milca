---
title: Divertor detachment
---

`divertor_detachment INPUT` solves the heat and pressure balance along one open field line with
impurity radiation. It gives the concentration of a seeded impurity that cools the target to a
chosen temperature, or the target temperature at a given concentration.

```sh
build/divertor_detachment examples/divertor-detachment/asdex_upgrade.nml
```

```fortran
&line
  density = 3.3e19                    ! upstream electron density, 1/m^3
  length = 20, length_divertor = 5    ! whole line and its part in the divertor, m
  species = 'N'                       ! C, N, O, Ne, Ar. Mixtures: share = 1, 0.05
  target_temperature = 4              ! eV, or concentration = 0.02
  flux_error = 0.2, density_error = 0.1
/
&tokamak
  power = 5.5e6, current = 1e6, field = 2.5
  major_radius = 1.65, minor_radius = 0.5, elongation = 1.6
  spreading = 2e-3                    ! of the heat flux in the divertor, m
/
```

| Input in `&line` | Default | Meaning |
|---|---|---|
| `flux`, `expansion` | from `&tokamak`, 1 | parallel heat flux in W/m², widening of the flux tube in the divertor |
| `diffusivity`, `width` | 0 | loss across the field \(\chi_\perp/w^2\), with the sum of both heat diffusivities in m²/s |
| `pitch` | 0 | pitch of the line in a magnetic island, adds the heat conducted down the island |
| `coulomb_log` | 13 | Coulomb logarithm of the heat conductivity |
| `fixed` | 0 | constant concentrations of the listed species |
| `ne_tau` | 5e16 | density times residence time of the impurity, s/m³ |
| `*_error` | 0, cooling 0.15, `ne_tau` 0.5 | relative standard deviations of the inputs |

`flux_width` in `&tokamak` replaces the width of the heat flux of attached plasmas. A file may
contain any number of cases.

The output lists each result with its numerical error and the error from the inputs, then the range of the
concentration that covers 23 measurements in ASDEX Upgrade and JET. Where a maximum of the
concentration lies at a hotter target, the plasma jumps from there to the cold state.
The measured concentration is 1.1 to 5.3 times lower than the calculated one. The
balance has no momentum loss. In the island divertor of W7-X the target comes out 2 to 7 times
too cold, so the program prints `OUTSIDE VALIDITY` and no model range for islands and for lines
above 60 m.

[Equations, limits and comparisons](https://github.com/itpplasma/milca/blob/main/docs/divertor-detachment.md)
