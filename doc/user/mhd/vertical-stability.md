---
title: Vertical instability
---

`vertical_stability` tells how fast an elongated plasma moves up or down inside its wall and coils when the position control fails, and how
large a shift a control coil can still reverse ([equations, limits and comparisons](https://github.com/itpplasma/milca/blob/main/docs/vertical-stability.md)).

```sh
build/vertical_stability examples/vertical-stability/tcv.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/vertical-stability/tcv.nml) is a namelist `&vertical` in SI units.

| Entry | Meaning | Default |
|---|---|---|
| `major_radius`, `minor_radius`, `elongation`, `triangularity`, `height` | shape and height of the plasma | , , 1, 0, 0 |
| `current`, `poloidal_beta`, `internal_inductance` | the inductance is normalised with the mean poloidal field at the edge | , 0.5, 1 |
| `equilibrium`, `edge` | VMEC file instead of the shape, radius of the surface used, root of the normalised toroidal flux | , 1 |
| `boundary_file` | table instead of the shape: `points` lines R, Z, poloidal field at equal steps of a smooth angle | |
| `density`, `ion_mass` | m^-3, u | 5e19, 2 |
| `field` | magnetic field of a stellarator in T, if not that of the file | |
| `wall_sheet_resistance` | resistivity over thickness in Ohm. 0 means no wall | 0 |
| `wall_gap` | distance between plasma and wall | 0 |
| `wall_half_width`, `wall_half_height`, `wall_centre`, `wall_height`, `wall_triangularity` | wall of a given size instead | 0 |
| `wall_exponent` | 2 is an ellipse, larger even numbers approach a rectangle | 2 |
| `circuit_file`, `circuit_resistivity`, `wire_radius` | coils and plates as [coil table](https://github.com/itpplasma/milca/blob/main/src/equilibrium/gs_coils.f90), Ohm m of each circuit or one value for all, radius of single filaments | |
| `active_circuit`, `voltage`, `delay` | control coil, its voltage in V and response time in s | 0, 0, 0 |
| `points`, `wall_points` | on plasma and wall, multiples of 4. Raise them until the numerical error is small | 64, 192 |
| `*_error` | standard deviations of the input: `position` in m, `triangularity`, the others relative | |

- The column `value` moves the current density with the plasma, `frozen flux` the flux, as in ideal MHD.
- The input error does not contain the error of the model. In 19 discharges of TCV the measured growth rate was 1.15 to 2.3 times the computed one. The program
  prints this range.
- A negative margin means that the conductors cannot hold the plasma. It then moves within microseconds.
- For a stellarator the program compares the external share of the rotational transform with the share that suppresses the instability and prints the growth
  rate of a straight ellipse. Stellarators without net current are stable.
