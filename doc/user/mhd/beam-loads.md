---
title: Loads of beams on the wall
---

`neutral_beam` gives the power of a beam on the wall, with and without plasma, and `wall_heat` the load of every triangle, its peak with the error and the time until the surface is too hot, for
beams and for the fast ions that `alpha_orbits` loses ([equations and checks](https://github.com/itpplasma/milca/blob/main/docs/beam-loads.md),
[examples](https://github.com/itpplasma/milca/tree/main/examples/beam-loads)).

```sh
test_fast_outside tokamak.geqdsk     # equilibrium of the example
neutral_beam beam.nml                # shine.csv and wall-births.csv
alpha_orbits wall-orbits.nml         # hits.csv, of examples/fast-orbits
wall_heat heat.nml
```

Keys of `&injection` for the wall, besides those of [neutral beams](neutral-beams.html):

| Entry | Meaning | Default |
|---|---|---|
| `grid_lines`, `seed` | number of random lines from a grid of beamlets, which replaces `radius`, `focus`, `rings` and `spokes` | 0, 1 |
| `grid_width`, `grid_focus`, `divergence` | horizontal and vertical size in m, focal lengths in m, 0 for parallel beamlets, and half angles in degrees at 1/e of the intensity | 0 |
| `wall_file` | case with `&geometry`, its wall is used | none |
| `port` | distance in m from the launcher at which a beam enters the vessel. -1: the wall is closed, and each line enters through the first surface that it meets | -1 |
| `loads_file` | triangle, place, power in W and its derivatives for each line | none |
| `frame_at`, `frame_size`, `frame_centre` | distance in m of each frame of the duct along the axis, width and height of its opening, and its centre to the left of the axis, seen along the beam, and above it, in m. The frames stand in front of the plasma, in the order of their distance | none |
| `gas_at`, `gas_density` | distances in m from the launcher and molecules per m³ there, linear between them | none |
| `gas_births_file` | `markers` ions that the gas makes, `beam_file` of `alpha_orbits` | none |
| `coil_file`, `clearance` | filaments of the coils (number of coils, then name, number of points and the points in m), distance in m that the beam should keep | none, 0 |

What stands between `port` and the plasma takes its part of the beam away. A wall that reaches into the plasma on a line of the beam is refused. A line that passes the hole of the torus without touching the wall goes through the plasma twice. Density 0 is a shot without plasma.

Keys of `&heat`:

| Entry | Meaning | Default |
|---|---|---|
| `wall_file` | the same case | |
| `power_files`, `causes` | tables of `neutral_beam` or `alpha_orbits` and their names | |
| `losses` | kind of the rows of a table of `alpha_orbits` for each file: 1 prompt, 2 later, 3 as atoms, 0 all | 0 |
| `table_file` | load of each triangle, its error and the parts by cause | none |
| `conductivity`, `heat_capacity`, `thickness`, `cooling` | plate in W/(m K), J/(m³ K), m, and W/(m² K) at its back, 0 if insulated | |
| `start_temperature`, `limit_temperature` | in °C | 20, none |
| `density_error`, `temperature_error`, `zeff_error`, `energy_error`, `stopping_error` | relative errors of the inputs, that of `zeff` absolute | 0, 0, 0, 0, 0.15 |

Each line of the output is a cause: power on the wall and beside it, peak load with its statistical error and that from the inputs, `least_MW_m2` as a lower estimate of the peak, its triangle and place, and the time to the
limit with its error. If peak and least value differ by more than the error allowed, more lines or larger triangles are needed.
