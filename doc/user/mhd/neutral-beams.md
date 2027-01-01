---
title: Neutral beams
---

`neutral_beam` follows a neutral beam through a tokamak or stellarator and gives the power that crosses the plasma, and for every flux
surface the births of fast ions, their heating of electrons and ions, pressure, driven current and, in a tokamak, torque
([equations, limits and comparisons](https://github.com/itpplasma/milca/blob/main/docs/neutral-beams.md)). The equilibrium is a VMEC or G-EQDSK file. A run
takes less than a second.

```sh
nested_equilibrium --config ../heating/tokamak.nml
neutral_beam tokamak.nml
```

The [examples](https://github.com/itpplasma/milca/tree/main/examples/neutral-beams) are 2 MW of deuterium into a tokamak and 2 MW of hydrogen into
a stellarator. The input is a namelist `&injection`:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC `wout` or G-EQDSK file, G-EQDSK to 0.99 of the poloidal flux | |
| `energy`, `mass`, `power` | full energy in keV, mass number, power in MW | -, 2, 1 |
| `shares` | shares of the power at the full, half and third energy | 1, 0, 0 |
| `launcher` | R in m, toroidal angle in degrees, Z in m of a point of the axis of the beam outside of the plasma | |
| `toroidal_angle`, `poloidal_angle` | direction in degrees: 0, 0 points to the torus axis, positive values to larger toroidal angle and upwards | 0, 0 |
| `radius`, `focus` | radius at the launcher at 1/e² of the central power and distance to the focus in m, 0 for one line and for parallel lines | 0, 0 |
| `rings`, `spokes` | lines of the beam | 3, 8 |
| `density`, `temperature` | electrons in m^-3 and eV at equidistant rho from 0 to 1, rho the root of the normalised toroidal flux | |
| `zeff`, `impurity`, `ion_mass` | effective charge, charge of the impurity (2, 4, 5, 6, 7, 8 or 26), mass number of the hydrogen ions | 1.5, 6, 2 |
| `density_error`, `temperature_error`, `energy_error`, `zeff_error` | relative input errors, that of `zeff` absolute | 0 |
| `profiles_file` | table of the [fast ions for the transport](https://github.com/itpplasma/milca/blob/main/docs/fast-ions.md): deposition, pressure, current and losses in SI units, none if empty | none |
| `shells`, `points` | shells of the profile, points on a line | 20, 100 |

Output for the tokamak:

```text
#                              value   numerical       input       model
shine-through  of 1        7.1760E-03    2.58E-03    1.46E-03    3.70E-03
to electrons   MW          8.1895E-01    7.05E-04    4.95E-02    1.37E-02
to ions        MW          1.1667E+00    5.87E-03    4.90E-02    9.55E-02
fast ions      1e20        1.0815E-01    4.54E-04    7.87E-03    1.94E-04
their energy   MJ          5.6476E-02    2.66E-04    4.81E-03    2.72E-03
unshielded     kA          1.2822E+02    5.96E-01    1.12E+01    3.64E+01
driven current kA          8.8159E+01    3.22E-01    8.16E+00    2.50E+01
torque         N m         1.9291E+00    4.20E-03    1.02E-02    6.18E-03
```

The columns are the value and its errors from the numerical resolution, from the input and from the model: 15 % of the stopping cross section, the energy
that the ions keep at the end and the current of ions born on trapped orbits. Currents are positive in the direction of the toroidal angle.
`unshielded` is the current of the fast ions without that of the electrons.

Every ion slows down on the surface of its birth. Losses along orbits and by charge exchange are not calculated and not part of the errors. In TJ-II charge exchange
takes up to 70 % of the available power. Use an orbit code for small tokamaks and beams nearly perpendicular to the field.
