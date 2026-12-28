title: Current quench and runaway electrons
---

`current_quench` follows the current of a tokamak or stellarator after a thermal quench. It gives the quench time, the current of
runaway electrons and the loop voltage ([equations, limits and comparisons](https://github.com/itpplasma/milca/blob/main/docs/disruption-runaways.md)).

```sh
build/current_quench examples/disruption/iter.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/disruption/iter.nml) is a namelist `&quench` in SI units. The radius r is
the root of the normalized toroidal flux.

| Entry | Meaning | Default |
|---|---|---|
| `major_radius`, `minor_radius`, `elongation` | elliptic cross-section | , , 1 |
| `equilibrium` | VMEC file of a tokamak or stellarator instead. `major_radius` and `field` then rescale it | |
| `field` | magnetic field in T | |
| `current`, `profile` | plasma current in A and exponents a, b of its density (1 - r^a)^b. 0 takes both from the equilibrium | 0, 2, 1 |
| `wall_ratio`, `wall_time` | radius of the wall over that of the plasma, time constant in s. 0 is an ideal wall | 1.1, 0 |
| `hydrogen_density`, `tritium_fraction` | m^-3, share of tritium | , 0 |
| `impurity`, `impurity_density` | `Ne` or `Ar`, m^-3 | `Ne`, 0 |
| `residence` | electron density times residence time of the impurity in m^-3 s | 1e19 |
| `temperature`, `hold_temperature` | at the start in eV, keep it instead of the balance of heating and radiation | 5, false |
| `photon_flux` | gamma rays of the wall that scatter on electrons, m^-2 s^-1, about 1e18 in ITER | 0 |
| `seed_current_density` | runaway electrons left by the thermal quench, A/m^2 | 0 |
| `core_temperature`, `temperature_profile` | in eV and exponents a, b of (1 - r^a)^b before the thermal quench | 0, 2, 2 |
| `thermal_quench_time` | the temperature falls as exp(-t/time) to `temperature`, in s. The kinetic equation then gives the runaway electrons at the start instead of `seed_current_density` | 0 |
| `thermal_quench_error` | the time is divided and multiplied by 1 plus this for the error of the runaway current | 0.5 |
| `seed_survival`, `confinement_time` | share of these electrons that stays in the stochastic field, then the confinement time in s, 0 without losses | 1, 0 |
| `partial_screening` | bound electrons and nuclei act on runaway electrons | true |
| `dreicer`, `kinetic_dreicer` | Dreicer mechanism, with the rate of the kinetic equation for this mixture or, if false, that of a fully ionized plasma, an upper limit | true, true |
| `heat_diffusivity`, `stochastic_field` | heat loss: diffusivity across the field in m^2/s and $\delta B/B$ of a stochastic field, 1e-3 to 1e-2 in a thermal quench | 1, 0 |
| `duration`, `cells`, `tolerance` | time in s, radial cells, relative error of the time steps | 0.15, 50, 1e-3 |
| `*_error` | relative standard deviations of `current`, `density`, `impurity`, `temperature`, `seed` | 0.02, 0.2, 0.2, 0.3, 1 |
| `series_file` | currents, voltages and temperature against time | |

Every result has three errors: numerical, from the input and from the physical laws. The last table gives the relative change of the results per
relative change of each input.

- The runaway current is an upper limit for a given start value and confinement time, because waves are missing.
- `thermal_quench_time` decides the runaway current and is rarely measured. The kinetic equation takes about a minute.
- In four discharges of ASDEX Upgrade the computed quench time is 0.6 to 1.6 of the measured one, for wall time constants of 10 to 3 ms. The program prints this range.
- Stellarators need a net plasma current, for example the bootstrap current of quasi-axisymmetric ones. Otherwise nothing quenches and the program
  stops. The [example](https://github.com/itpplasma/milca/blob/main/examples/disruption/stellarator.nml) reads the result of
  `nested_equilibrium --config examples/stability/precise_qa.nml`.
