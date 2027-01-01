---
title: Ion cyclotron heating
---

`ion_cyclotron` calculates the waves that an antenna near the gyrofrequencies of the ions excites in a tokamak, and the power that every species absorbs on every flux
surface ([equations, limits and comparisons](https://github.com/itpplasma/milca/blob/main/docs/ion-cyclotron-waves.md)). It solves for the full wave at any Larmor
radius, which covers a minority at its gyrofrequency, the second harmonic, the conversion into short waves and three-ion heating.

```sh
ion_cyclotron tokamak.nml
```

The [example](https://github.com/itpplasma/milca/tree/main/examples/ion-cyclotron) is 1 MW at the gyrofrequency of 5 % hydrogen in deuterium. The input is a namelist
`&waves`:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC `wout` or G-EQDSK file, G-EQDSK to 0.99 of the poloidal flux | none |
| `major`, `minor`, `elongation`, `field`, `safety` | Solov'ev equilibrium without a file: R0 and half width in m, elongation, field at R0 in T, safety factor on the axis | |
| `name`, `charge`, `mass` | species, the electrons first. `mass` is the mass number, 0 for the electrons | |
| `density`, `temperature` | (value, species) in m⁻³ and eV at equidistant rho from 0 to 1. rho is the root of the normalised toroidal flux, in the Solov'ev equilibrium of the poloidal flux | |
| `harmonics` | highest harmonic of each species | 4 |
| `collisions` | collision rate over the angular frequency of the wave, which widens the resonances | 0 |
| `frequency`, `power` | Hz, MW | -, 1 |
| `toroidal`, `share` | toroidal mode numbers and their shares of the power | 0, 1 |
| `antenna_rho`, `antenna_width`, `antenna_height`, `antenna_z` | surface of the current, half width in rho, height and centre in m | -, 0.02, 1, 0 |
| `antenna_r` | straight antenna at this R in m, when `antenna_rho` is 0. Then `antenna_width` is in m | |
| `wall`, `decay`, `vacuum` | rho of the wall, length in rho on which the density falls outside of the edge, density in m⁻³ below which there is vacuum | 1.1, 0.02, 0 |
| `modes` | waves along R and Z. With one along Z the plasma is a slab along the line Z = `line` in m | 64, 64 |
| `angle` | toroidal angle of the plane in degrees, for the line in a stellarator | 0 |
| `width` | least width of a resonance over the frequency, 0 for that of the mesh | 0 |
| `centred` | response at the mean wave number of field and current, false: at that of the field | true |
| `errors` | numerical error of the shares from a second solution with three quarters of the waves, up to a third of the time more | true |
| `shells` | shells of the profile | 20 |
| `tail` | solve for the distribution of this species, heated by the wave and slowed down by the others | false |
| `angles`, `rounds` | points of a surface for the tail, most repetitions of wave and tail | 256, 10 |
| `profiles_file` | table of the [fast ions for the transport](https://github.com/itpplasma/milca/blob/main/docs/fast-ions.md), needs `equilibrium` | none |
| `fields_file` | table of the field and the absorbed power in the plane | none |

Output of the example:

```text
# round  mode  defect  unresolved  shares of the species
  1    -12 -4.98E-11  4.13E-03  0.02280  0.33966  0.63753
# species, share of the absorbed power
e          0.02280
D          0.33966
H          0.63753
# numerical error of the shares   0.00722
```

`defect` is the error of the energy balance. `unresolved` is the share of the field in the two shortest waves of each direction. The numerical error of the shares
is three times their largest change with three quarters of the waves. It is an estimate, no bound. Take more waves until it is small enough: 32 × 32
waves take 7 to 9 s on 16 cores, 64 × 64 a minute and 2.4 GB on 32 cores. Without collisions a cold plasma needs more waves than a hot one.

Then follow the power density and the power inside of each shell, and the power ledger. The electrons can have a negative density in
a shell that is thinner than a wavelength. Their sum over the surfaces inside is the result.

## Tail of the heated ions

A strongly heated minority forms a tail that gives much of its power to the electrons and changes the absorption. `tail = F, F, T` solves for the distribution of the third species
([equations and limits](https://github.com/itpplasma/milca/blob/main/docs/ion-cyclotron-tail.md)):

```sh
nested_equilibrium --config ../heating/tokamak.nml
ion_cyclotron tail.nml
```

The program repeats wave and distribution until both fit, here six times in a minute on 8 cores. The table then has the power densities to electrons and ions with the tail and its energy
density. 1 MW to 5 % hydrogen gives 0.38 MW from the hydrogen to the electrons and 0.24 MW to the ions. Orbits have no width, so that losses are missing. The last columns compare the field that
the absorbed power needs with that of the wave. Far from 1 the shape of the tail is uncertain in this shell.
