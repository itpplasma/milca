title: Neutron load of the first wall
---

`neutron_load` gives the power of 14 MeV neutrons per area of the first wall of a tokamak or stellarator, before they collide
([equations, limits and comparisons](https://github.com/itpplasma/milca/blob/main/docs/neutron-load.md)).

```sh
build/nested_equilibrium --config examples/pellet/tokamak_equilibrium.nml
build/neutron_load examples/neutron-load/tokamak.nml
```

The input is a namelist `&neutrons`, here for a [tokamak](https://github.com/itpplasma/milca/blob/main/examples/neutron-load/tokamak.nml) and a
[stellarator](https://github.com/itpplasma/milca/blob/main/examples/neutron-load/stellarator.nml).

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium`, `scale` | VMEC `wout` or G-EQDSK file, factor for its lengths | , 1 |
| `rho` | root of the normalized toroidal flux at the knots of the profiles, from 0 to 1 | |
| `density`, `temperature` | density of deuterium and tritium together in m^-3, ion temperature in keV | |
| `tritium_fraction` | share of tritium | 0.5 |
| `emission` | shape of the neutron source instead of density and temperature | |
| `fusion_power` | in W, rescales the source. Needed with `emission` | from the profiles |
| `wall_distance` | distance of the wall from the plasma edge in m, or | |
| `wall_r`, `wall_z` | corners of the wall of a tokamak in m, or | |
| `wall_file` | table `m n rbc zbs` of Fourier harmonics, or triangles in an OBJ file in m | |
| `damage_limit` | damage at which the blanket is replaced, displacements per atom | 20 |
| `errors` | relative errors of density, temperature and fusion power, error of the distance in m | 0 |
| `source_points`, `wall_points`, `planes` | radial, poloidal and toroidal points per period. `planes` around a tokamak | 8, 48, 24, 48, 24, 120 |
| `map_file` | load and derivatives on every cell of the wall | |

The output has the largest, mean and smallest load, the peaking factor, the damage of steel and the derivatives in the profiles and in the distance of the
wall. Numerical, input and model errors stand next to the values.

- Neutrons that the blanket scatters back are not included. They add about 20 % to the energy current behind a lead-lithium blanket.
- No measurement of the load of a reactor exists. Published calculations of three reactor designs lie between 7 % below and 18 % above the largest load given here.
- An OBJ wall has no derivative in the distance and no symmetry, so its run takes longer.
