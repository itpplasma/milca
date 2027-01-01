title: Engineering of the device
---

`device_engineering` tells whether a tokamak or stellarator can be built around its plasma: radial build, forces and stresses of the coils
([equations, errors and comparisons](https://github.com/itpplasma/milca/blob/main/docs/coil-stress.md)), field at the conductor and margins of the superconductor
([equations, errors and comparisons](https://github.com/itpplasma/milca/blob/main/docs/magnets.md)).

```sh
build/device_engineering examples/engineering/structure.nml
build/device_engineering examples/engineering/magnets.nml
```

The input holds any number of namelists `&radial_build`, `&coil_stress` and `&magnet`. Each has an optional `title`. Lengths in m, fields in T, currents in A, temperatures in K, stresses in Pa, masses in kg.

## Radial build of a tokamak

| Entry of `&radial_build` | Meaning | Default |
|---|---|---|
| `major_radius`, `minor_radius`, `field` | of the plasma, field on the axis | |
| `scrape_off`, `first_wall`, `blanket`, `shield`, `vessel`, `gaps` | thicknesses at the inner side of the torus | 0.15, else 0 |
| `coil_case`, `depth`, `nose` | toroidal field coil: front of the case, winding pack, nose of the case | 0 |
| `solenoid_gap`, `solenoid`, `solenoid_field`, `solenoid_steel` | gap, thickness, field in the bore, share of steel in its section | 0, 0, 0, 0.5 |

The output has the radius of every layer, the field at the winding pack, flux swing and hoop stress of the solenoid. `DOES NOT FIT` means that the layers pass the axis of the torus.

## Forces and stresses

| Entry of `&coil_stress` | Meaning | Default |
|---|---|---|
| `field`, `major_radius`, `coils`, `outer_radius` | tokamak: field on the axis and its radius, number of coils, centre of the outer leg | |
| `radii` | inner face of the nose, of the winding pack, outer face of the pack, of the case | |
| `side_case` | share of the circumference filled by the cases beside the pack | 0 |
| `steel_modulus`, `pack_modulus`, `poisson` | stiffness of the steel, of the pack across and along the conductor, Poisson's ratio | 2.05e11, 4e10 and 1e11, 0.3 |
| `inner_share` | share of the vertical force on the inner leg | 0.5 |
| `allowed_stress` | Tresca stress | 6.67e8 |
| `coils_file`, `scale`, `circuit_current`, `depth`, `width` | coils of any shape as in `&magnet`, gives the stored energy | |
| `structure_mass`, `structure_density` | mass of coils and support, density | 0, 7900 |

- The stress of the nose does not contain the bending at the edges of the case. With it the largest local value in ITER is 1.4 times the printed one.
- For stellarator coils only the energy and the mass of a structure in pure tension are given, no local stress. Real coils are 10 to 50 times heavier.
- Out-of-plane forces, insulation and fatigue are not included.

## Field and superconductor

[The example](https://github.com/itpplasma/milca/blob/main/examples/engineering/magnets.nml) has a large and a compact tokamak
and the conductor of a stellarator.

| Entry of `&magnet` | Meaning | Default |
|---|---|---|
| `field`, `major_radius` | field on the axis, mean along the circle of this radius | |
| `coils`, `inner_radius`, `outer_radius` | tokamak: number of coils, radii of the centres of the inner and outer legs, or | |
| `coils_file`, `scale` | MAKEGRID file of any coils, factor of its lengths | , 1 |
| `circuit_current` | current per turn of each circuit in the file. All are rescaled if `field` is given | those of the file |
| `depth`, `width` | winding pack along the radius and along the torus | |
| `conductor` | `NbTi`, `Nb3Sn` or `REBCO` | none |
| `temperature`, `strain` | of the conductor | 4.5, 0 |
| `share` | part of the winding pack filled by superconductor without copper, for `REBCO` by whole tapes | |
| `measured_density` | critical current density in A/m^2 of the own strand or tape at 4.2 K: `NbTi` 5 T, `Nb3Sn` 12 T and strain -0.25 %, `REBCO` 19 T across the tape. Needed for `REBCO` | typical strand |
| `tape_exponent`, `tape_slope` | `REBCO`: exponent of the field, slope in the temperature | 0.65, 25 |
| `field_error`, `size_error` | relative errors of the field on the axis and of the winding pack | 0 |
| `given_field`, `given_density` | conductor alone: field at it and current density of the area that `share` refers to. Replaces the coils | |

The output has the largest field and where it is, the force per length of coils from a file, the share of the critical current, the margin in temperature and for `Nb3Sn` in strain, each with its error.

- `OUTSIDE OF THE RANGE` means that the critical surface was not measured at this field or temperature. The error is larger.
- Strands of different makers differ by 30 %, tapes by more. Use `measured_density` for a design.
- A quench and the heating by neutrons are not included.
