title: Engineering of the device
---

`device_engineering` tells whether the coils of a tokamak or stellarator can carry the field that the plasma needs
([equations, errors and comparisons](https://github.com/itpplasma/milca/blob/main/docs/magnets.md)).

```sh
build/device_engineering examples/engineering/magnets.nml
```

The input holds one or more namelists `&magnet`. [The example](https://github.com/itpplasma/milca/blob/main/examples/engineering/magnets.nml) has a large and a compact tokamak
and the conductor of a stellarator. Lengths in m, fields in T, currents in A, temperatures in K.

| Entry | Meaning | Default |
|---|---|---|
| `title` | printed in front of the results | |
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
- A quench, mechanical stress and the heating by neutrons are not included.
