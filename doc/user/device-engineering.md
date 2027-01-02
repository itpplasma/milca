title: Engineering of the device
---

`device_engineering` tells whether a tokamak or stellarator can be built around its plasma: radial build, forces and stresses of the coils
([equations, errors and comparisons](https://github.com/itpplasma/milca/blob/main/docs/coil-stress.md)), field at the conductor and margins of the superconductor
([equations, errors and comparisons](https://github.com/itpplasma/milca/blob/main/docs/magnets.md)), and length of the pulse, net electric power, mass and cost
([equations, errors and comparisons](https://github.com/itpplasma/milca/blob/main/docs/power-plant.md)), and tritium breeding, heat and fast neutrons at the coils
([equations, errors and comparisons](https://github.com/itpplasma/milca/blob/main/docs/shield.md)).

```sh
build/device_engineering examples/engineering/structure.nml
build/device_engineering examples/engineering/magnets.nml
build/device_engineering examples/engineering/plant.nml
build/device_engineering examples/engineering/neutrons.nml
```

The input holds any number of namelists `&radial_build`, `&coil_stress`, `&magnet`, `&pulse`, `&core_mass`, `&neutrons` and `&plant`. Each has an optional `title`. Lengths in m, fields in T, currents in A, temperatures in K, stresses in Pa, masses in kg.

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
- A quench is not included. The heat of neutrons follows from `&neutrons`.

## Pulse of a tokamak

| Entry of `&pulse` | Meaning | Default |
|---|---|---|
| `major_radius`, `minor_radius`, `elongation`, `current` | of the plasma | , , 1, |
| `flux_swing` | of the solenoid in Wb, as `&radial_build` prints it. The flux of the vertical field is added | |
| `internal_inductance`, `ejima`, `beta_poloidal` | \(l_i\), coefficient of the resistive flux of the ramp, \(\beta_p\) | 0.85, 0.45, 0 |
| `lost_flux` | for breakdown, heating and the end of the pulse, in Wb | 30 |
| `loop_volts` | voltage of the flat top, or the plasma: | |
| `inductive_share` | part of the current that the voltage drives | 1 |
| `temperature_axis`, `temperature_edge`, `density_axis`, `density_edge` | electrons in eV and m^-3 | , 100, , 1e19 |
| `peaking` | exponents of \(1-x^2\) in temperature and density | 1, 1 |
| `zeff`, `q_edge` | effective charge, safety factor at the edge | 1.5, 3 |
| `temperature_error`, `density_error`, `peaking_error`, `zeff_error` | relative errors of the plasma, which give that of the voltage | 0.1, 0.1, 0.2, 0.2 |
| `volts_error` | relative error of `loop_volts` | 0.05 |

## Mass around the plasma

`&core_mass` takes up to 12 shells from inside: `inside`, `outside`, `above` are their thicknesses at the inner side, outer side and top, `density` in kg/m^3, `names`. `half_axes` are those of the
inner face of the first shell, `major_radius` its centre, `coil_mass` coils and supports in kg.

## Blanket and shield

| Entry of `&neutrons` | Meaning | Default |
|---|---|---|
| `blanket_name`, `blanket_thickness` | `lead_lithium`, `ceramic` or `flibe`, 0.2 to 1.2 m | |
| `shield_name`, `shield_thickness` | `steel_water`, `carbide_water` or `titanium_hydride`, with the vacuum vessel, 0.15 to 0.8 m | |
| `coverage` | share of the neutrons whose first wall has a blanket, by the load from [neutron_load](mhd/neutron-load.html) | 1 |
| `wall_load` | neutron load of the wall in front of the coil in W/m^2 | 0 |
| `wall_area` | area of this wall, for the heat of the coil | 0 |
| `full_power_years` | for the fluence | 0 |
| `highest_fluence`, `highest_heat` | limits of the coil in 1/m^2 and W/m^3 | 1e23, 2000 |
| `p_fusion` | in MW, for the burned tritium | 0 |

- More than 1 triton per neutron is needed, because tritium is lost, decays and starts further plants.
- Gaps and ducts are not included. They can raise heat and fluence by orders of magnitude.
- Use the printed `multiplication` in `&plant`.

## Power and cost

| Entry of `&plant` in MW | Meaning | Default |
|---|---|---|
| `p_fusion`, or `p_neutron` and `p_charged` | power of the reactions. With `p_fusion` alone D-T is assumed | |
| `p_beam`, `p_electron_cyclotron`, `p_ion_cyclotron`, `p_lower_hybrid`, `p_other` | heating | 0 |
| `plug_efficiency` | of these five | 0.4 |
| `multiplication` | of the neutron power by reactions in the blanket | 1.2 |
| `efficiency` | of turbines and generators | |
| `pump_share`, `pump_efficiency` | pump power in the coolant over its heat, efficiency of the pumps | 0, 0.85 |
| `p_cold`, `cold_temperature`, `carnot_share` | heat in the cold parts, their temperature in K, efficiency of the refrigerator over Carnot's | 0, 4.5, 0.25 |
| `p_base` | tritium plant, supplies of the coils, buildings | 0 |
| `burn_time`, `dwell_time` | of a pulse in s | steady |
| `maturity` | cost of the `first` plant, the `tenth` or of `mature` technology | `tenth` |
| `availability`, `interest`, `construction_years`, `life_years` | share of the year at full power, yearly interest, years | 0.75, 0.07, 7, 35 |

- The cost follows from the net power and the published costs of other designs alone. It does not tell which of two designs is cheaper.
- The low and high cost are one standard deviation away from the median.
