title: Current diffusion
---

`current_diffusion` follows the current of a tokamak or stellarator while it diffuses, for example after a change of the
heating, and gives the rotational transform at a later time. The flux surfaces keep their shape
([equation](https://github.com/itpplasma/milca/blob/main/docs/current-diffusion.md)).

```sh
current_diffusion current_diffusion.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/stability/current_diffusion.nml) is a namelist `&diffusion`. Profiles are
coefficients of powers of s, the normalized toroidal flux, or values at `knots`.

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC file | |
| `knots` | 3 to 50 values of s from 0 to 1. Every profile then has its values there | |
| `resistivity` | along the field in Ohm m, positive up to the edge. Without it that of the temperatures, density and trapped electrons | |
| `driven_current` | current density along the field without a loop voltage, average of J.B over the field on the axis, in A/m^2 | 0 |
| `duration`, `outputs` | time in s, number of printed times | , 10 |
| `hold_current` | keep the enclosed current. Otherwise the edge has `loop_voltage` | true |
| `final_current` | A, reached linearly in time if the current is held | that of the start |
| `start_without_current` | start with the transform of the coils alone | false |
| `external_inductance` | H, of the field outside the plasma. A change of the current then lowers the loop voltage of the edge. About 1.257e-6 R (ln(8 R/a) - 2) for the radii R and a in m | 0 |
| `loop_voltage` | V along the toroidal angle. The printed current counts against this angle in VMEC files, so a negative voltage raises a positive current | 0 |
| `density`, `electron_temperature`, `ion_temperature` | n_e in m^-3, T_e and T_i in eV. Switch on the bootstrap current | 0 |
| `bootstrap` | false: use them for the resistivity only | true |
| `effective_charge`, `helicity` | charge of the ions, helicity of a quasi-symmetric field per field period | 1, 0 |
| `profiles_file` | rotational transform at the end | `current_diffusion_profiles.nml` |

It prints the enclosed current and the rotational transform at five radii. `profiles_file` contains the entries of the final transform for
`&nested_input` of [`nested_equilibrium`](../nested-equilibrium.html). If the transform changes much, split the time into parts and compute an
equilibrium after each.
