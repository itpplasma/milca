title: Profiles in time
---

`profile_evolution` follows the profiles of electron and ion temperature, and optionally density, in time while heating, fuelling and
edge change. The transport laws are those of [`profile_transport`](profile-transport.html), and so is its steady state
([equations and tests](https://github.com/itpplasma/milca/blob/main/docs/profile-evolution.md)).

```sh
profile_evolution iter-heating.nml
```

The input ([example](https://github.com/itpplasma/milca/blob/main/examples/profile-transport/iter-heating.nml)) holds the namelist `&profiles` of
`profile_transport` and a namelist `&evolution`:

| Entry | Meaning | Default |
|---|---|---|
| `duration` | time in s | |
| `steps`, `outputs` | time steps, a multiple of twice the number of printed times | 200, 10 |
| `start_te`, `start_ti` | central temperatures in eV of a parabola in `rho` at the start. Without them the start is the steady state of the sources at time 0 | |
| `time(1:50)` | times in s of the corners of the factors below, rising from 0 | 0 |
| `heat_e`, `heat_i`, `beam`, `particles` | factors on `power_e`, `power_i` and the heating of the table, on the beams and on the particle source at these times, linear in between and held after the last | 1 |
| `density`, `edge` | factors on the given density and on both edge temperatures | 1 |

With a third namelist `&current` the current diffuses with the profiles. Resistivity and bootstrap current follow from them, and the electrons receive the work of the electric field:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC file of the surfaces and of the current profile at the start | that of `&profiles` |
| `amperes(1:50)` | enclosed current in A at the times of `time`. The first one scales the profile of the start | that of the equilibrium |
| `hold_current` | false: the loop voltage is given instead, and only the first of `amperes` counts | true |
| `loop_voltage(1:50)` | V at the same times, positive along the current | 0 |
| `external_inductance` | H, lowers the voltage of a current that is not held as it rises ([value](current-diffusion.html)) | 0 |
| `driven_current`, `drive(1:50)` | current density of beams and waves along the current in A/m^2, coefficients in s, and factors on it in time | 0, 1 |
| `bootstrap`, `helicity` | bootstrap current, helicity of a quasi-symmetric field per field period | true, 0 |

Then each line also holds the currents, the loop voltage, the ohmic heat, q next to the axis and the internal inductance li(3).

It prints central values, stored energy and powers over time, the profiles at the end with the errors from the time steps and from the cells, and the
[account of power](https://github.com/itpplasma/milca/blob/main/docs/power-ledger.md) at the end, whose thermal balance contains the change of the stored energy. The value `energy confinement` is the stored
energy over the heating power. The times in the account subtract that change where they have to.

Fast ions heat without delay. The surfaces do not change, without `&current` neither does the safety factor. `mode_radii`, `kinetic_radii` and `tungsten` are for steady profiles only.
