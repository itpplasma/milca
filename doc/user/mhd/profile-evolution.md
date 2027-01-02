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

It prints central values, stored energy and powers over time, the profiles at the end with the errors from the time steps and from the cells, and the
[account of power](https://github.com/itpplasma/milca/blob/main/docs/power-ledger.md) at the end, whose thermal balance contains the change of the stored energy. The value `energy confinement` is the stored
energy over the heating power. The times in the account subtract that change where they have to.

Fast ions heat without delay. The surfaces and the safety factor do not change. `mode_radii`, `kinetic_radii` and `tungsten` are for steady profiles only.
