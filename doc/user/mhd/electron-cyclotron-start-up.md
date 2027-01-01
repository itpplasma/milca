---
title: Start with cyclotron waves
---

`ec_startup` tells whether a beam of cyclotron waves gives electrons at rest enough energy to ionise, and how much of the beam a thin cold plasma absorbs
([equations and checks](https://github.com/itpplasma/milca/blob/main/docs/cyclotron-start-up.md)).

```sh
ec_startup start_up.nml
```

The input is a namelist `&startup` ([example](https://github.com/itpplasma/milca/blob/main/examples/heating/start_up.nml)).

| Entry | Meaning | Default |
|---|---|---|
| `frequency`, `power`, `radius` | in Hz, W and m. `radius` is the 1/e radius of the field at the resonance | |
| `major` | major radius of the resonance in m | |
| `loss` | fraction of the power that a pass loses outside of the plasma | 0.02 |
| `density`, `temperature` | states in m⁻³ and eV, constant along the line of sight | none |

```text
# harmonic   largest gain [eV]   over 13.6 eV   width of the resonance [mm]
       1           5976.99          439.48              32.166
       2            497.61           36.59               2.678
       3              0.00            0.00               0.000
#  n [m^-3]     T_e [eV]  mode  optical depth   one pass    all passes
  1.000E+18        20.0    X2    1.6356E-02    1.6223E-02    2.4801E-01
```

Each mode has its own field at the resonance. The time until the breakdown is not calculated.
