title: Density limit
---

`density_limit` finds the largest density at which a plasma stays hot against its radiation, its exponents in every input and the time of the collapse beyond it
([equations and tests](https://github.com/itpplasma/milca/blob/main/docs/density-limit.md)).

```sh
density_limit w7x-size.nml [HIGHEST]
```

The input ([example](https://github.com/itpplasma/milca/blob/main/examples/density-limit/w7x-size.nml)) is the namelist `&profiles` of
[`profile_transport`](profile-transport.html). Its density is multiplied by a factor up to `HIGHEST`, 100 if missing. Two entries matter here:

| Entry | Meaning | Default |
|---|---|---|
| `impurity` | light atom that radiates in coronal equilibrium, `C`, `N`, `O` or `Ne` | none |
| `impurity_fraction` | its density over that of the electrons, uniform | 0 |

They work in `profile_transport` and `profile_evolution` as well. `model%zeff` does not contain this impurity.

The program prints the profiles at the limit, the limit with its errors by the cells, the inputs and the transport model, the density from which no heat reaches the edge, a jump to
a colder edge before the limit if there is one, the exponents and the [account of power](https://github.com/itpplasma/milca/blob/main/docs/power-ledger.md).

The limit is an upper one: atoms from the wall radiate more than in coronal equilibrium, and the radiation is uniform on each surface. The edge temperature is given, and its exponent tells how much that matters.
`mode_radii`, `kinetic_radii` and `tungsten` are refused.
