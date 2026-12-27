title: Fuel pellets
---

`pellet_fuelling` gives the depth that a frozen hydrogen pellet reaches in a tokamak or stellarator, the density that it leaves
and the errors of both ([equations and measurements](https://github.com/itpplasma/milca/blob/main/docs/pellet-fuelling.md)).

```sh
nested_equilibrium --config tokamak_equilibrium.nml
pellet_fuelling tokamak.nml
```

The [input](https://github.com/itpplasma/milca/blob/main/examples/pellet/tokamak.nml) is a namelist `&pellets`:

| Entry | Meaning | Default |
|---|---|---|
| `equilibrium` | VMEC `wout` or G-EQDSK file | |
| `scale`, `field` | factors on lengths and field of the file | 1, 1 |
| `launch`, `target` | R [m], Z [m] and toroidal angle [degree] of two points of the path, the first outside the plasma | |
| `fuel` | `H`, `D`, `T` or `DT` | `D` |
| `radius`, `speed` | radius of the sphere of equal volume [m], speed [m/s] | |
| `rho`, `density`, `temperature` | root of the normalised toroidal flux from 0 to 1, electron density [m^-3] and temperature [eV] there | |
| `errors` | relative errors of density, temperature, radius and speed | 0 |
| `field_exponent` | x of the factor (2 T/B)^x on the ablation | 0 |
| `points`, `shells` | cells on the path (even), shells of the source | 200, 20 |

The output has the depth with its numerical error, the error of the inputs and the factor 1.3 within which two of three measured
depths lie, the derivatives in the inputs, and the source on each shell. The drift of the ablated plasma is uncertain, so that
source and fuelling efficiency appear for 0, 1/2, 1 and 2 times its estimate. In stellarators use the columns 0 and 1/2: the estimate comes
from tokamaks and is 2 to 3 times too large in Wendelstein 7-X.

The plasma keeps its profiles while the pellet flies. A pellet beyond the axis ends too early for that reason, and fast ions,
which the model leaves out, make the real depth smaller.
