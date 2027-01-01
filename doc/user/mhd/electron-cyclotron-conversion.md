---
title: Conversion at the cut-off
---

`ec_conversion` gives the fraction of a beam of cyclotron waves that passes the cut-off of a dense plasma and becomes an electron Bernstein wave
([equations, checks and limits](https://github.com/itpplasma/milca/blob/main/docs/cyclotron-wave-conversion.md)). It solves the full wave equation in a layer, in less than a second.

```sh
ec_conversion conversion.nml
```

The input is a namelist `&conversion` ([example](https://github.com/itpplasma/milca/blob/main/examples/heating/conversion.nml)).

| Entry | Meaning | Default |
|---|---|---|
| `frequency` | in Hz | |
| `field`, `pitch` | field in T, its angle to \(z\) in degrees, at the nodes | , 0 |
| `scale_length` | scale length of a linear density in m, or | |
| `position`, `density` | nodes in m from the edge inwards, density in m⁻³ | |
| `temperature` | electron temperature in eV, adds the warm plasma | 0 |
| `collisions` | collision frequency in s⁻¹ | 0 |
| `mode`, `ny`, `nz` | O or X, refractive index along \(y\) and \(z\), which are across and along the field at pitch 0. `nz` above 1: optimum for the field at the cut-off, with `ny` across this field | O, 0, 2 |
| `waist` | radii of the beam in m, along the layer and in the plane of incidence, 0 for a plane wave | 0, 0 |
| `fluctuation`, `correlation` | relative density fluctuation at the cut-off, its correlation length in m | 0, 0.02 |
| `points`, `span` | map over the index with this many points and half width | 0, 0.2 |

```text
k0 times density scale length  2.4999E+01
field over resonant field        0.849772
index along y and z              0.000000    0.677785
converted, numerical error       0.999549    6.14E-10
reflected as O mode              0.000039
reflected as X mode              0.000412
formula of a long gradient       1.000000
plane wave, warm plasma          0.999546
```

The layer is flat, and the density has to rise to where no wave propagates. [`ec_heating`](electron-cyclotron-heating.html) with `bernstein = .true.` takes the conversion along a beam and follows the Bernstein wave to its absorption.
