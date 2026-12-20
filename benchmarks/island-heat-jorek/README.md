# Heat transport across a magnetic island: MILCA against JOREK

Steady anisotropic heat transport in a fixed field with a 2/1 island,

```
div(chi_perp grad T + (chi_par - chi_perp) b b.grad T) + S = 0,   T = 0 at r = a,     (1)
S = exp(-(r/0.3 a)^2),
```

in the torus `R = R0 + r cos(theta)`, `Z = r sin(theta)`, `r <= a`, with

```
B = grad(phi) x grad(psi_h) + F grad(phi),                                             (2)
psi_h = F/(2 R0 q2) log(1 + q2 r^2/q0) + eps r^2 cos(2 theta + phi),
```

`R0 = 3`, `a = 1`, `F = 3`, `q0 = 1.5`, `q2 = 1`, `eps = 1e-3`. B is divergence
free, `q ~ q0 + q2 r^2`, and the 2/1 island has its O points at `theta = 0, pi`
and its X points at `theta = +-pi/2` on `phi = 0`, with a width of about
`0.15 a`. The solution depends on `chi_par/chi_perp` only, so profiles are
compared as `T/T(axis)`.

| Code | Model of (1) |
|---|---|
| MILCA ([island_heat.f90](../../app/island_heat.f90)) | the NN2 transport solve `nt_solve` in the fixed field (2) on a polar mesh |
| JOREK model 183 ([iterorganization/JOREK](https://github.com/iterorganization/JOREK)) | the reduced-MHD temperature equation with (2) as the external vacuum field (`use_ext_field`), `eta = 0`, `D = 0`, a heat source `1e-12` so that the pressure force is negligible, implicit Euler to the steady state |

## Files

- `gvec2jorek_island.py N_RAD N_THETA OUT` writes the JOREK grid and field file
  (circular polar grid, P = J = 0, B = B_vac = (2), three toroidal harmonics,
  which represent (2) exactly on the axisymmetric grid).
- `build.sh`, `build.sbatch`: build `jorek_model180`, `jorek_model183` and
  `jorek2_postproc` on sCluster.
- `input_init`, `input`: namelists of the grid import (model 180) and of the
  transport run (model 183).
- `run.sh RATIO [N_TOR]`, `run.sbatch`: one ratio, with `pol_line` profiles of
  T through the O and X points at `phi = 0`.
- MILCA: `island_heat RATIO NR ORDER MODES NPHI` prints the same profiles.

## Results

MILCA: P3, 32 rings, toroidal modes 0..8. JOREK: 41 x 64 elements,
`n_tor = 9`, 20 implicit Euler steps of `1e6` (`input_fast`). Largest
difference of `T/T(axis)` along `phi = 0`, `r/a = 0 .. 0.99`:

| chi_par/chi_perp | through the O point (`theta = 0`) | through the X point (`theta = pi/2`) |
|---|---|---|
| 1e3 | 7.3e-7 | 5.2e-7 |
| 1e5 | 8.8e-7 | 1.6e-6 |
| 1e7 | 4.1e-4 | 4.5e-4 |

At `1e7` the profile flattens across the O point (`r/a = 0.6 .. 0.75`); the
difference there is below MILCA's own mesh change from 24 to 32 rings
(9e-4).
