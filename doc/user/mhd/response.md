---
title: Linear response to external coils
---

An axisymmetric equilibrium \(B_0,J_0,p_0\) is perturbed by the field of
external coils with one toroidal mode number \(n\), as
\(\delta B\,e^{in\varphi}+\mathrm{c.c.}\) Outside thin layers at the
rational surfaces \(q=m/n\) the static ideal response satisfies

$$
\delta J\times B_0+J_0\times\delta B=\nabla\delta p,\qquad
\delta B=\nabla\times(\xi\times B_0),\qquad
\mu_0\,\delta J=\nabla\times\delta B. \tag{1}
$$

The closure at the rational surfaces decides between shielding and
reconnection
([specification](https://github.com/itpplasma/milca/blob/main/docs/mhd-linear-response.md)).

## Programs

| Program | Problem | Input | Output |
|---|---|---|---|
| `gs_vacuum_3d` | coil field on the flux surfaces | `&l3`: `eqdsk`, `coils`, `currents`, mode numbers, surfaces | Fourier harmonics in two straight-field-line angles (PEST, Hamada) |
| `gs_response_3d` | plasma response (1) | `&l4`: `eqdsk`, `coils`, `currents`, `n`, `model`, `closure` | `PREFIX_res.dat`, one line per coil phasing and rational surface |

`eqdsk` is a G-EQDSK file, `coils` and `currents` are tables of filaments and
their currents, one `currents` table per phasing. The columns of
`PREFIX_res.dat` are phasing, q, normalised poloidal flux, m, surface area per
rad [m^2], then real and imaginary parts of the vacuum resonant flux [T m^2],
the vacuum resonant field [T], the stream function of the shielding sheet [A],
the field of that sheet [T] and the vacuum resonant flux from a second
evaluation. Harmonics are peak amplitudes.

| `model`, `closure` | Physics at the rational surface | Further output |
|---|---|---|
| `shield` | sheets cancel the coil flux, no other plasma current | |
| `ideal`, `sheet` | one current sheet, no resonant flux | |
| `ideal`, `frobenius` | ideal layer matched to the outer solution | `PREFIX_layer.dat` |
| `ideal`, `resistive` | rotating resistive layer, needs `profiles` | `PREFIX_layer.dat`, `PREFIX_resist.dat` |
| `ideal`, `kinetic` | kinetic layer, needs `kinetic_profiles`, `kinetic_btor`, `kinetic_r0` | `PREFIX_layer.dat`, `PREFIX_resist.dat` |
| `ideal`, `reconnected` | no layer current | `PREFIX_layer.dat`, `PREFIX_resist.dat` |

The resistive matching fails its test at finite pressure.

`export_psin` writes the displacement and the perturbed field on chosen
surfaces to `PREFIX_l7_ph<k>.dat`, k the phasing, for transport codes.

## Verification

The checks are analytic: cylinder limits, layer theory, reciprocity and the
torus at large aspect ratio.

```sh
ctest --test-dir build -R '^mhd_'
```

A public benchmark against another response code does not exist. The
definitions of the resonant quantities follow
[GPEC](https://github.com/PrincetonUniversity/GPEC). The
[strip-solver benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/response-strip)
measures the preconditioner only.
