# Multi-region relaxed MHD against SPECTRE and Biot-Savart

`milca_mrxmhd` and [SPECTRE](https://gitlab.com/spectre-eq/spectre) (MIT,
revision f4745f7) read the same TOML input and solve for the interfaces of
regions with $\nabla\times B=\mu B$
([model and gates](../../docs/equilibrium-mrxmhd.md)).

| File | Content |
|---|---|
| `w7x_island.toml` | W7-X, fixed boundary, three regions without current or pressure, $\iota=1$ island chain in the middle region |
| `w7x_vacuum.toml` | W7-X, free boundary in vacuum, two plasma regions and the region up to a computational boundary |
| `helical_axis.toml` | torus with a helical axis, fixed boundary, three regions without current, no low-order rational surface ([resolution study](../../docs/equilibrium-mrxmhd.md#gates)): `milca_mrxmhd helical_axis.toml 8 6 10 5 0 mint=8` |
| `compare_spectre.py` | distance in mm between the interfaces of MILCA and SPECTRE |
| `tearing_cylinder.py` | marginal q_0 of relaxed regions against the zero of the tearing index |
| `field_vs_biot_savart.py` | relative error of MILCA's field against the coil field |

Both inputs derive from the W7-X coils of
[simsopt](https://github.com/hiddenSymmetries/simsopt) (MIT), scaled to a mean
$B_\varphi=2.5$ T at $R=5.9$ m, $Z=0$ for the non-planar coils alone. The planar
coils carry $-0.10$ (island) and $0$ (vacuum) times the non-planar current.
[VMEC++](https://github.com/proximafusion/vmecpp) (MIT) gave the nested start
state from its example `w7x_free_bdy_vac.json` with 1.8 Wb, and SPECTRE's own
converters wrote the TOML files.

## Fixed boundary against SPECTRE

```sh
milca_mrxmhd w7x_island.toml 8 8 8 3 1
python3 SPECTRE_CHECKOUT/scripts/run/calc_spectre_eq.py w7x_island.toml
python3 benchmarks/mrxmhd/compare_spectre.py w7x_island.toml.mrx w7x_island_opt.toml
```

The arguments of `milca_mrxmhd` are poloidal and toroidal modes, radial
elements, spline degree and field periods of the Poincaré section. MILCA takes
22 s on 8 threads, SPECTRE 4.5 h on 16. Distance to SPECTRE at 12 modes:

| MILCA modes, elements | interface 1, max / mean (mm) | interface 2, max / mean (mm) |
|---|---|---|
| 8, 8 | 11.9 / 2.8 | 1.4 / 0.5 |
| 12, 8 | 5.4 / 1.5 | 2.5 / 0.7 |
| 12, 16 | 6.3 / 1.6 | 3.3 / 0.9 |

Interface 1 lies next to the island chain in low shear, and neither code has converged there
([#571](https://github.com/itpplasma/milca/issues/571)). SPECTRE stops at 300 iterations. A second
run of 300 iterations from its result moves the maxima by 0.2 to 0.5 mm and leaves a force error of 1e-5.

On `helical_axis.toml` with 8 modes the largest distance is 8e-5 mm. SPECTRE takes
2 h 20 min for it, started from MILCA's interfaces. Started from the input, its force
error is still 9e-9 after 7500 steps in 4 h, 0.18 mm away.

## Vacuum field against Biot-Savart

```sh
milca_mrxmhd w7x_vacuum.toml 12 12 8 4 1 mint=8
python3 benchmarks/mrxmhd/field_vs_biot_savart.py w7x_vacuum.toml.field --fraction 0
```

`mint` is the highest poloidal mode in which the interfaces move. The script
needs simsopt. Relative field error, rms / max:

| Modes, elements, degree, `mint` | region 1 | region 2 | region 3 |
|---|---|---|---|
| 12, 12, 3, 12 | 1.2e-3 / 1.2e-2 | 8.7e-3 / 4.1e-2 | 5.8e-3 / 2.1e-2 |
| 10, 8, 4, 7 | 6.7e-4 / 1.9e-3 | 1.3e-3 / 4.0e-3 | 4.5e-3 / 1.8e-2 |
| 12, 8, 4, 8 | 2.2e-4 / 1.2e-3 | 5.4e-4 / 2.7e-3 | 2.4e-3 / 1.2e-2 |

With the option `x2` the plasma boundary lies in the unbounded exterior instead of region 3 (`milca_mrxmhd w7x_vacuum.toml 12 12 8 4 1 COILS CURRENTS
mint=8 noband x2`, the coils of `field_vs_biot_savart.py` as polygons of 720 points, 50 in the full torus):

| Modes, elements, degree, `mint` | region 1 | region 2 |
|---|---|---|
| 10, 8, 4, 7 | 6.3e-4 / 1.9e-3 | 1.2e-3 / 3.8e-3 |
| 12, 8, 4, 8 | 1.9e-4 / 1.2e-3 | 5.2e-4 / 3.0e-3 |
| 14, 8, 4, 9 | 1.0e-4 / 8.1e-4 | 3.4e-4 / 2.5e-3 |

Both ways agree, so the error is that of the harmonics in the plasma regions and not of the outer field.
Keep `mint` below the number of modes. With 8 modes and `mint=8` Newton did not converge within 9 minutes on 32 cores, while 10 modes with
`mint=7` took 3 steps and 3.6 minutes and 14 with `mint=9` 3 steps and 14 minutes.

The [gate](../../docs/equilibrium-mrxmhd.md#gates) of 1e-4 is not met.

## Tests

```sh
ctest --test-dir build -R '^mrx_'
```

They cover exact Beltrami fields, two regions, and the vacuum field of the
[precise QA coils](../nn1_qa/README.md).

## Open

- The LHD input is not published, because its field parameters derive from
  experiment data.
- SPECTRE has not been run on its test input
  [`tests/wrapper/qa_3vol_light.toml`](https://gitlab.com/spectre-eq/spectre/-/blob/f4745f7/tests/wrapper/qa_3vol_light.toml),
  which its own tests never solve. MILCA converges on it from
  [flux surfaces of the field without current](../../docs/equilibrium-mrxmhd.md#interface-solve-and-derivatives):
  `milca_mrxmhd qa_3vol_light.toml 8 6 8 4`. With the harmonics of the file or n up to 4 it stops unconverged.
