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
| `field_vs_biot_savart.py` | relative error of MILCA's field against the coil field, and the coils as input of `milca_mrxmhd` |
| `distance_to_flux_surface.py` | distance of the interfaces to the exact flux surfaces of the coil field |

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

With the option `x2` the plasma boundary lies in the unbounded exterior instead of region 3, and with `swept` the
[unknowns of the interfaces](../../docs/equilibrium-mrxmhd.md#interface-solve-and-derivatives) are the areas they sweep:

```sh
python3 benchmarks/mrxmhd/field_vs_biot_savart.py --coils coils.txt currents.txt --fraction 0
milca_mrxmhd w7x_vacuum.toml 14 14 10 5 0 coils.txt currents.txt mint=11 noband swept x2
```

| Modes, elements, degree, `mint` | displacement | region 1 | region 2 | wall time, 32 cores (s) |
|---|---|---|---|---|
| 10, 8, 4, 7 | normal | 6.3e-4 / 1.5e-3 | 1.2e-3 / 3.5e-3 | 27 |
| 12, 8, 4, 8 | normal | 1.8e-4 / 7.8e-4 | 5.2e-4 / 2.7e-3 | 44 |
| 14, 8, 4, 9 | normal | 9.2e-5 / 4.6e-4 | 3.3e-4 / 1.2e-3 | 81 |
| 16, 8, 4, 11, n up to 20 | normal | 8.7e-5 / 5.6e-4 | 3.5e-4 / 1.9e-3 | 315 |
| 14, 8, 4, 11 | normal | 9.8e-5 / 4.3e-4 | 5.1e-4 / 2.0e-3 | 110 |
| 14, 10, 5, 11 | normal | 1.1e-4 / 6.7e-4 | 6.5e-4 / 2.8e-3 | 176 |
| 10, 8, 4, 7 | swept | 6.1e-4 / 1.4e-3 | 1.1e-3 / 2.4e-3 | 36 |
| 12, 8, 4, 9 | swept | 1.6e-4 / 6.9e-4 | 3.8e-4 / 1.6e-3 | 74 |
| 14, 8, 4, 11 | swept | 5.5e-5 / 2.0e-4 | 9.9e-5 / 4.1e-4 | 129 |
| 14, 10, 5, 11 | swept | 4.0e-5 / 1.8e-4 | 9.3e-5 / 3.1e-4 | 248 |
| 16, 8, 4, 13 | swept | 4.4e-5 / 2.2e-4 | 4.1e-5 / 1.4e-4 | 272 |

The values are from every 61st or 211th point of the output. Distance of the interfaces to the flux surfaces of the coil field with the same toroidal
flux (`distance_to_flux_surface.py`), rms / max in mm:

| Modes, elements, degree, `mint` | displacement | interface 1 | interface 2 |
|---|---|---|---|
| 14, 10, 5, 11 | normal | 0.60 / 2.2 | 0.92 / 3.6 |
| 14, 10, 5, 11 | swept | 0.034 / 0.13 | 0.084 / 0.28 |
| 16, 8, 4, 13 | swept | 0.69 / 1.9 | 0.064 / 0.21 |

- With displacements along the normal the error stops falling at 14 modes. Start surface and exact surface are smooth in a suitable angle, but
  the normal distance between them is not, because the normal turns quickly at the edges of the cross-section. The harmonics that are cut off
  then push the interfaces along the (5,-1) and (6,-1) displacements, which barely change the force near the 5/5 resonance.
- The rest at interface 1 with 8 elements of degree 4 is (6,-1) as well and comes from the radial resolution.
- With region 3 instead of the exterior, 14 modes and `swept` give 8.0e-5, 1.6e-4 and 9.9e-4 in the three regions.
- Keep `mint` below the number of modes, for `swept` by 3. With 12 modes and `mint=10` along the normal region 2 is at 3.9e-3.

The rms error is below the 1e-4 of [gate M3](../../docs/equilibrium-mrxmhd.md#gates) with the 5/5 island outside the plasma. The gate asks for the
largest error, which is not.
The interfaces are in
[milca-benchmark-data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/mrxmhd).

## Island at and inside a free boundary

With $-0.10$ times the non-planar current in the planar coils the 5/5 island lies between R = 6.142 and 6.188 m on the outboard
midplane. Two cases, whose interfaces start at flux surfaces of the coil field (`start_surfaces.py` of the
[benchmark data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/mrxmhd/island)):

- **inside:** interfaces at R = 6.07 and 6.198 m, the second is the plasma boundary in the unbounded exterior (`x2`),
- **at the edge:** plasma boundary at 6.10 m, the island in region 3 up to a computational boundary at 6.198 m.

```sh
milca_mrxmhd inside-m18.toml 22 18 8 5 0 coils.txt currents.txt mint=18 noband swept x2 island=100
milca_mrxmhd at.toml 20 15 8 5 0 coils.txt currents.txt mint=17 noband swept island=100
python3 benchmarks/mrxmhd/island_of_coil_field.py --fraction -0.1 --steps 80 --start 6.12 6.167 6.20
```

`island=T` measures the island from lines of T turns. `island_of_coil_field.py` follows the lines of the coils themselves with RK4:
width 45.525 mm, the same with 80 and 120 steps per field period. The phase is 5 times the poloidal angle of the O line about the axis
in the second and third field period, on the midplane it is fixed by the symmetry. Field error rms / max:

| Case | Modes m, n, elements, degree, `mint` | width | phase (rad) | field around the island | next region inside | wall time, 32 to 48 cores (s) |
|---|---|---|---|---|---|---|
| inside | 14, 12, 8, 5, 11 | -1.6 % | 0.012 | | | 90 |
| inside | 16, 14, 8, 5, 13 | -0.5 % | 0.005 | 1.6e-3 / 7.0e-3 | 8.7e-5 / 3.8e-4 | 180 |
| inside | 18, 15, 8, 5, 15 | -1.1 % | 0.0014 | 5.3e-4 / 1.8e-3 | 5.1e-5 / 2.0e-4 | 290 |
| inside | 20, 15, 8, 5, 17 | -0.3 % | 0.0002 | 3.8e-4 / 1.2e-3 | 5.2e-5 / 3.1e-4 | 390 |
| inside | 20, 15, 12, 5, 17 | 0.2 % | 0.0005 | 4.8e-4 / 1.6e-3 | 4.2e-5 / 2.9e-4 | 320 |
| inside | 22, 15, 12, 5, 19 | -1.1 % | 0.0006 | 3.8e-4 / 2.0e-3 | 4.3e-5 / 2.5e-4 | 450 |
| inside | 24, 15, 8, 5, 21 | -0.8 % | 0.0004 | 2.2e-4 / 1.2e-3 | 5.1e-5 / 2.7e-4 | 640 |
| inside, m <= 18 | 18, 18, 8, 5, 15 | -0.8 % | 0.0017 | 4.8e-4 / 1.9e-3 | 1.5e-5 / 2.0e-4 | 610 |
| inside, m <= 18 | 22, 16, 8, 5, 15 | -1.2 % | 0.0004 | 1.3e-4 / 9.0e-4 | 3.7e-5 / 2.2e-4 | 550 |
| inside, m <= 18 | 22, 16, 8, 5, 18 | -1.1 % | 0.0005 | 1.3e-4 / 8.2e-4 | 3.6e-5 / 2.0e-4 | 640 |
| inside, m <= 18 | 22, 18, 8, 5, 18 | -0.8 % | 0.0005 | 7.8e-5 / 4.1e-4 | 3.0e-5 / 1.5e-4 | 760 |
| at the edge | 18, 15, 8, 5, 15 | -0.4 % | 0.0003 | 4.6e-4 / 1.5e-3 | 1.4e-4 / 7.6e-4 | 370 |
| at the edge | 20, 15, 8, 5, 17 | 0.2 % | 0.0005 | 3.9e-4 / 1.5e-3 | 1.4e-4 / 7.1e-4 | 460 |

- `m <= 18`: start surfaces without the harmonics above m = 18 (`inside-m18.toml`), which moves interface 1 by 0.05 mm and the
  plasma boundary by 0.2 mm at most. All other runs start with harmonics up to 22. These four ran on 14 cores of an M3 Ultra, the first on 32 cores.
- **Cause of the field error beside the island:** the field had no more poloidal modes than the surfaces. The condition of a tangential field then has harmonics
  that the field cannot meet. On the start surfaces, without moving them:

  | harmonics of the surfaces | modes m, n, elements | field around the island, rms / max | region inside, rms / max |
  |---|---|---|---|
  | m <= 18 | 18, 18, 8 | 4.8e-4 / 1.9e-3 | 1.7e-5 / 1.5e-4 |
  | m <= 18 | 18, 22, 8 | 4.7e-4 / 1.9e-3 | 1.7e-5 / 1.5e-4 |
  | m <= 22 | 22, 18, 8 | 3.3e-4 / 1.5e-3 | 1.7e-5 / 1.5e-4 |
  | m <= 18 | 22, 18, 8 | 7.1e-5 / 4.7e-4 | 1.7e-5 / 1.5e-4 |
  | m <= 18 | 22, 18, 12 | 7.3e-5 / 5.1e-4 | 6.9e-6 / 1.3e-4 |
  | m <= 22 | 26, 18, 8 | 5.1e-5 / 3.4e-4 | 1.7e-5 / 1.5e-4 |
  | m <= 22 | 26, 22, 8 | 2.3e-5 / 1.4e-4 | 1.6e-5 / 1.5e-4 |
  | m <= 22 | 30, 22, 8 | 1.3e-5 / 1.2e-4 | 1.6e-5 / 1.5e-4 |
  | m <= 22 | 30, 22, 12 | 1.4e-5 / 1.4e-4 | 2.9e-6 / 3.6e-5 |

  Keep the harmonics of the surfaces, also those of the start, at least 4 below the poloidal modes of the field.
- With 22 and 18 modes the rms error is below the 1e-4 of [gate M3](../../docs/equilibrium-mrxmhd.md#gates), width and phase meet the gate, and Greene's residue of the
  O line is 0.0464 against 0.0472 in the coil field. The largest error, which the gate asks for, is 4e-4.
- **What limits the largest error:** the harmonics that the start surfaces leave out. The coil field has a normal component of up to 4.8e-4 |B| on the
  plasma boundary with m <= 18 and 1.6e-4 with m <= 22, the field of MILCA has none. With enough modes the largest error beside the island is of this size,
  1.4e-4 with 30 and 22 modes, and sits on the plasma boundary. Inside interface 1 it is 3.6e-5, the normal component there, once 12 elements resolve the axis.
  The gate therefore needs surfaces with harmonics above m = 22, more than 26 poloidal modes and 12 elements. The solve with them has not been run.
- The field on the start surfaces with 22 and 18 modes gives the width within 0.3 %. The rest comes from the solve, which moves the interfaces. The force on the start
  surfaces is 1.3e-4 with 16 and 3.7e-5 with 18 toroidal modes.
- Before, with as many harmonics as modes, the residue scattered from 0.029 to 0.061 and the width by 1 %.
- With the plasma boundary at 6.132 m, 10 mm from the separatrix, the width is -1.7 % with 20 and -1.6 % with 22 modes.
- The start surfaces are those of the coil field, so the runs show that the solve keeps them and what its resolution costs, not that it
  finds them. From the surfaces of a VMEC++ equilibrium the width was 21 % too small with 14 modes, and a start 12 cm off folded.
- Start surfaces in an angle of their own converge to a state with O and X lines exchanged, because harmonics beyond `mint` keep
  their start. The angle of `w7x_island.toml` is the right one.

## Tests

```sh
ctest --test-dir build -R '^mrx_'
```

They cover exact Beltrami fields, two regions, the width of an island against the helical flux of a cylinder, and the vacuum field of the
[precise QA coils](../nn1_qa/README.md).

## Open

- Largest field error below 1e-4 beside the 5/5 island, and LHD without island divertor coils ([gate M3](../../docs/equilibrium-mrxmhd.md#gates)).
- The LHD input is not published, because its field parameters derive from
  experiment data.
- SPECTRE has not been run on its test input
  [`tests/wrapper/qa_3vol_light.toml`](https://gitlab.com/spectre-eq/spectre/-/blob/f4745f7/tests/wrapper/qa_3vol_light.toml),
  which its own tests never solve. MILCA converges on it from
  [flux surfaces of the field without current](../../docs/equilibrium-mrxmhd.md#interface-solve-and-derivatives):
  `milca_mrxmhd qa_3vol_light.toml 8 6 8 4`. With the harmonics of the file or n up to 4 it stops unconverged.
