# Diagnostics of TIAGO on MILCA equilibria

## Island reconstruction

Reconstruction of the perturbation amplitude of a synthetic helical-coil
annulus from point polarisation angles. MILCA supplies its fixed-wall
nonnested stationary field and implicit derivatives
([nonnested model](../../docs/equilibrium-nonnested-nn2.md)). TIAGO supplies
its motional Stark effect (MSE) polarisation operator and maximum a posteriori
(MAP) optimiser. The adapter copies neither implementation.

### Cases

Geometry, coils and observations are synthetic. Sixteen channels are fitted,
and eight at a different toroidal plane are held out. The only inferred
parameter is the coil perturbation amplitude. Pressure source, current drive
and parallel diffusion are fixed. The angle uncertainty is 1e-4 rad.

| test | model |
|---|---|
| `tiago_island_vacuum` | zero pressure source |
| `tiago_island_pressure` | regularised finite-pressure stationary model |
| `tiago_island_direct` (slow) | observations from the segment Biot–Savart field of the coil with all toroidal harmonics, fitted with the P3, nr = 8, three-mode provider |

### Acceptance checks

- Zero and nonzero perturbations.
- Independently initialised finite differences of the composed field and
  polarisation map, and tangent/adjoint pairing.
- Parameter recovery and held-out prediction. The direct case uses tolerances
  of 1e-2 on the amplitude and 1 sigma on held-out angles, because its
  observations come from a different model than the fit. At the default P2,
  nr = 4, one-mode resolution the coarse field alone has a pitch error far
  above 1 sigma at the held-out points (`island_direct_coil_split`).

The data are noiseless and, except for the direct case, from the same model
family. The checks therefore do not establish posterior coverage or
cross-model topology discrimination. The case is not a machine reconstruction
or a moving-boundary island equilibrium, and the finite-pressure stationary
closure is not automatically ideal MHD or multi-region relaxed MHD. Physical
force-balance defects and numerical refinement are separate acceptance
conditions.

## Magnetic sensors

`milca_tiago_magnetics` gives the signals of flux loops, probes and Rogowski coils outside a nested equilibrium.
MILCA supplies [field and shape of the plasma edge](../../docs/spline-fourier-map.md#field-on-the-plasma-edge), TIAGO
the sheet current and the sensor weights. Coil contributions are TIAGO's and not included.

`tiago_magnetics` uses a torus with two field periods, a central pressure of 0.04 T²/μ0 and iota from 0.54 to 0.64:

- The Rogowski coil gives the plasma current of the state to 1.1e-4. The rest is current through the edge of the
  discrete state and falls with the resolution:

  | harmonics (m, n) | 3, 1 | 5, 2 | 8, 4 | 10, 6 |
  |---|---|---|---|---|
  | relative difference | 6.5e-4 | 1.1e-4 | 3.9e-5 | 1.4e-5 |

- Derivatives in edge shape, iota, pressure and flux agree with re-solved equilibria to 5e-9, forward and reverse
  derivatives with each other to 3e-14.

### States with islands

`tiago_island_magnetics` takes the field and the vector potential of an [island state](#island-reconstruction) on a torus around the
islands (`island_provider_sample`). Such a torus is no flux surface, so its normal field counts too. With the outer normal n
the plasma potential outside is

$$\mathbf A(\mathbf x)=\frac1{4\pi}\oint\frac{\mathbf n\times\mathbf B}{r}\,dS+\nabla\times\frac1{4\pi}\oint\frac{\mathbf n\times\mathbf A}{r}\,dS+\nabla\chi .$$

Without the second term the probe signals are wrong by 3 to 8 %.

- Without plasma the signals of probes, loop and Rogowski coil are those of the helical coil inside the torus. Largest
  difference from Biot-Savart: 0.4 % with 4 rings of degree 2, 0.03 % with degree 3.
- The flux through a loop is that of the field on its disk to 1e-7.
- Derivatives in heat source, resonant field and parallel conduction agree with re-solved states to 1e-6 and in forward and
  reverse direction with each other to 1e-8.

## Reconstruction from magnetic signals

`tiago_reconstruction` recovers coil currents, plasma current, axis pressure, edge flux and a displacement of a free-boundary plasma
with two field periods from 24 probes, 6 toroidal flux loops and a Rogowski coil. TIAGO fits and gives the covariance,
MILCA solves the equilibrium and gives the exact Jacobian (`milca_tiago_nested_posterior`). The signals carry 0.3 %
noise and come from an equilibrium with more harmonics and elements, whose signals differ from the fit resolution by less
than 0.3 standard deviations. Values are relative to the start of the fit, the prior has a standard deviation of 0.3 and of 1 cm for a shift:

| parameter | truth | found | standard deviation |
|---|---|---|---|
| loop current | 1.050 | 1.0513 | 0.0015 |
| window coil current | 0.930 | 0.9273 | 0.0045 |
| plasma current, term s | 1.040 | 1.05 | 0.12 |
| plasma current, term s² | 0.950 | 0.97 | 0.24 |
| axis pressure | 1.100 | 1.10 | 0.10 |
| edge flux | 0.980 | 0.97 | 0.08 |
| shift along x | 8 mm | 5.2 mm | 2.0 mm |
| shift along y | -5 mm | -0.9 mm | 3.2 mm |

- The fit takes 8 steps, chi² is 26.7 for 31 signals.
- The shift moves all coils and the plasma against the sensors. The plasma follows by the
  [response of an ideal plasma](../../docs/stability-flux-coordinates.md#free-plasma-edge), linear in the shift. The signals of the truth
  are exact, from displaced sensors. `patterns` takes any displacement of the coil vertices.
- Signals outside the plasma fix its total current to a standard deviation of 0.12 % (error 0.024 %) and hardly its
  profile, the two terms above.

**Against VMEC++.** `vmecpp_signals.py` solves the truth without shift with VMEC++ (free boundary, coil field on a grid, 6 poloidal and
2 toroidal harmonics) and takes the signals from the edge field by virtual casing. The derivatives are differences of re-solved states.

| surfaces of VMEC++ | 35 | 51 | 71 | 99 | 151 |
|---|---|---|---|---|---|
| signals: difference from MILCA over the noise, root mean square | 0.24 | 0.12 | 0.072 | 0.050 | 0.041 |
| largest | 0.57 | 0.32 | 0.21 | 0.15 | 0.12 |

- With 151 surfaces the derivatives in the currents and the pressure agree to 0.1 to 0.4 %, in the edge flux to 0.65 %.
  The derivative in the edge flux differs by 4.8 % with 35 surfaces.
- MILCA changes by 0.12 of the noise (root mean square) and 0.2 to 0.6 % in the derivatives from the resolution of the fit to that of the
  truth. The rest at 151 surfaces lies within that.

## Commands

Configure with `-DMILCA_TIAGO_SOURCE_DIR=/path/to/tiago`, a TIAGO tree that
provides `cmake/TiagoInferenceCore.cmake`. The adapter links the `fortnum`
target selected by MILCA.

```sh
cmake --build build --target test_tiago_island test_tiago_magnetics test_tiago_island_magnetics \
  test_tiago_reconstruction
ctest --test-dir build -R '^tiago_(island_(vacuum|pressure|magnetics)|magnetics|reconstruction)$' --output-on-failure
```

Comparison with VMEC++, one `solve` per state and parameter step (steps in `STEPS`):

```sh
build/test_tiago_reconstruction milca.txt
python vmecpp_signals.py solve 151
python vmecpp_signals.py solve 151 1 0.01
python vmecpp_signals.py solve 151 1 -0.01
python vmecpp_signals.py compare 151 milca.txt
```
