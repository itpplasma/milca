# Fixed-boundary flux map against VMEC

MILCA's Lagrangian map (`nested_equilibrium`) is an inverse map, from flux
coordinates to physical space, as in VMEC. The flux map on the O-grid
([flux-map.md](../../docs/flux-map.md)) is the direct map, from physical
space to flux coordinates. Both are compared with stock
[VMEC2000](https://github.com/hiddenSymmetries/VMEC2000) on the same boundary,
toroidal flux, rotational transform and pressure. A converged reference for
the magnetic axis, flux surfaces and magnetic field is part of the comparison.
See the [equilibrium roadmap](../../docs/equilibrium-roadmap.md).

## Cases

| Case | Input | Independent check |
|---|---|---|
| H1 | Sheared Landreman equilibrium from `test_equilibrium_3d deck INPUT landreman-sheared` | Analytic magnetic field |
| H2 | Quasi-axisymmetric vacuum case in [label-qa](../label-qa/) | Radial force-balance bands and resolution of the wall |
| H3 | Compact Toroidal Hybrid case in [flux-map-standard](../flux-map-standard/cth/input.cth-iota) | Radial force-balance bands with finite pressure and shaped geometry |

The H1 deck uses a Fourier approximation to the analytic boundary.
`MILCA_FM3_EXACT=landreman-sheared` reports the volume magnetic-field error.

The integer Landreman case is not a benchmark. Its rotational transform is 2
on every surface without shear, so the harmonics n = 2m are resonant
everywhere, the Pfirsch-Schlueter current is singular unless the integral of
dl/B is the same on every closed field line, and the interchange of closed
flux tubes costs no energy. VMEC++, the Lagrangian map and the flux map do not
converge on it.

The sheared flux-map benchmark starts from polar labels. Later stages place their
outboard section anchors at the coarse magnetic axis height and solve for
stationarity.

## Force diagnostic

With magnetic field \(B\), pressure \(p\), vacuum permeability \(\mu_0\) and
normalized toroidal flux \(s\),

\[
\eta_{s>0.1} =
\frac{\| (\nabla\times B)\times B - \nabla(\mu_0 p)\|_{L^2(s>0.1)}}
     {\|\nabla(B^2/2)\|_{L^2(s>0.1)}} .
\]

The drivers also report the whole-volume norm and ten flux bands. The
finite-element integral samples cell interiors. The flux map additionally reports the
block-interface jump and the wall distance. Stock VMEC's whole-volume norm is
sensitive to radial differentiation near the axis. `test_flux_map_qa ... vmec`
reconstructs the field from Wout geometry and the straight-field-line angle. A
field built from the saved magnetic-field coefficients gives different force
estimates on the same physical points. The Lagrangian diagnostic matches
poloidal orientation to the frozen-in field and rejects a result in which
quadrature reveals a fold in the geometry or flux labels.

## Reproduction

From the checkout root, `build` is the absolute CMake build path, `deck` the
prescribed-transform VMEC input, `nested_deck` the same case in MILCA's
`nested_input` syntax with `discretisation = 'triangle'` and `xvmec` the stock VMEC2000 executable. Timing
comparisons use the same CPU allocation and binding for all codes.

```sh
cmake --build "$build" --target test_equilibrium_3d test_flux_map_qa nested_equilibrium milca_import
benchmarks/flux-map-vs-vmec/run_flux_map.sh "$build" "$deck" flux-map 3:4:21 8
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 MILCA_NESTED_EXPORT="$PWD/lagrangian" \
  "$build/nested_equilibrium" --config "$nested_deck"
benchmarks/flux-map-vs-vmec/run_stock.sh "$xvmec" "$deck" stock mpirun -np 8 --bind-to core
MILCA_FM3_VMEC="$PWD/stock/wout_benchmark.nc" \
  "$build/test_flux_map_qa" "$deck" stock vmec
```

The sheared flux-map case runs at seven planes per field period.

```sh
"$build/test_equilibrium_3d" deck input.landreman-sheared landreman-sheared
MILCA_FM3_EXACT=landreman-sheared \
  benchmarks/flux-map-vs-vmec/run_flux_map.sh "$build" input.landreman-sheared flux-map-sheared 2:4:7 8 2:2:7
```

Finer flux-map output refines the in-plane mesh before the toroidal grid.

```sh
MILCA_FM3_EXACT=landreman-sheared \
  benchmarks/flux-map-vs-vmec/run_flux_map.sh "$build" input.landreman-sheared flux-map-sheared-fine 2:8:13 8 2:2:7,2:4:7,2:8:7
```

The sheared forward map uses the stationary solver to reach an energy
saddle at the prescribed rotational transform. Import the same deck.

```sh
"$build/milca_import" --format vmec input.landreman-sheared landreman-sheared.nml
```

Replace the importer's `angle_mpol = 8, max_iterations = 400,` line
inside the `nested_input` group with these controls.

```fortran
discretisation = 'triangle', stationary = .true.,
degree = 4, boundary_nodes = 16, map_ntor = 8, angle_mpol = 6,
ladder_nodes = 12, ladder_degree = 3,
tolerance = 1e-5, max_iterations = 48,
```

```sh
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 MILCA_NESTED_EXPORT="$PWD/lagrangian-sheared" \
  "$build/nested_equilibrium" --config landreman-sheared.nml
```

`run_stock.sh` takes the MPI launcher and its arguments after the output
directory and runs one rank without them. It checks the normal exit message
and the Wout exit flag and rejects `Try increasing NITER`. The final `FSQR`,
`FSQZ` and `FSQL` in `run.log` must reach the final `FTOL_ARRAY` entry of the
deck. The geometry comparison rejects forward output flagged as unconverged.
Timings cover setup through converged output, with postprocessing separate.

Geometry and field comparisons use a converged symmetric Wout exported with
`export_wout.py` (NumPy and netCDF4). Two Wout refinements must agree before
the finer one serves as reference.

```sh
python benchmarks/flux-map-vs-vmec/export_wout.py stock/wout_benchmark.nc stock
python benchmarks/label-qa/compare.py flux-map stock
python benchmarks/label-qa/compare.py lagrangian stock
```

The sheared comparison uses `flux-map-sheared-fine` and `lagrangian-sheared`
with a converged reference from the same sheared deck.

## Options

- `MILCA_FM3_RADIAL` increases the number of radial integration points in the
  Wout force check, to quantify radial sampling error.
- `MILCA_FM3_GRADING=1` selects curvature-graded sections for the flux map. The meshes
  must pass the geometry check.
- Flux-map stage syntax is `degree:cells:planes`: poloidal degree, cells per block
  direction and number of toroidal planes.
- The flux map uses the input boundary's winding to convert the sign of the rotational
  transform to its counterclockwise poloidal convention.
