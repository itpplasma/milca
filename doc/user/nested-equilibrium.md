---
title: Nested 3D equilibrium
---

The unknown is the inverse map, from flux coordinates \((s,\theta,\varphi)\)
to cylindrical \((R,Z,\varphi)\), with \(s\) the normalised toroidal flux, as
in VMEC (Hirshman and Whitson 1983) and GVEC.
It minimises the ideal-MHD energy at frozen fluxes,

$$
W[X]=\int\Big(\frac{|B|^2}{2\mu_0}-p\Big)\,dV ,
$$

for a given plasma boundary, total toroidal flux \(\Phi_\mathrm{edge}\),
pressure \(p(s)\) and either the rotational transform \(\iota(s)\) or the
enclosed toroidal current \(I(s)\). Two discretisations of the map are
available. A free boundary without stellarator symmetry and `chart = 'deck'` need `triangle`.

| Mode | `discretisation` | Section | Toroidal | Boundary | Prescribed |
|---|---|---|---|---|---|
| triangle-Fourier | `'triangle'` | curved P2/P3 triangles on a disc | Fourier | fixed or free | \(\iota\) or \(I\) |
| spline-Fourier | `'spline_fourier'` | B-splines in \(\rho=\sqrt s\) times Fourier in \(\theta\) | Fourier | fixed or free | \(\iota\) or \(I\) |

With `discretisation = 'spline_fourier'` and `direction = 'direct'` the unknown
is the direct map, from space to flux coordinates, with a prescribed
\(\iota\) only ([flux-map](https://github.com/itpplasma/milca/blob/main/docs/flux-map.md)).

## Spline-Fourier example

A three-period stellarator with boundary
\(R=5+\cos\theta+0.3\cos(\theta+3\varphi)\),
\(Z=\sin\theta-0.3\sin(\theta+3\varphi)\), \(\iota=0.8+0.1s\) and
\(\mu_0p=p_0(1-s)^2\), solved on 2 to 8 radial elements:

```fortran
{!examples/doc/spline_fourier.f90!}
```

```text
{!build/doc-media/doc_spline_fourier.txt!}
```

![Flux surfaces rho = 0.2, ..., 1 at two toroidal angles](|media|/spline_fourier_surfaces.svg)

## Input example

```sh
./build/nested_equilibrium --config examples/nested-equilibrium/circular-tokamak.nml
ncdump -v iotaf_axis,iotaf_edge,wb output/nested_equilibrium.nc
```

```text
{!examples/nested-equilibrium/circular-tokamak.nml!}
```

More decks, including `spline-fourier-w7x-standard.nml`, a free-boundary
tokamak and a prescribed current, are in
[`examples/nested-equilibrium`](https://github.com/itpplasma/milca/tree/main/examples/nested-equilibrium).
`milca_import` writes this namelist from GVEC, DESC, SPECTRE and VMEC inputs.

## Input: namelist `nested_input`

| Name | Meaning | Default |
|---|---|---|
| `nfp` | field periods | 1 |
| `mpol`, `ntor` | largest poloidal and toroidal boundary mode, at most 64 and 256 | 1, 0 |
| `map_mpol`, `map_ntor` | poloidal (`spline_fourier`) and toroidal modes of the interior map, at least `mpol` and `ntor`; -1 chooses them by `fourier_tolerance` | -1, -1 |
| `radial_elements` | `spline_fourier`: uniform elements in rho of the splines of degree `degree`; -1 chooses them by `mesh_tolerance` | -1 |
| `fourier_tolerance` | largest accepted `fourier_error` with automatic modes | 1e-4 |
| `rbc(n,m)`, `rbs(n,m)`, `zbc(n,m)`, `zbs(n,m)` | boundary R, Z = sum C cos(m theta - n nfp phi) + S sin(m theta - n nfp phi), indexed (n, m) as in VMEC | 0 |
| `phiedge` | total toroidal flux (Wb), positive | 1 |
| `iota(k)`, `pressure(k)` | coefficients of s^k, s the normalized toroidal flux; pressure in Pa | 0 |
| `iota_type`, `pressure_type`, `current_type` | `power_series` (the coefficients above and `current(k)`) or `hermite` | `power_series` |
| `n_knots`, `profile_knots(:)` | knots 0 = s_1 < ... < s_K = 1 of the `hermite` profiles, K at most 1024 | 0 |
| `iota_values(:)`, `iota_slopes(:)`, `pressure_values(:)`, `pressure_slopes(:)`, `current_values(:)`, `current_slopes(:)` | values and s-derivatives at the knots of a piecewise cubic Hermite profile; pressure in Pa, current in A | 0 |
| `degree` | degree of the splines or of the cells | 5 (`spline_fourier`), 3 (`triangle`) |
| `boundary_nodes` | `triangle`: disc mesh of the final level; -1 chooses it by `mesh_tolerance` | -1 |
| `mesh_tolerance` | largest accepted `mesh_error` with automatic `radial_elements` or `boundary_nodes` | 1e-4 |
| `ladder_nodes(:)`, `ladder_degree(:)` | coarser levels solved first; each corrects the next seed (`ideal_map_prolong_correction`); `ladder_nodes = 0` solves the final level directly | one level at `boundary_nodes/2` and `degree` when `boundary_nodes >= 24` and not `stationary` |
| `angle_mpol` | poloidal modes of the boundary field-line angle; -1 pins the boundary angle | -1 |
| `tolerance`, `max_iterations` | free reduced-gradient reduction and Newton limit per level | 1e-8, 200 |
| `stationary` | solve for a stationary point at fixed boundary and prescribed rotational transform | false |
| `parallel_damping` | Newton damping of the map's slides along B relative to the Hessian diagonal (fixed boundary; 0 switches it off) | 1e-2 |
| `chart` | `cylindrical`: the map in (R, Z, phi); `deck`: the curve chart along the boundary's m = 0 curve ([chart](#chart)) | `cylindrical` |
| `discretisation` | `triangle`: triangle-Fourier mode, the map on a disc mesh, for a free boundary without stellarator symmetry and `chart = 'deck'`; `spline_fourier`: spline-Fourier mode, radial B-splines times Fourier modes ([spline-fourier-map](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md)), cylindrical chart only. At a fixed boundary the prescribed current holds at every radial point | `spline_fourier` |
| `wout_file` | `spline_fourier` with `direction = 'inverse'`: also write the equilibrium as VMEC `wout` file on 401 surfaces, for example for [`mhd_stability`](mhd/stability.html) | none |
| `lambda_form` | `spline_fourier`: `harmonic` (rho^m per mode, no relabelling freedom) or `spline` (GVEC's space) | `harmonic` |
| `raxis_cc(n)`, `zaxis_cs(n)` | `spline_fourier`: start axis R = sum raxis_cc cos(-n nfp phi), Z = sum zaxis_cs sin(-n nfp phi) as in VMEC; all zero takes the area centroid of the boundary section, which can fold the start of a strongly shaped boundary | 0 |
| `angular_points(2)` | `spline_fourier`: quadrature points in theta and in phi per period; 0 chooses 4 map_mpol + 1 and 4 map_ntor + 1, required with automatic modes | 0, 0 |
| `prescribe_current` | match the enclosed toroidal current `current(k)` (A, coefficients of s^k) instead of keeping `iota` | false |
| `max_current_iterations`, `current_tolerance` | Newton steps on iota and the largest iota increment of the last step; with automatic resolution at most a tenth of the active `fourier_tolerance`, `mesh_tolerance` and `iota_tolerance` | 30, 1e-5 |
| `bootstrap` | `spline_fourier`: add the bootstrap current of a quasi-symmetric field to `current(k)` and take the pressure from the kinetic profiles ([bootstrap current](#bootstrap-current)) | false |
| `density(k)`, `electron_temperature(k)`, `ion_temperature(k)` | `bootstrap`: electron density (m^-3) and temperatures (eV), coefficients of s^k | 0 |
| `effective_charge` | `bootstrap`: charge Z of the single ion species, ion density `density`/Z | 1 |
| `helicity` | `bootstrap`: B depends on theta - `helicity` nfp phi in Boozer angles, 0 for a quasi-axisymmetric field or a tokamak, 1 or -1 for a quasi-helical field | 0 |
| `iota_nodes`, `iota_tolerance` | `triangle`, and `spline_fourier` in free boundary with `free_solver = 'newton'`: Chebyshev-Gauss surfaces of the matched iota polynomial, 2 to 32; -1 raises them from 6 under error control (`triangle`) or takes 6 | -1, 1e-4 |
| `free_boundary` | the boundary is the initial guess of a free-boundary solve | false |
| `mgrid_file`, `extcur(k)` | MAKEGRID mgrid file of the coil groups and the current of group k (VMEC's EXTCUR) | none, 0 |
| `mgrid_degree` | interpolation degree of the mgrid in (R, Z), 1, 3 or 5 | 5 |
| `coupling_margin` | clearance of the coupling surface around the guess, in units of the minor radius | 0.5 |
| `vacuum` | `auto`: `bem` for an axisymmetric deck, otherwise `shell`; `bem`: sheet current on the plasma boundary, no vacuum mesh (axisymmetric decks only); `shell`: vacuum shell between the plasma and the coupling surface | `auto` |
| `direction` | `spline_fourier`: `inverse`, the map from flux coordinates to space, or `direct`, the map from space to the flux disc ([flux-map](https://github.com/itpplasma/milca/blob/main/docs/flux-map.md)), which refuses `prescribe_current` | `inverse` |
| `direct_chart` | `direction = 'direct'`: chart of the direct map, `initial` (the start map) or `solved` (the solved inverse map; required with `free_boundary`) | `initial` |
| `deck_raxis_cc(n)`, `deck_zaxis_cs(n)` | `spline_fourier`: axis guess of an imported deck, used when `raxis_cc` is zero | 0 |
| `free_closure` | `spline_fourier` free boundary: `pressure` (pressure balance), `flux_surface` (the coil-field flux surface enclosing `phiedge`, vacuum only) or `auto` (`flux_surface` for zero pressure and zero prescribed current, else `pressure`) | `auto` |
| `vacuum_method` | `spline_fourier` free boundary: `nystrom` (boundary integral equation) or `sources` (point sources) | `nystrom` |
| `vacuum_alpha` | `spline_fourier` free boundary: exterior sources on the boundary with its m > 0 coefficients scaled by this factor | 0.6 |
| `vacuum_sources(2)` | `spline_fourier` free boundary: sources in theta and in phi per period; 0 chooses them from the spacing (1 - `vacuum_alpha`) a | 0, 0 |
| `vacuum_tolerance` | `spline_fourier` free boundary: > 0 refines the sources by 3/2 per direction until the relative Neumann misfit on the start boundary is at most this | 0 |
| `vacuum_stiffness_every` | `spline_fourier` free boundary: Newton steps per recomputation of the exterior stiffness | 1 |

The solver and its resolution control are described in the
[specification](https://github.com/itpplasma/milca/blob/main/docs/nested-equilibrium-input.md).

## Bootstrap current

```sh
./build/nested_equilibrium --config examples/nested-equilibrium/precise-qa-bootstrap.nml
```

The input gives density and temperatures instead of `pressure`:

```fortran
  discretisation = 'spline_fourier', iota(0) = 0.42,
  bootstrap = .true., helicity = 0,
  density(0) = 2.38e20, density(5) = -2.38e20,
  electron_temperature(0:1) = 9450.0, -9450.0,
  ion_temperature(0:1) = 9450.0, -9450.0,
```

- `iota` is the start value. The equilibrium and the current are solved in turn
  until the current changes by less than `current_tolerance`.
- `current(k)` holds a driven current, zero for a stellarator without one.
- `free_boundary` works in the same way. A tokamak also needs `free_start = 'deck'`,
  because its coils alone have no closed flux surface to start from.
- Keep `iota` away from resonances `nfp`/m. Close to one the current depends on the
  Fourier resolution, so compare two values of `map_mpol` and `map_ntor`.
- A quasi-helical field takes `helicity = -1` if its `iota` is negative in the
  input. The opposite sign gives a current of the wrong size without an error.
- The result file adds `bootstrap_current` and, against `s`, the profiles `iota`,
  `toroidal_current` and `bootstrap_parallel` (⟨j·B⟩).

The formula holds for tokamaks and quasi-symmetric fields. For other fields it is
not valid ([bootstrap current](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md)).

## Output

`output/nested_equilibrium.nc` holds:

`volume_p`, `aminor_p` (sqrt of the mean cross-section area / pi), `rmajor_p`
(volume / (2 pi mean area)), `aspect`, `raxis_cc` (toroidal mean of the
O-point's major radius), `iotaf_axis`, `iotaf_edge`, `pressure_axis` (Pa),
`wb` (int B^2/2 dV / (2 pi)^2 with mu0 = 1, VMEC's normalisation), `betatotal`,
`force_residual` (free reduced-gradient norm relative to the final level's
uncorrected seed), `tolerance`, `iterations`, `ctor` (enclosed toroidal
current at the edge, (1/mu0) of B.dl along the discrete wall at phi = 0),
with a prescribed current also
`current_error`, `current_iterations`, `iota_nodes` and the attribute
`current_status`, with automatic iota nodes `iota_error`, the
map's modes `map_mpol` and `map_ntor`, `radial_elements` or `boundary_nodes`, with automatic
resolution `fourier_error` and `mesh_error`, the final solve's wall seconds
(`energy_seconds`, `hessian_seconds`, `factor_seconds`) and counts
(`factorizations`, `indefinite_trials`, `analyses`), and the global attribute
`converged`. A seed that is not admitted, a folded map, a failed correction
or a vanishing matched iota ends the run with exit status 1,
`converged = "false"` and the global attribute `failure` giving the reason.
Invalid input stops with an error. Volume integrals use collapsed
Gauss-Legendre on each triangle and the trapezoidal rule in phi, and the mean
area is int dV/R / (2 pi).

`mesh_error` and `fourier_error` estimate the truncation from two levels
each and are not bounds.
