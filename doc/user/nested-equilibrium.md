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
enclosed toroidal current \(I(s)\). The map is a B-spline in
\(\rho=\sqrt s\) times Fourier modes in \(\theta\) and \(\varphi\). The
boundary is fixed or free, with or without stellarator symmetry.

With `direction = 'direct'` the unknown
is the direct map, from space to flux coordinates, with a prescribed
\(\iota\) only ([flux-map](https://github.com/itpplasma/milca/blob/main/docs/flux-map.md)).

## Example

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
| `map_mpol`, `map_ntor` | poloidal  and toroidal modes of the interior map, at least `mpol` and `ntor`; -1 chooses them by `fourier_tolerance` | -1, -1 |
| `radial_elements` | uniform elements in rho of the splines of degree `degree`; -1 chooses them by `mesh_tolerance` | -1 |
| `fourier_tolerance` | largest accepted `fourier_error` with automatic modes | 1e-4 |
| `rbc(n,m)`, `rbs(n,m)`, `zbc(n,m)`, `zbs(n,m)` | boundary R, Z = sum C cos(m theta - n nfp phi) + S sin(m theta - n nfp phi), indexed (n, m) as in VMEC | 0 |
| `phiedge` | total toroidal flux (Wb), positive | 1 |
| `curve_c(xyz,k)`, `curve_s(xyz,k)`, `normal_c(xyz,k)`, `normal_s(xyz,k)` | [plasma along a curve](#plasma-along-a-curve): cos and sin coefficients of a closed curve and its normal, k per turn | 0 |
| `iota(k)`, `pressure(k)` | coefficients of s^k, s the normalized toroidal flux; pressure in Pa | 0 |
| `gamma` | adiabatic index; 0 holds `pressure` fixed, > 0 holds the mass profile fixed with p(s) = K(s)/V'(s)^gamma and VMEC's mass normalisation K(s) = mu0 P(s) (2 pi \|phiedge\| rbc(0,0))^gamma ([model](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md#adiabatic-pressure)). Excludes `direction = 'direct'`, `bootstrap`, `coil_growth_file` and `symmetry_surfaces` | 0 |
| `hot_pressure(k)`, `hot_anisotropy`, `hot_critical_field` | further species with T_perp/T_par = `hot_anisotropy`: its parallel pressure (Pa) where B = `hot_critical_field` (T), coefficients of s^k ([model](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md#anisotropic-pressure)). Excludes `transport_file` and `neoclassical_radii` | 0, 1, 0 |
| `iota_type`, `pressure_type`, `current_type` | `power_series` (the coefficients above and `current(k)`) or `hermite` | `power_series` |
| `n_knots`, `profile_knots(:)` | knots 0 = s_1 < ... < s_K = 1 of the `hermite` profiles, K at most 1024 | 0 |
| `iota_values(:)`, `iota_slopes(:)`, `pressure_values(:)`, `pressure_slopes(:)`, `current_values(:)`, `current_slopes(:)` | values and s-derivatives at the knots of a piecewise cubic Hermite profile; pressure in Pa, current in A | 0 |
| `degree` | degree of the splines | 5 |
| `mesh_tolerance` | largest accepted `mesh_error` with automatic `radial_elements` | 1e-4 |
| `tolerance`, `max_iterations` | free reduced-gradient reduction and Newton limit per level | 1e-8, 200 |
| `smooth_start` | m, n: fixed boundary only, the smooth state of a plasma unstable within its field period, started from the minimum with these harmonics. The minimum with more harmonics is a displaced state | 0, 0 |
| `mass_density` | mass density (kg/m^3) of the [lowest ideal mode](#lowest-ideal-mode), fixed boundary only; 0 leaves it out | 0 |
| `wout_file` | with `direction = 'inverse'`: also write the equilibrium as VMEC `wout` file on 401 surfaces, more with short [`radial_breaks`](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md#packed-elements), for example for [`mhd_stability`](mhd/stability.html). Where the [radial current](https://github.com/itpplasma/milca/blob/main/docs/stability-flux-coordinates.md#radial-current) is not small, \(\lambda\) gets twice the modes of R and Z | none |
| `coils_file` | free boundary: MAKEGRID file of coil polylines instead of `mgrid_file` | none |
| `stability_files(k)` | up to 16 inputs of [`mhd_stability`](mhd/stability.html), each for one family of modes of the solved state; writes the growth rates and [their derivatives](#stability-of-the-state) | none |
| `rational_n` | toroidal numbers n of the rational surfaces m iota = n or -n to find; writes [their positions and derivatives](#rational-surfaces-and-islands) | none |
| `rational_m` | largest m | 12 |
| `island_widths` | also the widths of the saturated islands on them | F |
| `island_conduction` | heat diffusivity across over along the field in the islands | 0 |
| `sequence_pressure`, `sequence_current` | up to 200 factors of the pressure and the current (without `prescribe_current` of iota) of further states, fixed boundary only, each with its `stability_files`, rational surfaces and islands | none |
| `stability_margin(k)` | `'pressure'` or `'current'`: for file k also the factor at which the mode is marginal, fixed boundary only | none |
| `coil_growth_file` | free boundary with `coils_file` and `prescribe_current`: input of [`mhd_stability`](mhd/stability.html) for an ideal mode with `free = T`; writes its growth rate and the [derivatives in every coil](#growth-rate-and-coils) | none |
| `displaced_coils(k)` | with `coil_growth_file`: up to 64 MAKEGRID files with the same coils at other places; the equilibrium follows each of them and gives its [growth rate and derivatives](#growth-rate-and-coils) | none |
| `displaced_nfp`, `displaced_lasym` | field periods of these equilibria, a divisor of `nfp` (0: `nfp`), and whether they lose stellarator symmetry. Errors of single coils need 1 and `.true.` | 0, .false. |
| `symmetry_surfaces(k)` | free boundary with `coils_file` and `prescribe_current`: surfaces s on which the deviation from the quasi-symmetry `helicity` is taken; writes it and its [derivatives in every coil](#growth-rate-and-coils) | none |
| `error_band` | estimated error of the results from two more resolutions, see [Error bands](#error-bands) | `.true.` |
| `angle_elements` | start from a solve with a free poloidal angle on so many elements and keep its [angle](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md#reference-angle). 4 suits most shapes, elongated sections gain up to 12, a [displaced core](https://github.com/itpplasma/milca/blob/main/benchmarks/helical-core/README.md) needs 12. Not more elements than `radial_elements` puts between two sheets. 0 leaves it out | 0 |
| `radial_breaks` | up to 513 values of \(\rho=\sqrt s\) from 0 to 1 that share the elements equally, for a [steep layer](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md#packed-elements) such as an edge barrier. Default uniform |
| `raxis_cc(n)`, `zaxis_cs(n)` | start axis R = sum raxis_cc cos(-n nfp phi), Z = sum zaxis_cs sin(-n nfp phi) as in VMEC; all zero takes the area centroid of the boundary section, which can fold the start of a strongly shaped boundary | 0 |
| `angular_points(2)` | quadrature points in theta and in phi per period; 0 chooses 4 map_mpol + 1 and 4 map_ntor + 1, required with automatic modes | 0, 0 |
| `prescribe_current` | match the enclosed toroidal current `current(k)` (A, coefficients of s^k) instead of keeping `iota` | false |
| `max_current_iterations`, `current_tolerance` | Newton steps on iota and the largest iota increment of the last step; with automatic resolution at most a tenth of the active `fourier_tolerance` and `mesh_tolerance` | 30, 1e-5 |
| `bootstrap` | add the bootstrap current to `current(k)` and take the pressure from the kinetic profiles ([bootstrap current](#bootstrap-current)) | false |
| `density(k)`, `electron_temperature(k)`, `ion_temperature(k)` | `bootstrap`: electron density (m^-3) and temperatures (eV), coefficients of s^k | 0 |
| `effective_charge` | `bootstrap`: charge Z of the single ion species, ion density `density`/Z | 1 |
| `helicity` | `bootstrap` and `symmetry_surfaces`: B depends on theta - `helicity` nfp phi in Boozer angles, 0 for a quasi-axisymmetric field or a tokamak, 1 or -1 for a quasi-helical field | 0 |
| `transport_file`, `total_current`, `sawtooth_iota` | `bootstrap`: file with `&profiles` for the temperatures, enclosed current (A) that a loop voltage completes, largest `iota` in a tokamak ([steady plasma](#steady-plasma)) | '', 0, 0 |
| `fast_alphas`, `fast_rho`, `fast_parallel`, `fast_perpendicular` | `transport_file`: pressure of the alpha particles of its fusion power, pressure (Pa) of other fast ions along and across the field at up to 1024 radii \(\sqrt s\). `hot_anisotropy`, `hot_critical_field` set how their difference varies along a surface, and with 1 the isotropic \((p_\parallel+p_\perp)/2\) acts ([model](https://github.com/itpplasma/milca/blob/main/docs/steady-plasma.md#fast-ions)) | T, 0, 0, 0 |
| `fast_ion_files` | `transport_file`: up to 8 tables `profiles_file` of `neutral_beam` or `alpha_orbits`, whose power, particles, current and pressure enter the plasma instead of `fast_parallel` and `fast_perpendicular` ([beams](https://github.com/itpplasma/milca/blob/main/docs/steady-plasma.md#beams)) | none |
| `neoclassical_radii` | `bootstrap`: 0 takes the formula for tokamaks and quasi-symmetric fields, 3 or more solves the drift-kinetic equation at so many radii, for any field | 0 |
| `neoclassical%ntheta`, `%nzeta`, `%legendre`, `%speeds` | drift kinetics: angular points of one field period (odd), Legendre polynomials (even), Gauss points in speed | 25, 25, 60, 8 |
| `neoclassical%elements`, `%order`, `%speed` | elements in speed in place of the Gauss points, if above 0, their order and upper end | 0, 5, 5 |
| `neoclassical%ambipolar`, `%potential(k)` | electric field from equal fluxes of both charges, otherwise from the potential (V), coefficients of s^(k-1) | false, 0 |
| `neoclassical%symmetry` | largest relative deviation from the symmetry of `helicity` at which one angle suffices | 0.02 |
| `neoclassical%mass`, `%logarithms(2)` | ion mass (u), Coulomb logarithms of electrons and of ions with ions, 0 computes them | 2.014, 0 |
| `iota_nodes` | `current_method = 'iota_loop'` and free boundary with `free_solver = 'newton'`: Chebyshev-Gauss surfaces of the matched iota polynomial, 2 to 32; -1 takes 6 | -1 |
| `free_boundary` | the boundary is the initial guess of a free-boundary solve | false |
| `mgrid_file`, `extcur(k)` | MAKEGRID mgrid file of the coil groups and the current of group k (VMEC's EXTCUR) | none, 0 |
| `mgrid_degree` | interpolation degree of the mgrid in (R, Z), 1, 3 or 5 | 5 |
| `direction` | `inverse`, the map from flux coordinates to space, or `direct`, the map from space to the flux disc ([flux-map](https://github.com/itpplasma/milca/blob/main/docs/flux-map.md)), which refuses `prescribe_current` | `inverse` |
| `direct_chart` | `direction = 'direct'`: chart of the direct map, `initial` (the start map) or `solved` (the solved inverse map; required with `free_boundary`) | `initial` |
| `deck_raxis_cc(n)`, `deck_zaxis_cs(n)` | axis guess of an imported deck, used when `raxis_cc` is zero | 0 |
| `free_closure` | free boundary: `pressure` (pressure balance), `flux_surface` (the coil-field flux surface enclosing `phiedge`, vacuum only) or `auto` (`flux_surface` for zero pressure and zero prescribed current, else `pressure`) | `auto` |
| `vacuum_method` | free boundary: `nystrom` (boundary integral equation) or `sources` (point sources) | `nystrom` |
| `vacuum_alpha` | free boundary: exterior sources on the boundary with its m > 0 coefficients scaled by this factor | 0.6 |
| `vacuum_sources(2)` | free boundary: sources in theta and in phi per period; 0 chooses them from the spacing (1 - `vacuum_alpha`) a | 0, 0 |
| `vacuum_tolerance` | free boundary: > 0 refines the sources by 3/2 per direction until the relative Neumann misfit on the start boundary is at most this | 0 |
| `vacuum_stiffness_every` | free boundary: Newton steps per recomputation of the exterior stiffness | 1 |

The solver and its resolution control are described in the
[specification](https://github.com/itpplasma/milca/blob/main/docs/nested-equilibrium-input.md).

## Plasma along a curve

The axis of a figure-eight stellarator is no function of the toroidal angle. Such a plasma is given by sections normal to a closed curve:

```sh
./build/nested_equilibrium --config examples/nested-equilibrium/figure-eight.nml
```

- `curve_c`, `curve_s` are the coefficients of cos(k phi) and sin(k phi) of the Cartesian coordinates of the curve, with phi from 0 to 2 pi for one turn of all
  field periods. `normal_c`, `normal_s` give a direction across the curve. Only its part normal to the curve counts.
- `rbc`, `zbs` hold the coordinates q1 along the normal N and q2 along T x N instead of R and Z, with T the tangent.
- `iota` counts turns relative to N.
- The result file holds `axis_q1`, the mean distance of the axis from the curve along N, instead of `raxis_cc`.
- Fixed boundary only, without `wout_file` and `bootstrap`.

[Comparison with GVEC](https://github.com/itpplasma/milca/blob/main/benchmarks/figure-eight/README.md).

## Bootstrap current

```sh
./build/nested_equilibrium --config examples/nested-equilibrium/precise-qa-bootstrap.nml
```

The input gives density and temperatures instead of `pressure`:

```fortran
  iota(0) = 0.42,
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

The formula holds for tokamaks and quasi-symmetric fields. For any other field solve the
[drift-kinetic equation](https://github.com/itpplasma/milca/blob/main/docs/bootstrap-current.md#drift-kinetics):

```fortran
  neoclassical_radii = 5, neoclassical%ambipolar = .true.,
  neoclassical%ntheta = 21, neoclassical%nzeta = 21,
```

- One radius takes seconds with a symmetry and minutes with up to 20 GB of memory without one.
- `neoclassical_change` in the result is the largest relative change of the current if one radius is left out. Raise
  `neoclassical_radii` if it is too large, and compare two angular resolutions.
- `neoclassical_surfaces examples/neoclassical/w7x.nml` prints current, electric field and fluxes of a VMEC file.

## Steady plasma

```sh
cd examples/steady-plasma && nested_equilibrium --config iter.nml
```

`transport_file` replaces density and temperatures by the steady state of [`profile_transport`](mhd/profile-transport.html) on the surfaces of
the equilibrium. With `total_current` a loop voltage drives what `current(k)` and the bootstrap current leave
([equations, tests and limits](https://github.com/itpplasma/milca/blob/main/docs/steady-plasma.md)):

```fortran
  bootstrap = T, transport_file = 'iter-profiles.nml', total_current = 15e6, sawtooth_iota = 1
```

- The file holds a namelist `&profiles` with `density` and without `equilibrium`, `table` and `model%ohmic`.
- With `edge` below 1 the temperatures fall from `edge_te`, `edge_ti` there to `boundary_te`, `boundary_ti` at the plasma edge.
- `sawtooth_iota = 1` keeps q at or above 1. Without it a hot core can contract to q far below 1.
- `kinetic_radii` in the file and `neoclassical_radii` take heat flux and bootstrap current of a field without symmetry from drift kinetics.
- The result file adds `loop_voltage`, the profiles against `profile_s` and `transport_...` with stored energy, fusion power and confinement time.

## Lowest ideal mode

With `mass_density` the program also solves for the lowest ideal mode at a fixed boundary, adiabatic index 0 and
frozen fluxes, from the second variation of the energy, and writes `lowest_growth_rate` (1/s), or `lowest_frequency`
(rad/s) of a stable plasma. The mode has the field periods and the stellarator symmetry of the equilibrium and the
harmonics `map_mpol`, `map_ntor`. For every toroidal mode number give the boundary with `nfp = 1`.

`hot_pressure` counts with both its components. The fast particles keep their distribution on the displaced
surfaces, and their kinetic response is left out. It is stabilising where the distribution falls with the energy,
which holds for B >= `hot_critical_field` everywhere, so the plasma is then at least as stable as computed.
With `wout_file` the species goes into the file as `hot_pressure`, `hot_anisotropy` and `hot_critical_field`, and
[`mhd_stability`](mhd/stability.html) computes modes of any toroidal mode number, with resistivity and a free edge. Other codes read only the
isotropic `presf`.

`examples/nested-equilibrium/hot_pinch.nml` has T_perp = 3 T_par and the unstable mode m = 1, n = 12. Its growth
rate is 4.46e6 1/s, that of the straight pinch 4.39e6 1/s, and 3.54e6 1/s with T_perp = T_par at the same parallel pressure.

## Stability of the state

```fortran
  stability_files = 'kink.nml', 'tearing.nml', 'ballooning.nml', stability_margin = 'pressure'
```

Each file holds the namelist `&stability` of [`mhd_stability`](mhd/stability.html) without `equilibrium`. `target`, `accuracy` and `sensor_file` are
rejected, and `aligned` is off. The equilibrium has a fixed boundary, or a free one with `free_closure = 'pressure'` and `prescribe_current`. Examples: `iter-kink.nml`,
`iter-tearing.nml` and `iter-ballooning.nml` in
[`examples/steady-plasma`](https://github.com/itpplasma/milca/tree/main/examples/steady-plasma). The result file adds, one value per file:

| Name | Content |
|---|---|
| `stability_rate`, `stability_frequency` | largest growth rate (1/s), 0 if stable, and its frequency. Ballooning: sign(gamma^2) sqrt(\|gamma^2\|) of the most unstable surface, negative if stable |
| `stability_mode`, `stability_surface` | largest harmonic (m, n) and s of its resonance |
| `stability_ln_pressure`, `_hot_pressure`, `_current`, `_flux`, `_density`, `_resistivity`, `_conductance` | derivatives of the rate in the logarithms (1/s), the others held |
| `stability_pressure_profile`, `stability_current_profile`, `stability_edge` | derivatives in the coefficients of the pressure, in the enclosed current at `stability_current_s` or the coefficients of iota, and in R and Z of each harmonic of a fixed edge |
| `stability_edge_current` | free boundary: derivative in the current of the whole plasma in the vacuum field, added to `stability_current_profile` |
| `stability_margin_factor`, `stability_margin_change` | factor of the pressure or current at the marginal point and its change in the last step |
| `stability_margin_open` | 1 where none was met up to this factor |
| `stability_margin_ln_pressure`, `_current`, `_flux` | derivatives of ln(factor) |
| `stability_rate_band` | with `error_band`: estimated error by the resolution of the equilibrium |
| `stability_force_error` | force error. Above 0.05 raise `radial_elements` and watch the rates |

[Model and tests](https://github.com/itpplasma/milca/blob/main/docs/steady-plasma.md#stability-of-the-state).

## Rational surfaces and islands

```fortran
  rational_n = 1, 2, island_widths = T, island_conduction = 1e-9
  sequence_current = 1, 0.95, 0.9
```

With a bootstrap current the islands include it. One value per surface from the axis outwards, or per state of the sequence:

| Name | Content |
|---|---|
| `rational_mode`, `rational_s`, `rational_shear` | (m, n) with m iota + n = 0, normalised toroidal flux s, d iota/ds |
| `rational_ln_pressure`, `_current`, `_flux` | derivatives of s in the logarithms, the others held |
| `rational_current_profile`, `rational_pressure_profile` | derivatives of s in the enclosed current at the radial points, or the coefficients of iota, and in those of the pressure |
| `rational_s_band` | with `error_band`: estimated error by the resolution of the equilibrium |
| `island_width`, `island_range`, `island_seed` | full width in rho = sqrt(s), its range and the width from which the island grows, -1 without an answer |
| `island_overlapping` | 1 where the island reaches the next resonance, the axis or the edge |
| `island_ln` | derivatives of the width in the logarithms of pressure, current and flux, fixed boundary only |
| `sequence_factor`, `sequence_iota`, `sequence_rate` | factors of pressure and current, iota on the axis and at the edge, growth rate for each of `stability_files` |
| `sequence_mode`, `sequence_s`, `sequence_width` | each surface met in the sequence, its s and the width of its island in each state, -1 where it is absent |

The log names each surface that comes or goes through the axis, the edge or an extremum of iota. Examples:
[`iter-sequence.nml`](https://github.com/itpplasma/milca/tree/main/examples/steady-plasma/iter-sequence.nml) and
[`w7x-current.nml`](https://github.com/itpplasma/milca/tree/main/examples/nested-equilibrium/w7x-current.nml).
[Model and tests](https://github.com/itpplasma/milca/blob/main/docs/steady-plasma.md#rational-surfaces-and-islands).

## Growth rate and coils

With `coil_growth_file` the result file adds

| Name | Content |
|---|---|
| `growth_rate`, `growth_mode` | rate (1/s) of the fastest ideal mode, 0 if stable, and its largest harmonic (m, n) |
| `growth_coil_current(coil)` | derivative in the logarithm of each coil current (1/s) |
| `growth_coil_points(xyz, point)` | derivative in each coil point (1/(s m)) |
| `displaced_growth_rate(file)`, `displaced_growth_coil_points(xyz, point, file)` | the rate and its derivatives for each file of `displaced_coils` |
| `symmetry_error` | with `symmetry_surfaces`: root mean square deviation from quasi-symmetry, 0 for a quasi-symmetric field |
| `symmetry_coil_current(coil)`, `symmetry_coil_points(xyz, point)` | its derivatives, as for the growth rate |
| name`_band` | with `error_band`: estimated [error](#error-bands) of each of these results, without that of the vacuum field and of the eigenvalue solver |
| `coil_points(xyz, point)`, `coil_current(coil)`, `coil_first(coil)` | the coils, `coil_first` the first point of each |

The plasma current and the pressure profile stay fixed, and the plasma follows the coils.
[Example](https://github.com/itpplasma/milca/tree/main/benchmarks/coil-tolerances): coil
tolerances from random errors, and a step of a coil optimization.

## Output

`output/nested_equilibrium.nc` holds:

`volume_p`, `aminor_p` (sqrt of the mean cross-section area / pi), `rmajor_p`
(volume / (2 pi mean area)), `aspect`, `raxis_cc` (toroidal mean of the
O-point's major radius), `iotaf_axis`, `iotaf_edge`, `pressure_axis` (Pa),
`wb` (int B^2/2 dV / (2 pi)^2 with mu0 = 1, VMEC's normalisation), `betatotal`,
`force_residual` (gradient norm relative to the start), `tolerance`, `iterations`, `ctor` (enclosed toroidal
current at the edge),
with a prescribed current also
`current_error`, `current_iterations`, `iota_nodes` and the attribute
`current_status`, the
map's modes `map_mpol` and `map_ntor`, `radial_elements`, with automatic
resolution `fourier_error` and `mesh_error`, the final solve's wall seconds
(`energy_seconds`, `hessian_seconds`, `factor_seconds`) and counts
(`factorizations`, `indefinite_trials`, `analyses`), and the global attribute
`converged`. A seed that is not admitted, a folded map, a failed correction
or a vanishing matched iota ends the run with exit status 1,
`converged = "false"` and the global attribute `failure` giving the reason.
Invalid input stops with an error. The mean area is int dV/R / (2 pi).

### Error bands

With `error_band` the program solves the equilibrium at two other resolutions, coarser ones where possible, and writes the estimated distance of
each result from the exact equilibrium: `surfaces_error` (m, root mean square over the flux surfaces), `wb_error`,
`betatotal_error`, `volume_p_error`, `raxis_error`, `iotaf_axis_error`, `iotaf_edge_error`. The attribute
`error_band` says how the band was obtained or why there is none. With `direction = 'direct'` the other two are always coarser. With `error_ratio` above 0.8 the resolution is
too low for a band. With `wout_file` = `X.nc` the neighbouring resolution goes to `X_band.nc`, from which
[`mhd_stability`](mhd/stability.html) finds the error of its growth rate. With `bootstrap` the current is held. The bands contain neither the uncertainty of the input nor that of the model
([derivation](../../docs/spline-fourier-map.md#error-bands)).

`mesh_error` and `fourier_error` estimate the truncation from two levels
each and are not bounds.
