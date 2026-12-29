# Nested equilibrium from a boundary and profiles

`nested_equilibrium --config FILE` solves the nested 3D equilibrium on splines
times Fourier modes ([spline-fourier-map](spline-fourier-map.md)) for a boundary, a
toroidal flux and prescribed profiles, or with `free_boundary` in the field of
coil groups ([free boundary](#free-boundary)), and writes the solved state's
global quantities to `output/nested_equilibrium.nc`. `milca_import` writes this
namelist from GVEC, DESC, SPECTRE and VMEC inputs
([equilibrium-import](equilibrium-import.md)).

## Input: namelist `nested_input`

The names, meanings and defaults are listed in the [user guide](https://itpplasma.github.io/milca/page/user/nested-equilibrium.html).

A `hermite` profile is C1 and cubic on each knot interval, and the iota integral
from the axis is exact on it. Any other profile form (VMEC's splines, sums of
arctangents, pedestals) is passed as values and slopes at enough knots, and the
interpolation error of that representation belongs to the converter.

With `gamma > 0` the pressure follows the volume of each flux surface,
$p(s) = K(s)/V'(s)^\gamma$ with $V' = dV/ds$ over the full torus and VMEC's mass
normalisation $K(s) = \mu_0 P(s)\,(2\pi\,|\Phi_\mathrm{edge}|\,R_{00})^\gamma$,
where $P$ is the `pressure` profile and $R_{00} = \text{rbc}(0, 0)$
([spline-fourier-map](spline-fourier-map.md#adiabatic-pressure)). `pressure_axis`,
`betatotal` and `wout_file` then carry the pressure of the solved state.

With a prescribed current, `iota` is the starting profile. By default the current
holds at every radial quadrature point by the Legendre transform in iota
([spline-fourier-map](spline-fourier-map.md#prescribed-current)). On the QI input this
gives the edge iota -0.4418 at `map_mpol` = 8 and `map_ntor` = 6, VMEC -0.4417.

`current_method = 'iota_loop'`, and a free boundary with `free_solver = 'newton'`,
match the current instead at n = `iota_nodes` Chebyshev-Gauss surfaces
s_j = (1 - cos((2j - 1) pi/(2n)))/2, which exclude the axis:

    I(s_j) = I_T(s_j),                                                       (1)

with iota the polynomial through its values at the s_j, stored by values and
slopes on 129 uniform Hermite knots. On the QI input this polynomial leaves the
edge iota at -0.436 for 6, 8 and 12 nodes.

The resolution is chosen by the change of the observables between levels:
wb (relative), raxis/aminor_p and iota on axis and edge.

The solve starts at `map_mpol` = max(6, `mpol`), `map_ntor` = `ntor` + 2 (0 for an
axisymmetric boundary) and 8 radial elements. It raises `map_mpol` and `map_ntor` together by 2 until the
error is at most `fourier_tolerance`, then `radial_elements`
by the factor 3/2 until it is at most `mesh_tolerance`, and repeats
both until each is met by its first refinement. A fixed boundary starts each
level from the last solution (`sf_map_prolong`). A resolution that is given
stays fixed, and its error is then not estimated. `converged` requires both
errors within their tolerance. The errors `fourier_error` and `mesh_error` are the last change $d$ or, where the
changes shrink by a ratio $q>1/2$, $d\,q/(1-q)$.

`smooth_start = m, n` is for a plasma that is unstable within its field period, where the energy
minimum is rippled or absent. The minimum with the harmonics m, n is refined to `map_mpol`,
`map_ntor` with the soft modes held ([smooth state](spline-fourier-map.md#smooth-state)). Fixed
boundary, prescribed iota or current. `force_error` in the output is the error of the result.
`radial_current_drift` is the radial particle drift from $J^s\neq0$ over that from the gradient of $|B|$
([radial current](stability-flux-coordinates.md#radial-current)).

The boundary must run counterclockwise in (R, Z) for increasing theta.

`sheet_s` lists up to 32 surfaces between 0 and 1, in increasing order, where `sheet_iota` and `sheet_pressure` (Pa) are added to
iota and the pressure outside. The surface then carries a [sheet current](current-sheet-equilibrium.md#interfaces-in-the-map). It
needs at least two radial elements between sheets. With `prescribe_current`, in fixed or free boundary (`free_solver = 'trust'`), the
current determines iota on both sides, so `sheet_iota` stays zero. A free boundary needs `prescribe_current`. `sheet_halvings` (default 0) shrinks the
elements beside every sheet towards it by 2^-sheet_halvings, in steps of sqrt(2), as [resonant boundaries](current-sheet-equilibrium.md#resonant-perturbation-of-the-pinch)
need. The result file holds the currents `sheet_current` (K_R, K_phi, K_Z in A/m) at
`sheet_position` (R, phi, Z) on the surfaces `sheet_surface`, and `sheet_pressure_balance`, the largest jump of
p + B^2/(2 mu0) relative to its mean. Example: `examples/nested-equilibrium/sheet-tokamak.nml`.

## Free boundary

With `free_boundary` the vacuum field
is sum_k `extcur(k)` b_k with b_k group k of the mgrid file at unit current
in every `mgrid_mode`, as in VMEC2000 and VMEC++ (`raw_coil_cur` is
not applied). The grid is
interpolated in (R, Z) and across its planes by a local spline of degree
`mgrid_degree`, periodic over the field period (error O(h^(degree + 1)) in B and
O(h^degree) in its gradient). A Fourier series in phi at fixed (R, Z) does not
converge on a circle that passes a coil. The toroidal flux is positive: a deck with a negative
toroidal field reverses the signs of all `extcur` and of the current.

`external_sources` names a file that replaces `mgrid_file`: a line `n c`, then n lines `x y z q` (m, T m^2). The external
field is evaluated directly, with its exact derivatives:

    B = sum_k q_k (x - y_k)/|x - y_k|^3 + c (-y, x, 0)/(x^2 + y^2).

Every field period and stellarator image is listed. On HSX at beta 1 % with
sources 0.5 a outside the boundary, a 36-plane mgrid of this field was wrong by
1.2 % (median) and up to 100 % on the boundary, while the direct field balances
the pressure of the exact equilibrium on it to 1.1e-3 of B^2.

`coils_file` names a MAKEGRID coils file that replaces `mgrid_file` the same way:
its straight segments are evaluated by Biot-Savart (coils_3d), coil group k at
`extcur(k)` times the current column of the file. It may be combined with
`external_sources`.

`coil_growth_file` names a file with the namelist `&stability` of
[`mhd_stability`](../doc/user/mhd/stability.md) for an ideal mode with `free = T`. The result
file then holds `growth_rate` (1/s), `growth_mode` (m, n), and of the coils of `coils_file` the
derivatives `growth_coil_current` (1/s per relative change of a current) and
`growth_coil_points` (1/(s m), every point of every coil), with `coil_points`, `coil_current`
and `coil_first`, the first point of each coil. It needs a converged state in pressure balance
with `prescribe_current`. One adjoint solve gives all derivatives
([equations](spline-fourier-map.md#derivatives-in-the-data)).

`displaced_coils` lists up to 64 MAKEGRID files with the coils of `coils_file` at other places. The equilibrium of each file
[follows from the first state](spline-fourier-map.md#derivatives-in-the-data) with the same currents and profiles. `displaced_nfp` and
`displaced_lasym` give these states fewer field periods (a divisor of `nfp`, 0 for `nfp`) and no stellarator symmetry, as errors of single coils
need. The entries `nvz` and `ksides` of `coil_growth_file` stay those of the first state. `displaced_growth_rate` and `displaced_growth_coil_points` hold the results, and
differences of the derivatives are products with the second derivative. The run stops if another harmonic becomes the
largest of the mode.

`symmetry_surfaces` lists up to 16 values of s between 0 and 1. The result file then holds `symmetry_error`, the root mean square
[deviation from quasi-symmetry](stability-flux-coordinates.md#deviation-from-quasi-symmetry) with the helicity `helicity` on
these surfaces, and its derivatives `symmetry_coil_current` and `symmetry_coil_points` (1/m), under the same conditions.

The boundary of the map is free, and the exterior field solves the
boundary integral equation (`vacuum_method = 'nystrom'`, the default) or is a
fit of point sources inside the plasma to the Neumann data of the coil field
(`vacuum_method = 'sources'`,
[spline-fourier-map](spline-fourier-map.md#free-boundary)). `free_closure =
'auto'` (the default) takes the flux-surface closure for zero pressure and zero
prescribed current and pressure balance otherwise. With pressure balance and
`free_solver = 'trust'` the energy solve starts from the vacuum flux surface
(`free_start = 'flux_surface'`, the default) or from the deck's boundary
(`free_start = 'deck'`), each with the interior solved there. The boundary
keeps the gauge of the start (`free_angle = 'frozen'`, the default) or moves to
the slice of least spectral width (`free_angle = 'slice'`), which widens the
boundary spectrum of elongated sections; the soft near-resonant modes of
pressure balance amplify the truncation of that spectrum. A distant start needs
the slice: the frozen gauge keeps an angle that suits the start and not the
solution. On the test tokamak with the start displaced by 0.15 m the axis differs from
that of a near start by 1.2e-2, 7e-4 m (frozen, 4 and 6 poloidal modes) and
3e-5, 2e-6 m (slice). From the vacuum flux surface it follows the pressure from zero by the
exact tangent predictor (`free_continuation = .true.`, the default,
[spline-fourier-map](spline-fourier-map.md#pressure-continuation)) and stops
at a state that is no minimum. With point sources,
`vacuum_alpha` (default 0.6) scales the m > 0 boundary
coefficients to the source surface, `vacuum_sources = n_theta, n_h` sets the
source lines and the degree of their toroidal strength (default from the
source spacing (1 - vacuum_alpha) a and 2 ntor + 2), `vacuum_tolerance`
(default 0: off) the largest relative Neumann misfit of the source fit on
the solved boundary (the sources are refined by 3/2 per direction until the
fit meets it, and the solve is repeated from the solution while the moved
boundary does not), and
`vacuum_stiffness_every` (default 1) the Newton steps per recomputation of
the exterior stiffness (2 n_mode refits each). A deck whose plasma field
is reversed against the coil field at the edge (a negative toroidal flux
after import) runs with all `extcur` reversed, which is the same equilibrium.

## Output

The output quantities are listed in the [user guide](https://itpplasma.github.io/milca/page/user/nested-equilibrium.html#output).
