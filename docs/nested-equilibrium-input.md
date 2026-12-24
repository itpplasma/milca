# Nested equilibrium from a boundary and profiles

`nested_equilibrium --config FILE` solves the fixed-boundary nested 3D map
equilibrium on splines times Fourier modes ([spline-fourier-map](spline-fourier-map.md), the default) or on triangles
times Fourier modes ([ideal-seed-3d](ideal-seed-3d.md)) for a boundary, a toroidal flux and prescribed profiles, or with
`free_boundary` the free-boundary equilibrium in the field of coil groups
([free boundary](#free-boundary)), and writes the solved
state's global quantities to `output/nested_equilibrium.nc`. `milca_import` writes
this namelist from GVEC, DESC, SPECTRE and VMEC inputs
([equilibrium-import](equilibrium-import.md)).

## Input: namelist `nested_input`

The names, meanings and defaults are listed in the [user guide](https://itpplasma.github.io/milca/page/user/nested-equilibrium.html).

A `hermite` profile is C1 and cubic on each knot interval, and the iota integral
from the axis is exact on it. Any other profile form (VMEC's splines, sums of
arctangents, pedestals) is passed as values and slopes at enough knots, and the
interpolation error of that representation belongs to the converter.

With a prescribed current, `iota` is the starting profile. Iota is the
polynomial through its values c_j at n = `iota_nodes` Chebyshev-Gauss
surfaces s_j = (1 - cos((2j - 1) pi/(2n)))/2, which exclude the axis, stored
by values and slopes on 129 uniform Hermite knots. The current is matched at
the s_j:

    F_j(c) = I(s_j; x(c), c) - I_T(s_j) = 0,                                  (1)

with x(c) the map in equilibrium and I(s) = (1/mu0) oint B . dl along the
image of the reference circle s at phi = 0. VMEC's toroidal current
(`CURTOR`) has the opposite sign. The circle is cut at its
crossings with the straight cell edges, which a quadratic gives exactly, and
every arc lies in one cell, where 8-point Gauss-Legendre converges
spectrally (`milca_map_3d_loop`). The arcs depend only on the reference mesh
and are built once per level.

On a fixed map, B on the surface s depends on iota(s) alone and linearly, so
I(s_j) = A_j c_j + C_j. Newton on (1) uses

    dF/dc = diag(A) + (dI/dx) dx/dc,    dx/dc = -H^-1 dg/dc,                  (2)

with g the energy gradient and H its Hessian (`ideal_map_sensitivity`, one
factorisation for all columns). A comes exactly from one shift of every c_j
by 1. The energy is quadratic in c on a fixed map (third and fourth
differences are at roundoff), so dg/dc_k from the unit steps +-e_k is exact.
(dI/dx) dx_k is a central difference of the loop integrals along dx_k, whose
O(h^2) error changes only the rate, not the matched current. The iota
increment of the last Newton step is `current_error`. Intermediate maps are
solved to max(tolerance, min(1e-4, 1e-3 * increment)) against the first
seed's gradient, and the last step is repeated on the fully solved map. A
step may reverse the sign of iota on every surface (a current-free
stellarator started from the other handedness). An iota that changes sign
inside [0, 1] is not admitted by the frozen map
([ideal-seed-3d](ideal-seed-3d.md)), so a step that would produce one is
halved until iota keeps one sign. An iterate whose |iota| comes within
`current_tolerance` of zero has no resolved sign and ends the solve with
`current_status = "iota vanishes"` and a `failure` reason. On an axisymmetric boundary Ampere's
law on the surface s gives mu0 I(s) = psi'(s) oint |grad s|/R dl with a
positive integral of order s near the axis, so iota has the zeros of
I_T(s)/s. A prescribed current that vanishes on (0, 1], or has dI_T/ds = 0
on the axis, is therefore reported as a `failure` before the seed.

The current is matched pointwise because the energy weighs iota with s near
the axis: for a large-aspect-ratio circle the poloidal field energy is
proportional to int s iota^2 ds. dW/dc_k = mu0 phiedge int I l_k ds (l_k the iota
of c = e_k) holds on the discrete map, but a Galerkin match of these weak
currents fixes iota only in that weighted norm, so the axis iota is not
determined and does not converge under mesh or degree refinement.

With `iota_nodes = -1` the nodes start at 6 and are raised by 2 until the
change of the observables, `iota_error`, is at most `iota_tolerance`. A
ladder whose change does not shrink stops there: the mesh then limits the
pointwise iota.

The resolution is chosen by the change of the observables between levels:
wb (relative), raxis/aminor_p and iota on axis and edge.

`spline_fourier` starts at `map_mpol` = max(6, `mpol`), `map_ntor` = `ntor` and
8 radial elements. It raises `map_mpol` and `map_ntor` together by 2 until the
change, `fourier_error`, is at most `fourier_tolerance`, then `radial_elements`
by the factor 3/2 until `mesh_error` is at most `mesh_tolerance`, and repeats
both until each is met by its first refinement. A fixed boundary starts each
level from the last solution (`sf_map_prolong`). A resolution that is given
stays fixed, and its error is then not estimated. `converged` requires both
errors within their tolerance. For the QI input (`qi-nfp2-current-free.nml`)
the changes are 1.3e-1, 4.5e-3, 6.8e-4 and 2.6e-5 up to `map_mpol` = 14 and
`map_ntor` = 10.

At a fixed boundary `spline_fourier` holds the prescribed current at every
radial quadrature point by the Legendre transform in iota
([spline-fourier-map](spline-fourier-map.md)), without the polynomial of (1). On the QI input the
polynomial leaves the edge iota at -0.436 for 6, 8 and 12 nodes. The transform
gives -0.4418 at the same `map_mpol` = 8 and `map_ntor` = 6, VMEC -0.4417.

`triangle`: with `boundary_nodes = -1` the mesh runs through 16, 24, 32, 48, 64, 96 and 128
boundary nodes at fixed `degree` until that change, `mesh_error`, is at most
`mesh_tolerance`. The interior map needs more toroidal harmonics than the
boundary: the equilibrium inside a boundary with `ntor` modes is not limited
to them. With `map_ntor = -1` the map's modes are raised by 2 until the
change, `fourier_error`, is at most `fourier_tolerance`. Each level is seeded
with the correction of the solved previous one
(`ideal_map_prolong_correction`), and the current is matched to a tenth of the
tolerances so that the changes measure truncation. With both automatic, the
mesh ladder runs first at the boundary's modes, then the toroidal ladder and
the iota-node ladder, and the active ladders alternate until each is met by
its first refinement. Axisymmetric data
(`ntor = 0`) keep `map_ntor = 0`.

## Chart

`chart = 'deck'` solves the map in the curve chart of `milca_deck_chart`
([ideal-map-3d](ideal-map-3d.md#curve-chart-fourier-axis-and-projected-guide-g-frame)):
the guide curve is the boundary's m = 0 curve, and the boundary is
converted to the chart's normal-plane coordinates in the sense of the
input's theta, with 32 poloidal modes and the map's toroidal modes. On a
helical boundary the sections then stay centred, but the frame turns with
the curve, so the map needs more toroidal modes than in the cylindrical
chart. The volume, wb, raxis and ctor are evaluated through the chart jet.
The deck chart takes a fixed boundary and prescribed iota, and
`MILCA_NESTED_EXPORT` needs the cylindrical chart.

With `stationary = .true.`, the Newton step solves \(H d = -g\), where
\(H\) is the undamped Hessian and \(g\) is the free energy gradient. The
line search reduces \(\|H^{-1} g_{\mathrm{trial}}\|_2\) with \(H\) held
at the current iterate. This can reach a saddle of the energy. Each
refinement transfers the solved geometry and field-line angle and retains
the target level's boundary. The stopping tolerance is a fraction of the
free-gradient norm of the uncorrected seed at that level.

The energy sees the map only at its
quadrature points, so the continued start of a level can reach a stationary
point that folds between them. The volume-integral points detect the fold,
and that level is solved again from its Winslow seed. A level whose map still
folds does not resolve the map. A fold on a plane of the energy's toroidal
quadrature lies between in-plane points and raises the mesh, and a fold only
between those planes raises the toroidal modes (the interior of a boundary
with a large axis excursion needs more harmonics than the boundary). With
that resolution fixed or at its limit the run ends with a `failure`.

The seed of every toroidal plane is the Winslow map of its cross-section
(`milca_winslow_seed`, [ideal-seed-3d](ideal-seed-3d.md)): the interior that
minimises the Dirichlet energy of the inverse map, which is injective for any
simply connected section and needs no initial axis. A boundary without an
injective interior map, such as a curve traversed twice, ends the run with
`failure = "the seed is not admitted ..."`.

The boundary must run counterclockwise in (R, Z) for increasing theta. A
boundary given in an arbitrary poloidal angle (every VMEC input) needs
`angle_mpol >= 0`: with the boundary angle pinned, the field lines on the wall
are tied to that angle and the solve converges to a different, constrained
state with a displaced axis.

## Free boundary

With `free_boundary` the plasma map of the
[3D free boundary](free-boundary-nested-map-3d.md#10-free-boundary-decks-of-the-nested-equilibrium-app)
is solved on the cylindrical chart with the per-n exterior. The vacuum field
is sum_k `extcur(k)` b_k with b_k group k of the mgrid file at unit current
in every `mgrid_mode`, as in VMEC2000 and VMEC++ (`raw_coil_cur` is
not applied). The grid is
interpolated in (R, Z) by the tensor Lagrange polynomial of degree
`mgrid_degree` (error O(h^(degree + 1))), and across its planes by the exact
discrete Fourier series for the per-n exterior. The spline-Fourier free
boundary interpolates the planes locally by the same Lagrange degree, periodic
over the field period (error O(h^(degree + 1)) in B, O(h^degree) in its
gradient and O(h^(degree - 1)) in its second derivatives, with jumps of these
orders where the stencil moves). The Fourier series at fixed (R, Z) does not
converge on a circle that passes a coil. The toroidal flux is positive: a deck with a negative
toroidal field reverses the signs of all `extcur` and of the current.

`external_sources` names a file that replaces `mgrid_file` in the spline-Fourier
free boundary: a line `n c`, then n lines `x y z q` (m, T m^2). The external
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

An axisymmetric deck takes `vacuum = 'bem'` by default: the vacuum is the
coil field plus a sheet current on the plasma boundary, whose energy is a
boundary integral of the Grad-Shafranov single layer
([derivation](../theory/derivations/free-boundary-plasma-boundary-bem.md)),
solved by the inertia-controlled Newton. The coil flux is fitted by ring
sources to the grid nodes inside Gamma_c, which only selects those nodes, and
the misfit is printed. An up-down symmetric deck holds the vertical position. The result
records the vacuum used in the attribute `vacuum`.

The coupling surface Gamma_c is an axisymmetric curve that keeps
`coupling_margin` times the minor radius from every cross-section of the guess
and stays inside the grid and off the coils that lie inside it (grid nodes
where the curl of the field is not small). Where they are closer, the
clearance shrinks to 70 % of the room. The reference disc of the frozen field
is the ellipse inscribed in the mean bounding box of the sections.

A prescribed current fixes the circulation c = mu0 I(1) of the vacuum field.
Before the first free-boundary solve the interior of the guess is brought to
fixed-boundary equilibrium with the current matched there, so that the
plasma's edge current equals c from the start. The free-boundary current is
then matched as in (1) and (2), with dx/dc from the slide-gauged KKT matrix of
the free boundary (`ideal_fb_sensitivity`). With prescribed iota, c is set to
mu0 times the solved edge current by secant steps. Further mesh and toroidal
levels start from the solved map interpolated to the new mesh. `angle_mpol`
is not used: the boundary nodes move freely.

With `discretisation = 'spline_fourier'` the boundary slot of the
spline-Fourier map is free, without Gamma_c, and the exterior field solves the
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

The free-boundary output adds `coupling_margin` (the smallest clearance used),
`coil_closure` (a bound of the n = 0 closure of the coil traces, zero when no
coil lies inside Gamma_c), `circulation` and `vacuum_f` (R B_phi of the coil
field). `force_residual` is the free-boundary residual sqrt(merit/(sigma V)).

## Output

The output quantities are listed in the [user guide](https://itpplasma.github.io/milca/page/user/nested-equilibrium.html#output).
