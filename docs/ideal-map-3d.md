# Nonlinear 3D ideal equilibrium: frozen-in energy map (N1)

Step N1 of the 3D design: fixed boundary, ideal, nested-compatible,
gamma = 0. Module `milca_ideal_map` (`src/mhd/ideal_map.f90`), generated
leaves `src/generated/milca_ideal_map_leaves.f90` from
`gen/gen_ideal_map.f90`.

## Formulation

The unknown is a map X from abstract coordinates s = (s1, s2, s3) into
Cartesian space: (s1, s2) are the master coordinates of each triangle of the
MILCA 2D reference mesh (curved P2/P3) and s3 = phi-hat. The frozen reference
flux density b (a closed 2-form, contravariant density in s) and pressure p are
carried by the reference. With J = sigma det DX > 0,

    B = DX b / J,      W[X] = int ( |DX b|^2 / (2 mu0 J) - p J ) ds

per field period (Kruskal--Kulsrud frozen-in principle, the VMEC energy without
flux coordinates). B is divergence-free for every map: within a cell it is the
push-forward of a closed form, and face fluxes equal reference fluxes because
X is continuous. The reference data are a label chi (poloidal flux), the
toroidal density b3 and p(chi), all given in reference coordinates and pulled
back to master coordinates exactly (`ideal_map_freeze`).

At N = 0 with the cylindrical chart this is the inverse (prescribed toroidal
flux, i.e. prescribed q) Grad--Shafranov problem. The generator proves the
pointwise reduction w = R B^2/(2 mu0) - p R at the identity map.

## Charts

The energy, quadrature, leaves and solver see the geometry only through
X = H(q) and its q-derivatives (`ideal_chart_t%jet`: H, dH, d2H, d3H). The map
unknowns are q1, q2 (Lagrange P_k in the plane times a real Fourier series in
phi-hat, n in nfp*Z, |n| <= nfp*N) and omega with q3 = phi-hat + omega.
`cylindrical_chart_t` is H = (q1 cos q3, q1 sin q3, q2).
`curve_chart_t` supplies the same jet for

    H(q) = Gamma(q3) + q1 N(q3) + q2 B(q3).

Both extend `ideal_chart_t` in `src/equilibrium/equilibrium_chart.f90`, and the
fixed-boundary map solver accepts either. A curve-chart reference mesh uses
normal-plane coordinates, and its frozen label, gradient and flux density must
be expressed in those coordinates, including orientation. A curve chart needs
an explicit `nphi` in `ideal_map_init` and the chart's admitted `nfp`
(`chart%field_periods()`). Even at `ntor = 0` the geometry can couple modes,
so periodic quadrature resolutions are compared. The fixed omega gauge uses the
periodic mean of |dH/dq3|^2, emitted by FortSym, in place of the cylindrical
R^2 factor.

`ideal_map_curve_chart_landreman` solves the epsilon = 0 Landreman case in
cylindrical and circular G-frame coordinates and compares gauge and solved
states. `ideal_map_curve_chart_figure8` checks directional gradient/Hessian
consistency, a fixed-wall solve and periodic energy refinement on the lifted
Gerono tube. Both are numerical checks without continuous error bounds or
implicit parameter sensitivities. The figure-8 is a schematic geometry, not a
device equilibrium.

The cylindrical mass/background residual diagnostic and exact quadratic omega
elimination reject curve charts with their bad-input status. The free boundary
(`ideal_fb_init`) accepts any chart. Only the cylindrical chart gets the
axisymmetric per-n exterior, and every other chart takes the R2 full-surface
exterior on Gamma_c = H(gamma x [0, 2 pi)) and the 3D traces
([free-boundary-nested-map-3d.md](free-boundary-nested-map-3d.md), section 9).

### Curve chart: Fourier axis and projected-guide G-frame

**Definition.** `chart%init(axis_c, axis_s, nfp, status, guide_c, guide_s,
samples)` accepts real Cartesian coefficient arrays `(3,0:M)`:

    Gamma(t) = sum_m [axis_c(:,m) cos(m t) + axis_s(:,m) sin(m t)].

The sine coefficient at m = 0 must be zero. The optional guide arrays come
together with matching shapes, and their truncation can differ from the axis.
The default guide is g(t) = e_z. The frame is

    T = Gamma'/|Gamma'|,  B = (T x g)/|T x g|,  N = B x T.

This orthonormal G-frame is a member of the flexible frame family of
[Hindenlang, Plunk and Maj, §3.2](https://arxiv.org/html/2410.17595v2#S3.SS2).
It does not divide by curvature, so inflections are regular. It requires
Gamma' != 0 and Gamma' x g != 0 everywhere, so the default guide excludes
vertical tangencies, which need a transverse periodic Fourier guide.
Initialization fails if either margin cannot be established. A fixed guide is
not claimed to work for every closed curve.

**Closure and twist.** The frame is built algebraically from periodic inputs,
without a transport ODE or a seam correction, and the positive normalization
fixes its sign. N, B and all jets therefore close after 2 pi with no
half-turn sign mismatch. It is not rotation-minimizing and does not promise
zero self-linking: any smooth integer winding inherited from the guide is
retained, and changing the guide changes the chart. The coefficient checks
enforce rotational field-period symmetry
Gamma(t + 2 pi/nfp) = R_z(2 pi/nfp) Gamma(t), and the same relation for g,
hence for H and its jets. Modes are full-turn Cartesian integer modes, not
multiples of nfp: restricting all axis modes to nfp*m would retrace the same
axis nfp times and violate injectivity. nfp = 1 admits general curves.

**Generated mathematics and derivatives.** `gen/gen_curve_chart.f90` emits
`src/generated/milca_curve_chart_leaves.f90` with FortSym. The leaves supply
Fourier derivatives through order four, normalization and cross-product jets,
and H through d3H. Handwritten code sums modes and assembles tensor
symmetries. For fixed axis and guide data the jet defines consistent q
tangents and Euclidean adjoints by contraction with dH (and their derivatives
with d2H/d3H). The discrete admission decisions are not differentiated.
Consumers need no CAS. With `MILCA_FORTSYM_BUILD` configured,
`gen_curve_chart` is run from the source root, and
`equilibrium_curve_chart_regeneration` checks the circular symbolic
identities and equality of the regenerated output.

**Admission and tube validity.** Initialization status is 0 for an admitted
frame, 1 for invalid input or symmetry, and 2 for an unresolved regularity
margin. A failed initialization invalidates the previous chart, whose jet then
returns NaNs. Initialization checks the frame, not the global embedding.
`chart%tube_radii(samples, curvature_radius, tube_radius, status)` reports a
sampled local curvature ceiling 1/max(kappa) and a conservative global tube
radius, with kappa = |Gamma' x Gamma''|/|Gamma'|^3 and

    det DH = |Gamma'| [1 - q1 kappa_vector.N - q2 kappa_vector.B].

A round tube must have radius strictly below the curvature ceiling, but a
positive determinant does not exclude distant self-overlap. The second radius
covers that:

1. Fourier coefficient norm sums bound V >= |Gamma'| and A >= |Gamma''|.
2. On an initialization mesh of spacing h, v = min_sample |Gamma'| - A h/2 is
   a lower speed bound. The analogous Lipschitz bound for Gamma' x g checks
   guide transversality between samples.
3. Set delta = min(pi, v/A). On a tube mesh of spacing h_t < delta/2, D is the
   minimum distance between sampled axis pairs with cyclic parameter
   separation at least delta - h_t.
4. The returned radius is r_tube = max(0, min(v^2/(4 A), (D - V h_t)/2)).
5. For parameter separations below delta, the chord projected on the first
   tangent is at least v/2 times the separation, and two normal offsets of
   radius r cancel at most r A/v times that separation. Hence r < v^2/(4 A)
   excludes a collision.
6. For separations at least delta, the nearest mesh pair has distance at
   least D and the continuous chord at least D - V h_t, which excludes a
   collision when 2r is smaller.

This proves nonoverlap in exact arithmetic, modulo the identified 2 pi
endpoints. The curvature bound also keeps the Jacobian positive. Margins and
radii use ordinary floating point without outward rounding, so continuous
validity is a hypothesis until rounding is bounded. Status 0 means the diagnostic
was computed, not that the radius is positive. Status 1 means an invalid chart
or insufficient tube sampling. A tube is admitted only for
0 <= r < tube_radius. The quadratic pair scan and its O(samples) storage occur
only in this diagnostic. Each jet costs O(M_axis + M_guide) with fixed scratch
and no allocation.

**References for the chart tests** (`equilibrium_curve_chart_{circle,jets,tube,
periodic,invalid}`):

- the circle Gamma = 3(cos t, sin t, 0), g = e_z, which gives N = e_z,
  B = e_R and exactly the affine relabelling (R, Z, phi) = (3 + q2, q1, q3).
  FortSym proves the position and determinant identities, and all tensor
  entries through d3H are compared with the cylindrical chart.
- nine-point centred finite differences of an independent direct position
  formula at two step sizes on the closed toroidal helix
  Gamma = (3 + 0.2 cos 3t)e_R + 0.2 sin 3t e_z (nfp = 3), including a
  nonconstant guide, and on the lifted Gerono figure-8
  Gamma = (sin t, sin 2t, 0.3 cos t) (nfp = 1).
- the planar Gerono limit, which has exact inflections and zero global tube
  radius because its axis crosses.

These are schematic analytic geometries, not the
[Plunk et al. equilibrium](https://arxiv.org/abs/2411.16411).

## Discretisation

- Energy density, DX-gradient (9) and DX-Hessian (45) are FortSym leaves. The
  chain rule through the chart jet is a further leaf family
  (`ideal_point_gradient`, `ideal_point_hessian`, array wrappers `*_jets`):
  density, gradient and packed Hessian with respect to v = (q, Q), emitted
  from the same expression DAG by `gen/gen_ideal_map.f90`.
- The coefficient Hessian is assembled per cell by sum factorisation in three
  stages (`ideal_map_hessian`): the weighted point Hessians are contracted
  over the planes (DGEMMs per trig/dtrig pairing, map-level products `pphi`),
  then over the quadrature points with the nodal basis (two DGEMM families on
  the merged N, dN/ds1, dN/ds2 factors), then reduced by P and reflected. The
  point-loop assembly is the test oracle.
- Planes: N_phi = 3N + 1 by default for cylindrical charts, explicit for
  curve charts, trapezoidal in phi-hat. Gauss order 7 in the plane. The
  integrand is rational, so neither rule is exact.
- Fixed boundary: nu = 0 on boundary nodes for all modes.

### Relabelling gauge

Each node moves in the poloidal plane only along a fixed transversal
d_a = grad chi / |grad chi| (a VMEC-like fixed-angle gauge, omega in the role
of lambda), plus a global axis expansion T(chi) sum_j sigma_j P_j(y), with
T = 1 at the O-point and 0 at the edge and P_j the monomials of degree
<= k - 1 about the O-point node. Fixed transversals alone cannot translate
small surfaces, so without the axis expansion the map becomes cone-like at
the axis and loses order.

### Omega gauge

The n = 0 rigid rotation is pinned at one node. omega = f(chi) remains a
continuum null direction at n = 0 (b_pol . grad f(chi) = 0) and is discretely
near-null, with curvature ~ h^(2k). Treatments:

- Penalty (default). A small term, gauge_weight = 1e-4 of the largest
  physical omega stiffness,
  (w/2) int R^2 (det G grad chi . grad omega_0)^2 / det G,
  penalises the across-surface derivative. The physics never sees the surface
  function it selects.
- `gauge_hessian_only` keeps the form in the Hessian (regularisation of the
  near-null block) and removes it from energy and gradient, so the end point
  is the stationary point of W itself.
- `omega_elimination` (nested solve, ntor = 0 only). W is exactly quadratic in
  omega at fixed transversal dofs, because J does not depend on omega for the
  cylindrical chart at ntor = 0. Omega is eliminated by one undamped solve of
  the omega block at the start and at every trial point, and Newton runs on
  W_red(nu) = min_omega W without gauge form. With g_omega = 0 the
  full-system solve with right-hand side -g is the Schur-complement step, and
  damping and trust region act on nu only. `ideal_map_eliminate_omega`
  exposes W_red. An inner Newton for ntor > 0 converges only linearly, so
  ntor > 0 is rejected.

Under the penalty, the slow linear crawl of a diagonally damped Newton
iteration is this near-null omega block: the step is almost entirely omega
while the gradient is not.

At the discrete level omega = f(chi) is not a gauge: the discrete minimiser
uses it to absorb the P_k error of B_phi. Hard orthogonality to hat functions
of chi, or band constraints C^T du = 0 on omega_0 in a bordered KKT system,
therefore bias the solution and cost order.

In the nested solve, gauge directions are excluded from the unknowns rather
than damped:

1. Nested axis basis (`nested_axis_basis`). Of the 2 npoly axis fields only
   the 2K tangential harmonics (shift, elongation, triangularity) are kept.
   The near-normal fields, which nu duplicates, and the field-line slides
   g b_pol, g = T P (deg P <= K - 2), are removed.
2. Omega moments (`nested_omega_gauge`). Along the smooth near-nulls f of
   H_oo the minimiser omega* jitters with the roundoff of g_omega and sets a
   floor on the nu-gradient. Omega is therefore constrained by its L2 moments
   against the C1 partition of unity cos^2(pi/2 (L rho - l)),
   rho = (1 - T)^1/2, L = one per element layer, entered as Lagrange rows of
   the omega and Schur solves. The omega pin is released, since the moments
   exclude the constant. The moments are smooth functionals, so a smooth f
   restores them for any continuum minimiser. The gradient reported for omega
   is projected onto ker C^T. The constrained omega space is a different
   discrete gauge, so end points differ from the pinned ones at the
   discretisation level.

`gauge <k>` (`ideal_map_nested_slide_null_p{2,3}`) measures the W_red
curvature at the exact A3 map relative to an axis shift by Richardson second
differences. Slides g = T, T u1, T u2, the tangential r^2-translation and
omega f = T are discrete near-nulls whose curvature falls at high order under
refinement. The tangential translation and omega f = sin(2 pi T) are
physical.

Outer step (`nested_line_search`): damped Schur Newton direction d
(g.d >= 0 raises the damping), line search with Armijo 1e-4 and
g(t).d <= |g.d|/2, cubic interpolation in [0.1 t, 0.9 t]. Inside the roundoff
band of W the change is the trapezoid (g.d + g(t).d) t/2. Convergence is the
gradient tolerance only.

## Solver

Damped Newton (Levenberg--Marquardt, Hessian diagonal metric) on the reduced
(nu, omega, sigma) coefficients with the exact assembled Hessian (all Fourier
modes coupled), factorised by MUMPS LDL^T (nested dissection) when MILCA is
built with MUMPS, SuperLU LU otherwise. The CSR pattern is built once per map,
and `sparse_refactor` keeps the MUMPS analysis (the SuperLU column ordering)
across same-pattern refactorizations. Cell energies are summed serially and
MUMPS factors on one thread by default (`factor_threads`), so a solve is
independent of OMP_NUM_THREADS.

- Steps keep J > 0 at every quadrature point.
- The damped Hessian of every factored step must be positive definite
  (Cholesky, or the LDL^T inertia of the Krylov policy). Relabelling
  near-nulls make H itself slightly indefinite near the solution, and a step
  towards that saddle raises the damping instead. A pivoted LU of the
  indefinite matrix stalls.
- A step is accepted when W decreases beyond its roundoff band by at least a
  tenth of the predicted reduction g.s + s.H s/2. Inside the band, where the
  energy cannot rank steps, the trapezoidal energy change
  (g(x) + g(x + s)).s/2 must not be positive. A plain gradient-decrease test
  keeps the damping tiny, crawls linearly and stops at other points of the
  near-null valleys.
- A trust region caps the nodal displacement at 5% of the reference extent
  and omega at 1 rad per step, because the near-null directions carry large
  Newton components.
- Convergence: the reduced free gradient falls by 1e-6 (tests). Seed ladders
  stop at 1e-11 times the gradient of X0 = id on each mesh, which makes the
  end point path independent.

Parallel-only Levenberg--Marquardt (`parallel_damping`,
[comparators](relaxation-comparators.md) item 2). The near-null crawl
direction is v || B: the lowest generalized curvatures of
H v = lambda M_total v are 92-99.8 % parallel (v.M_par v). The trial matrix is
H + kappa_k M_par + mu diag(H) with

    M_par(u, v) = int (u.b)(v.b) dx,   u = DH dq,  b = B/|B|,
    kappa_k = parallel_damping min(1, |g|/g0) max diag H / max diag M_par,

(`ideal_map_parallel_mass`), so the extra damping vanishes with the gradient
(LM with mu ~ |g|). It cuts the trial-matrix condition number by orders of
magnitude against diagonal damping alone. Replacing the diagonal metric by the
parallel one fails, because the perpendicular floor then sets the damping of
the stiff modes, so M_par enters only as the additive term. Damped and
undamped solves can end at different local minima of the near-null valley,
both with positive lowest curvature, which differ at discretisation level.
The fixed-boundary
app sets `parallel_damping = 1e-2` (namelist input of the same name, 0
switches it off). `parallel_damping > 0` with `omega_elimination` is
`IDEAL_MAP_BAD_INPUT`.

### Matrix-free products and preconditioning

- `ideal_map_hvp` gives the reduced Hessian-vector product P^T H P d without
  the assembled matrix: the direction is evaluated on the toroidal planes,
  contracted with the same point Hessians (and the field-angle blocks of
  `hessian_angle`) at every quadrature point and plane, and projected back
  onto the Fourier coefficients, in O(nodes nphi) memory.
- `ideal_map_store_hessians` keeps the point Hessians of one state (78 values
  per quadrature point and plane, O(cells nq nphi)), so that a product is a
  pass of contractions.
- `milca_ideal_map_mode_pc` preconditions H by overlapping additive Schwarz
  in the toroidal number. Subdomain p holds the modes n = p and p + 1 with
  their exact couplings (a principal submatrix, positive definite where H
  is), each a 2D mesh matrix factored by Cholesky and weighted by
  1/sqrt(multiplicity) for symmetry. An axisymmetric state gives H^-1. A
  plane-averaged n-diagonal operator loses the phi-dependent near-null
  relabellings and is a weak preconditioner.
- `milca_ideal_map_krylov` runs deflated preconditioned CG (Saad et al. 2000)
  on H + mu |diag H|, recycling the Ritz vectors of the smallest Ritz values
  from the previous solve. The spectrum of the Schwarz-preconditioned
  operator is a broad band, not a few outliers, and its lower end moves down
  under refinement.

### Relabelling directions

`ideal_map_relabel_space` (position gauge) spans the displacements
f(rho) g(theta, phi) dX/dtheta with f = rho^k (1 - rho^2), k <= 3, and
g = cos, sin(m theta - n nfp phi). The energy slope along them is measured
relative to the slope along a radial expansion (1 - rho^2)(X - X_axis)
(`test/test_ideal_map_relabel.f90`). The reshuffles theta -> theta + f(rho)
are continuum nulls (slope falls with h). The theta-dependent family is not
(slope independent of h, a force). Only the reshuffles may be projected out
of a gradient norm, and the wider family serves as a coarse space.

## Nested seed (`src/mhd/ideal_seed.f90`)

`nested_seed_t` builds the frozen data from a boundary b(t), q(s), p(s) in
normalised poloidal flux s and the total toroidal flux Phi_edge (the MILCA 2D
prescribed-q inputs). The boundary is extended harmonically into the unit disk
(Fourier coefficients of b, kept above 1e-13 of the size), optionally with the
seed axis moved to a chosen centre. The labels

    chi = psi_axis (1 - |zeta|^2),
    b3 = 4 pi |psi_axis| q(s)/(R K(s)),   K(s) = int det DY/R dtheta,

distribute the toroidal flux like 1/R on each surface and are smooth at the
seed axis. A ray map y = c + rho (b(t) - c) is only C1 at c for a
non-circular boundary and leaves an error floor. `ideal_map_prolong`
initialises a finer map from a solved coarser one (grid sequencing, VMEC's ns
ladder).

Seed lessons:

- Reference for the seed path on A3: the smooth exact map X* = P(xi(y)) of
  the seed labels, P(xi) = (sqrt(R0^2 + 2 R0 a xi1), R0 a xi2/R)
  (`seeddiag 2`). Its P2 interpolant converges at order 3 independently of
  the quadrature degree, so map space, frozen data and quadrature are
  consistent, and an order deficit comes from the solved omega.
- With b3 uniform in the seed disk (1/det DY), the equilibrium needs omega of
  several radians. Its P_k error in B_phi, amplified by B_phi/B_pol, sets the
  surface error at order k. The 1/R distribution cuts omega to about 1 rad
  and restores order k + 1.
- The position gauge (full (q1, q2), omega = 0) is more accurate on pullback
  ladders but does not return from a nested seed, because redistributing the
  seed's toroidal flux within surfaces needs poloidal slides of order
  q R d(omega).
- The linear axis-expansion terms carry a tangential drift, but removing them
  restores the cone at the axis and loses the P3 order.
- Moving normal gauges (centroid or nodal normals), increments perpendicular
  to B per node (they cannot change omega by radians without huge poloidal
  slides) and an anchor (harmonic-map) regulariser (biased, since the
  physical omega is O(rad)) do not repair the seed.

## Verification (`test/test_ideal_map_axisymmetric.f90`)

Exact states: Solovev A3 (R0 = 6.2, a = R0/3, FF' = 0) and a shaped Solovev
(kappa 1.61, delta 0.18, FF' /= 0). The labels are the exact state pulled back
through an interior shift Y (Y = id on the LCFS, axis offset about 0.2 m), so
the seed X0 = id is not an equilibrium and the solver must return the axis and
surfaces. Gauge-invariant error: RMS of psi_exact(X(y)) - chi(y) over the
reference, divided by |psi_axis|. The same with MILCA's 2D fixed-boundary GS
solution psi_2D on the same mesh is the second oracle. The 2D forward solution
is much more accurate on the same mesh, so the 3D-vs-2D difference measures
the 3D discretisation error.

- `ideal_map_hessian_sum_factorisation_oracle`: P2/P3, toroidal truncations
  0/1/2 and the transversal, nested-axis and position-gauge bases, against the
  point-loop assembly (`test/support/ideal_map_hessian_oracle.f90`). The
  P4/P5/P6 companions `ideal_map_hessian_p{4,5,6}_oracle` use an eight-point
  synthetic circular contour and truncations 0/2 with the same bases. Gates:
  1e-12 largest-entry-relative matrix agreement, exact stored symmetry, CSR
  identity, mixed-block actions, and the full-coupling Hessian action against
  centred gradient differences. Loop and chart-chain assembly share energy
  leaves, mesh data and quadrature, so agreement does not certify those
  inputs, continuum error or nonlinear convergence.
- `ideal_map_derivatives_and_rotation_null`: generated gradient against
  central differences of W and reduced Hessian against differences of the
  reduced gradient, at N = 0 and N = 1 (nfp = 3). Rigid rotation is a null
  to roundoff.
- `ideal_map_hvp`: matrix-free product against the assembled matrix to
  1e-12. `ideal_map_mode_pc`: Schwarz preconditioner equals H^-1 for an
  axisymmetric state. `reduced`: g_omega after elimination, W_red gradient
  against differences and the Schur complement.
- `ideal_map_n0_solovev_a3_p{2,3}`, `ideal_map_n0_shaped_solovev_p{2,3}`:
  three-mesh ladders with observed order >= k + 1 - 0.4 against the exact
  flux and against the 2D solution.
- `ideal_map_n3_leakage`: N = 1, nfp = 3, seed with an n = 3 interior
  perturbation and axisymmetric boundary. Map coefficients with n /= 0 are not
  gauge invariant (relabelling along B), so the test measures the
  phi-variation of the surface defect. It must fall below the axisymmetric
  defect and decrease under refinement, and the total energy must equal the
  N = 0 energy to 1e-8. The variation converges at low order because the
  near-null relabelling gauge sets its pattern.
- `ideal_map_n0_seed_return_{a3_p2,a3_p3,shaped_p2}`: nested seed from the
  exact boundary, q(s), p(s) and Phi_edge, seed axis 0.19 m (A3) and 0.38 m
  (shaped) from the magnetic axis, grid-sequenced ladders. Gates: return to
  1e-3 of the seed error and order k + 1. A3 P3 uses gauge weight 1e-2 and
  initial damping 1e-6.
- `ideal_map_parallel_mass`: M_par against a direct quadrature of
  (u_i.b)(u_j.b) from finite-difference displacements.
  `ideal_map_parallel_damping_p2`: the eight lowest curvatures are at least
  90 % parallel, kappa_k decays below 1e-3 of its initial scale, and the
  exact-flux error stays within 5 % of the undamped baseline.
- The shaped P6 exact-flux ladder uses 8/16/32 boundary segments with the
  finest-pair order gate 6.6 and a hundredfold seed-error reduction.
- `ideal_map_n0_normalised_residual_a3_p2`: the weak residual of
  equilibrium-core D3 (`ideal_map_residual`), R[xi] = -dW[xi] for every basis
  displacement (dR, dZ, R d omega), in the dual L2(V) norm through the
  consistent mass, times (A_ref/pi)^1/2, divided by sigma |V|^1/2 with
  sigma = <|B - F_vac/R e_phi|^2>/mu0 + <p>. The exact interpolant converges
  at order k - 1 (an L2 force), the discrete solution at order k. The
  solution is stationary in the gauge space only, so the tangential
  components stay at discretisation level.
