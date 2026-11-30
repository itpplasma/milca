# Energy-criterion island seeding

Item 4 of the [relaxation comparators](relaxation-comparators.md#algorithms-to-adopt).
Module `src/mhd/island_seed.f90` (`milca_island_seed`), generated leaves
`src/generated/milca_island_seed_leaves.f90` from `gen/gen_island_seed.f90`.
The seeding is opt-in.

## Seed construction

`island_seed(field, options, report, potentials)` acts on an NN1 state
([free-B lane](equilibrium-nonnested.md)): an axisymmetric background in mode
0 plus any n > 0 modes, for example a converged nested state with shielding
currents. For every coprime (m, n) with 1 <= n <= `n_max` (default: all modes
of the field) and 1 <= |m| <= `m_max` it finds the circles where the background
rotational transform equals n/m. For each one it builds two seed potentials

    dA = alpha((r - r_mn)/w) B0/|B0| {cos, sin}(m theta - n phi),
    alpha(xi) = (1 - xi^2)^2,  w = min(1/|m|, r_mn - r_inner, r_outer - r_mn),

with r in units of the radial scale. Each potential is projected into V1 with
zero boundary trace and moved to the R A_phi = 0 gauge by subtracting
grad_n(a/(i n)), which leaves its curl exactly unchanged. The magnetic energy
W = int |B|^2/(2 mu0) is exactly quadratic in the seed amplitudes a:

    W(B + sum a_i curl dA_i) = W(B) + a.g + a.G a/2,
    g_i = <J, dA_i> = (curl dA_i, B)/mu0,   G_ij = (curl dA_i, curl dA_j)/mu0,

and the seed is a* = -G^{-1} g, solved by dense Cholesky. G couples seeds
only within the same n. The state's V2 modes and, if given, the caller's gauge
potentials are updated in place, so `nn_solve` or `relax_run` can continue
from the seeded state. `island_resonances` returns the resonances without
seeding.

For each chain the report gives r_mn, iota, d iota/dr, the support, the
resonant radial-field amplitude dB^r before and after seeding, the O-point
angle at phi = 0, and the pendulum width

    w_mn = 4 sqrt(R dB^r / (|m| |d iota/dr| B_phi)),

where R is the metric radius (R0 of the axis, or the cylinder radius) and
B_phi is averaged on the circle. This is the separatrix width of
H = m iota' x^2/2 - (R dB^r/B_phi) sin(chi + phase), chi = m theta - n phi,
a large-aspect-ratio, single-harmonic estimate. It is asymptotic in the island
width, so its ratio to the traced width tends to 1 as dB^r decreases.

## Numerical choices

- iota = 1/<dphi/dtheta> and dB^r are computed on geometric circles about
  `field%centre`. The background must therefore have nearly circular nested
  surfaces. The largest background B_r/B_theta on each resonant circle is
  reported as `circularity`.
- The circle mean uses Gauss-Legendre rules on arcs split where the circle
  crosses element edges. Represented fields are only piecewise smooth along a
  circle, and a uniform rule across their jumps converges at first order.
- d iota/dr is a least-squares slope over 17 points in a window of at least
  two ring intervals. The represented iota oscillates on the element scale, so
  a central difference is inaccurate.
- Resonances inside half the first ring of a disc are not seeded, because
  the axis cells do not resolve iota.
- A purely axisymmetric state gives g = 0 for every n > 0 seed by Fourier
  orthogonality, so it is never seeded. Seeding acts only on the resonant
  n > 0 content of the state.

The pointwise kernels (`circle_rotation`, `seed_potential`, `pendulum_width`)
are FortSym leaves with JVP/VJP. `circle_rotation` also supplies the poloidal
and radial field components of the diagnostics (at unit metric).

Resonances in range that cannot be seeded (no radial support next to the axis
or a boundary, or no window for d iota/dr) are counted in
`seed_report_t%skipped` and the optional `skipped` of `island_resonances`.
The width diagnostics run before the state is changed. If one fails,
`island_seed` returns status 1 with the field and the caller's potentials
unchanged.

## Reference case

A periodic cylinder with R0 = 3, radius 1, B_z = 1, P2 FEEC and P2 geometry,
modes 0..1. The nested background has iota(r) = 0.4 + (0.1/0.5625) r^2, so the
only resonance with m <= 4 is q = 2 at r = 3/4 with iota' = 4/15, placed on a
mesh ring. The n = 1 boundary trace is B = grad psi x e_z with
psi = (eps/2) (x - i y)^2. The relaxed state is the vacuum mode, which has a
q = 2 island. The independent nested reference is the shielded minimiser: the
least energy with the same trace and zero resonant B^r on r = 3/4, obtained
with one Lagrange multiplier. Properties of this case:

- W(seeded) >= W(vacuum), because the relaxed vacuum mode minimises W at the
  given trace.
- The seed is linear in the trace and the pendulum width is linear in
  sqrt(dB^r), so eps/4 halves the predicted width exactly. The traced width
  follows the sqrt(dB^r) scaling only asymptotically.
- The traced width is the radial extent, on the phi = 0 O-point ray, of field
  lines whose helical angle librates.
- The NN1 problem is linear, so a Newton solve returns the vacuum from any
  start. The hand-off only checks that the seed is an admissible initial guess.
- An axisymmetric resonant state gives g = 0 and a* = 0 exactly.
- The prescribed iota profile carries a current that is not force-free, so an
  ideal relaxation from the seeded state also relaxes the background.

The shielding sheet must lie on element edges. A sheet on the represented
resonance circle cuts through elements, is not resolved, and g does not
converge under refinement.

## Limits

- Model: the magnetic energy only, as in the NN1 vacuum restriction. No
  pressure term, and no helicity or flux constraint enters the quadratic
  model (the seed has zero boundary trace, so fluxes through the boundary are
  unchanged).
- The seed space has two functions per chain, so the seeded resonant field is
  a fraction of the relaxed one, consistent with W(seeded) >= W(vacuum).
- Geometric circles and theta, not straight-field-line coordinates. Shaped
  or strongly shifted backgrounds need flux-surface coordinates first.
- Overlapping chains (Chirikov) are not detected. Widths are reported, but
  nothing limits the amplitudes.
- No certificate: all numbers are candidate diagnostics.
- Only the pointwise leaves have JVP/VJP. The seed a* = -G^{-1} g, the
  resonance radii (bisection roots of iota) and the widths have no
  sensitivities with respect to the state, the mesh or the options. Their
  equation-level tangent is G da = -dg - dG a* at fixed r_mn, plus the
  implicit root derivative dr_mn = -d iota / iota'. Without it the seed is a
  nondifferentiable initial guess for the relaxations, which own the
  derivatives of their stationary states.
