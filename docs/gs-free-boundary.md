# Free-boundary Grad-Shafranov: refit loop and `gs_free`

The formulation (FEM-BEM coupling on a fixed curve Gamma_c, cut-cell source
with exact interface Jacobian, Newton on the coupled operator) is in
`milca_gs_coupling` and `milca_gs_free_boundary`. The coil-current inverse is
`milca_gs_coil_inverse`. Units are m, A and Wb/rad, and the flux is absolute
with psi = 0 on the symmetry axis.

## Refit loop

`gs_fb_refit_solve` (`src/equilibrium/gs_free_boundary.f90`):

1. Newton on the given mesh (`gs_fb_newton`).
2. Distance of the Gamma_p chain from the computed boundary,
   `max_j |psi - psi_b| / |grad psi|` at the chain points, in units of the chain
   spacing h (`gs_fb_chain_movement`). Stop when it is below `tolerance` (1e-3).
3. Otherwise `gs_fb_refit_mesh`: trace {psi = psi_b} around the axis along rays,
   resample at equal arc length, project onto the curve (Newton along grad psi),
   rebuild the two-loop mesh (same Gamma_c, order and curvature, the chain as
   curved P2/P3 edges), interpolate psi onto the new nodes, re-solve.
4. The chain cannot follow the boundary closer than the flux discretisation error.
   If a refit does not reduce the distance below `contraction` (0.7) times the
   previous one, the loop ends and reports `stagnated`. Exhausting `max_refits`
   while still contracting returns `GS_FB_REFIT_NOT_CONVERGED` with a valid solution.

The boundary is traced along rays from the axis, so the plasma must be star-shaped
about the axis. A mesh-dependent psi-independent load (`sys%extra_load`, used by
manufactured tests) is rebuilt through the `extra_cb` callback after each mesh change.
With a coil-current fit each pass solves, fits the currents and refits the mesh
onto the new boundary until the chain is within `refit_tolerance` h, rebuilding
the model on every mesh. Fit constraints are `isoflux_pair`, `xpoint_br`,
`xpoint_bz`, `psi_point`, `isoflux_lcfs` and `psi_bound` (defined in
`gs_coil_inverse`), circuit limits come from the coil table, and
`tie_a(k) = tie_b(k)` ties two circuit currents.

A fit whose line search stalls keeps its last accepted equilibrium and reports
`fit_status = 6`. The scaled residuals `fit_residual` decide whether it is
usable. With `continuation_steps = n` the row targets move in n steps from
their values t_0 on the start equilibrium to the requested t,

    t_k = t_0 + (k/n) (t - t_0),   k = 1, ..., n,

each step a fit with mesh refits warm-started from the previous one. A
large change of the coil currents in one Gauss-Newton step otherwise moves
the plasma through configurations where the forward Newton solve fails.

Start flux: `seed_file` (a rectangular map), `seed_mesh_file` (the mesh file
of an earlier solve on the same Gamma_c, whose flux is measured from its
boundary and regains its constant in the first Newton step), or `seed_current` I_s, the coil
flux plus I_s spread uniformly over `plasma_ellipse` on 10 x 24 filaments of
5 cm radius. Without one of them the seed is a Gaussian of `seed_amplitude`.

On a fixed mesh the functionals that depend on the cut (psi_b, Ip, boundary
position) lose their convergence order, and the refit restores it. Flux probes
away from the boundary keep their order on both meshes. A manufactured case
whose nodal load subtracts the source of the interpolated exact flux cannot
show this, because the subtraction cancels the jump on any mesh.

### Separatrix tracing

`gs_fb_trace_lcfs` reuses the level finder's cell-polynomial Newton search
on grad psi and negative Hessian determinant to locate saddles at psi_b.
Its optional output `xpoints(2, :)` returns those bounding X-points, and the
returned chain includes their exact represented positions. Regular limited
contours use the fixed-step ray and normal-projection path.

For diverted contours, each X-point radius is a mandatory ray-march event.
A change from negative to positive radial derivative brackets a local minimum.
FortNum polishes that minimum before bracketing the first flux crossing.
This resolves narrow vacuum wedges that a fixed step can skip into the private
flux region. Rays through a bounding saddle end at the saddle. Arc-length
resampling retains the corners, and radial polishing preserves the
axis-connected branch near them. The contour must still be star-shaped.
The generated signed gap and directional derivative have JVP/VJP leaves.
Contour derivatives at topology changes and continuous bounds are unavailable.

Reference: the Cerfon–Freidberg double-null Solov'ev polynomial

    psi = (R^2-1)^2 + (5/4-R^2) Z^2

has X-points `(sqrt(5)/2, +/-1/sqrt(2))` with psi_X = 1/16
(`gs_free_boundary_separatrix_solovev`). A reflected mesh preserves both
saddle levels.

### Faces on the boundary and slivers

On a fitted mesh the nodes of a chain edge have psi = psi_b up to rounding. In
`gs_fb_evaluate`, a face of a plasma cell whose nodes all satisfy
`|psi - psi_b| <= face_tolerance |psi_a - psi_b|` (default 1e-10) is snapped to
exactly psi_b in the level-cut input (`cell_psi` of `gs_cubic_load`). This removes
the rounding-level slivers on both sides. The cell is then assigned by the sign of
psi - psi_b at its centroid. On the plasma side it keeps the face as its boundary,
and the Jacobian receives the face interface term

    sigma int_face f_edge v_i v_j / |grad psi| dl

with the gradient of the plasma cell. On the vacuum side the cell leaves the
plasma. A cell that is zero at its centroid counts as vacuum. Faces beyond the
tolerance take the ordinary cut path. With the face term the source is
continuous in the chain-node shift and its derivative matches a one-sided
finite difference (`test_gs_fb_refit`).

## Error estimates

`src/equilibrium/gs_majorant.f90`. Energy norm
`|||v|||^2 = int |grad v|^2/R dA + <S v,v>`. For the frozen problem
`a(psi,v)+<S psi,v>=(f,v)+<g,v>` and every conforming H(div) flux sigma,

    |||psi-psi_h||| <= D + B + N,
    D = ||sqrt(R)(sigma-grad psi_h/R)||,
    B = source_oscillation + C_F ||div sigma+Pi_p f||,
    N = ||sigma.n+S psi_h-g||_{S^-1}.

The continuous residual identity is checked by FortSym identities. Recovery
uses FortFEM's mapped RT vertex patches. Boundary flux moments are free
reconstruction unknowns, and their Piola-transformed traces enter N. This
admits arbitrary boundary loads without assuming homogeneous Dirichlet data.
Affine cells use local mean-free source bounds, curved cells the coupled
Friedrichs constant.

The estimate is practical: S and its inverse norm come from a refined reference
BEM, the coupled Friedrichs constant is estimated, and integrals use ordinary
quadrature. N tests the residual only against the finite reference trace space.
A nonzero full-trace residual can annihilate that space, so increasing the
reference panel count supplies no upper bound on the omitted part, and
`gs_coupled_majorant_t%exterior_status` is `unavailable-bem-remainder`
independently of the nonlinear stability status.

FortFEM's `bem_residual_factor` and `bem_residual_energy` quantify flux
enrichment on a common curve. For single-layer matrix V_h and residual
`r_h=b_h-V_h lambda_H` the diagnostic is `sqrt(r_h^T V_h^-1 r_h)`, the V_h
energy of the enriched Galerkin flux correction. With exact continuous
operators it is a lower bound on the omitted flux error, so it is not added to
M0 as an upper bound. A Fourier example with zero restricted residual and
nonzero error shows that no continuous BEM remainder follows from it.

Nonlinear free boundary (`gs_fb_majorant`): M0 is the frozen-source majorant at
psi_h (law in the plasma cells where s < 1, plus a pointwise forcing that must
match `sys%extra_load`). beta is the smallest singular value of J in the energy
pairing (`gs_fb_inf_sup`, power iteration on J^-1 A J^-T A, which approaches
1/beta^2 from below). The bound |||e||| <~ M0/beta is first order.

Goals (`gs_coupled_goal`): Q(psi) = int q psi + <q_b, psi> lies in
Q(psi_h) + rho +- M_psi M_z for the frozen problem, with M_z the adjoint
majorant. The Ip goal is Ampere on Gamma_c (`gs_coupled_ip_moments`,
z = 1/mu0 is exact). For the nonlinear solution `gs_fb_goal` returns
|||z_h||| M0 with J^T z_h = Q' (first order). `gs_coil_current_bounds`
propagates row bounds b_i to

    |dI_k| <= sum_i |(H^-1 D^T)_ki| b_i

on the free set, attained by the sign vector.

A guaranteed continuous lower stability bound is unavailable for this
normalized formulation. Its Jacobian contains the point-value functionals
`g_a` and `g_b`. Point evaluation is unbounded in the two-dimensional H1 energy
space: a logarithmic spike, constant inside radius epsilon and proportional to
`log(1/r)/sqrt(log(1/epsilon))` outside, has bounded gradient norm but an
unbounded centre value. An enclosed eigenvalue of the discrete Jacobian
therefore cannot establish the continuous operator bound. Replacing beta or
asserting nonlinear product goal bands needs a function-space/regularity
argument or bounded flux-level functionals, a continuous FEM-BEM remainder and
a nonlinear neighbourhood theorem. The fixed-Dirichlet absolute-flux
coercivity bound does not apply to this model.

`gs_free` reports the estimate of its final psi through `gs_fb_certifier_t` as
`majorant` (M0/beta), `majorant_frozen` (M0), `majorant_stability` (beta),
`majorant_flux` (D), `majorant_balance` (B) and `majorant_interface` (N).

## Large-aspect-ratio reference

Circular plasma, a = 0.5 m, R0 = a/eps, uniform vertical field from a ring pair at
(3 R0, +-1.5 R0) (`test_gs_fb_large_aspect`). The Shafranov vertical field

    B_v = mu0 Ip/(4 pi R_g) (ln(8 R_g/a_g) + beta_p + l_i/2 - 3/2),

from the measured boundary centre R_g, half width a_g, beta_p and l_i, must
match the coil field at (R_g, 0) with a relative mismatch of order eps^2. A
quadrupole with current of the sign of Ip raises the elongation, the opposite
sign lowers it.

## Linear algebra and tangents

- The Gamma_c Steklov operator is cached per curve (`gs_coupling_steklov`,
  keyed on the bitwise BEM trace nodes) and shared with the majorant
  estimator. A refit that enters the same curve at another panel is
  relabelled, not reassembled.
- The indefinite J0 = A - M (symmetric, checked at run time) uses FortSparse
  pivoted LDL^T with AMD ordering, an asymmetric J0 general LU.
  `MILCA_FB_SOLVER=lu` selects general LU, `MILCA_FB_ORDERING=nd` nested
  dissection. Circuit sensitivities use one block solve. A factor owns
  mutable solve/refinement workspaces and cannot be shared by concurrent
  calls.
- `gs_fb_law_tangent` gives the implicit tangent of a converged state along
  profile-law coefficient directions: one factor of J at the state and one
  block solve J dpsi = b(psi; dlaw), with the envelope tangents of psi_a and
  psi_b and mu0 dIp = 1^T b(psi; dlaw) + 1^T (A - J) dpsi
  (`gs_free_boundary_law_tangent_finite_differences`).

## Spline O-grid solver (`gs_spline_free`)

`milca_gs_spline` solves the same problem on FortFEM's block-structured
spline spaces instead of P2/P3 triangles. The unknown ψ lives on an O-grid
whose core blocks are the plasma and whose periodic annulus up to the wall
is vacuum, so the blocks follow the plasma boundary Γ_p and the law sources
never cut a cell. The weak form of Δ*ψ = −R f is the stationary point of

    E(psi) = int [ |grad psi|^2/(2 R) - f psi ] dR dZ,

and the wall couples ψ to the coil fluxes and to the exterior by FortFEM's
axisymmetric Steklov–Poincaré operator (`gs_spline_vacuum_setup`,
`gs_spline_newton_free`). The application `gs_spline_free` moves Γ_p after
each Newton solve onto the contour ψ = ψ_b, ψ_b the mean of ψ at the target
points, until Γ_p moves less than `move_tolerance` (ALE: the mesh moves by
its own update, never as a physical unknown). Tests:
`gs_spline_solovev_rate` (Dirichlet Solov'ev and law kernel at order p + 1
= 4 for degree 3) and `gs_spline_free_boundary_coupling` (coil-only and
plasma-plus-coil fluxes at order 4, the nonlinear free-boundary Newton equal
to the linear solve to roundoff). No test runs the application itself.

## Flux-surface readback

`read_gs_equilibrium` (`milca_gs_readback`) with `psi_bound` and `plasma_cell`
reads back on the sub-mesh of the plasma cells with the flux measured from
psi_b. The contour code then gives q and the toroidal flux

    Phi = contour integral of F |dpsi| / (R |grad psi|)

up to the cut level, with s the normalised poloidal flux (0 on the axis, 1 on
the boundary) and s_tor the normalised toroidal flux. The volume is 2 pi times the plasma current of a
unit-dp/dpsi law on the same cut cells. Field evaluation uses B_T = F/R with F
from the law inside the plasma and the vacuum F_edge outside.

## FreeGS comparison

`gs_free_boundary_freegs_public_parity` solves the physical case of
[FreeGS 0.8.2's 01-freeboundary.py](https://github.com/freegs-plasma/freegs/blob/8b838c1df162ca770a6937ac79d8c73e8f10a53b/01-freeboundary.py)
(LGPL-3.0-or-later): TestTokamak with two shaped coils and two point coils,
200 kA, 1 kPa axis pressure, vacuum F = 2 T m, and ConstrainPaxisIp with
alpha_m = 1, alpha_n = 2 and Raxis = 1 m. The coil table carries the shaped
coils' weighted polygon-quadrature filaments. MILCA fixes the FreeGS coil
currents and solves both profile amplitudes for the same pressure/current
constraints with FortNum's multiroot driver and the two-by-two Jacobian from
`gs_fb_law_tangent`. The cubic law represents `(1-s)^2` exactly. Both codes use
the lower X-point boundary with limiter checks disabled. MILCA uses curved P3
meshes with a FEM-BEM vacuum interface that encloses the plasma and excludes
all coils. A small reference grid selects the branch and seeds Newton, and its
flux is never a boundary condition. FreeGS runs on 65/129/257 square grids
over R = [0.1, 2], Z = [-1, 1] at fourth order with Picard rtol = 1e-9 and
atol = 1e-12. FreeGS's positive q
is compared with minus MILCA's signed COCOS-3 q. The integral definitions
follow FreeGS `poloidalBeta` and `internalInductance2`:

    beta_p = 2 mu0 integral(p dV) / integral(Bp^2 dV),
    li2    = 2 integral(Bp^2 dV) / (mu0^2 R_axis Ip^2).

Acceptance: each discrepancy is below twice the sum of the larger adjacent
FreeGS grid change, the readback-refinement indicator and the MILCA mesh
difference, plus a 1e-8 relative roundoff floor. For critical points the grid
indicator is at least the root-polishing defect. Every budget is below 1% of
the observable scale, or 5 mm for positions. LCFS flux-gap budgets include the
FreeGS boundary-root defect separately from contour interpolation. The current
and pressure constraints have their own residual gates. The traced MILCA LCFS
is compared with the FreeGS boundary samples in distance and in distance times
the local flux-gradient magnitude. The reference uses FreeGS's direct-Green
`freeBoundary`. The comparison qualifies this physical case at empirical
refinement budgets, with continuous bounds unavailable, and not a cold start,
the coil-current inverse or other machines.

Limitations of FreeGS 0.8.2:

- The Hagenow boundary method (`freegs/boundary.py`) evaluates its integral
  1 cm outside the domain and assigns it to the boundary. The offset does not
  shrink under grid refinement, so Hagenow and direct-Green results differ
  beyond grid error.
- Critical-point search stops at the fixed floor `Bp^2 < 1e-6`
  (`freegs/critical.py`), which displaces X-points by millimetres on a
  257-point grid.
