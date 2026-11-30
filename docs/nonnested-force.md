# Projected force, harmonic deflation and the residual floor

Code: `milca_nonnested_force` (`src/mhd/nonnested_force.f90`) and
`equilibrium_residual_floor` (`src/equilibrium/equilibrium_harness.f90`).
These are items 3 and 5 of
[relaxation comparators](relaxation-comparators.md#algorithms-to-adopt).

## Force

The force of a state on the NN1 real-Fourier complex is the projection
P(J x B) of J x B onto the velocities u in V2_0 (RT x DG with zero normal
trace, all Fourier blocks) with div u = 0. P removes every gradient, so
P(J x B - grad p) = P(J x B): the pressure is the multiplier and need not be
supplied. This is the force measure of the MRX relaxation (arXiv:2510.26986,
Leray projection with an incompressible multiplier pressure). Two discrete
forms of the same projection exist:

- Leray (mixed): [M2 D^T 0; D 0 l; 0 l^T 0] (u, phi, mu) = (F, 0, 0), with
  F = <V2, J x B>, D the metric-free coefficient divergence V2 -> V3 and l
  the n = 0 integral functional that removes the constant from ker D^T on
  V2_0.
- Potential velocity: u = C psi + sum_j <F, h_j> h_j with K psi = C^T F on
  V1_0, K = C^T M2 C, i.e. curl (curl curl)^-1 curl (J x B) + <J x B, h> h.
  K is singular (gradients, and in a shell the relative harmonic 1-form). The
  solve is deflated by the gauge multiplier lambda in V0_0,
  [K M1 G; G^T M1 0] (psi, lambda) = (C^T F, 0), so psi is M1-orthogonal to
  ker K, and a right-hand side with kernel content returns the same psi with
  its kernel part reported.

On the exact complex ker D in V2_0 = C V1_0 + H, so both forms are the same
M2-orthogonal projection. They agree to solver roundoff, and D u = 0 holds as
a matrix identity for the potential form. The potential form is the cheaper
one.

Harmonic 2-forms are computed per geometry (`nf_prepare`): always the toroidal
class (an n = 0 DG field with toroidal flux), and in a shell (`inner` wall
nodes) also the poloidal class C a_in with a = R A_phi = 1 on the inner wall.
Each candidate g becomes h = g - C psi(g) (the discrete Hodge projection) and
is M2-orthonormalised. The shell's relative harmonic 1-form G phi_in is
deflated by tying the n = 0 multipliers of the inner wall to one unknown, the
NN2 floating-conductor tie. `nf_deflate` removes the harmonic part of any V2
vector. `nf_potential_solve` is the deflated singular curl-curl solve.
`divergence_blocks` applies FortFEM's block rule to `fs%div` because FortFEM
has no Fourier-block divergence.

## Current

`nf_lorentz_load` has two discrete currents. The default strong current is
J = C B1 in V2, with B1 the full-V1 L2 projection of B without boundary
condition. It has no wall layer and converges at order k - 1. `dual = .true.`
selects J = M1^-1 (C^T M2 B + f_vac C^T <V2, e_phi/R>) in V1_0, the FEEC curl*
of the metriplectic relaxation. Its zero tangential trace forces J to zero at
the wall. Where n x B /= 0 there, this leaves an O(1) layer of width h, and
P(J x B) decreases only like h^1/2. This wall artefact would mask real
current-sheet floors, so the force measure uses the strong current. J x B and
|J|^2 |B|^2 come from the generated `lorentz_force` leaf
(`gen/gen_metriplectic.f90`, with primal/JVP/VJP and the orthogonality and
Lagrange identities proved at generation). The force is normalised as
|P(J x B)|_M2 / <|J|^2 |B|^2>^1/2.

## Exact references

The manufactured load f = grad phi + curl w + 12 e_phi/R with
w = p(R, Z)(0, 1 + 0.3 cos phi, 0.4 sin phi) and p = 0 on the wall has the
exact projection P f = curl w + 12 e_phi/R. A pure gradient load has
P grad phi = 0. The harmonic part of J x B, the net toroidal force, vanishes
on axisymmetric states. The vacuum field with a = R^2 and toroidal field F/R
has zero force.

## Convergence order on curved flux meshes

On axis-containing Solov'ev flux meshes the projected force converges below
order k, while on an annulus without axis it reaches k. The M2 best
approximation of P f converges at the same reduced rate, so neither the space
nor the projection causes the deficit. The lagging error is concentrated where
`flux_mesh_build` blends straight and curved geometry (`curvature_weight`) and
keeps a fixed angular core. Piola-mapped H(div) spaces need asymptotically
affine element maps for optimal L2 approximation (Arnold, Boffi and Falk,
SIAM J. Numer. Anal. 42 (2005) 2429, for non-affine maps, and Bernardi, SIAM J.
Numer. Anal. 26 (1989) 1212, for curved elements). The blended maps meet these
conditions only asymptotically, with a large constant. Disk ladders therefore
show a pre-asymptotic order.

## Residual floor

`equilibrium_residual_floor(residuals, ratio, norm, report)` records the
observed orders log(r_(i-1)/r_i)/log(ratio) of a refinement ladder. It reports
`decreasing`, or `floor` with the finest residual when some refinement reduces
the residual by less than ratio^-min_order (min_order 1/2 by default).
`write_residual_floor` prints the report. A floor is reported, not chased.

A tangential discontinuity of B_z on a cylinder (J x B = -grad B_z^2/2 in the
continuum, a current sheet balanced by a pressure jump) produces a floor,
while a smooth B_z(r) decreases. The dual current's h^1/2 wall layer is also
flagged as a floor. It is a boundary artefact of J in V1_0, not physics, and
the strong current removes it.
