# Direct flux map: the ideal model as a map into the flux disc

One of the two discretisations of the ideal model in
[equilibrium-roadmap.md](equilibrium-roadmap.md). The unknown is the direct
map u from physical space to a model torus in which the field is fixed by
the profiles alone. The other discretisation, the Lagrangian map, solves for
the inverse map X from flux coordinates to space, the unknown of VMEC
(Hirshman and Whitson 1983), GVEC and DESC. The direct map is the inverse
of VMEC's unknown. Its polar form, the pair (χ, g) with axis unknowns of
the label plan (`docs/eulerian-label-plan.md` at ea0fea7e), is superseded.

The section is discretised by splines on a disc O-grid, the toroidal
direction by a trigonometric basis. Section 6 gives the spline-Fourier
discretisation on a chart, `direction = 'direct'` of `nested_equilibrium`.

Against the inverse map, the direct map has a mesh fixed in physical space
(no chart or shell folds), a gauge reduced to θ* → θ* + k(s) where the
inverse map can relabel the poloidal angle by any function, and an energy
density polynomial in u and ∇u where the inverse map divides by the
Jacobian. Its costs are guide-field locking (section 3), the exact wall
condition (section 2) and one inversion of u per point for surface targets.
The spline-Fourier discretisation gives up the fixed mesh: u lives on a
chart, whose boundary coefficients move in free boundary.

## 1. Formulation

Model torus: the unit disc times a circle, with Cartesian disc coordinates
(x, y), s = x² + y² the normalised flux label and ζ the toroidal angle. On it
the profiles define a closed 2-form,

    β = (Φ'(s)/π) dx∧dy + ψ'(s) dζ∧ds,

Φ the toroidal flux inside s and 2πψ the poloidal flux (ψ' = ι Φ'/(2π)). The
unknown is the map u = (x, y) from the plasma volume Ω to the disc. ζ is a
given closed form of the toroidal class, not an unknown. The field is the
pullback of β,

    B = (Φ'(s)/π) ∇x×∇y + ψ'(s) ∇ζ×∇s,   s = x² + y²,                  (1)

    W[u] = ∫_Ω |B|²/2 dV − ∫_Ω p(s) dV.                                  (2)

By construction, for every u:

- ∇·B = 0 (the pullback of a closed form is closed);
- B·∇s = 0, so the level sets of s are magnetic surfaces;
- the fluxes and ι(s) are those of β, provided u maps the wall onto the unit
  circle with winding number one;
- the magnetic axis is the zero of u. It is a result, not an unknown, and the
  mesh need not know where it is.

Orientation: u runs counter-clockwise in (R, Z), ι > 0 and ζ = φ. The
energy fixes it: under ι → κι, W(κ) has its minimum near κ = 1.

(1) is polynomial in u and ∇u apart from the profiles: no winding form, no
1/ρ terms and no special quadrature. VMEC, GVEC and DESC solve for the
inverse map (flux coordinates → space). (1) is the direct map on a mesh in
physical space.

Relation to the label lane. With polar coordinates of the disc, x = √s cos θ*,
y = √s sin θ*, (1) is B = (Φ'/2π) ∇s×∇θ* + ψ' ∇ζ×∇s: the Clebsch form of the
label plan with χ = s and θ* = θ − g/F' the straight-field-line angle
(Kruskal and Kulsrud 1958). (χ, g) are the polar coordinates of the same
map, and the constructions of the label lane are artefacts of the polar
singularity: the axis X as an unknown with multipliers for χ(X) = 0 and
∇χ(X) = 0, the winding form about X and its polar quadrature, the frame
H^(1/2) (the linearisation of u at the axis), the adapted forms
θ ← θ − g/F', and the mesh tied to X.

Gauge. A rotation of each flux circle, θ* → θ* + k(s), leaves β and B
unchanged (the gauge g → g + k(χ) of the label lane). The choice of ζ is a
further freedom, fixed by giving ζ. Of this family the discrete energy keeps
one exact symmetry, the rigid rotation k = const, removed by a moment
constraint (section 5).

Variations. δu = −ξ·∇u for a displacement ξ. The component of ξ along B
drops out, so δu and ξ_⊥ correspond one to one, and stable equilibria are
minima of W at fixed profiles (pressure as a function of the label). The
Hessian of W in u is therefore expected to be the ideal δW at γ = 0 (not
derived).

Axisymmetry. With ζ = φ and (x, y) functions of (R, Z):

    B_φ = τ(s) (x_R y_Z − x_Z y_R),  τ = Φ'/π,
    B_pol = ψ'(s) ∇s×∇φ,
    W = 2π ∫ [B_φ²/2 + |B_pol|²/2 − p(s)] R dR dZ.

## 2. Wall condition

On the wall |u| = 1. Imposed at nodes only, the image of the wall cuts
chords of the unit circle, the toroidal flux inside the image is smaller
than Φ, and it shrinks further whenever that lowers the energy, down to the
collapse of the map to a point of the circle (B = 0, W = 0).

The wall therefore carries an angle Θ, and u = (cos Θ_h, sin Θ_h) holds
along the whole wall. With N_b the V0 functions with a trace on the wall and
σ = Σ_b N_b,

    u_h = Σ_interior N_i u_i + σ (cos Θ_h, sin Θ_h),  Θ_h = Σ_b N_b Θ_b/σ.

On the wall σ = 1 and the interior functions vanish. The toroidal flux is
then ∫ τ(s) dx dy over the disc for every state. In 3D the same holds at
every toroidal point: Θ_h = Σ_k L_k(t) Σ_b N_b Θ_bk/σ.

## 3. Guide field: locking and its cure

B_φ is τ times the Jacobian determinant of u, so the energy has the
structure of a nearly incompressible material: a bulk modulus of order B_φ²
on det ∇u against a stiffness of order B_pol² on ∇s. The angle part of the
map (θ*) is controlled by B_φ alone. With B_φ evaluated pointwise, the
discrete space cannot satisfy R τ(s) det ∇u_h = f(s) at every quadrature
point, and the defect is paid by the label: the error of B_pol grows with
B_φ/B_pol.

Cure: the energy uses a projection of B_φ onto a smaller space that keeps
the flux. Per cell, with the area measure dA (not R dA: the flux ∫ B_φ dA
must be reproduced, so constants must be in the test space of that measure),

    ⟨b̄, q⟩_dA = ⟨τ det ∇u_h, q⟩_dA  for all q in Q,   W_tor = ∫ R b̄²/2 dA.

The admissible Q depends on the spaces:

- C0 Lagrange Q_p elements: Q = Q_(p−1) per element removes the
  amplification. P_(p−1) with the R dA measure loses flux and oscillates.
- Splines, C^(p−1) inside a block: Q_(p−1) per cell still locks at strong
  field. The cell mean (Q_0) removes the amplification at p = 2 and p = 3.
  Smooth splines have about one function per cell and component, while Q_m
  has (m + 1)² constraints per cell.

The cell mean makes b̄ itself first order. The pointwise τ det ∇u_h of the
same solution stays accurate and is the reported field. The order-consistent
choice for splines is the global projection onto the splines of degree p − 1
(V2 of the complex, one function per cell), which needs a mixed system. In
3D every per-cell projection tried (all reference components of ∇x×∇y or
only the plane-normal one, degrees p − 1 and p) is unstable, so the 3D
solver uses pointwise B. A candidate is B_h = Π_2(u_h*β) with a commuting
projection, in mixed form.

A weaker projection space frees spurious modes of det ∇u_h (folded maps of
low energy). Far from the solution at a strong guide field the Hessian is
indefinite and the minimiser can fall into them. Continuation in the guide
field from B_φ/B_pol of order one avoids this (section 5).

At the same error of B, the pointwise force residual grows with the guide
field: a first-order current J_h times a strong toroidal field. The part
along B×∇s grows most.

The spline-Fourier basis (section 6) uses pointwise B without projection.
On QA (B_φ/B_pol ≈ R/(ι a) ≈ 14) its W and s = 0.5 surface agree with the
inverse map on the same basis to 10⁻¹⁵ and 0.06 µm, so locking
does not limit the energy there. Its force residual is not
measured: `milca_flux_map_force` evaluates the O-grid map only.

## 4. Discretisation and code

Axisymmetric: module `milca_flux_map`, kernels `flux_map_toroidal` and
`flux_map_poloidal` (FortSym, `gen/gen_flux_map.f90`, with proofs of
tangency, of the rotation invariance of both kernels and of Hessian
symmetry). Newton with an identity shift, accepted on energy decrease.

3D (`milca_flux_map_3d`): the spline section times the trigonometric nodal
basis of nt planes over one field period (the complex of
`clebsch_3d_system`), the section of each plane isoparametric in t, vector
components (R, φ, Z), ζ the cylindrical angle. Kernel: the generated leaf
`flux_map_energy_3d` (proofs of tangency, rotation invariance and Hessian
symmetry). B enters pointwise. `flux_map3d_system` assembles the upper
triangle of the Hessian (local blocks la <= lb, section-pair blocks (1,1),
(1,2), (2,2), the (2,1) block the transpose of (1,2)), so it is symmetric by
construction. `flux_map3d_solve` factorises it by LDLᵀ (FortSparse,
`options%triangle`), which gives the Sylvester inertia. At convergence the
unshifted Hessian is factorised once more and the count is stored in
`flux_map3d_t%negative_eigenvalues`. `flux_map3d_expand_symmetric` mirrors
the triangle where a full matrix is needed. The Hessian couples all planes
of a section cell (dense blocks of (2 (p + 1)² nt)²). Its eigenvalues μ
are taken from H v = μ M v, M the per-plane L² mass matrix of δu, so that
they compare between meshes.

Sign of the map and winding of the wall are reported per stage:
∇φ·(∇x×∇y) must have one sign at all quadrature points, and the wall angle
must wind once on every plane and be monotone.

### Section meshes by harmonic maps

`fm3_build` of `test/support/flux_map_sections.f90` on FortFEM
`fortfem_harmonic_disc`. Per plane, G = (ξ, η) is harmonic on the section
with the wall mapped to the unit circle by normalised arc length. The target
is convex, so G is a diffeomorphism for any simple closed wall curve
(Radó–Kneser–Choquet), nonconvex ones included. G is computed without a mesh
(double layer as the real part of a Cauchy integral, trapezoidal rule on the
wall samples, barycentric evaluation inside). The mesh of a plane is the
pullback of one O-grid of the unit disc (tensor Greville interpolation of
G⁻¹ ∘ disc block map), and the start is u = G. The wall samples start at
the outboard wall point at the height of the area centroid (bisection), a
smooth function of the plane. Nothing co-rotates with the section.

Error control of the mesh: the boundary residual of the harmonic maps (wall
samples doubled from 256 until it is below 1e-9), the largest distance of
the mesh wall from the wall curve, the error of the section area, and a
certificate that the Bernstein coefficients of every block Jacobian are
positive (an uncertified mesh is refused). The mesh between the planes
(trigonometric interpolation of the control points) is not certified. Its
Jacobian ratio at the quadrature points is printed.

Wall area. With the wall interpolating the curve, the energy error is the
error of the section area (ΔW/W ≈ −1.1 ΔV/V). `preserve_area` (default)
moves the wall data along the normal by one constant per plane so that the
area is exact. Without it a degree-k interpolated wall moves the boundary by
O(h^(k+1)), which bounds the energy order by k + 1 instead of 2k. A harmonic
map spreads cells away from convex tips, so the
wall distance stays large on coarse meshes where a tip is not resolved.

Grading (`MILCA_FM3_GRADING=c`, argument `grading` of `fm3_build`, opt-in):
the wall is mapped to the circle by the measure (1 + (c κL/2π)²)^(1/3) dl
instead of arc length l, κ the curvature and L the length of the wall curve.
The correspondence is still a homeomorphism onto the circle, so the map is
still a diffeomorphism and the certificate is unchanged.

Fourier wall sample angles (default). For a boundary given as a Fourier
series, uniformly spaced poloidal samples give a periodic boundary
correspondence directly. The driver maps them to uniform angles on the unit
disc, starting at the outboard anchor of each plane. Arc-length placement
(`MILCA_FM3_SAMPLE_ANGLE=0`) and grading both reparameterize the wall,
which introduces higher harmonics before it is interpolated on the mesh and
leaves a force-residual layer at the wall.

Stages are `degree:cells:planes:radial`: `cells` along the wall and in the
central block, `radial` across the outer blocks (equal to `cells` when
omitted).

### Integer-transform Landreman saddle

The exact integer-transform equilibrium is a saddle of the fixed-boundary
energy in (2), including for perturbations that preserve stellarator symmetry.
Its field alone is insensitive to a class of perturbations that change the
flux label and pressure surfaces.

Let $D$ be the unit disc, $s=\psi_L/\delta$ the normalized toroidal flux,
and $\varphi$ the geometric toroidal angle. Here $\psi_L$ is Landreman's
positive flux label with boundary value $\delta$. Write the flux map
$u=(u_1,u_2)$ in the counterclockwise straight-field-line angle, where
the rotational transform is $-2$. Equation (24) of Landreman uses a
clockwise angle and gives $+2$. Rotating the disc by $2\varphi$ gives
the normalized material coordinates $w$ of Landreman's closed field lines.
Here $a=\sqrt{1+\epsilon}$, $b=\sqrt{1-\epsilon}$, and $\epsilon$ controls
the horizontal stretch. The constant toroidal flux derivative gives
$B=-\delta ab\,\nabla w_1\times\nabla w_2$. Equations (14) and (27) give
the volume element $\delta ab\,d^2w\,d\zeta$ and the mean magnetic energy
density $E(w)=(1-\epsilon^2/2)/2+\delta|w|^2$, where $\zeta$ runs once
around a closed field line. [Landreman, sections 2.2–2.5](https://arxiv.org/html/2609.26742v1#S2).

A diffeomorphism $g:D\to D$ equal to the identity at the wall replaces $s$
by $|g(w)|^2$ and multiplies $B$ by $\det Dg$. For
$p(s)=2\delta(1-s)$ and $C=2\pi\delta ab$, its energy is

$$
W[g]=C\int_D \bigl[E(w)(\det Dg)^2-p(|g(w)|^2)\bigr]\,d^2w . \tag{A1}
$$

Let $H(v,h)$ be the mixed derivative of $W[\mathrm{Id}+\alpha v+\beta h]$
at $\alpha=\beta=0$. Take $v$ divergence-free and both increments zero at
the wall. Differentiating the determinant and pressure gives

$$
H(v,h)=C\int_D\bigl[-2E\,\mathrm{tr}(Dv\,Dh)+4\delta\,v\cdot h\bigr]\,d^2w . \tag{A2}
$$

Integrating the first term by parts and using $\nabla E=2\delta w$ gives

$$
H(v,h)=4\delta C\int_D \nabla(w\cdot v)\cdot h\,d^2w . \tag{A3}
$$

Set $q=1-|w|^2$, $v=(\partial_{w_2},-\partial_{w_1})(w_2q^3)$, and
$h=q^2\nabla(w\cdot v)$. Under the stellarator reflection
$(w_1,w_2)\mapsto(w_1,-w_2)$, the first component of each increment is even
and the second is odd.
Equation (A3) and integration by parts give

$$
H(v,v)=0,\qquad H(v,h)=4\delta C\int_D q^2|\nabla(w\cdot v)|^2\,d^2w
=\frac{50\pi^2\delta^2 ab}{63}>0 . \tag{A4}
$$

The determinant of the Hessian on these two directions is
$-H(v,h)^2$. The pressure surfaces change along $v$ while the magnetic
field is unchanged to first order. A magnetic-field error check alone
therefore cannot detect departure from the target branch. The discrete
Hessian adds positive curvature along $v$ that vanishes under refinement,
so coarse discrete minimisers lie on another branch and the exact state is
reached by Newton on stationarity (`stationary`, any Hessian signature).

Pressure drives these negative directions: they occur in the analytic cases
whose pressure energy equals or exceeds the magnetic energy and vanish when
the pressure is scaled down. A vacuum field has δW = ∫|δB|² ≥ 0, and the
discrete vacuum Hessian has no negative eigenvalue.

### Force-balance residual

Module `milca_flux_map_force`, leaf `flux_map_force_3d` (FortSym, in
`gen/gen_flux_map.f90`, proved there: ∇·B = 0 and F·B = 0). It does not
enter the solver.

From the 2-jet of u = (x, y) in (R, φ, Z) the leaf forms B of (1),
J = ∇×B, F = J×B − p′(s)∇s and ∇(B²/2), all pointwise. J comes from the
second derivatives of the map, not from the gradient of W. For the discrete
state the jet is that of u_h inside each cell (section functions with their
second derivatives, the trigonometric basis in t, the isoparametric planes
and the wall part σ (cos Θ_h, sin Θ_h), changed to (R, φ, Z) by the chain
rule). Reported:

- η_B = ‖F‖/‖∇(B²/2)‖ and η_p = ‖F‖/‖∇p‖, ratios of L² norms over the
  volume (η_p only with pressure), the same over s > 0.1, and per band of s
  (ten bands) the root mean squares;
- the parts of F along ∇s (radial balance) and along B×∇s (equal to
  |B| |J·∇s|/|∇s|: current crossing the surfaces). F·B = 0 identically;
- the jump of B²/2 across the C0 block interfaces of the section (B·n is
  continuous there, the tangential field need not be), relative rms;
- the enclosed toroidal current: the circulation of B_h along a surface
  s_h = const in a plane over 2 ι s Φ_edge/R, the current that would carry
  the transform. It vanishes for a vacuum field.

B converges at order p and the residual at order p − 1 (J takes one more
derivative).

The same measure for a VMEC state (`fm3_vmec_force`, `vmec_state_jet`): no
mesh, u = ρ (cos θ*, sin θ*), θ* = θ + λ, as a function of (R, φ, Z)
through the 2-jets of R, Z, λ in (ρ, θ, ζ), on the midpoints of 200 equal
intervals of s. Radially a coefficient is ρ^parity h(s), parity = mod(m, 2),
h the C2 cubic spline through the grid values. Dividing by ρ^m instead (as
`vmec_state_eval` does) fails near the axis: the high modes of a wout file
are not ∝ ρ^m there. VMEC states have η_B of order one on the few grid
surfaces next to the axis, a property of the radial grid data differentiated
twice.

Wall layer. In outer cells of radial width h_r the error of B_h does not
shrink with h_r, so its derivative in J_h = ∇×B_h is of order
|B − B_h|/h_r: η_B near the wall grows with the radial cell count at fixed
wall resolution and falls only under uniform refinement.

Oracles (`test_flux_map_force`):

- the leaf on B = e_φ/R (J = 0) and on a poloidal field with
  J_φ = −ψ′ Δ*s/R, using curl(∇s×∇φ) = −Δ*s ∇φ;
- the change of variables of the 2-jet on an analytic function;
- J and F of a discrete 3D state against the curl of B_h of
  `flux_map3d_point` by central differences;
- the VMEC route on the vacuum field B₀R₀/R in a torus of circular section,
  whose flux coordinates are closed forms:

    2πB₀R₀ (R₀ − √(R₀² − r²)) = sΦ,   θ* = 2 atan(√((R₀ − r)/(R₀ + r)) tan(θ/2)).

### Wall layer of the Lagrangian map

The energy does not penalise tangential sliding of the labels at the pinned
wall. The part of the boundary field-line angle above `angle_mpol` (the
field angle of [ideal-seed-3d.md](ideal-seed-3d.md)) therefore goes into a
shear layer one cell wide at the wall, a perpendicular sheet current, which
costs energy only through its volume. Energy and self-convergence at fixed
`angle_mpol` do not show it, the outer bands of η_B do. The outer η_B is
therefore a convergence criterion of the Lagrangian map and `angle_mpol` belongs to
the refinement ladder (QA needs `angle_mpol = 8`, the importer default).
Analysis: [force residuals as error measures](https://github.com/itpplasma/writeups/blob/main/theory/force_residual_measures.md).

## 5. Solver: gauge constraint, step acceptance and continuation

`flux_map_solve` and `flux_map3d_solve` call `flux_map_newton`, which is
FortFEM's `fortfem_constrained_newton`: Newton on the KKT system of W with
linear constraints, factorised by LDLᵀ, with the inertia of the Hessian on
the constraints. Both Hessians are assembled as upper triangles.

Gauge. The rotation of the disc by one angle maps the discrete space onto
itself (interior values rotate, wall angles shift), so it is an exact
symmetry of W_h and the Hessian is singular along it at every stationary
point. A rotation by non-constant k(s) is a symmetry of W but not of W_h:
the rotated u_h is not in the spline space. The rotation is removed by one
linear constraint from `milca_gauge_moments`: rows
⟨g_j(z_ref), z − z_ref⟩_M = 0 for generators g_j of a continuous symmetry,
dependent generators (in the Gram matrix) dropped. Here g is the generator
(−y, x), whose pointwise moment with a variation is the generated leaf
`flux_map_gauge_moment`, M is restricted to the wall functions (of plane 1
in 3D), and the reference follows the iterate: every Newton step keeps the
mean wall angle of that plane, weighted by the moment of the generator with
each wall function. The multiplier vanishes at convergence. A row over the
whole volume or a whole plane section densifies the 3D factorisation.

The k(s) directions are soft, not null. A mesh without symmetry excites
them and multiplies the Newton steps. Constraining them is a constraint on
the solution and changes B and the axis. Constraining and then releasing
them returns the unconstrained state.

Step acceptance. Two modes: minimisation (energy test with an identity
shift) and the stationary point next to the start (line search on the
scaled gradient norm). Relaxed steps (watchdog: a refused step on a
positive matrix is taken on trial and judged with the next one, FortFEM
`NEWTON_ACCEPT_ENERGY_RELAXED`) are available (`relaxed_steps`, off by
default). Far from the solution at a strong guide field the Hessian is
indefinite, so neither the natural monotonicity test (the simplified Newton
correction from the factors of the step must contract, affine covariant and
blind to the stiffness) nor a second-order correction (the simplified
correction added to the refused trial point) makes the cold start direct.

Continuation. `fortfem_parameter_continuation`: the caller solves one stage
P(s), the driver chooses s: P(0) from the start, then steps that double
after a converged stage and halve after a failed one. The axisymmetric
solve uses R B_φ = 3 · 100^s from the polar start. `nc_continue`
(anisotropy ratio, NN2) runs on the same driver.

## 6. Spline-Fourier basis

`direction = 'direct'` with `discretisation = 'spline_fourier'` in
[nested_equilibrium](nested-equilibrium-input.md) solves the flux map on the
basis of the spline-Fourier mode ([spline-fourier-map.md](spline-fourier-map.md)),
module `milca_spline_fourier_flux_map`. A fixed chart
$q(\rho,\theta,\varphi)=(R,Z)$, by default the start map of the spline-Fourier mode
(`direct_chart = 'initial'`) or its solution (`'solved'`), carries

$$x=\sum_{i<N}\sum_k c^x_{ik}\psi_i(\rho)\cos(m_k\theta-n_kN_\mathrm{fp}\varphi)+B_N(\rho)\cos\Theta,\qquad y=\sum_{i<N}\sum_k c^y_{ik}\psi_i(\rho)\sin(\dots)+B_N(\rho)\sin\Theta, \tag{S1}$$

$$\Theta=\theta+\sum_k t_k\sin(m_k\theta-n_kN_\mathrm{fp}\varphi), \tag{S2}$$

with $\psi_i$ the axis-regular B-splines of the spline-Fourier mode and $B_N$ the last
one, so $|u|=1$ at every wall point (section 2) and stellarator symmetry
removes the rotation gauge. The energy density is the leaf
`flux_map_energy_3d` with $(u_R,u_\varphi/R,u_Z)$ from the chart Jacobian,
times $|R_\rho Z_\theta-R_\theta Z_\rho|$. The Hessian is exact (the wall
term enters through $\Theta$ nonlinearly), its angular part a 2D transform
per radial point, block banded in $\rho$ with $t$ on the last slot. Newton
and damping are those of the spline-Fourier mode. The orientation of $\psi'$ is
fixed by the energy: the opposite sign is the case with $-\iota$ and gives a
lower $W$. The direct map takes a prescribed $\iota$ only, and
`nested_equilibrium` refuses `prescribe_current` with it. With
`free_boundary` the chart is the solved free-boundary inverse map
(`direct_chart = 'solved'`) and its last slot moves
([spline-fourier-map.md](spline-fourier-map.md), direct map section). Tests:
`spline_fourier_flux_map` (gradient and Hessian against differences, wall,
chart-boundary derivatives, $W$ and wall circulation against the inverse
map) and `equilibrium_nested_sf-direct-vs-gvec-qa_lowres` ($W$ within
$10^{-9}$ of GVEC's, axis within $5\cdot10^{-5}$ m).

## 7. Separatrix singularity and the model per region

Any field-line label is singular at a separatrix: a field line needs
infinitely many toroidal turns to pass the X-line, so q → ∞ like
log|ψ − ψ_X|. For the flux map

- θ* is constant along each separatrix branch away from the X-line, and its
  whole variation is squeezed into the neighbourhood of the X-line;
- det ∇u → 0 like 1/log along the whole separatrix, while B (a diverging
  profile times a vanishing determinant) and A stay smooth.

The inverse map of VMEC has the same singularity. In the (χ, g) form of
the label plan B converges at order 1/2
near a separatrix on an unaligned mesh, and at order p on an aligned mesh
graded towards it with fixed labels.

Grad–Shafranov avoids it because symmetry supplies (i) a surface label that
is a component of A (ψ = R A_φ, smooth at a saddle) and (ii) the toroidal
field as f(ψ)/R, without a field-line label. Without a continuous symmetry
neither exists, and B·∇ has to be inverted somewhere:

| Route | Where B·∇ is inverted | Cost |
|---|---|---|
| Ampère iterated with J from force balance (the Picard loop of GS in 3D, as in PIES and HINT) | magnetic differential equation for J_∥ | 1/(m ι − n) currents |
| A ∈ V1 with a label and B·∇χ = 0 as a constraint ([eulerian-3d.md](eulerian-3d.md)) | the constraint | locks with an equal-degree multiplier |
| Clebsch field, flux map | the representation | labels singular at separatrices |

An A-based model (NN2) is a different physical model, not the same model in
other variables:

- B·∇p = 0 needs a closure: a constraint (locks), flat pressure per relaxed
  region (the SPEC model) or strongly anisotropic transport (NN2);
- profiles are outcomes of sources and transport, so p(s) and ι(s) of a
  VMEC deck cannot be posed one to one;
- topology is not preserved: islands open where the model allows;
- anisotropic transport on an unaligned mesh pollutes the perpendicular
  balance, so alignment returns in another form;
- it gives no flux coordinates for kinetic and neoclassical consumers and no
  ideal δW.

Model per region. The flux map gives exact surfaces, prescribed profiles,
the ideal limit and flux coordinates where surfaces are good. The A-based
model is strong exactly where the map is singular.

- Flux map: volumes of closed surfaces bounded by good surfaces. The core
  map ends at a chosen surface s = s_i inside the separatrix, not on it. An
  island interior likewise ends inside its own separatrix.
- A-based model (NN2, Beltrami or vacuum): the separatrix layer, X-lines,
  open field lines (scrape-off layer, private flux region) and chaotic
  volumes, where B and A are smooth and labels are not. In 3D that layer is
  chaotic, so nested ideal surfaces up to the separatrix are not the physics
  there.
- Interface at s = s_i: B·n = 0 from both sides, continuity of the
  tangential trace of A (fluxes), balance of p + B²/2, and a transport-flux
  law where NN2 meets the map. Its position is an unknown and the mesh
  follows it. The conditions are to be derived from the variation of the
  shared interface.
- In axisymmetry the combination reduces to Grad–Shafranov. The flux map
  adds something there only when q or ι is prescribed instead of f.
- Alternatives: the aligned mesh graded up to the separatrix (fixed labels
  only), and the analytic form of the map at an X-line built into the
  discretisation (Reiman, Pomphrey and Boozer 1989).

## 8. Measured results

Decks: QA of Landreman and Paul (edge ι ≈ 0.42, aspect ratio 6), QH, li383
(NCSX-like) and a CTH-like deck from VMEC++. Spline-Fourier levels L1 to L4
and REF have (elements, degree, m, n) = (8, 3, 6, 6), (12, 3, 8, 7),
(16, 4, 10, 8), (24, 4, 12, 10) and (32, 5, 14, 12). Results of pull
requests [#475](https://github.com/itpplasma/milca/pull/475),
[#507](https://github.com/itpplasma/milca/pull/507) and
[#526](https://github.com/itpplasma/milca/pull/526):

| Case | Discretisation | Result |
|---|---|---|
| QA, li383, CTH-like | O-grid | s = 0.5 surface 0.015, 0.31 and 0.35 mm from the finest of a VMEC++ ladder whose own coarsest and finest levels differ by 0.019, 1.20 and 0.53 mm |
| QA, REF | spline-Fourier | W equal to MILCA's inverse map on the same basis to 10⁻¹⁵, s = 0.5 surface to 0.06 µm (QH: 2 · 10⁻¹³ and 5 µm) |
| QA, L1 | spline-Fourier | W within 3.1 · 10⁻¹⁰ of GVEC at its level L1, axis within 2 µm |
| li383, W7-X, L4 | spline-Fourier | VMEC++, GVEC, the inverse and the direct map do not agree with each other |
| CTH-like, L1, free boundary | spline-Fourier | boundary within 0.54 mm and W within 8 · 10⁻⁶ of MILCA's inverse map |
| QA and others, force residual | O-grid | above VMEC++, growing with the guide field at fixed B error, not converging for s > 0.9 on QA |

Not measured: the force residual of the spline-Fourier direct map, the cost
at matched accuracy against VMEC++ (P0 and P1 of the
[roadmap](equilibrium-roadmap.md)), and the cost of surface targets (Boozer
spectrum, effective ripple) through the inversion of u.

## Sources

- S. P. Hirshman and J. C. Whitson, Phys. Fluids 26, 3553 (1983),
  [doi:10.1063/1.864116](https://doi.org/10.1063/1.864116): the inverse map.
- Kruskal and Kulsrud, Phys. Fluids 1, 265 (1958): the Clebsch form with a
  single-valued part and multivalued angles and the variational principle.
- Elguedj, Bazilevs, Calo and Hughes, B-bar and F-bar projection methods for
  nearly incompressible elasticity with higher-order NURBS elements,
  Comput. Methods Appl. Mech. Engrg. (2008): projection of the volumetric
  part onto a lower-degree spline space (volume, pages and DOI unconfirmed).
- Babin, Hindenlang, Maj and Köberl, Construction of an invertible mapping
  to boundary conforming coordinates for arbitrarily shaped toroidal
  domains, arXiv:2411.04683: section meshes as inverted harmonic maps onto
  the disc.
- Deuflhard, Newton Methods for Nonlinear Problems (Springer 2004): natural
  monotonicity test. Chamberlain, Powell, Lemaréchal and Pedersen, The
  watchdog technique for forcing convergence in algorithms for constrained
  optimization, Math. Programming Study 16 (1982): relaxed steps. Nocedal
  and Wright, Numerical Optimization (2nd ed., Springer 2006): inertia of a
  KKT matrix. Bibliographic details of these three unconfirmed.
- Reiman, Pomphrey and Boozer (1989): analytic form of the map at an X-line.
- The exact vacuum state of `test_flux_map_force` and
  curl(∇s×∇φ) = −Δ*s ∇φ are derived here.
- Reference data: VMEC++ (benchmarks/label-qa,
  benchmarks/flux-map-standard) and DESC (github.com/PlasmaControl/DESC,
  MIT) for the QA axis.
