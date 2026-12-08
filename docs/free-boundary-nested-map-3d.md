# 3D free boundary of the nested map with circuit currents as parameters

`milca_ideal_fb_circuits` (`src/mhd/ideal_fb_circuits.f90`) builds on the N4
residual of `milca_ideal_free_boundary` ([ideal-free-boundary.md](ideal-free-boundary.md)),
its formulation ([free-boundary-theory.md](free-boundary-theory.md)) and the R2
coupling surface ([free-boundary-chart-surface.md](free-boundary-chart-surface.md)).
The forward stellarator case and the coil-current inverse share one state and
one residual R(x; p), with the same Γ_c exterior, readback and certificates.
The coil currents p enter only as parameters of R, and the inverse uses the
JVP/VJP of R in p rather than a separate solver.

## 1. State, residual and exterior

The state is the N4 KKT vector

x = (X, x_s, λ, Φ̃),

with X the plasma map coefficients in the position gauge, x_s the harmonic
shell map between Γ_p and the fixed coupling surface Γ_c, λ the shell-map
multipliers and Φ̃ the single-valued shell potential (real Fourier modes in
nfp·φ̂). The vacuum field in the shell is

B = ∇Φ,  Φ = F_vac q₃ + c θ/2π + Φ̃,

where F_vac is the toroidal period divided by 2π and c = μ0 I_p is the poloidal
circulation. The residual is the gradient of the Lagrangian

L(x; a, h, F_vac) = W_p[X] − E_v[x; F_vac]/μ0 + λ·C(x),
R(x; p) = ∇_x L(x; a(p), h(p), F_vac(p)).

The exterior part of E_v couples the Γ_c trace u = Φ̃|Γc − a to the decaying
exterior through one of three interchangeable symmetric operators.

| exterior | operator | E_v exterior term | code |
|---|---|---|---|
| per-n (axisymmetric Γ_c) | Galerkin Steklov–Poincaré S_n per harmonic | Σ_m c_m [½⟨S_n u_m, u_m⟩ − ⟨h_m, Φ̃_m⟩] | N4, FortFEM toroidal-mode BEM |
| R2 (general 3D Γ_c) | full-surface DtN S on P2 panels | [½⟨S u, u⟩ − ⟨h³, Φ̃⟩ + harmonic periods]/nfp | `milca_equilibrium_boundary_3d`, FortFEM parametric BEM |
| frozen | any fixed SPD S of R2 shape | as R2 | `ideal_fb_attach_exterior_3d` |

Here c_m = 2π/nfp for n = 0 and π/nfp otherwise. The R2 full-turn pairing
is a³ = a and h³_m = nfp c_m h_m (`ideal_fb_full_turn_traces`, shared by the
R2 adapter and the circuit layer). On the Φ̃ rows at the Γ_c trace nodes the
exterior contributes

−∂E_v/∂Φ̃|Γc = −(c_m/μ0)(S_n(Φ̃_m − a_m) − h_m)            (per n),
−∂E_v/∂Φ̃|Γc = −(S(Φ̃ − a³) − h³ + K κ)/(μ0 nfp)           (R2),

with K κ the fixed harmonic-period cross term of R2, independent of p. Every
other block of R is free of a and h.

## 2. Vacuum source linear in the circuit currents

Circuit k is a group of filaments c with winding counts N_c (a MAKEGRID
group with its EXTCUR, or a FreeGS-style circuit with multipliers). At unit
circuit current its field is

b_k = Σ_{c ∈ k} N_c B_c[1 A],

where B_c is the closed-form straight-segment Biot–Savart field of
`milca_coils_3d`. The external field is

B_vac(p) = B_0 + Σ_k I_k b_k,  p = (I_1, …, I_K),

with B_0 fixed. B_0 is the unit-circulation filament times c, which makes the
trace single valued.

R depends on B_vac only through three functionals on Γ_c, all linear in
B_vac (`ideal_fb_drive_traces`, any number of fields).

- Normal load: h_{i,m} = ∫_Γc (B_vac·n)_m N_i R ds.
- Single-valued trace: for n = 0, a = ∫ (B_vac − c ∇θ/2π)·t ds from trace node
  1, whose closure after one turn is the poloidal circulation of B_vac minus c.
  It vanishes for circuits outside Γ_c by Ampère's law. For n ≠ 0, a_n follows
  from B_φ = (1/R)∂Φ/∂φ, so that a = R B_φ,sin/n and −R B_φ,cos/n.
- Toroidal period: F_vac = R B_φ^(0) on Γ_c. For a field that is curl free
  across the shell, ∂(R B_φ^(0)) vanishes along the meridian, so F_vac is
  constant and equals μ0 I_link/2π, where I_link is the circuit current that
  links the torus.

Superposition gives

a(p) = a_0 + Σ I_k a_k,  h(p) = h_0 + Σ I_k h_k,  F_vac(p) = F_0 + Σ I_k F_k.

`ideal_fb_circuits_build` evaluates all K circuits in one pass over the Γ_c
sample points. Per point, the coil basis takes an nphi-point toroidal DFT
over a full turn, with aliasing error exp(−nphi d/R), d the distance from the
coils to Γ_c. `ideal_fb_set_currents` installs a(p), h(p) and F_vac(p) through
`ideal_fb_set_traces`, and with an R2 exterior also the full-turn drive and
load.

## 3. Derivatives in p

Write e = (δa, δh, δF) = Σ_k δI_k (a_k, h_k, F_k). Then

J_p δp = ∂R/∂a δa + ∂R/∂h δh + ∂R/∂F δF.

The trace part is linear and touches only the Φ̃ rows on Γ_c:

δR_Φ̃(m, Γc) = (c_m/μ0)(S_n δa_m + δh_m)                     (per n),
δR_Φ̃(Γc) = (S δa³ + δh³)/(μ0 nfp)                             (R2/frozen).

F_vac enters only the shell density |cof(DX)·g|²/(2μ0 J) through
g = ∇̂Φ̃ + F_vac Q_{3,:} + c ∇̂θ/2π and through the chain row
dv(9+i, 6+3(i−1)) = F_vac of the shell map. With gd the generated leaf
gradient, hd its generated Hessian and v the local variables,

∂(gd·dv)/∂F = (hd_{:,g} Q_{3,:})·dv + gd·∂dv/∂F,  with ∂dv(9+i, 6+3(i−1))/∂F = 1.

`shell_point(..., fdot)` evaluates this from the generated
`vacuum_energy_hessian`. `ideal_fb_traces_jvp` assembles −(∂g_x/∂F, ∂g_Φ/∂F)
on the x_s and Φ̃ rows. Since g is linear in F, the density is quadratic in F,
so R is exactly quadratic in p and affine along circuits with F_k = 0.

The VJP is the transpose, ⟨v, J_p e⟩ = ⟨ā, δa⟩ + ⟨h̄, δh⟩ + F̄ δF, with

ā_m = (c_m/μ0) S_nᵀ v_Γc,m,  h̄_m = (c_m/μ0) v_Γc,m,  F̄ = −⟨v_x, ∂g_x/∂F⟩ − ⟨v_Φ, ∂g_Φ/∂F⟩,

or the R2 form of the same expressions. Contracting with the circuit columns
gives (J_pᵀ v)_k = ⟨ā, a_k⟩ + ⟨h̄, h_k⟩ + F̄ F_k (`ideal_fb_currents_vjp`,
OpenMP over k).

For the inverse, let O(x) be the observables (probe fields or boundary
points), with ∂O/∂x read back from the same state. At an equilibrium
R(x*; p) = 0 the implicit-function theorem gives

dO/dp = −(∂O/∂x) (∂R/∂x)⁻¹ J_p.

∂R/∂x is the symmetric KKT Hessian of L (`ideal_fb_hessian`), factored as
LDLᵀ/LU by the Newton solve. The adjoint form solves
(∂R/∂x) μ = (∂O/∂x)ᵀ with the same factor and returns
dO/dp = −J_pᵀ μ = −`ideal_fb_currents_vjp`(μ), one solve per observable block
instead of one per circuit. On the slide-gauged system the bordered matrix of
`ideal_fb_slide_system` replaces ∂R/∂x.

## 4. Readback and certificates

The definition of R is unchanged, only the production of (a, h, F_vac), so
every readback and certificate applies at a given p: the residual norm in σV
units, the solved-vacuum field and traction defects, the hypotheses (V), (R)
and In(S_red) with slide bordering, the harmonic-pair stability audit and the
frozen-exterior energy normalisation. Per circuit the layer adds the n = 0
poloidal closure (zero for unlinked circuits), the n ≠ 0 curl-free indicator of
the P2 trace (a discretisation measure, not roundoff), and the spread of
R B_φ^(0) with an Ampère check of F_k.

## 5. General 3D Γ_c and exterior reduction

### Traces on a 3D coupling surface

`ideal_fb_drive_traces_3d` evaluates the three functionals on
Γ_c = H(γ × [0, 2π)) of the plasma chart H at Cartesian points
X = H(γ(t), φ), with x_t = dH(γ′, 0) and x_φ = dH e_3:

- nfp c_m h_{i,m} = ∫ B·(x_φ × x_t) N_i trig_m dt dφ,
- the n = 0 drive from ⟨B·x_t⟩ along γ,
- the n ≠ 0 drive from B·x_φ = ∂Φ/∂φ at the trace nodes,
- F_vac = ⟨B·x_φ⟩.

⟨·⟩ and the harmonics use the nphi-point trapezoid rule over the full turn.
The field basis has a Cartesian contract (`sample_points`). Coils evaluate
Biot–Savart directly with OpenMP over points, and other bases fall back to
their harmonics. `ideal_fb_circuits_build(..., nphi_surface=)` and
`ideal_fb_set_drive_3d` use it. With the cylindrical chart the result equals
the meridional path.

### Field-period and rotational reduction of R2

With `periodic=.true.`, `ideal_fb_use_bem3d` assembles FortFEM's
block-circulant operators from the target pairs of one field period
(`assemble_parametric_bem_p2_circulant`). The traces repeat in every period, so
only the zero sector harmonic acts:

R^T S R = nfp R_0^T S_0 R_0,  S_0 = W_0 + J_0^T V_0^{-1} J_0,  J_0 = M_0/2 − K_0,

with X_0 the sum of the circulant blocks (`gamma_c_3d_build_periodic`). This is
exact algebra. Pair work falls by nfp and the dense DtN by nfp^3.

For the cylindrical chart without `periodic`, `gamma_c_3d_build` uses
`sectors = nphi`, assembles sector-zero target pairs only and forms
S = W + J^H V^{-1} J per toroidal harmonic (`build_circulant_exterior_dtn`),
so non-repeating Fourier modes are also supported. Only R^T S R is dense. A
nonrotational surface with `sectors` is rejected
(`ideal_fb_chart_surface_circulant`). The near-pair quadrature
degree of FortFEM `converge_pair` grows with the panel aspect and dominates the
cost.

### Charts

`ideal_fb_init` takes any `ideal_chart_t`. The per-n exterior exists only for
the cylindrical chart. Any other chart has no exterior until R2 is attached,
and residual, Newton step and traces return bad input until then.

## 6. Synthetic stellarator case: globalisation and symmetry

The nfp = 3 synthetic case (`fb3d_synthetic`) fixes these properties of the
method.

- Iota sign. The frozen iota takes the sign of the coil field's rotation in
  the chart frame. The vacuum field turns clockwise in (q1, q2) per unit φ̂,
  while VMEC++ reports positive iota with θ counter-clockwise in (R, Z), so
  sign = −1.
- Stalls are not gauge freedoms. At a converged state the reduced Hessian
  S_red of `ideal_fb_hypotheses` (slide gauge kept) is positive definite, and
  its softest modes are smooth n = 0 motions (rigid R, Z shifts and a core
  shift). Fixing single nodes would change the discrete equilibrium. Stalled
  states have negative S_red eigenvalues concentrated on a single Γ_p node,
  with the plasma block alone positive, so the negative curvature comes from
  the eliminated shell, vacuum and exterior block. A stall is a nonzero local
  minimum of the residual merit, a globalisation problem.
- Negative-curvature escape. With `ideal_fb_t%negative_curvature` (set by
  `ideal_fb_init` together with `trust_region` for ntor ≥ 2 on a
  non-axisymmetric chart) a stalled merit hands over to
  `ideal_fb_negative_curvature`. It takes exact Moré–Sorensen trust-region
  steps on the second-order model of the reduced energy E_red(q) (shell map,
  Φ̃ and λ solved exactly, slide gauge) while S_red has a negative eigenvalue,
  also from a state that passes the residual gate. A saddle still passes when
  the escape budget (20 per solve) is spent or no escape step is accepted,
  so the returned In_−(S_red) is the stability check. A wanted unstable target (the vertical
  mode at fixed currents) resets both flags after `ideal_fb_init`.
- Fold barrier. E_red is not coercive against folds of the shell map: the
  trust region can drive the smallest shell Jacobian ratio to zero while the
  plasma map stays regular. The escape therefore minimises E_red + B with

  B = μ Σ det0 φ(J/(t0 det0)),  φ(u) = −log u + (u − 1) − (u − 1)²/2 for u < 1, 0 otherwise,

  summed over shell quadrature points, t0 = `fold_threshold` = 0.1 and
  μ = `fold_barrier` times the mean shell vacuum energy density at entry
  (`gen/gen_fold_barrier.f90`). B is C2, vanishes above the threshold and is
  switched off on return, so the Newton residual never contains it.
- Stellarator symmetry. Coils, frozen labels and the chart frame are
  stellarator symmetric, and the chart frame maps (q1, q2, φ̂) to
  (−q1, q2, −φ̂) under (x, y, z) → (x, −y, −z). The residual
  gate also admits symmetry-broken saddles and nearby symmetry-broken stable
  states, so acceptance is In_−(S_red) = 0, the boundary symmetry defect, the
  vacuum oracle and, where available, the distance to a reference
  (`benchmarks/fb3d-synthetic/state_check.py`). A mesh that is not mirror
  symmetric produces a spurious symmetry defect. `initialize_gs` with
  `mirror_x` meshes the half q1 ≥ 0 with the mirror line as a constrained
  boundary and reflects it, so every node and cell has an image
  (`gs_mirror_mesh`). Both loops must be mirror symmetric and meet the line
  in two of their nodes.
- Coil ripple in the vacuum oracle. A discrete set of 24 coils at
  φ = 2π(j + 1/2)/24 puts φ = 0 midway between coils, where B_φ is smallest and
  the true flux surface bulges outward. The n = 24 ripple lies above every
  toroidal mode of the model and of VMEC++, so the boundary differs from the
  traced discrete-coil surface by a φ-dependent offset that is not a MILCA
  error. `vacuum_reference.py --subdivide 3` traces the same winding on three
  coils per MAKEGRID coil with a third of the current, which keeps the winding
  and removes the ripple.
- Deterministic exterior. Atomic accumulation of the R2 pair blocks makes the
  operator roundoff vary between runs, and near a stall this decides between
  convergence and stall. The pair blocks are summed in a fixed order, so the
  operator is bitwise identical for every thread count.

## 7. Coil input and parallelism

`neo_makegrid_coils` in [libneo](https://github.com/itpplasma/libneo) reads
MAKEGRID groups. MILCA compiles its two dependency-free modules from the pinned
`MILCA_LIBNEO_REVISION`, and `makegrid_circuits_read` turns a file into
coils_3d polygons with circuit = MAKEGRID group and turns = fourth column (per
unit EXTCUR). Generic readers belong in libneo, linear algebra in fortnum and
BEM in FortFEM.

Parallelism:

- The coil basis samples all circuits at once with OpenMP over sample points.
  Points are independent, so the result does not depend on the thread count.
  Circuits share the per-point segment sweep.
- The ∂/∂F tangent runs inside the OpenMP cell loop of the shell energy. The
  circuit VJP contraction runs with OpenMP over circuits.
- The segment Biot–Savart kernel is the handwritten closed form in `coils_3d`.

## 8. Related formulations in other codes

- VMEC/NESTOR and VMEC++ `mgrid` treat the vacuum field as a precomputed
  per-group field scaled by EXTCUR and summed (Hirshman, van Rij and Merkel,
  Comput. Phys. Commun. 43 (1986) 143). MILCA uses the same linearity but
  precomputes the per-circuit Γ_c traces (a_k, h_k, F_k) instead of a volume
  grid, so no grid interpolation enters the residual.
- FreeGS circuits share one current with per-coil multipliers, here the
  winding count N_c in b_k.
- DESC treats coil currents as differentiable parameters of the external
  field (DESC repository, PlasmaControl/DESC, interface not checked). MILCA
  derives J_p analytically (section 3) and reuses the symmetric KKT factor for
  the adjoint.

## 9. Verification (synthetic public coils only)

| CTest | checks |
|---|---|
| `ideal_fb_landreman_axisymmetric_circuits` | Landreman fitted drive written as 24 ring circuits plus a TF circuit (unit 1/R), currents = fit coefficients and F(δ). The traces equal the sampler traces to roundoff and the gates of `ideal_fb_landreman_axisymmetric` pass. |
| `ideal_fb_circuits_derivatives` | nfp = 3, N = 1, four circuits (PF pair, 2-turn inner ring, 3 window coils, 12 planar TF coils). JVP against central differences of R (exact because R is quadratic in p), adjoint identity, trace superposition, vanishing second difference along F_k = 0 circuits and third difference along the TF current, F_TF against Ampère μ0·12/2π. |
| `ideal_fb_circuits_exterior3d` | the same checks with a frozen full-surface R2 operator |
| `ideal_fb_landreman_helical_circuits` | nfp = 3, N = 1, Landreman drive plus six alternating-sign window coils (n = 3(2j+1)). Newton converges, the axisymmetric budgets pass and the n = 3 boundary amplitude is linear in the current. |
| `ideal_fb_traces3d_axisymmetric` | 3D traces with the cylindrical chart equal the meridional path |
| `ideal_fb_exterior3d_periodic` | periodic R2 reduction against the full-surface DtN of the expanded operators and the dense all-pairs build |
| `ideal_fb_traces3d_helical` | 3D traces on the helical-axis curve chart |

The helical row tests a small nonaxisymmetric response, not a validated 3D
equilibrium. The Landreman family has closed field lines, and the per-n
exterior assumes an axisymmetric Γ_c.

## 10. Free-boundary decks of the nested equilibrium app

`nested_equilibrium` with `free_boundary`
([input](nested-equilibrium-input.md#free-boundary)) solves VMEC free-boundary
decks (LFREEB, MGRID_FILE, EXTCUR) with this residual on the cylindrical chart
and the per-n exterior, which holds for every toroidal mode on an
axisymmetric Γ_c.

- Field basis. `mgrid_basis_t` (`src/mhd/ideal_fb_mgrid.f90`) implements the
  basis contract for MAKEGRID's grid (reader `milca_mgrid_file`): field k is
  group k per unit EXTCUR, interpolated in (R, Z) by the tensor Lagrange
  polynomial of degree 5 (error O(h^6), degree 1 and 3 selectable) and
  across the kp planes by their exact discrete Fourier series, so that the
  harmonics n = k nfp of `sample` are those of the trigonometric interpolant.
  Test `ideal_fb_mgrid_field` checks the order against analytic harmonic
  fields on synthetic grids. The series at fixed (R, Z) converges only if the
  circle through the point stays clear of the coils. `sf_mgrid_field_t`, the
  point evaluation of the spline-Fourier free boundary, therefore does not use
  the series: it is the tensor B-spline quasi-interpolant of the same degree
  in (R, φ, Z) (FortNum `tensor_bspline_t` with `local = 3`: knots at the
  nodes, periodic over the field period, each coefficient from 7 nodes per
  direction), C^(p-1) with exact first and second derivatives. `local`
  selects the tensor Lagrange polynomial on the (p+1)^3 nodes around the
  point (errors O(h^6), O(h^5), O(h^4) at degree 5, and jumps of these orders
  where the stencil moves). The test places a wire 12 mm from the circle: the
  quasi-interpolant is within 2e-7, the local field within 4e-7, the B-spline
  through all nodes within 1.6e-4 (the unresolved wire decays along φ over 18
  planes), the series was 79 % off.
- Γ_c. An axisymmetric curve r(α) about the centre that keeps the clearance
  `coupling_margin` × a from every section of the guess, stays in the grid and
  avoids the coils inside it. Coils are the grid nodes where curl B exceeds
  5 % of |B|/h (`mgrid_current_nodes`), widened by the stencil half-width.
  Without this, coil groups end up inside Γ_c with a nonzero n = 0 closure. A
  thin shell between plasma and coils forces mesh cells of at most twice the
  narrowest gap.
- Plasma current. The multivalued part c θ/2π continues outside Γ_c as an
  axisymmetric filament of unit circulation at the reference centre
  (`filament_basis_t`), so the traces are c times its field plus
  Σ_k EXTCUR_k times the group traces. c = μ0 I(1) for a prescribed current.
- Start. The interior of the guess is solved in fixed-boundary equilibrium with
  the current matched, so Newton starts with the edge current equal to c. A
  Winslow interior with unmatched iota leaves a current sheet on Γ_p that
  drives the boundary into Γ_c.
- Limits of the axisymmetric Γ_c. When plasma and coils leave only a thin
  shell, Newton drives the edge against Γ_c into a shell fold where the shell
  Hessian no longer matches the gradient. For strongly rotating sections the
  harmonic extension of the shell map from the reference ellipse folds before
  the first step. Both need a Γ_c that follows the sections, the 3D chart with
  the R2 exterior.
