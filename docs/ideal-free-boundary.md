# 3D free boundary of the map lane (N4)

Design: [equilibrium-core.md](equilibrium-core.md) D3, D6, D8. Module
`milca_ideal_free_boundary` (`src/mhd/ideal_free_boundary.f90`), vacuum leaves
`gen/gen_vacuum_shell.f90`, driver `app/gs_free_3d.f90`. Formulation theory
and proof obligations (FB-*): [free-boundary-theory.md](free-boundary-theory.md).
Circuit currents as parameters of this residual:
[free-boundary-nested-map-3d.md](free-boundary-nested-map-3d.md).

## Formulation

One curved P2/P3 reference mesh of the region inside a fixed axisymmetric
coupling curve Γ_c, with the plasma boundary Γ_p as an internal chain
(`initialize_gs(..., interior_chain=)`).

- Plasma cells: N1's frozen-in energy W_p (same generated leaves) in the
  position gauge. Every node, Γ_p included, carries its full poloidal
  position (q1, q2) per Fourier mode, and the toroidal displacement ω is zero.
  Relabelling along B needs a toroidal component, so this gauge has no
  relabelling null, and rigid motions are represented exactly. The Hessian
  is assembled in these coefficients (`plasma_hessian`). The gradient is N1's
  full-coefficient gradient.
- Shell cells (Γ_p to Γ_c): curl-free field B = ∇Φ,
  Φ = F_vac q3 + c θ/2π + Φ̃, with q3 the physical toroidal angle of the shell
  map, c the poloidal circulation (−μ0 I_p for current along +φ), θ the
  reference poloidal angle about the reference axis and Φ̃ single valued
  (P_k × real Fourier in φ̂, n ∈ nfp ℤ). The shell map is the harmonic
  extension of the Γ_p displacement (mesh motion only), imposed by
  multipliers.
- Outside Γ_c: per n the decaying exterior enters through the exact
  Steklov–Poincaré map S_n (FortFEM `tm_bem_assemble`,
  `tm_bem_steklov_symmetric`, curved P2 panels), and the coils (PF/CS at
  n = 0 from `gs_coils`, RMP at n ∈ nfp ℤ from `coils_3d`) through their traces
  on Γ_c. At n = 0 the multivalued part is carried by a unit-circulation
  filament inside Γ_c, so the exterior unknown is single valued.

Equilibrium is a stationary point of

L = W_p[X] − (1/μ0) E_v[X, Φ̃] + λ·C(X),
E_v = ∫_shell |∇Φ|²/2 + Σ_m c_m [⟨S_n u_m, u_m⟩/2 − ⟨h_m, Φ̃_m⟩_Γc],

with W_p the plasma energy at frozen fluxes, −E_v/μ0 the vacuum co-energy at
fixed coil currents and fixed c, u_m = Φ̃_m − a_m on Γ_c (a_m the external
trace, h_m the external normal field) and C the shell-map constraints. The Φ̃
equations are vacuum magnetostatics with B·n = 0 on Γ_p and continuity of B·n
and B_t on Γ_c. The Γ_p map equations give [[p + B²/2μ0]] = 0 as the natural
traction. The plasma position is not a [[B²]] relaxation: it follows from
the coupled Newton system with the coil traces fixed on Γ_c. Everything is
per field period (c_m = 2π/nfp at n = 0, π/nfp otherwise). The vacuum
density |cof(DX) g|²/(2μ0 J) is a generated leaf. FortSym proves its
reduction to R|∇Φ|²/2μ0 for the identity cylindrical map.

## Newton method

The KKT matrix is symmetric and indefinite: the vacuum block is negative
definite, and with fixed coil currents the vertical mode is a negative
direction of the reduced plasma Hessian. Newton therefore uses an LDLᵀ
(MUMPS) or LU (SuperLU) factor of the exact matrix, never an energy descent.
Globalisation:

- merit Σ g²/|H_ii| (primal rows) and Σ g²|H_xx| (constraint rows)
- Levenberg damping on the plasma map rows only
- `tangential_damping` adds μ_t |H| t tᵀ to the plasma node blocks of the
  Newton matrix only, so the equilibrium is unchanged. It damps the n = 0
  tangential near-null (tangential flow on each surface weighted by 1/B_φ,
  which keeps the surfaces, the poloidal flux and the toroidal-flux 2-form).
  μ_t lies below the vertical eigenvalue in this metric. The damping is
  reduced by 100 after accepted full steps
- trust radii of 2 % of the Γ_c extent for displacement and 0.5 rad for ω.

Φ̃ and λ are first solved at fixed geometry. The shell-map rows carry
toroidal-field-scale forces on shell nodes that the multipliers absorb
exactly, and their O(ε²) change after an RMP step would dominate the merit.
Cᵀ is therefore factorised once (it depends only on the reference), λ is
re-solved after every trial step, those rows are zero, and the Γ_p plasma
rows carry the corrected boundary force. One MUMPS handle keeps the analysis
across factorisations (`sparse_refactor`). The first try of each later Newton
step is FGMRES on the current KKT matrix preconditioned by the previous
factor (relative residual 1e-10 within 20 iterations, else refactorise).
FortSparse reads CSC, so blocks that are not symmetric are passed transposed.

`save_state`/`load_state` restart from a converged axisymmetric state.
`linear_response` makes one exact Newton step restricted to n ≠ 0. At an
axisymmetric state that is the exact ε → 0 limit of this discrete system.
`gamma_c_scale` and `gamma_c_modes` give a scaled 2D boundary with low-pass
Fourier smoothing as Γ_c for in-vessel coils. The driver checks coil
clearance and plasma margin, and `max_area` is passed explicitly so the
plasma mesh does not follow the Γ_c spacing.

N1's gauge (transversal displacement plus ω, axis expansion) fails here:
material slides along surfaces only through ω₀, whose ω₀ = f(χ) part is a
continuum null. A small gauge term lets Newton drift along that null and drag
the surfaces, pinning ω₀ over-constrains the map, and leaving ω₀ free makes
Newton crawl.

### Stopping

With a positive `residual_tolerance`, success requires that absolute residual
in σV units. Relative merit, small increments and a stagnation heuristic
cannot bypass it, and an unmet absolute target returns not-converged even
when no acceptable step remains. Without an absolute target, the
relative-merit and stagnation rules apply. `max_iterations` caps accepted
Newton steps. The residual is evaluated before the first step and after the
last allowed step. With zero steps, a loaded state is checked against the
same stopping criterion and the last step is zero. The relative merit is zero
for an exactly zero initial merit.

### Vertical mode

`ideal_fb_rigid_stiffness` reports the generalised force F_Z, F_R and
stiffness K_R, K_Z of rigid R and Z shifts, with shell map, Φ̃ and λ
re-solved. With fixed coil currents K_Z < 0: the vertical mode is unstable and
much softer than the radial one, and Newton converges to the saddle. The
remaining vertical force over K_Z is the vertical position uncertainty.
`rigid_vertical = .true.` applies dZ = -F_Z/K_Z after every accepted step,
kept only if the merit decreases.

## Relabelling (slide) gauge

A map of the reference onto itself that keeps χ and the toroidal-flux 2-form
b3 dR dZ moves points with v = f(χ) ∇^⊥χ / b3 for any f. The fields, pressure
and surfaces do not change, so this is an exact continuum symmetry and
near-null once discretised. The straight Newton step along it leaves the
curved surfaces at second order, and the discrete minimiser along the null
carries no physics, so an ungauged solve creeps along it.

The gauge holds the b3-weighted slide moments of the displacement from the
start at zero,

M_l(u) = ∫ φ_l(ρ) b3 v · u dR dZ,

with φ_l the C¹ partition of unity in ρ = (1 - T)^1/2, one layer per element
layer (the nested ω gauge of the map lane). The moments enter the Newton
matrix as bordered Lagrange rows, and the merit is taken with their
multiplier removed. Integration by parts shows that M_l vanishes for every
curl-free u (translations, elongation). Offset starts therefore need no
relabelling, and a smooth f restores the moments for any continuum
equilibrium (`ideal_fb_slide_gauge_curl_free`).

The gauge metric matters. Holding the Euclidean nodal projection onto
P_k(2T - 1) v at zero does not leave translations free. Removing every n = 0
tangential component of the plasma gradient is not a gauge either: where the
surface tangent is R, these components include the net force on the plasma,
so an offset start stops short of the equilibrium (FB-D4).

## Inputs and the offset start

`gs_free_3d --config in.nml` (`&gs_free_3d`) reads a gs_free result (`mesh.dat`,
`profile-law.dat`, `summary.dat`, coil table, Γ_c curve). The frozen data are
the 2D state pushed forward by an offset map T: a translation (offset_r,
offset_z) or an elongation about the axis. So X = T⁻¹ is the exact target and
the seed X = id is displaced from it. Profiles are clamped to the plasma side
and p is measured from p_edge, since the map lane sees absolute pressure at
Γ_p and GS sees only p′. Outputs: `summary-3d.dat` (Newton report, boundary
distance ψ/|∇ψ| to the 2D boundary at every φ plane, interior surface defect,
Γ_p normal amplitude per n) and `boundary-3d.dat`.

## Verification

- `ideal_fb_derivatives`: gradient of L against central differences and the
  KKT Hessian against gradient differences, all blocks, N = 0 and N = 1
  (nfp = 3), symmetry to roundoff.
- `ideal_fb_vacuum_exact_n0_p{2,3}`: exact n = 0 oracle (PF filaments plus a
  current filament, Γ_p one of its flux surfaces, the shell solution must be
  that field), relative L2 error of B under refinement of Γ_c.
- `ideal_fb_vacuum_gamma_c_independence_n3`: n = 3 field of a 3-fold window
  coil set at shell probes, independent of the scale of Γ_c.
- `gs_free_3d_nl3a_fixture_return_{r0,rp,rm,zp,zm,el,gzm}`: offset starts
  (±R, ±Z, elongation, Z with `rigid_vertical`) on the gs_free fixture return
  to the state of the unshifted start, measured by the gauge-invariant
  boundary distance of the mapped Γ_p nodes and the interior surface defect.
- `ideal_fb_vertical_newton`: for N = 0 and N = 1 (nfp = 3), the
  slide-bordered Newton matrix against central differences of the gradient
  (the border rows exactly), its symmetry and the net vertical force row. A
  retained constant manufactured load makes a discrete state with vertically
  displaced Solov'ev frozen data an exact target. Γ_p is the zero-pressure
  level of that data, so the frozen field is tangent to Γ_p as the slide
  gauge assumes. The start is the target shifted rigidly in Z and projected
  onto the gauge set. Pure gauged Newton (`ideal_fb_newton_step`) returns
  quadratically. This is a manufactured discrete solver oracle, not an
  analytic coil-supported free boundary.

## Discrete hypothesis diagnostics (FB-A2, FB-C5, FB-D2, FB-E1)

`ideal_fb_hypotheses` evaluates, at the current state, the open discrete
hypotheses of [free-boundary-theory.md](free-boundary-theory.md). These are
diagnostics, not stopping criteria. `gs_free_3d` writes them to
`summary-3d.dat` with `hypotheses = .true.`, and prints them at every Newton
state of a verbose solve with `monitor_hypotheses = .true.`.

- (V) A_h + S_h ≻ 0: the asymmetry of the Galerkin W and V of every
  harmonic before FortFEM symmetrises them, λ_min of every S_k, and the
  extreme eigenvalues and asymmetry of −μ0 H_ΦΦ (dense).
- (R) full row rank of R = [∇C; M] on the map unknowns: σ_min from inverse
  iteration through the factor of [I Rᵀ; R 0] (nonsingular iff R has full
  row rank, the value is an upper bound of σ_min), σ_max by power iteration.
  Full rank means σ_min > 1e-10 σ_max.
- S_red: the exact Schur complement S_q of the KKT matrix onto the plasma
  positions (one sparse solve per Γ_p-coupled plasma unknown, with the shell
  map, Φ̃ and λ eliminated), restricted to ker M with a QR basis. Since ∇C
  fixes the shell map as xs = E q, this is Zᵀ S_map Z with Z = [I; E] Z_M,
  Z_M orthonormal in the Euclidean metric of the plasma coefficients
  (eigenvalues in J/m² per field period). Reported: inertia with zero
  tolerance 1e-10 max |λ|, smallest |λ| and the overlap of the lowest
  eigenvector with the rigid Z shift.
- The slide multiplier of the merit projection (FB-C5) and the residual it
  removes, in σV units.
- The bordered KKT inertia implied by FB-D2, In(S_red) + (r, r + dim Φ̃, 0).
  The reduced inertia is computed densely (np, nf ≤ 8000).
  `ideal_fb_hypotheses_bordering` checks the relation against a dense
  Bunch–Kaufman LDLᵀ of the slide-bordered KKT matrix on a small mesh for
  N = 0 and N = 1.

At a converged axisymmetric state with fixed coil currents, S_red has one
negative direction, the vertical mode. A rigid Z shift gives a Rayleigh
quotient that bounds λ_min from above.

## Landreman axisymmetric benchmark

`ideal_fb_landreman_axisymmetric` drives the N = 0 free-boundary map solver
with an independently constructed external field.
`src/mhd/landreman_benchmark.f90` provides frozen data and the
`ideal_fb_set_drive` sampler contract.

The source is [Landreman v2, equations (7)–(8)](https://arxiv.org/html/2609.26742v2#S2.SS1),
with μ0 = 1, δ = 0.01, ψ = (R² − 1)²/4 + Z² and S0 = {ψ = δ}:

- B_in = (2Z/R, sqrt(1 − 4ψ)/R, 1 − R²) in (R, φ, Z) components
- p̃ = 2(δ − ψ), with zero pressure at S0
- J = curl B_in = (4Z/(R sqrt(1 − 4ψ)), 2/R + 2R,
  −2(R² − 1)/sqrt(1 − 4ψ)).

`gen/gen_landreman.f90` emits primal, JVP and VJP leaves in
`src/generated/milca_landreman_leaves.f90`. Six exact FortSym zero tests check
divergence, field tangency, all three force balance components and current
tangency. CTest checks the invariants at roundoff, the current against an
independent closed form, field derivatives by finite differences, and JVP/VJP
pairing.

**Plasma-current field on S0.** The toroidal current is integrated over the
meridian section with FortFEM's ring Green function. Boundary-centred Duffy
rays in (u = (R² − 1)/2, Z) remove the leading singularity. The poloidal
current's Biot–Savart field is purely toroidal, (F(ψ) − F(δ))/R inside and
zero outside, and its continuous trace on S0 is zero. This gives the full
boundary vector B_J.

**External field.** B_in − B_J on 96 S0 points is fitted by 24 toroidal ring
sources on ψ = 9δ, outside Γ_c = {ψ = 2.56δ}, by SVD with cutoff 1e-12. The
TF part is F(δ)/R, with F(δ) = sqrt(1 − 4δ). The sources lie outside the open
solid torus D_c and the TF singular axis is excluded, so the fitted field is
vacuum there. Half-step and shifted holdout points check the fit and the full
traction defect, and finite-difference curl and div at 1.2, 1.4 and 1.6
sqrt(δ) check the continuation. Agreement with the exact exterior field B_x is
sampled only, so G4 for the exact field remains a hypothesis: neither a small
residual nor exterior source placement validates analytic continuation of the
exact Cauchy data.

**Drive.** The sampler supplies the fitted external field plus the
c = −I_p circulation filament. B_J itself is not added: its exterior
multipoles are the BEM's unknown plasma response. The external field has zero
poloidal period. The reference toroidal cycle is a coaxial longitude with
linking number zero with the circular magnetic axis, and both interior and
external toroidal periods are 2πF.

**Second lane.** The same test runs `milca_gs_free_boundary` on both meshes
with the fitted rings as filament coils. Its χ = −ψ convention requires
p′ = 2/μ0, FF′ = 2 and circuit current scale 1/μ0 for the dimensionless ring
coefficients. The target-mean boundary functional sets χ_b on S0, without
manufactured load. The converged χ − χ_b and poloidal field are compared with
δ − ψ and B_in, and the boundary flux error divided by |∇ψ| is a distance
indicator.

**Map-lane distance.** An explicit projection onto S0 along radial lines in
(u, Z) gives a sampled upper estimate of the nearest-surface distance,
including edge interiors, not a whole-surface bound. The solve starts from
S0 with the physical gradient and requires an absolute residual below 1e-8
in σV units. Family 1 has closed lines, so this tests stationarity and
refinement, not nondegeneracy or offset-start recovery.

**Acceptance.** 1 % of the scales a = sqrt(δ), 2a for the poloidal field and
2δ for pressure: 1e-3, 2e-3 and 2e-4. The drive field defect receives 1 % of
the field allowance (2e-5). The stress tolerance follows
|B·dB| + |dB|²/2 + |dp| with |B| ≤ 1.2 as the engineering scale. Errors must
also fall under refinement. These are benchmark tolerances, not solution
bounds from FB-E2.

**Curved panel pairs.** On a pair of adjacent curved panels of the Γ_c
boundary-element operator, the successive Gauss rule does not reach its
tolerance up to degree 96. An explicit chart of the shared edge converges at
low degree and is consistent under changes of degree and metric aspect, which
is a consistency check, not an independent accuracy bound.

The sheared family has p′ = −1/λ² in its paper's flux normalization and must
not reuse family 1's pressure law. `ideal_frozen_t%evaluate(point(2), ...)`
cannot encode 3D frozen data.

## Harmonic-pair stability audit

Axisymmetry decouples distinct |n|, but the cross term between B_pol·grad and
(B_φ/R) ∂_φ couples the cosine and sine phases of the same n, and a helical
displacement needs both. `ideal_fb_mode_stability` therefore retains
(R_cos, Z_cos, R_sin, Z_sin) at every plasma node and both phases of every
shell, potential and multiplier unknown. Either phase index selects this
block. Nonaxisymmetric states are rejected. A single-phase restriction drops
the cross term retained in `plasma_hessian`, and on the external kink below
the cosine-only displacement has positive energy while the coupled pair is
unstable.

The probe runs up to 800 inverse iterations (`iterations`) and returns the
unshifted Rayleigh quotient with a relative residual in the |diag H| metric.
A residual above 1e-6 returns `IDEAL_FB_NOT_CONVERGED`, and the driver
excludes failed probes from its minimum. A negative converged value witnesses
a discrete negative direction. Positive values near a finite set of shifts do
not count negative eigenvalues and do not prove stability. The n = 0 slide
null and FB-D2 hypotheses need the bordered diagnostics.

### Independent cylindrical external kink

`gen/gen_ideal_fb_kink.f90` proves with exact FortSym zero tests the
divergence, two force-balance components, the energy identity, its
surface-term transfer and the standing-wave control. With mu0 = a = 1,
B = (-y, x, B_z), p = 1 - x² - y² and a rigid displacement
xi = (cos(kz), sin(kz), 0), let q = k B_z. Then div xi = 0 and
Q = curl(xi cross B) = (q - 1)(-sin(kz), cos(kz), 0). In units
C = pi a² L/(2 mu0), the energy-principle volume term is

    delta W_plasma / C = |Q|² + J·(xi cross Q) = q² - 1.

For the unbounded vacuum, Phi_1 is proportional to K_1(kr) sin(theta-kz).
Its Dirichlet-to-Neumann factor is f(ka) = K_1/(K_1 + ka K_0), so

    delta W_vacuum / C = f(ka) (q - 1)²,
    delta W_total / C = q² - 1 + f(ka) (q - 1)².

At ka -> 0, f -> 1 and the total is 2q(q - 1), unstable for 0 < q < 1.
The raw map/co-energy ledger assigns q² to plasma and f(q-1)²-1 to vacuum.
The surface term of magnitude 1 is transferred before comparing with the
energy-principle split. The generator emits the raw terms, total and
standing-wave control with JVP/VJP under `test/generated/`.

`ideal_fb_external_kink` embeds this cylinder in a torus at R/a = 80, 160,
with n = 8, 16, k = n/R = 0.1 and B_z = 10q fixed. Increasing R at fixed n
while scaling B_z would retain curvature at leading order and is not this
cylinder limit. The toroidal states have a finite-curvature equilibrium
defect, so they are an asymptotic energy oracle, not exact toroidal
equilibria. K_0 and K_1 are evaluated by their integral representation. The
test uses `ideal_fb_hessian` and the fixed-plasma vacuum Schur solve of the
stability probe, with decaying exterior and no conducting wall, and checks
the three raw terms against the cylinder for q = 0.5 and 1.5 with error
decreasing in R/a. At ka = 0.1 the cylinder totals are
delta W_total / C = -0.50601 (q = 0.5) and 1.49399 (q = 1.5).

### DCON comparison limits

DCON constructs W_T = W_P + W_V in `dcon/free.f`, normalizes boundary response
vectors with `jmat/v1` and contracts both matrices with the same eigenvector,
without a volume kinetic-energy norm. MILCA uses |diag H|, so DCON energies
and a MILCA Rayleigh quotient are not directly comparable. The MILCA ledger
prints raw plasma, vacuum, exterior, constraint and total half-quadratic forms
for the same converged vector. Exterior is the negative potential co-energy
trace term. Vacuum includes it and the shell geometry work, so it is not added
a second time. Γ_c is a transparent coupling surface, not a conducting wall.

MILCA's frozen pressure has gamma = 0 (`gen/gen_ideal_map.f90`), without an
incompressibility constraint or mass-density operator. The cylinder
displacement above is incompressible, so its comparison does not rely on
reading gamma = 0 as incompressibility. Equivalence of the full regular
displacement space of a device case with DCON's minimized singular-surface
response space needs matched equilibrium data and the same boundary
displacement. A 2D MILCA re-solve and an imported DCON state are not identical
because they share a name.

FB-D2 relates the physical Morse index to bordered KKT inertia only under
vacuum-block negativity and full rank of the constraints plus slide rows. The
shifted probe establishes neither hypothesis nor an inertia count.

## Harmonic inertia and near-zero Schur probes

`ideal_fb_mode_inertia` counts the paired real harmonic spectrum below supplied
shifts. For the plasma/rest partition `K = [A B; B^T C]` and the positive
diagonal plasma metric `M`, it uses
`In(S - sigma M) = In(K - diag(sigma M,0)) - In(C)`, with
`S = A - B C^-1 B^T`. Both factorizations use FortSparse real indefinite
LDL^T with AMD ordering and bounded blocked panels with scalar pivot recovery.
A positive diagonal congruence controls the mixed physical units. Singular
elimination or uncertain pivot signs reject the diagnostic. Computed-pivot
inertia is a floating-point diagnostic, not an exact-real or continuous
spectral certificate. The n = 0 slide-gauge reduction is not included. The
driver enables this n > 0 diagnostic with `inertia=.true.`, with default
shifts 0, 1e-9, 1e-8 and 1e-7 in the diagonal metric.

`eigen_backward_error=.true.` selects `ideal_fb_mode_lanczos`. It applies the
Schur complement through a fixed-rest solve, and shift-invert through the full
KKT solve, without a dense plasma matrix. FortNum checks the original
Euclidean residual at tolerance 1e-10, using an observed lower estimate for
the Schur norm and the exact diagonal-mass norm, which can make acceptance
stricter than the exact norm. The residual radius is the metric-scaled
residual norm of a unit-metric vector. It indicates proximity to some discrete
eigenvalue under exact Schur elimination and does not identify the lowest
branch, so an extremal or sign claim needs inertia and a resolution study.

Both diagnostics require a residual-converged axisymmetric equilibrium.
`ideal_fb_schur_spectrum` extracts and eliminates a small dense harmonic
Hessian, compares its full spectrum with sparse inertia at three shifts,
checks the Lanczos pair against its residual allowance, and rejects a
nonaxisymmetric input.

## Physical inertia

`fb%mass_density > 0` replaces the |diag H| metric of `ideal_fb_mode_inertia`,
`ideal_fb_mode_lanczos` and `ideal_fb_mode_stability` by the physical
perpendicular inertia of a uniform mass density: per point
rho J (P e_a).(P e_c) for the chart tangents of the two position
coefficients, with B = DX b / J and P = I - B B^T/|B|^2 (generated leaf
`dw_point_mass` of `gen/gen_ideal_dw.f90`), assembled on the element blocks
of the plasma Hessian. At gamma = 0 the parallel displacement carries no
energy, so this perpendicular norm is the minimal kinetic energy and the
eigenvalues are omega^2 of the full ideal model. The default 0 keeps the
|diag H| metric.

`ideal_fb_physical_kink` (label `slow`) embeds the uniform-current cylinder of
the [external-kink check](#independent-cylindrical-external-kink)
(q = 0.5, ka = 0.1, rho = 1.3). The lowest n = 1 eigenvalue approaches the
free-boundary cylinder minimum -0.5268153501/rho of `milca_ideal_cylinder` as
R/a grows, with the two real phases as the two lowest eigenvalues.

## Compressibility

`fb%adiabatic_index = gamma > 0` (with `mass_density > 0`) adds the adiabatic
energy to the mode spectra. The equilibrium functional freezes the pressure p
per reference volume (gamma = 0), and the solved map has a Jacobian J0 /= 1.
An adiabatic displacement freezes p J^gamma instead, so its internal energy
per reference volume is e(J) = p J0 (J/J0)^(1-gamma)/(gamma - 1). At J = J0
its gradient in DX equals that of -p J, so the equilibrium is unchanged, and
its Hessian exceeds that of -p J by (gamma p/J0) dJ dJ^T, which is
gamma p J0 (div xi)^2 per reference volume. `gen/gen_ideal_dw.f90` proves
both statements entry by entry for a general DX and ties the increment to the
adiabatic Hessian at the identity map.

The position gauge has no parallel displacement, which is harmless at
gamma = 0 and wrong at gamma > 0, where the parallel motion sets div xi. The
third plasma unknown is therefore a nodal scalar beta with the displacement
e_1 dq_1 + e_2 dq_2 + beta B. At an equilibrium the frozen-in energy does not
see beta B, so the position-gauge Hessian is kept, and beta enters only
through its compression dJ = J0 B.grad beta = b.d(beta)/ds (div B = 0) and
through the full inertia rho J |xi|^2 (generated leaves `dw_point_adiabatic`
and `dw_point_inertia`). The added stiffness is positive semidefinite. Taking
the toroidal displacement as third unknown with the frozen-in Hessian on all
three components gives wrong eigenvalues (a gamma -> 0 limit away from the
gamma = 0 value).

`ideal_fb_physical_kink` repeats the embedded cylinder at gamma = 5/3, where
the cylinder minimum moves to -0.5261629893/rho, and
gates the eigenvalue shift between gamma = 0 and 5/3 on one torus against the
cylinder shift, since the shift is smaller than the aspect-ratio error of
either eigenvalue. At gamma -> 0 the three-unknown problem returns the
gamma = 0 eigenvalue. The external kink is nearly incompressible and tests the
size of the adiabatic term only weakly. The fixed-boundary cases below test
it.

## Fixed-boundary spectrum

`ideal_fb_init_fixed` sets up the plasma alone inside a fixed wall, the
boundary of the mesh, and `ideal_fb_fixed_mode` returns, for one toroidal
harmonic, the eigenvalue omega^2 nearest a shift and the number of
eigenvalues below it (inertia of one supernodal LDL^T of K - shift M, which
also serves the shift-invert Lanczos). The blocks are those of the mode
spectra above: position-gauge Hessian, adiabatic term, parallel unknown and
physical inertia. Element blocks are added straight into the sparse
matrices, so the memory is that of the matrices and their factor.

The wall must be a flux surface. The position gauge removes the toroidal
displacement by adding a multiple of B, which turns a toroidal slip on the
wall into a poloidal one. The wall condition is therefore xi.grad chi = 0
with a free slip along the wall, and the parallel unknown stays free.

- The slip is tangent to the discrete wall everywhere: on a wall edge X(s),
  s in [0, 1], it is tau(s) X_s with tau linear in s, a cubic field for cubic
  elements. The unknowns are the slip lengths u at the wall vertices.
- A point that slides by u stays on the wall only with the second-order
  shift u^2/2 dt/ds (t the unit tangent). The wall force, the energy
  gradient g at the wall node, does work on it, which adds g.dt/ds to the
  stiffness of u (half of it for a cosine or sine mode). On a level curve of
  chi, dt/ds = -(t.H t/|grad chi|) grad chi/|grad chi| with H the Hessian of
  chi, taken from a central difference of the frozen gradient.

Both points are required. The failures without them are in
[lessons/ideal-mhd-stability.md](lessons/ideal-mhd-stability.md).

`milca_nested_ring_mesh` builds the reference mesh: rings of curved P2 or P3
triangles between consecutive surfaces rho_k, all nodes on the image of a
regular (rho, theta) lattice, and a fan at the axis. The radial spacing is
independent of the poloidal one, which the minimum-angle refinement of the
unstructured mesher does not allow.

`ideal_fb_fixed_kink` (label `slow`) is the n = 1 internal kink of the
Solov'ev equilibrium of the flux-coordinate oracle ([stability.md](stability.md):
elongation 1.5, q from 0.89 to 1.15, wall at psi_N = 0.8, rho = mu0 = 1,
gamma = 5/3, oracle omega^2 = -1.30328e-3 in PEST and -1.30331e-3 in Hamada
coordinates). Rings are packed at q = 1 with the spacing growing by 1.25 per
ring between h_min and h_max in rho = sqrt(psi_N/0.8). The test gates the
unstable count (the two real phases of one mode), the decrease of the error
under refinement and the distance to the oracle. The values approach the
oracle from above, as a Ritz value must.

`ideal_fb_fixed_pinch` is the fixed-wall m = 1 kink of the screw pinch of
rung R2 (Btheta = r, Bz = sqrt(1/4 + r^2), p = 3/2 (4 - r^2), wall at
a = 2, kz = -0.4) as the toroidal harmonic n = 0.4 R0 of a torus with major
radius R0, on uniform rings. The cylinder oracle `milca_ideal_cylinder` gives
omega^2 = -0.1949752661 at gamma = 0 and -0.1486421297 at gamma = 5/3.
Compression changes this eigenvalue by 24 %, so the case checks the size of
the adiabatic term and not only its presence. The bent pinch is not a toroidal
equilibrium, and its distance from the cylinder oracle falls as (a/R0)^2. The
test gates that rate, the distance at the largest R0 for gamma = 0 and 5/3,
and the absence of eigenvalues far below the oracle.

Limits. Sparse matrices and the factor interface use default integers, so a
mode matrix is limited to 2^31 - 1 stored entries (about 10^7 unknowns
here). FortFEM stops with a message at that point. The slip is linear per
wall edge, so its part of the error is second order in the poloidal spacing
at the wall.
