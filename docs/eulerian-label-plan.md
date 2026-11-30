# Label-field equilibrium without locking

The (χ, g) pair with axis unknowns is the polar form of the
[flux map](flux-map.md), which replaces it
([equilibrium-roadmap.md](equilibrium-roadmap.md), [lane audit](equilibrium-lane-audit.md)).

Question: which discrete spaces make the label formulation of
[eulerian-3d.md](eulerian-3d.md) stable and free of locking on a mesh that is
not aligned with the labels, in 3D and for non-nested surfaces?

## 1. Defect

Symbols as in [eulerian-3d.md](eulerian-3d.md): A the vector potential, χ the
label, λ̃ the multiplier of B·∇χ = 0, p(χ) and C(χ) the profiles, h_θ the
winding form about an O-line, h_φ the toroidal harmonic form.

The kernel of B·∇ is the flux functions f(χ). On a mesh not aligned with χ_h,
f∘χ_h is not a spline for nonlinear f, so:

- a field tangent to the surfaces with a nonlinear flux profile is not in the
  trial space of A, and the weak constraint with an equal-degree multiplier
  locks (G2a: the B error does not fall under refinement),
- a smaller multiplier space cannot absorb the pressure equation, and χ
  takes the error at O(h) (G2).

## 2. Tangent fields in closed form

Every divergence-free field tangent to the level sets of χ is, locally,
B = ∇α×∇χ. Around O-lines and the torus, α is multivalued, and its
multivalued part is a flux function times an angle:

    α = g + Σ_j a_j(χ) θ_j + b(χ) φ,   g single valued.                 (1)

With ∇θ_j = h_θ,j (one winding form per O-line) and ∇φ = h_φ:

    A = g ∇χ + Σ_j F_j(χ) h_θ,j + G(χ) h_φ,   F_j' = −a_j,  G' = −b,     (2)

    B = ∇×A = ∇g×∇χ + Σ_j F_j'(χ) ∇χ×h_θ,j + G'(χ) ∇χ×h_φ,               (3)

    B·∇χ = 0  pointwise, for every g, F_j, G.                            (4)

(3) uses ∇×(g∇χ) = ∇g×∇χ and ∇×(F(χ)h) = F'∇χ×h, because ∇×h = 0 away from
the O-lines. The line current 2π F_j(χ(X_j)) δ_X at an O-line X_j vanishes
for F_j(χ(X_j)) = 0. F_j and G are the toroidal and poloidal flux profiles.
In axisymmetry the poloidal part of (2) is ψ = G(χ), the Grad–Shafranov
form, and F with g carries the toroidal field.

(2) is a direct (Eulerian) Clebsch representation. χ and g are fields in
physical space on a mesh that does not follow them. VMEC, GVEC and DESC are
inverse: they solve for the map x(s, θ, ζ) from flux coordinates. In (2)
the topology of the level sets of χ is free:

- several magnetic axes and island chains: one h_θ,j per O-line, profiles
  per region,
- separatrices: χ has a saddle and is smooth there, h_θ,j is smooth away
  from its own O-line. The q → ∞ of flux coordinates moves into g: with θ*
  the straight-field-line angle, g = Φ'(χ)(θ* − θ) + k(χ), and Φ' grows like
  log|χ − χ_s|. g jumps across the separatrix by a function of this
  amplitude. B does not see the jump (its gradient is normal to the
  surfaces), but a continuous g on an unaligned mesh does (E2a).

Clebsch coordinates do not generalise to non-nested surfaces, Clebsch
fields do.

Relation to flux coordinates. VMEC writes B = ∇ζ×∇Ψ + ∇Φ×∇(θ + λ) with Ψ,
Φ the poloidal and toroidal flux. With α = g − F'(χ)θ − G'(χ)φ the field-line
label of (2), F ↔ −Φ/(2π), G ↔ Ψ and g = Φ'(χ) λ up to k(χ):

| | VMEC | label lane |
|---|---|---|
| surfaces | R(s, θ, ζ), Z(s, θ, ζ): positions of fixed labels | χ(R, φ, Z): the label at fixed positions |
| field-line angle | λ(s, θ, ζ) | g(R, φ, Z) |
| profiles | Φ(s), ι(s) or current, p(s) | F(χ), G(χ), p(χ) |

In axisymmetry the lane is Grad–Shafranov with ψ = G(χ). Straight-field-line
angles follow from θ* = θ + g/F', Boozer angles from them by the usual
transform. SPEC keeps a few nested interfaces and relaxed (Beltrami) volumes
with flat pressure, the lane keeps labels and a continuous p(χ) everywhere.
Its field is integrable by construction (B·∇χ_h = 0 pointwise): a thin
chaotic layer at a separatrix is replaced by the separatrix, wide chaos needs
an unlabelled region (section 6).

## 3. Place among the lanes and prior work

In the lane table of [equilibrium-core.md](equilibrium-core.md) (D2) this is
the label lane:

| Lane | Unknown U | B = P(U) | Constraint set | Gauge | Seed |
|---|---|---|---|---|---|
| label | χ, g ∈ V0, F_j, G splines in χ, O-lines X_j | (3) | B·∇χ = 0 exactly, p = p(χ), topology of the level sets of χ | g → g + k(χ), relabelling | ψ lane or map lane |

It is ideal and keeps the topology of χ, like the map lane, but on a fixed
or ALE mesh in physical space, like the free-B lane. It shares the D3
Maxwell-stress residual and the D8 cross-lane checks. Against the free-B
lane's NN2 closure (parallel pressure diffusion) it is the ideal limit with
labelled pressure.

Prior work:

- Kruskal and Kulsrud, Phys. Fluids 1, 265 (1958), section H: B =
  ∇ψ×∇ν with ν = λ + η χ'(ψ) − θ, single-valued λ and multivalued angles,
  and W stationary over (p, λ, ψ). This is (2) for nested surfaces and one
  axis, as an analytic variational principle. The representation is not
  new.
- Terradas and Neukirch, A&A 671, A31 (2023): Euler potentials (α, β)
  as finite-element fields in a fixed 3D box, solved in physical space, with
  open, line-tied field lines and single-valued potentials. No toroidal
  topology, winding parts or net current.
- Cheng, GRL 22, 2401 (1995) (abstract only) and Zaharia et al., Ann. Geophys. 22, 251
  (2004): B = ∇ψ×∇α for the magnetosphere, solved in inverse form.
- Chodura and Schlüter, J. Comput. Phys. 41, 68 (1981): nested surfaces as
  Lagrangian coordinates allow one axis, a space-fixed Eulerian grid several,
  at the price of flux not attached to the plasma motion (p. 69). W =
  ∫(B²/2 + p/(γ − 1)) is minimised under δρ = −∇·(ρξ), δB = ∇×(ξ×B) by
  friction, gradient and conjugate-gradient iterations on a staggered grid
  (mass at cell centres, magnetic fluxes on faces, E on edges, force from
  the discrete energy). Solov'ev converges at order 2 in the displacement
  (Fig. 7), ι drifts by flux loss on coarse grids (Fig. 8), and a
  double-star equilibrium with two axes and a separatrix is computed
  (Fig. 13, quadrupole on an l = 3 field, A = 16, β = 0.03). No label: tangency and ι are not preserved discretely,
  and topology is whatever the relaxation reaches.
- Hender, Carreras, Garcia, Rome and Lynch, J. Comput. Phys. 60, 76 (1985),
  NEAR: the Chodura–Schlüter relaxation on vacuum flux coordinates used as a
  fixed grid, Fourier in both angles and finite differences in radius, to
  allow flux-surface topology to change with pressure. It is far more
  economical than the cylindrical grid and agrees with Chodura–Schlüter at
  low β. Panici et al.,
  J. Plasma Phys. 89, 955890303 (2023), sections 1–2, place both in the
  move to spectral angle representations.
- Reiman, Pomphrey and Boozer, Phys. Fluids B 1, 555 (1989): the limiting
  form of a 3D equilibrium near a separatrix with nonzero toroidal field. In
  hyperbolic coordinates ξ = aρ cosh α, η = cρ sinh α about the x-line (a, c
  from the second derivatives of the helical flux), the magnetic angle is
  Θ = −a c B_0 α/(2 q_h) + Θ_1 and q_h ∝ ln(1/√Ψ_h): the straight-field-line
  angle carries the hyperbolic angle α, the singular part of g near X
  (section 4a, E2b). ∇p vanishes on the x-line and the pressure-driven
  current stays finite at the separatrix, unlike on a rational surface.
  They propose this local solution for equilibrium codes, as axis
  expansions are used.
- HINT, PIES, SIESTA (abstracts only): Eulerian or mixed equilibrium codes without a label
  field. SIESTA's V3FIT coupling uses normalised pressure as a diagnostic
  label.
- Degond, Lozinski, Narski and Negulescu, J. Comput. Phys. 231, 2724 (2012),
  and Deluzet and Narski, Multiscale Model. Simul. (2019): the kernel of B·∇
  is reached by penalty, multiplier or iteration for a given b. The latter
  name the failure without functions constant along b in the discrete space
  locking (after Babuška and Suri 1992), the counterpart of section 1.
- Cianciosa, Hirshman, Seal and Shafer, Plasma Phys. Control. Fusion 60,
  044017 (2018): V3FIT with VMEC + SIESTA reconstructs DIII-D 154921 with
  islands from 377 signals. The island size is the amplitude of an
  artificial helical seed perturbation (with artificial resistivity) fitted
  to the data, the phase follows from fitted n = 1 coil currents, the
  Jacobian is finite differences, and stellarator island divertors are
  named out of reach.
  In (2) the island size is the island toroidal flux, a physical invariant,
  the nested solution is its zero limit, and Newton gives the derivatives
  (section 4a).
- MRX (arXiv:2510.26986, see [equilibrium-nonnested.md](equilibrium-nonnested.md)):
  FEEC relaxation in physical space with δB = ∇×(v×B), no label.

Eulerian equilibria with several axes and a separatrix are not new
(Chodura and Schlüter 1981). Not found in the literature searched, with
thin results on enrichment: a discretisation of (2) on a mesh in physical
space with Newton that keeps the integrable topology exactly
(B·∇χ_h = 0), one winding form per O-line, the O-lines as unknowns, the
island flux as a parameter, convergence at order p, and the use of (2)
against parallel-constraint locking. Each of these stands only with its
gate (E2b, E5).

Measures beyond the force residual: enclosed toroidal and poloidal flux per
region, ι on the surfaces, and the topology (number of O- and X-lines)
against the reference.

## 4. Discrete spaces

- χ, g ∈ V0 (degree p), profiles F_j, G as 1D splines in χ with
  F_j(χ(X_j)) = 0, O-lines X_j as unknown curves (two numbers per toroidal
  node each).
- A from (2), evaluated pointwise at the quadrature points. No multiplier,
  because (4) holds exactly: the locking of section 1 cannot occur.
- Outside the plasma (scrape-off layer, vacuum) A ∈ V1 as in G1, matched to
  (2) on Γ_p by the tangential trace of A.

Energy and stationarity (μ0 = 1):

    W[χ, g, F, G, X] = ∫ |B|²/2 dV − ∫ p(χ) dV.                          (5)

- δg: ∫ (∇δg×∇χ)·B dV = ∫ δg ∇χ·∇×B dV (no wall term, since ∇χ ∥ n on
  the wall), so J·∇χ = 0 weakly.
- δχ: the force balance J×B = ∇p across the surfaces.
- δF_j, δG: one equation per profile coefficient, the flux-surface averaged
  current balance. In current mode (VMEC's I(s)) the profiles of the toroidal
  current are constraints with scalar multipliers per coefficient.

Redundancies of (2) are removed by constraints, not regularised:

- g → g + k(χ) leaves B unchanged. Constraint: g orthogonal to the 1D splines
  in χ_h (K scalar constraints, the same K as the profile splines). A ridge
  only damps this direction, and since k∘χ_h is not exactly in the discrete
  null space, Newton drifts along it or stalls.
- relabelling χ → m(χ) with p, F, G carried along. Constraint: the label is
  fixed by a profile, e.g. the toroidal flux F_1(χ) = χ Φ_edge.

Pointwise evaluation of f(χ_h) needs a quadrature that resolves the profile
splines. Profiles are one degree smoother than V0. A piecewise-cubic profile
table with jumps in F' leaves an inconsistent Jacobian and costs quadratic
convergence, a Chebyshev series in χ does not.

## 4a. Regions, islands and the island size

With several O-lines, A = g∇χ + Σ_j F_j^r(χ) h_j + G^r(χ)∇φ in region r
(each lobe or island, the region between separatrix and wall):

- in region r, F_j^r is constant for every O-line j that the surfaces of r
  do not enclose (h_j is closed there, so it adds no B), and F_j^r(χ_s) is
  continuous across the separatrix, so A is continuous,
- outside a doublet's separatrix the split of the toroidal flux between h_1
  and h_2 is a gauge choice absorbed by g. Up-down symmetry fixes it,
- region membership of a point is topological (the side of the
  separatrix), not a value of χ: inside an island χ takes values of the
  outer region,
- at an elliptic O-point θ_j is the angle in the frame where the Hessian H of
  χ_h is isotropic, θ_j = atan2 of H^(1/2)(x − X_j). The circular angle
  leaves θ* − θ = O(1) at the axis, so g is discontinuous there.

Ideal MHD conserves the flux of each region, so the island size is an input:
the island toroidal flux ΔΦ_I = −2π F_I(χ_s), with the label inside the island
the normalised island flux. It is prescribed (from data or from a resistive
or two-fluid response), zero (ideal response: no island, a shielding current
sheet at the rational surface), or fixed by ∂W/∂ΔΦ_I = 0 at fixed helicity
(one scalar equation per chain). ΔΦ_I → 0 joins the nested solution, and the
Newton factorisation gives the derivatives with respect to ΔΦ_I, the
profiles and the boundary: island width and O-line phase become parameters
of a reconstruction from measured profiles and magnetics.

Separatrices are region interfaces of the mesh. Any field-line label (θ*,
α = θ* − ιφ, g) is log-singular at a separatrix while B and A are smooth.
θ* has a layer normal to the separatrix (tangential slope ∝ 1/log|χ − 1|,
weighted by F' ∝ log|χ − 1| in B), which a mesh not aligned with the
separatrix resolves only to h^(1/2) in a band of width h (E2a, E5u). The
separatrix is therefore a block edge, the X-point a vertex, V0 for g is cut
across it, and the mesh is graded towards it (E2b).

## 4b. Angle forms and the guide field

The forms h_θ,j and h_φ in (2) need only be closed 1-forms of the right
class: one poloidal turn about O-line j, one toroidal turn. Their geometry
is free, the class is topological. Replacing h by h + ∇ψ (ψ single valued)
maps (χ, g) to (χ, g − F'(χ)ψ): the same fields, a different discrete space,
in which the part F'(χ)ψ of g is represented exactly. So the forms are
chosen near the straight-field-line angles of the solution and g stays small:

- at an elliptic O-point the angle in the frame H^(1/2) of χ_h at X (section
  4a). Without it g has an O(F') jump at X that no single-valued shift
  removes,
- between Newton passes the shift ψ ← ψ − g/F'(χ), g ← 0, g re-solved
  (adapted forms, in the sign convention of the code θ* = θ − g/F'). The
  forms move by their own rule between solves, never inside Newton, like the
  mesh,
- toroidally the form need not be ∇φ of the cylinder: an angle along the
  magnetic axis (curve frame of `milca_deck_chart`) or the harmonic toroidal
  field of the domain. For strongly shaped and figure-8 axes the cylindrical
  φ and in-plane θ are far from the field-line angles, and the adapted forms
  are essential.

Guide field. B_φ comes from F'(χ)∇χ×h_θ + ∇g×∇χ, so the toroidal flux
density follows the spacing of the label surfaces, |∇χ|. Any constant
f0 = R B_φ leaves an exact Solov'ev state, so E1 and E2 with f0 scaled test
the guide field alone. In the continuum the
guide field adds positive compressional stiffness B_φ²(∇·ξ + 2ξ·κ)².
Discretely g cannot follow grid-scale relabelings, so a relative
interpolation error h^p in ∇χ leaves an energy defect O(h^p B_φ²) of either
sign against the poloidal stiffness O(B_pol²):

    label error ∝ (B_φ/B_pol)² h^p,   Newton basin ∝ (B_pol/B_φ)².        (6)

The defect dominates once (B_φ/B_pol)² h^p ≳ 1. It shows as negative
grid-scale checkerboard modes of the label Hessian after eliminating g,
located in the lobe cores and the separatrix layer. This is the locking of
section 1 again, now in χ. The Grad–Shafranov form has no amplification:
B_φ = f(ψ)/R needs no derivative. VMEC's B^ζ = Φ'/√g has the same structure
as the label lane. Real tokamaks and stellarators have B_φ/B_pol ≈ 10–20.

Remedies, by (6): higher order p (p = 4 brings B_φ/B_pol ≈ 15 into the
asymptotic range on coarse meshes) and continuation in the guide field, as in
β. Quadrature is not the limit. The Hessian frame and adapted forms reduce g
and the axis error but do not remove the amplification. A multiplicative
update in log|χ_i − 1| fails because control points of C1 block interiors
near X carry the other sign. g of degree p + 1 with χ of degree p does not
help either.

Recipe for realistic configurations, in this order: p ≥ 4, frames and
adapted forms (toroidal form along the axis in 3D), one field period with
stellarator symmetry (on the full torus a near-shearless ι leaves near-null
label modes m ι ≈ n that the symmetry forbids), gauge by constraint,
continuation in the guide field and the shaping.

## 5. Gates

| Gate | Case | Pass criterion |
|---|---|---|
| E0 | G2a geometry, fixed χ_h, nonlinear label, unknowns g and profiles | B at the interpolation error, no locking at any mesh |
| E1 | G2: Solov'ev, χ, g, profiles and axis unknown, both labels | B and χ at order p, quadratic Newton, profile error at the 1D spline error |
| E2a | doublet with fixed labels, g fitted, unaligned mesh | measurement: order p in the lobes and outside, the separatrix band at h^(1/2) |
| E2b | E2a on a separatrix-aligned mesh, g broken across the separatrix | acceptance below, before any Newton with several O-lines |
| E2 | Solov'ev doublet (two magnetic axes, one separatrix) | as E1, both axes found, separatrix flux to the interpolation error |
| E3 | E1 through the 3D complex (M ≥ 2, n = 0 solution) | identical to E1 |
| E3b | E3 with one axis point per toroidal plane, non-axisymmetric start | identical to E3, axis curve a circle |
| E4a | exact 3D Landreman equilibria, fixed labels, g fitted | B at order p against the exact field |
| E4 | E4a with χ, g and the axis curve by Newton (sheared family), then the integer case against VMEC++, DESC and GVEC | B and χ at order p |
| E5 | tokamak with a resonant boundary perturbation, island chain, ΔΦ_I as input | continuous to the nested solution at ΔΦ_I → 0, derivatives against finite differences, minimum-energy width against a published SPEC or HINT case |
| E5u | E2a with g broken along the level set and the log slope factored out, unaligned mesh, only O and X tracked | measurement: separatrix band order |
| E6 | free boundary: plasma (2) coupled to V1 vacuum and the wall operator | E6a: axisymmetric, exact manufactured solution. E6b: 3D, exact (oracle field as source). Then Landreman–Paul QA |

E0 and E1 also run the multiplier formulation with the same enrichment of A
(V1 ⊕ span{f_k(χ_h) h}) for comparison. The representation that passes E1
with fewer unknowns and better Newton convergence is kept.

### E0, E1: single axis

With (2) the nonlinear label converges at order p where the multiplier
formulation locks. E1 is Newton on (χ, g, X, μ) with given F, G, p (FortSym
leaf `clebsch_energy_axisym`):

- ∇×(F(χ) h_θ) contains 2π F(χ(X)) δ_X, which the quadrature does not see.
  The constraint χ_h(X) = 0 is required, otherwise Newton converges to a
  state with a mesh-independent B error.
- With X fixed while argmin χ_h moves, F' ∇χ×h_θ ∝ 1/ρ at X. X is therefore
  the label minimum, ∇χ_h(X) = 0, as a Newton unknown. An outer update of X
  oscillates.
- The gradient terms F' ∇N×h_θ are ∝ 1/ρ. Gauss quadrature gets the cells
  at X wrong at O(1). A polar (Duffy) rule in the cells whose closure
  contains X fixes them, given enough points per direction.
- With X free in a fixed mesh, the residual jumps whenever X crosses a cell
  edge. ALE removes this: the core of the O-grid moves with X, so X stays the
  central vertex and the polar cells never change. The core is held as a
  region: pinning one point of a Winslow map to X is a point constraint on a
  harmonic map, singular in the continuum, and makes the axis drift and B
  converge at order 1. The core translates with X and the rest follows a
  fixed harmonic blend (1 on the core, 0 on the wall), so the residual is
  smooth in X (`milca_label_ale`, `milca_spline_ale`). Winslow between core
  and wall also converges at order p but with a larger B error than the
  blend, so the blend is the default.

### E2: doublet

Case: ψ = R⁴/8 + 1.2373 R² − 3.3090 ψ3 − 2.0931 ψ4 + 0.4209 ψ5 +
0.1550 ψ6 + 0.00694 ψ7 (R0 = 1, ψ_k the up-down symmetric homogeneous
solutions of Cerfon and Freidberg, Phys. Plasmas 17, 032502 (2010)): magnetic
axes at (1, ±0.170), X-point at (1, 0), wall level ψ_X + 9.3e-4 closed within
0.27 of the X-point.

E2a: with continuous g on the unaligned O-grid centred at X the lobes and
outside converge at order p, the total at h^(1/2) from the band at the
separatrix, where g jumps. The circular winding angle instead of the Hessian
frame costs order p in the lobes.

E2b acceptance (fixed labels, B against the exact Solov'ev doublet):

| Check | Required |
|---|---|
| B away from the separatrix and X | order p, as in E2a |
| B in a band along the smooth separatrix branches | order p or close to it |
| B in a disc around the X-point | order p or close to it, B_φ(X) = f0/R_X |
| jump of B_φ across the separatrix | at the approximation order: no spurious current sheet |
| labels exact χ, projected χ_h, χ_h constrained to the exact separatrix | separates the error of a misplaced separatrix from that of g |

The exact g is log-singular near X, g ≈ (B_0/2) log|(x + y)/(x − y)| for
χ − χ_X = (x² − y²)/2. B sees only |∇χ| times its tangential derivative, which
is bounded, so the aligned, graded, broken space reaches order p, at X
included, and the B_φ error in the layer next to the separatrix falls under
refinement, so there is no current sheet and no singular enrichment
g = g_sing + g_h is needed. Its general
3D form is the hyperbolic angle of Reiman, Pomphrey and Boozer (1989) about
the x-line, with a, c from the Hessian of χ_h there. A smooth carrier B_reg
of the guide field is a diagnostic in axisymmetry only: in 3D a
divergence-free field tangent to χ is again of Clebsch form and carries the
same singularity. The one-sided traces of B_φ are no sheet measure: each
Clebsch term is log-singular on the separatrix and only their sum is finite.

Discretisation for E2b (`test_eulerian_clebsch_doublet_aligned`, FortFEM
`layout_doublet`: 18 blocks, X of valence 8, V0 cut across
`LAYOUT_SEPARATRIX`, one-sided traces, `layout_island_chain` for any m ≥ 2):

- Grading. Power grading (i/n)^β along a whole block chain keeps cells of size
  about β/n away from the separatrix, so the smooth regions lose order
  before the singular ones gain it. A graded layer fixes it: a fraction
  θ = 1/2 of the chain's cells at τ (i/m)^β, the rest uniform, with
  τ = θ/(β(1 − θ) + θ) so the cell size is continuous. β = 4 suffices at
  p = 2 for B. For a log singularity in g, power grading with exponent above
  2(p + 1) is needed for order p + 1 in L2 of g. Geometric grading with a
  fixed ratio stalls.
- Conditioning. The graded cells spread the diagonal of the normal equations
  over many decades. A ridge relative to the largest entry swamps the rows
  of the smallest cells, and the error grows under refinement. Symmetric
  Jacobi scaling with the ridge relative to the scaled diagonal, plus
  iterative refinement against the unscaled matrix, removes it.
- Profiles at X. dΦ/dχ follows A log|χ − 1| + B, so the reference profile is
  extrapolated along it below the tabulated range instead of clamped. For
  Newton the profiles are fitted in t^m, t^m log|t| (t = χ − 1, m ≤ 4), so
  the Newton matrix is exact.
- The exact label on the mesh, whose separatrix is the degree-p
  isoparametric image of the traced one (misplacement at order p + 1), puts
  band points on the wrong side of the log-singular profiles and lowers the
  band order. In Newton χ_h is the unknown, so the discrete label is the
  relevant case.

E5u (`test_label_e5_unaligned`): B_φ fitted on the unaligned O-grid centred at
X by three representations of g: (1) continuous V0, (2) one copy of V0 per
region, broken along the level set χ_h = 1 (region per quadrature point),
(3) as (2) with the log-singular slope factored out, g = F_r'(χ_h) ζ, so
ζ = θ − θ* is bounded and B_φ = F_r'(∇ζ × ∇χ_h + ∇χ_h × h_r). Each step
reduces the band error, but all three stay at h^(1/2) in the band, for the
reason of section 4a. Cut-cell quadrature is not the limit.

E2 Newton (`test_label_ale_doublet_clebsch`, O and X fixed by multipliers
χ_h(O_j) = 0, ∇χ_h(O_j) = 0, χ = 1 pinned on the mesh separatrix): converges
at B_φ/B_pol ≈ 1 and fails at the doublet's B_φ/B_pol ≈ 1e3, equally with the
log terms of the profiles removed. The obstruction is the guide field (6), not
the separatrix. Further properties of this system:

- χ free on the separatrix makes the residual non-differentiable on the
  scale of the smallest |χ − 1| at Gauss points of the graded layer, because
  they cross the log singularity of F' under any step.
- The cut g space has exact null modes, a constant and χ per region, removed
  by g = 0 on one transversal node line per region.

Grad–Shafranov form of the label (`milca_label_ale_multi`, ψ = ψ_O + sχ, f
prescribed, no winding form): each core follows its O-point by its own blend
(0 on the wall, the other core and the separatrix sides), the X vertex follows
the saddle of χ_h between passes, and the pins are renewed each pass in the
original mesh so a core never moves by more than half a cell. χ_h is only C0,
so at the X vertex its saddle is a kink and Newton on ∇χ_h circles the vertex.
The saddle comes from a kernel-weighted quadratic fit of χ_h (smooth in χ_h,
exact for a quadratic label). Fixed pins far from the O-point fold thin lobe
rings.

### E3, E4: 3D

E3b (3D leaf `clebsch_energy_3d`) gives each plane its own axis X_k. The
section map is s(ξ, t) = Σ_k L_k(t) s_k(ξ) with V0 node values s_k, the core
following X_k, so the axis conditions stay linear in χ. W of g = R, χ = Z is
independent of the axis curve and of a section translated with φ.

E4a, E4 (`test_eulerian_clebsch_landreman_newton`, χ = ψ/δ, F = −Φ/(2π),
G' = −ιΦ'/(2π), p = −ψ/λ², Φ(ψ) and ι(ψ) Chebyshev series fitted to the
oracle):

- The sign pair F = −Φ/(2π), G = −ιΦ/(2π) is selected by the data.
- The integer family has ι = 2 everywhere, so every surface is rational and
  shearless, B·∇ has a kernel far beyond functions of χ, the g block is
  nearly singular and the label equation loses its stiffness. It stays a
  fixed-label (E4a) and cross-code case. Newton runs on the sheared family.
- The multiplier of χ(X) = 0 is nonzero and mesh independent: the winding
  form leaves a point term 4πκF'² δχ(X) in the first variation of W, which
  the constraint absorbs.
- The O-grid of each plane is centred on its axis (FortFEM
  `layout_set_curve(..., centre_core=.true.)`). Core corners scaled about the
  axis with the wall leave the core centre off the axis wherever the boundary
  is not centred on it. The Solov'ev gates keep the default core, because
  centring crowds the outboard cells there.
- The planes must resolve the toroidal variation of the axis.
- The 3D systems take field periods (`clebsch_nfp`: planes over one period).

### E6: free boundary

E6a (`test_eulerian_clebsch_free_boundary`, axisymmetric):

- Plasma: E1 inside Γ_p (χ = 1 on Γ_p, χ, g, X, μ), on an O-grid whose wall
  is Γ_p and whose core is centred on X (FortFEM `centre_core`), so X is
  always the central vertex. Otherwise a boundary deformation moves X across
  a cell edge, the polar rule switches cells and the residual is not
  differentiable in Γ_p.
- Shell: ψ in V0 of an O-grid with an annulus between Γ_p (interface) and
  the fixed Γ_c (wall). The functions inside Γ_p, interface included, are
  tied to one unknown ψ_b, so ψ is constant there and adds no energy, and
  continuity across Γ_p is exact. Energy ∫ |∇ψ|²/(2R) − fψ plus the
  exterior terms of `gs_spline_vacuum_setup` on Γ_c (Steklov–Poincaré map
  and coil data). B_φ = F_vac/R in the shell.
- Γ_p: R = (r0, 0) + r(θ)(cos θ, sin θ), r a Fourier series of 2M + 1
  coefficients. Rows: the pressure balance ∮ (p + |B_in|²/2) w_m =
  ∮ |B_out|²/2 w_m tested with the same modes, and for ψ_b the current
  through Γ_p from both sides.
- Newton: the trace rows differentiated by the chain rule, the X and Γ_p
  columns by central differences with both meshes rebuilt (ALE).
  Globalisation: Γ_p frozen first (E1 with the axis free), then all free, a
  monotone backtracking search in a trust region, and mesh continuation,
  because the axis basin shrinks with h.
- Coarse meshes are pre-asymptotic: the discrete equilibrium lies far from
  the exact one along the weakly restored rigid displacements (vertical and
  radial shift of plasma and axis).

Manufactured exact case: the Solov'ev field of E1 everywhere inside Γ_c,
Γ_p = {ψ = ψ_b}, Γ_c = {ψ = 2ψ_b}. The shell carries the toroidal current of
a distributed coil (f = −(8α + 2β) R, Δ*ψ = (8α + 2β) R²), the exterior sees ψ
and ∂_nψ on Γ_c as coil data, p = 0 and B is continuous on Γ_p.

E6b (`test_eulerian_clebsch_free_boundary_3d`). The plasma is E4 on per-plane
O-grids whose wall is Γ_p(θ, φ) and whose core follows the axis curve. The
shell field is split, B = B_s + ∇Φ: B_s a given divergence-free source field
(the coil field by Biot–Savart, or in the manufactured case the oracle field)
and Φ single valued in V0 of the shell section times the trigonometric nodal
basis in φ, with ΔΦ = 0, ∂_nΦ = −B_s·n on Γ_p (B·n = 0) and either a
conducting wall ∂_nΦ = 0 on Γ_c or the per-mode exterior map. Γ_p is a
double Fourier series of normal offsets about the reference axis curve, its
rows the pressure balance tested with the same modes. With the oracle field
as B_s, Γ_c an oracle flux surface and the edge pressure zero at ψ = δ, the
exact solution has Φ = 0, and a perturbed Γ_p sees a nonzero vacuum response
and must return.

- The Fourier series about the plane's axis converges slowly for shaped
  sections, and modes the boundary cells cannot carry (M above about 4n/3
  for 4n boundary cells) make the Newton matrix nearly singular. A
  refinement ladder needs M with n, or a boundary parametrised by the mesh.
- Shape columns: FortSym leaves `clebsch_energy_3d_ref` and
  `shell_energy_ref` give the energy densities in reference coordinates with
  mixed second derivatives in the unknowns and in the geometry (s, F, v, X,
  Ẋ, M, Ṁ). `clebsch_3d_shape_system` assembles ∂residual/∂nodes from them,
  chained with ∂nodes/∂(ρ, X) from plane rebuilds.
- Null directions. g + a + bχ_h is exactly null (χ_h lies in the space of g)
  and every other k(χ_h) nearly so. Fixed by orthogonality of g to
  T_j(2χ₀ − 1), j < pn + 1, with the reference label χ₀ and the reference
  measure: linear constant rows with multipliers, no shape derivative, so
  they commute with the ALE parametrisation. Φ → Φ + a is fixed by one pinned
  value. The circulation c is scaled to plasma units.
- Exterior map. The plasma current is a filament along the axis curve
  scaled to the circulation, its coefficient c an unknown with the row
  c ∮B_fil·dl = mean ∮B·dl. Beyond an axisymmetric artificial wall Φ is the
  exterior per-mode Steklov–Poincaré map (FortFEM `tm_bem`) plus the source
  cross term −∮Φ (B_s + c B_fil)·n. B·n of the source on an axisymmetric wall
  decays slowly in n, so the planes must resolve the wall data as well as the
  plasma.

## 6. Open

- Guide field: separate the guide-field part so that its discretisation
  error does not enter the label stiffness (6), e.g. B_φ carried by a field
  whose relabeling response is exact, or g eliminated by a compatible pair
  of spaces in which the compressional term is represented. Test on E1 at
  B_φ/B_pol ≈ 15 and 150 first.
- E2 with moving O-points, E5 and VMEC parity wait for the guide-field
  remedy.
- E4 sheared cases at ε = 1.2: at weak shear the linearised problem is nearly
  singular even from the exact state. Candidates beyond weak shear are a
  near-marginal pressure-driven mode of the label Hessian and the coarse
  planes, to be measured by the smallest eigenvalues of the reduced Hessian
  against ε. Shear of the sheared family grows with S and δ and is
  independent of λ.
- E5: whether Newton from nested initial labels finds the island topology,
  or the topology has to be seeded.
- E6: an exact exterior case with a vacuum region (E6a's Solov'ev coils in
  3D), the plasma current I_p as input instead of G', filament coils as B_s,
  coils and passive structures ([wall model](wall-model.md)), Newton–Krylov
  with AMS for the V1 part and AMG for χ and g.
- Regions and closures. Representation (labels (2), free A ∈ V1, vacuum)
  and physical closure (prescribed profiles, ideal force balance, Taylor
  relaxation, anisotropic transport, kinetic closures) are separate choices.
  Ideal force balance gives B·∇p = 0: where ∇p ≠ 0 the level sets of p are
  local magnetic surfaces, so ideal pressure gradients sit where labels are
  exact. On a fully ergodic volume p is constant and current continuity makes
  α in ∇×B = αB constant (Beltrami). The long-term model is one residual
  system with region blocks: labels for the core and island interiors, the
  Taylor closure (`nonnested_beltrami`) for fully relaxed volumes, NN2 for
  stochastic and open edge regions with finite transport, vacuum and coils
  through the free-boundary coupling. Interfaces are good magnetic surfaces
  with continuous tangential A, matched harmonic fluxes and total-pressure
  balance from the variation of the shared interface, plus a transport-flux
  law where NN2 meets them. At material targets sheath conditions replace
  B·n = 0. Regions are chosen explicitly or from a verified topology analysis
  between solves, never inside Newton. Island size is an input in
  reconstruction and needs a Taylor, NN2 or resistive closure in prediction.
  NN2 with vanishing pressure gradient does not reduce to the
  helicity-constrained Beltrami state by itself (different invariants). The
  same closed stochastic region solved with both, on matched boundary
  fields, calibrates when the Taylor closure suffices.
- Stability: the Newton Hessian of W in (χ, g) at fixed F, G and p(χ) is
  not the ideal δW (no compressional γp(∇·ξ)² term, not the space of
  displacements ξ). Global stability of a label equilibrium goes through the
  ξ-based stability machinery until the relation is derived.
- Kinetics: the regional labels and θ* = θ + g/F' give the flux coordinates
  that a nested-surface drift-kinetic solver needs inside island interiors.
  Orbits that cross separatrices or stochastic regions remain open. With
  anisotropic or flowing kinetic pressure, ∇p ≠ 0 no longer implies surfaces.
- Globalisation: continuation in β, boundary and ΔΦ_I.
- Inf–sup of the δχ equation near O-points and saddles, where ∇χ = 0.
- Uniqueness of the representation (2) with several O-lines in one region.
