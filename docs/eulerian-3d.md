# Eulerian 3D equilibrium: vector potential, labels and current potential

Question: which discrete formulation solves 3D ideal-MHD equilibria with
nested or several regions in Eulerian unknowns on FortFEM's spline de Rham
complex, with no gauge in the physics and no material map
([ideal-map-3d.md](ideal-map-3d.md))?

## 1. Model

Symbols:
- Ω: the domain inside the wall Γ_c.
- A: the vector potential, a 1-form, with B = ∇×A.
- χ: a label per region (a 0-form) whose level sets are the flux surfaces.
- p(χ): the pressure as a function of the label.
- λ: the multiplier of the constraint B·∇χ = 0.

The potential energy and the Lagrangian:

    W[A, χ] = ∫_Ω |∇×A|²/(2μ0) dV − ∫_Ω p(χ) dV + W_wall[n×A on Γ_c]   (1)

    L[A, χ, λ] = W + ∫_Ω λ B·∇χ dV.                                     (2)

## 2. Stationarity

The variation in A uses ∫ λ (∇×A)·∇χ = ∫ A·∇×(λ∇χ) + boundary terms, and
∇×(λ∇χ) = ∇λ×∇χ:

    ∇×B/μ0 = J = ∇χ×∇λ          (variation in A, inside Ω)             (3)

The variation in χ uses ∫ λ B·∇δχ = −∫ δχ ∇·(λB) and ∇·B = 0:

    B·∇λ = −p'(χ)                (variation in χ)                      (4)

    B·∇χ = 0                     (variation in λ)                      (5)

From (3) to (5):

    J×B = (∇χ×∇λ)×B = ∇λ (B·∇χ) − ∇χ (B·∇λ) = p'(χ) ∇χ = ∇p.           (6)

So the stationary points are ideal-MHD equilibria with nested surfaces
χ = const. λ is the current potential: (3) is the Clebsch form of J, and (4)
is the magnetic differential equation of the Pfirsch–Schlüter current.

## 3. Net currents

With single-valued λ, J = ∇×(χ∇λ), so the toroidal current inside the
surface χ vanishes:

    I(χ) = ∮_{∂S(χ)} χ ∇λ·dl = χ ∮ ∇λ·dl = 0.                           (7)

The net currents come from multivalued parts of λ, one per angle:

    J = ∇χ×∇λ̃ + ∇×(C(χ) h_θ) + ∇×(G(χ) h_φ),   λ̃ single valued.       (8)

- h_φ = ∇φ is closed on the whole torus. It is FortFEM's toroidal harmonic
  class (`spline_derham_harmonic`), and G(χ) gives the poloidal current.
- h_θ = ∇θ is the winding form about the magnetic axis X. Poloidal loops
  are contractible in the solid torus, so the complex has no such class:
  ∇×h_θ = 2π δ_X. Then

      ∇×(C h_θ) = C'(χ) ∇χ×h_θ + 2π C(χ(X)) δ_X,                       (9)

  and the line current at X vanishes only for C(χ_axis) = 0, so X must be
  the magnetic axis. X is an unknown per toroidal plane, fixed by Newton
  together with the axis, as in the 2D solver. The toroidal current is
  I(χ) = 2π C(χ).

Both terms enter weakly, ∫ A·∇×(C h) dV = ∫ B·C(χ) h dV (plus a wall
term), with h evaluated pointwise. h_θ ~ 1/ρ at the axis is integrable.
A gradient added to h changes the load by −∫ f ∇·(C B) dV =
−∫ f C' B·∇χ dV, which vanishes under (5), so only the winding matters.

Current mode (VMEC's I(s)): C(χ) is the given profile. ι mode: C follows
from ι(χ) as an unknown profile with the poloidal flux as its constraint.

## 4. Discrete spaces and the weak constraint

- A ∈ V1, ungauged. B = ∇×A ∈ V2 is divergence free exactly (d∘d = 0).
- χ ∈ V0 and λ̃ ∈ V0 of one degree lower (section 5), one pair per region. C(χ) and G(χ) are splines in χ,
  and X is a curve sampled at the toroidal nodes.
- The constraint holds weakly: ∫ ν B·∇χ dV = 0 for all ν ∈ V0.
- Label normalisation: (1)–(5) are invariant under χ → g(χ) with p and C
  carried along, so a profile constraint fixes the label, e.g. the poloidal
  flux ψ_p(χ) = χ ψ_p,edge. One scalar per region is not enough.
- Discrete flux functions of χ_h ∈ V0 are only approximately in V0. With
  an equal-degree multiplier ν ∈ V0 the constraint locks for a profile that
  is not affine in χ_h. The multiplier space is therefore one degree lower
  than χ (section 5).
- Fixed values or constraints on the harmonic coefficients of A: the
  toroidal flux and, by mode, the linked poloidal flux.

## 5. Inf–sup and rational surfaces

The constraint operator χ ↦ (ν ↦ ∫ ν B·∇χ) has the flux functions as its
kernel. On a rational surface it also has the field-line labels, so the
magnetic differential operator B·∇ has no bounded inverse there: (4) has
the Pfirsch–Schlüter singularity ~ 1/x at a resonance. The discrete inf–sup
constant therefore falls with resolution near rational surfaces. This is
the physics, not a discretisation defect. Options:

1. **Axisymmetry and quasi-symmetry:** in axisymmetry the resonant parts
   vanish.
2. **Regularisation:** ε ∇⊥·∇⊥λ added to (4), with the limit ε → 0
   controlled by the mesh. This is a resistive-layer model, and its convergence
   must be shown.
3. **Stepped pressure:** p' = 0 inside regions with pressure jumps at
   interfaces (SPEC). Then (4) is homogeneous, and the jumps carry sheet
   currents with [[p + B²/2μ0]] = 0.
4. **Islands:** opening resonant surfaces into islands (several regions),
   where the topology allows it.

VMEC hides this by truncating Fourier modes. MILCA has to state it.

Discrete pairing of label and multiplier, in axisymmetry (A and χ of degree
p, Solov'ev field of section 8):

- Equal degrees with labels fixed: D^T has a near kernel of discrete flux
  functions, so a regularisation −ε I on the λ̃ block is needed, and a fixed
  ε pollutes B more on finer meshes. For a label nonlinear in ψ_N the exact
  field violates the discrete constraint by an amount that falls with h, and
  the solution locks until it falls below ε.
- Multiplier one degree lower with labels fixed: stable without
  regularisation (only the constants remain in the kernel and one node is
  pinned), no locking for linear or nonlinear labels, and B at the
  interpolation error. A penalty still pollutes.
- Labels as unknowns, multiplier one degree lower: (4) has one equation per
  χ node. Its surface average fixes the label, and the rest must be absorbed
  by λ̃. The lower-degree multiplier has a quarter of the unknowns, so χ
  absorbs the excess at O(h), B stays a fixed factor above the interpolation
  error, and Newton does not converge quadratically.
- Labels as unknowns, equal degrees with λ̃ = 0 on the wall: D on the free A
  is square, the weak Poisson bracket {ψ_h, χ_h} tested in V0, whose kernel
  is only ψ_h affine in χ_h. It locks for every label in which ψ is
  nonlinear, also with λ̃ kept orthogonal to projected flux functions
  T_k(2χ_h − 1).
- In 3D both Φ(χ) and ψ_p(χ) are constrained and one of them is nonlinear in
  any label, so the locking applies.

The weak constraint B·∇χ = 0 with one multiplier for both (4) and (5)
therefore has no stable discrete pairing on a mesh that is not aligned with
χ. Ways out: a mesh aligned with χ (ALE, flux functions exact in V0), a
Clebsch representation B = ∇χ×∇α that satisfies (5) identically, or separate
test spaces for (4) and (5) (Petrov–Galerkin, loses the symmetric Hessian).

The direct Clebsch representation that replaced the multiplier, the label
plan (`docs/eulerian-label-plan.md` at ea0fea7e), is superseded by the
[direct flux map](flux-map.md).

## 6. Wall and exterior

W_wall depends on A only through B·n = ∇_s×(n×A) on Γ_c (the surface curl
of FortFEM's `spline_derham_surface`), so it is gauge invariant. The
exterior vacuum enters through a 3D Steklov–Poincaré or BEM operator on
B·n. The coil split enters through the coil fluxes (item X of the
[equilibrium roadmap](equilibrium-roadmap.md)), with a fast multipole method
for the far field. The surface has two loop
classes (toroidal, poloidal), and their fluxes are the two numbers of the wall.

## 7. Solver

- **Production:** Newton–Krylov on the saddle-point system in (A, χ, λ̃, X)
  and the scalar multipliers.
  - A stays ungauged: the energy depends on A only through B, so every Newton
    right-hand side lies in range(∇×ᵀ) and Krylov iterations converge there.
  - Preconditioner: AMS (Hiptmair–Xu) for the curl-curl block, AMG for χ and
    λ̃, and a Schur complement approximation for the constraint block.
  - The harmonic directions are kept out of the Krylov space and enter as
    constraints.
- **Small verification cases:** a direct solve with the tree gauge
  (`spline_derham_tree`).

## 8. Reference fields

- Vacuum torus with n×A of the exact field fixed on Γ_c and prescribed
  harmonic fluxes: B = B0 R0/R φ̂, a Dommaschk field, and the potential
  A = (−B0 R0 ln R + 2ε x y) e_z with R0 = 3, a = 1, ε = 0.1, M = 2.
  Galerkin B converges at the interpolation order.
- Axisymmetric Solov'ev: ψ = α(R² − R0²)² + βR²Z², α = 1/4, β = 1, R0 = 3,
  wall ψ = 6.25, μ0 = 1, F = 3, the toroidal current through C(χ) h_θ about
  the exact axis, labels χ = ψ_N and χ = (ψ_N + ψ_N²/2)/1.5. With A and χ of
  degree 2 and λ̃, ν of degree 1, B is at the interpolation error, and (4)
  holds weakly without being imposed, tested with interior ν of degree 2.

## 9. Open

- The size of the inf–sup degradation for smooth p on a QA case, and which
  option of section 5 applies.
- Stability of the lower-degree multiplier without axisymmetry and near
  rational surfaces.
- Moving surfaces in 3D: Γ_p as a mesh surface needs FortFEM's 3D chart
  with a moving interface. Without it the plasma boundary is the level
  χ = 1, not a mesh surface, and the interface integrals need a level-set
  quadrature.
- Several regions: χ jumps at interfaces, with a multiplier per region
  boundary.
