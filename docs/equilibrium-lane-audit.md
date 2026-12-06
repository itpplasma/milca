# Equilibrium representations: method limits

## Limits of the physics and of the methods

- A single label field across a separatrix on an unaligned mesh converges with
  order 1/2. The label singularity at the separatrix is physical
  ([flux map](flux-map.md)).
- Shearless, all-rational cases (Landreman integer family, ι = 2): Newton fails
  from the exact state. The argued cause is a kernel of B·∇ larger than the
  flux functions, so the Hessian has null directions beyond the gauge. The
  Lagrangian map and VMEC++ show an unstable mode on the same family
  ([nested benchmarks](../benchmarks/nested/README.md)).
- Null directions that are damped by a ridge or penalty instead of removed by a
  constraint let Newton creep along them: ω = f(χ) in the map formulation,
  g → g + k(χ) in the (χ, g) label formulation, the closed-line gauge of Φ in
  NN2.
- A stiff parameter shrinks the Newton basin: the guide field B_φ/B_pol in the
  label formulation and the flux map, the anisotropy ratio g_⊥/g_∥ in NN2,
  where the basin shrinks like 1/ratio and degree 3 is needed at ratio ≥ 1e6.
- Gates at weak guide field (B_φ/B_pol ≲ 1), large ι or degree 2 hide these
  limits. Gates therefore include B_φ/B_pol ≥ 10, a low-shear case and degree
  ≥ 3, and null directions are removed by constraints from the first version.

## Lagrangian map (`nested_equilibrium`, [ideal map](ideal-map-3d.md))

Properties: orders 3–4 on analytic cases, exact energy Hessian, a curve chart,
axisymmetric and 3D free boundary through an exterior operator. Limits:
memory grows like ntor², the shell map folds on strongly shaped CTH-like and
DIII-D decks, the axis-following chart `milca_deck_chart` serves the fixed
boundary only, and 3D stalls come from globalisation of the shell map. The 3D
synthetic free-boundary error is set by the n = 24 coil ripple of the oracle,
not by toroidal resolution
([free-boundary-nested-map-3d.md](free-boundary-nested-map-3d.md)).

## Properties specific to a representation

Not specific to the flux map (any inverse map has them): Newton on the exact
Hessian and derivatives for optimisation, the axis as an ordinary mesh point
(disc mesh, not a polar grid), finite elements or splines in the section, a
toroidal coordinate along a guiding curve, gauge by moment constraints,
stability from the equilibrium Hessian, an exterior or neighbouring model
through an interface operator, one map per region with interfaces.

Specific to the flux map: a mesh fixed in physical space (no chart or shell
folds, shared with A-based regions), a gauge reduced to θ* → θ* + k(s) where an
inverse map can relabel the poloidal angle by an arbitrary function, and a
polynomial energy density (the inverse map divides by the Jacobian). Its own
costs: guide-field locking, the exact wall condition, and for optimisation an
inversion per point for surface targets. The spline-Fourier CEMV gives up the
fixed mesh: it lives on a chart whose boundary coefficients move
([history and trade-offs](equilibrium-map-history.md)).
