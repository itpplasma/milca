# Relaxation comparators and adopted algorithms

Published three-dimensional relaxation codes without nested surfaces, their
relation to milca's equilibrium formulations, and the algorithms milca adopts
from them. Sources are in
[references](references.md#three-dimensional-equilibrium-comparators).

## Relation to milca

**Frozen-in map and Eulerian relaxation.** milca's nested 3D formulation
minimizes the energy over a map from a reference domain
([spline-Fourier map](spline-fourier-map.md)). Field lines move with the map, so the topology
is preserved exactly. MRX evolves B on a fixed mesh by δB = curl(v × B), the
linearized form of the same frozen-in transport, and topology changes only by
grid-scale reconnection. Both discretize the same second variation (the δ²W
energy principle), so the map Hessian and MRX's Newton operator can be
cross-checked on one nested case. The map tangles as islands grow, so
non-nested states use the [FEEC formulation](equilibrium-nonnested.md).

**Pressure closure.** The codes differ mainly in how pressure is determined:

| Closure | Codes | Effect in islands |
|---|---|---|
| adiabatic transport with the displacement | milca map, SIESTA | pressure follows compression |
| Lagrange multiplier for divergence-free flow | MRX | final profile depends on the initial state |
| parallel diffusion towards B·∇p = 0 | NTEC, HINT | flattening at a diffusion-set rate |
| stepped pressure, Taylor state per region | SPEC, SPECTRE | MRxMHD |

These are different models, not numerical variants. The closure is an explicit
model choice of each equilibrium. Comparisons hold only at the same closure or
in limits where the closures agree (vacuum, low β with nested surfaces, small
islands).

**Metriplectic relaxation.** milca's
[metriplectic relaxation](metriplectic-relaxation.md) dissipates energy and
conserves Casimirs such as helicity by construction. MRX obtains the same
structure with an H⁻¹-smoothed gradient flow, a rank-one correction that
restores discrete helicity, and a resistive phase guided by a prescribed
current. In MRX, seeded and unseeded states relax to one equilibrium after the
resistive phase, a case the metriplectic and resistive formulations should
reproduce.

**Islands.** milca represents prescribed islands through its island closure
provider ([equilibria with islands](island-equilibrium.md)). MRX seeds resonant
perturbations at rational surfaces and chooses their amplitudes by minimizing
a quadratic energy model, a* = −G⁻¹∇E.

**NTEC.** C¹ Bell triangles times Fourier modes are not structure-preserving
(div B needs a cleaning term), and the hyperbolic parallel diffusion relaxes
towards B·∇p = 0 rather than imposing it. milca keeps FEEC and solves the
constraint directly. NTEC's published SIESTA and HINT comparisons are
reference data for the resistive formulation.

**SIESTA, SPEC/SPECTRE, PIES, HINT.** SIESTA assembles the Hessian by finite
differences and factors it block-tridiagonally, close to milca's factored
non-nested Newton. SPEC and SPECTRE correspond to a native MRxMHD formulation,
and their Taylor states are milca's [Beltrami closures](equilibrium-beltrami.md).
PIES and HINT are Picard and explicit relaxation methods and serve only as
published references.

## Algorithms to adopt

Each is reimplemented in milca's own stack (FortFEM operators, FortSym-generated
kernels), in order of expected payoff:

1. **Matrix-free Newton–Krylov for the non-nested FEEC formulation.** Newton-MR
   (Liu and Roosta, ref. 100 of the MRX paper) with MINRES on the second
   variation, applied through sum-factorized FortFEM actions, with
   preconditioners from metric lumping (Kronecker products and sums of 1-D
   matrices, a dense axis block) and geometric multigrid on the div-div
   stiffness. It replaces the assembled Hessian and FortSparse factorization in
   the [harness](equilibrium-harness.md) as the default path. For the
   Taylor/Beltrami closure, MINRES acts on the symmetric indefinite saddle
   system and Newton-MR on the helicity-constrained Lagrangian.
   A prototype of both without a program that used it is at 44463cbb.
2. **Parallel-only Levenberg–Marquardt term.** Damping on the v ∥ B component
   only, the near-null mode of the second variation, instead of diagonal
   damping of all unknowns ([prototype](https://github.com/itpplasma/milca/blob/c2649e45/docs/ideal-map-3d.md)). The NN2 coupled Newton has A as unknown, and v ∥ B maps to
   dA = v × B = 0, so NN2 has no parallel near-null mode to damp.
3. **Harmonic deflation and the potential-velocity force.** Harmonic forms are
   computed per geometry and projected out of every solve. The force is
   curl (curl curl)⁻¹ curl(J × B), with a mixed Leray form as comparison
   (`milca_nonnested_force`, [projected force](nonnested-force.md)).
4. **Energy-criterion island seeding** as an initializer for island cases
   ([island-seed.md](island-seed.md)).
5. **Residual floor as a diagnostic.** Current sheets at rational surfaces set
   a force-residual floor that does not decrease under h or p refinement.
   Acceptance gates report it instead of chasing it with smooth spaces
   (`equilibrium_residual_floor`,
   [projected force](nonnested-force.md#residual-floor)).

Not adopted: explicit damped iteration, Bell elements, hyperbolic pressure
relaxation as a production method, and accelerator-specific frameworks.

## Benchmarks

- Analytical and limiting cases: [Landreman and Issan nested references](nested-oracles.md),
  Cerfon–Freidberg and Solov'ev, MRX's manufactured vacuum field, Taylor
  states, the pendulum island-width estimate, vacuum and low-β limits.
- Open source, run at a pinned revision: MRX, SIESTA, SPECTRE, VMEC++, DESC,
  GVEC.
- Published only: NTEC and HINT figures and tables, with their model
  assumptions.
