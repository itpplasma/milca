# Matrix-free Newton-MR for the mapped NN1 lane

Opt-in path, item 1 of the
[relaxation comparators](relaxation-comparators.md#algorithms-to-adopt).
Problem type in `src/mhd/nonnested_newton_mr.f90`
(`milca_nonnested_newton_mr`). MINRES (`real_minres`, `fortnum_krylov`) is
FortNum's and the Newton-MR driver (`fortopt_newton_mr`) is FortOpt's.

## Problem

Energy minimisation of the mapped non-nested FEEC lane
([nn1-mapped-3d.md](nn1-mapped-3d.md)): with `h = F/R e_phi` and fixed traces,

    W(A) = int |h + curl A|^2 / (2 mu0),    S = C^T M2(K) C,   K = DF^T DF / J.

`nn_mapped_solve` assembles `S` with mode-dense element blocks
(`O((nl (2N+1))^2)` per element) and solves by FGMRES(100), right-preconditioned
by a factor of the assembled phi-averaged operator. `nn_mapped_solve_mr` takes
the same arguments plus `nn_mr_options_t`, returns the same
`nn_mapped_report_t` and never assembles `S`:

- **Hessian action.** FortFEM's sum-factorised `meridian_fourier_curl_curl_apply`
  (FFT in phi per meridional quadrature point, OpenMP over elements), equal to
  the assembled product to roundoff.
- **Newton-MR** (Liu and Roosta 2022). Each step solves `H d = -g` by
  preconditioned MINRES to the Eisenstat-Walker forcing
  `eta = min(1/2, (|g|/|g0|)^(1/2))`, floored at what the stopping test needs.
  MINRES stops at the first residual of nonpositive curvature (test
  `c_(k-1) gamma1_k >= 0`) and returns `M r`. Such a step is forward-tracked,
  a solution step backtracked under the Armijo rule. Inside the roundoff band
  of `W` steps are ranked by the trapezoidal change, as in `milca_ideal_map`.
  The singular `n = 0` block (kernel `grad V0`) needs no treatment: the
  right-hand side is consistent and MINRES stays in the range. `B = C A` is
  unique.
- **Preconditioners** (`options%preconditioner`): `NN_MR_PC_NONE`,
  `NN_MR_PC_JACOBI` (diagonal of the lumped operator) and `NN_MR_PC_LUMPED`
  (default).

Callbacks are type-bound procedures of caller-owned objects, so no
executable-stack trampolines are needed.

## Metric lumping

MRX lumps the metric along each logical coordinate of a tensor-product spline
space, so each block becomes a Kronecker product or sum of 1-D matrices with a
dense block at the polar axis. Here only phi is a tensor direction:

- **phi.** `K` is replaced by its phi mean `Kbar(R, Z)` at each meridional
  quadrature point (`lumped_metric_t`). The Fourier V2 mass of `Kbar` is
  exactly `blockdiag(M0, M0/2, M0/2, ...)`, so the lumped operator is the
  Kronecker sum of the meridional forms with the diagonal 1-D phi mass and the
  stiffness `n^2`. The Fourier basis is the fast diagonalisation in phi: mode
  `n` is one meridional system `C_n^T (M0/2 (+) M0/2) C_n` on its (cos, sin)
  pair, with `C_n = [[a, n b], [-n b, a]]`, built from FortFEM's per-n curl
  pieces and factored once by `nn_factor`. `n = 0` adds `eps M1` on the
  Nedelec block.
- **(R, Z), not lumped.** The meridional mesh is unstructured triangles
  (P_k Lagrange/Nedelec/RT), so in-plane forms are not Kronecker products. The
  per-mode sparse factor is the exact inverse of the lumped model. Triangles
  have no singular logical axis, so no dense axis block arises.
- **Multigrid, not applicable.** `flux_mesh_build` meshes are not nested under
  refinement (new rings re-triangulate each band), so a geometric V-cycle has
  no hierarchy. The multilevel route is FortFEM's Hiptmair-Xu auxiliary-space
  preconditioner per mode.

The lumped preconditioner is spectrally equivalent to `S` with constants
`sup K / Kbar` and `sup Kbar / K`, independent of `h` and `N`. For the
identity map it is exact (one MINRES iteration). Jacobi and no
preconditioner need iteration counts growing like `1/h`.

## Limits

- The objective is quadratic, so on this lane Newton-MR runs only in its
  convex regime.
- MINRES needs a symmetric operator. NN2's coupled Newton is nonsymmetric
  and stays on GMRES/FGMRES. The map lane's Newton (`ideal_map_solve`) has
  an indefinite Hessian but no matrix-free action.
- MINRES runs without Lanczos reorthogonalisation.
- The converged state solves the same discrete equation, so its
  tangent/adjoint is the symmetric solve with `S`. Residuals and sampled
  oracle errors are the only error measures.

# Taylor/Beltrami closure: MINRES on the saddle system

Opt-in path for the symmetric indefinite Taylor closure of
[equilibrium-beltrami.md](equilibrium-beltrami.md), in
`src/mhd/nonnested_beltrami_mr.f90` (submodule of `milca_nonnested_beltrami`).
Passing `mr=beltrami_mr_options_t()` to `beltrami_prepare` routes later
`beltrami_solve` and `beltrami_constraint` calls on that system to this path.

## Equations

After lifting the trace, a fixed-mu solve is

    [ S - mu H_s   G ] [A]   [b(mu)]     S = C^T M2(K) C,  H_s = (P C + (P C)^T)/2,
    [ G^T          0 ] [p] = [c    ],    G = M1 grad_0 (Coulomb multiplier, n = 0).

`S` is applied by `meridian_fourier_curl_curl_apply` and never assembled. `C`,
`P`, `G` are mode-block-diagonal and sparse. The lifted trace enters through
`P C`, the free-free block through `H_s`, as in the factored path. MINRES
(`npc_exit` off) solves to `|K x - b| <= tol max(1, |b|)` (default
`tol = 1e-10`). The result is accepted at relative residual `<= 1e-9`, and a
MINRES failure is reported as `BELTRAMI_RESONANT` without publishing B. The
`dmu` tangent is a second MINRES solve with the same operator.

**Helicity constraint.** `H(A) = H0` is the stationary point of the Taylor
Lagrangian `L = W(A) + p.G^T A - mu (H(A) - H0)/(4 pi)`, whose Hessian in
`(A, p, mu)` is the symmetric bordered saddle
`[[K, G, -g], [G^T, 0, 0], [-g^T, 0, 0]]`, `g = H_s A + P h`. Newton-MR starts
from `mu0` at mid-bracket and the fixed-`mu0` state. The line search uses the
preconditioned merit `grad L^T P grad L / 2` (`NEWTON_MR_MERIT_GRADIENT`,
after the Newton-MR of Roosta et al. for non-minimising stationary points),
with `P` of the current linearisation fixed across the line search.
Preconditioned MINRES does not increase `|H d + g|_P`, so every iterate
descends that merit, with slope `(H d)^T P g < 0`. The Euclidean `|g|^2` has
no such guarantee under a preconditioner and mixes A rows, multiplier rows
and the scaled mu row. The converged mu must lie in the bracket. The state is
re-solved at that mu and published only if `|H - H0| <= tol max(1, |H0|)`.
Closed walls only.

## Preconditioner

Block-diagonal SPD `blockdiag((Sbar + tau M1)^-1, tau L0^-1)`,
`L0 = grad_0^T M1 grad_0`, `Sbar` the phi-lumped curl-curl above (one
meridional factor per Fourier mode, `nn_factor`):

- **Multiplier block exact.** `C grad = 0` gives `(S + tau M1) grad q =
  tau M1 grad q`, so the Schur complement `G^T (S + tau M1)^-1 G = L0/tau`
  exactly for every `tau > 0` (Greif and Schoetzau 2007 for the mixed Maxwell
  system). On `grad V0 x V0` the preconditioned saddle has eigenvalues `+-1`.
- **A block.** On the Coulomb complement `|a.H_s a| <= |a||curl a| <=
  C_P |curl a|^2` (discrete Poincare, uniform in `h`), so `S^-1 K = I -
  mu S^-1 H_s` is the identity plus a compact, `h`-uniformly bounded
  perturbation. Its spectrum clusters at 1, and its negative part is the
  finitely many Beltrami eigenvalues below `|mu|` (the inertia of `K`). The
  MINRES count is bounded in `h` and grows with that number and with the
  inverse distance of mu to the nearest resonance, as for SPD-preconditioned
  indefinite Helmholtz problems. Each added toroidal mode brings its Beltrami
  eigenvalues below mu, up to `n ~ mu R0`. Mapped, `Sbar ~ S` adds the
  lumping constants.
- **tau.** `tau` only regularises the `n = 0` gradient kernel, so it is small
  and mu-independent, `tau = 0.01/a^2` (`a` the meridional half-width), and
  the factors are reused while Newton moves mu. The H(curl) choice
  `tau = mu^2` squeezes the low curl modes towards zero and needs several
  times more iterations. The mapped 1-form mass (phi mean of `K^-1`) in place
  of `M1` is also worse.

## Limits

- No inertia and no near-resonance rejection by pivots. Resonance proximity
  shows only as iteration growth or MINRES failure. The factored LDLT path
  stays the default and the reference for resonance diagnostics.
- An SPD preconditioner cannot remove the growth with the number of Beltrami
  eigenvalues below mu. An indefinite per-mode factor would need a non-MINRES
  Krylov method or an `L |D| L^T` factor, which FortSparse does not expose.
- The Newton-MR helicity solve finds the root nearest to mid-bracket and
  checks only that it lies in the bracket. It does not enforce the
  branch/inertia condition of bisection.
