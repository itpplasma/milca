# GLL nested map

The opt-in axisymmetric GLL operator (`MILCA_BUILD_GLL_SPIKE`) replaces the
meridional triangular interpolation of the ideal map by continuous,
isoparametric tensor GLL interpolation on a five-patch O-grid. It checks the
operator and is not a production equilibrium solver.

## Map energy

The independent coordinates are a regular disk atlas `(s1,s2)` and periodic
`phi_hat`. The unknown physical map is `X=H(q)` with
`q=(q1,q2,phi_hat+omega)`. The O-grid changes the carrier, not the frozen-in
physical model.

The reference data are the closed contravariant flux density `b` and the
material pressure `p`. For an element geometry `y=G(s1,s2)`, freeze

```
c = DG^T grad_y chi
b = (-c2, c1, b3_y det DG)
J = sigma det DX > 0
B = DX b / J
W = integral [ |DX b|^2/(2 mu0 J) - p J ] ds1 ds2 dphi_hat .
```

`p` is the gamma=0 material pressure of the existing map, not a new pressure
equation. `sigma` is the chart orientation, sigma=-1 for cylindrical
`(R,Z,phi)`. The energy is the shared `frozen_energy` of
`gen/milca_symbolic_ideal.f90`, also used by `gen/gen_ideal_map.f90`.

With the fixed gauge expansion `q=q_ref+E U`, interpolation `T` and pointwise
energy `w`,

```
g  = E^T T^T w'
Hv = E^T T^T w'' T E v ,
```

with quadrature weights included. For a general chart, `T` gathers `q` and its
three reference derivatives, and `w''` contains both
`(dDX/dq)^T w_DXDX (dDX/dq)` and the chart's second-derivative term. Dropping
the latter changes the Newton operator. A matrix-free path caches quadrature
leaves, not element or global Hessian blocks, and its Euclidean coefficient
pairing is the derivative of the quadrature energy. The implicit tangent and
adjoint of a converged constrained equilibrium use the stationary equation,
not differentiation of Krylov or line-search iterations.

## Axisymmetric leaves

For n=0, rotational invariance removes omega and Z from the energy. The seven
inputs are `(R,R_s1,Z_s1,omega_s1,R_s2,Z_s2,omega_s2)`. At azimuth zero,

```
DX = [ R_s1        R_s2       0
       R omega_s1  R omega_s2 R
       Z_s1        Z_s2       0 ] .
```

`gen/gen_ideal_gll.f90` substitutes this into `frozen_energy` and derives the
seven-component gradient and symmetric Hessian with FortSym, written to
`src/generated/milca_ideal_gll_leaves.f90`. All nonlinear R factors and mixed
Hessian terms are retained.

## Unknowns, axis and constraints

The production map uses reduced unknowns: transversal displacement nu and
omega per node and mode, plus global axis-expansion coefficients
(`src/mhd/ideal_map.f90`). The frozen transversal `grad chi/|grad chi|` is
singular at the O-point. A regular O-grid makes the axis an ordinary interior
node but does not remove this gauge singularity. The smooth axis corrections
and rank filtering stay unless a smooth quotient-space alternative is verified.
A polar-axis Dirichlet condition on q1 or q2 is never imposed.

Fixed-boundary solves hold nu on the wall and keep the frozen fluxes and
pressure law, without re-freezing after a map update. The rigid omega rotation
is pinned. At n=0 the surface-function nulls `omega=f(chi)` require the layer
moments and their projection. In nested mode omega is eliminated at each trial,
so the outer operator is the constrained Schur complement

```
H_nunu - H_nuomega H_omegaomega^-1 H_omeganu ,
```

not `H_nunu`. A matrix-free version needs an inner omega solve, projected
moments and a compatible preconditioner. A scalar diffusion V-cycle does not
supply that operator.

The GLL operator check instead uses all nodal `(R,Z,omega)` coefficients,
holds R, Z and the wall tangential parametrization fixed, and pins one omega
value. Identity damping regularizes the remaining near-null relabellings. It
does not reproduce the reduced functional, its moment constraints or its
nonlinear iteration count.

## Third direction

Three-dimensional states use local periodic GLL cells in phi by default, with
Fourier as an option for low-mode or exact-symmetry cases. The current map
uses `2*ntor+1` real Fourier coefficients and periodic quadrature. A GLL phi
carrier interpolates all three components with their phi derivatives,
preserves field-period seams and chart orientation, and controls nonlinear
aliasing by quadrature refinement. The n=0 omega elimination does not apply for
ntor>0.

## Nonlinear step

A step keeps fold rejection at J<=0, a displacement and rotation cap, damping

```
D = |diag H| + epsilon * max|diag H| ,
```

and roundoff-aware energy acceptance (`ideal_map.f90`). The GLL check solves
`(H+mu I)s=-g` once with FortNum CG on a unit-normalized right-hand side,
because the CG tolerance is relative to `max(||b||,1)`, and then checks the
true residual. FortNum CG reports negative curvature only as breakdown, so a
Steihaug policy needs a distinct status and direction. Residual-norm Armijo
alone is insufficient for the near-null energy directions of the map.

## Discretisation and reference case

The scalar DOF count is `5(np)^2+2np+1` for n cells per patch direction and
degree p, tripled for the map. Geometry is isoparametric (q=p). Field
quadrature uses `2p+3` Gauss points per direction because collocation is not
exact for the rational map energy.

The reference case is axisymmetric Landreman with eps=tau=0, delta=1/64 and the
analytic field frozen at identity. Its exact energy is
`V*(<B^2>/2-<p>)` from `nested_oracle_t%averages`. Energy convergence and finite
differences establish operator agreement, not B, p or ds accuracy of a newly
solved equilibrium.

## Preconditioner lessons

- Scalar FortFEM p-MG, applied as one V-cycle per R/Z block with a
  reaction-regularized omega surrogate, is slower than identity
  preconditioning and does not give p-independent CG iterations for this
  operator. It is not a Hessian Galerkin hierarchy, so this limits the
  surrogate and not every p-MG formulation.
- Scalar Jacobi is also slower than identity preconditioning.
- Exact nodal 3-by-3 block Jacobi, each block the principal
  `(R_i,Z_i,omega_i)` block of `P H P + mu P + Q` (`P` selects free and `Q`
  fixed coefficients), also does not reduce the iteration count. Local nodal
  coupling does not address the hundreds of near-null Krylov iterations.
- Cholesky of these blocks admits a local preconditioner but does not prove
  the global operator positive definite.
