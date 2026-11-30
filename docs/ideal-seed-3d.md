# Boundary and toroidal-profile initializer

`milca_ideal_seed_3d` initializes the frozen-in map solver from a Fourier
boundary and polynomial profiles, without interior equilibrium fields.
`ideal_seed_3d_init` accepts the four R/Z sine/cosine channels in the
convention `m*theta - n*nfp*phi`, with positive `nfp`. The coefficient array
has shape `(4,2*ntor+1,0:mpol)`, with `mpol` the largest poloidal mode number,
the second dimension ordered from `-ntor` to `ntor`, and the first
`(Rcos,Rsin,Zcos,Zsin)`. `nested_integer_driver` and `test_equilibrium_3d` use
the same `mpol` and `ntor`.

## Frozen field

Profiles use normalized toroidal flux `s` with ascending monomial iota and
pressure coefficients, unlike the poloidal-flux profiles of `ideal_seed`. In
reference-disk coordinates `(u,v)=(Rref-2,Zref)`,

```
s   = u^2+v^2
b3  = Phi_edge/pi
chi = Phi_edge/(2*pi) * integral_1^s iota(t) dt
b   = (-chi_v, chi_u, b3) .
```

The density is divergence-free and its field-line rotation number is the
supplied iota. The generator proves both identities exactly, including the
chain rule for an arbitrary smooth iota.

The boundary is extended through disk harmonics `(u+i*v)^m`, regular at the
axis. The initializer samples the represented Jacobian for uniform orientation
and rejects folding. Clockwise and counterclockwise poloidal angles are
admitted, and the prescribed iota refers to the input angle. All boundary
omega increments are fixed, so Newton cannot move the prescribed
nonaxisymmetric wall. The cylindrical positive-toroidal-flux slice keeps the
native gauge that fixes the toroidal coordinate and allows both R/Z
increments. Fixed reference-disk radial directions can become tangent to
seeded surfaces, even for a clockwise circle. FortSym proves flux-form
invariance of the corresponding angle relabelling for a positive relabelling
Jacobian. The target must admit B_phi>0 in this chart, so toroidal-field
reversal is excluded.

Iota must have one sign on the sampled profile-admission grid, either sign.
The iota = 0 surface is resonant with every n = 0 perturbation, and a profile
through zero produces axis drift under refinement and nonconvergent solves.
Admission is sampled, not a certified positivity test. Arbitrary nonconvex
boundaries may fail harmonic extension.

## Boundary field-line angle

The wall nodes are pinned at the input angle, `X(rho=1, theta, phi) =
wall(theta, phi)`, and the frozen form

    b = (F/2 pi) ds^dtheta - chi'(s) ds^dphi,   F = Phi_edge,

has field lines straight in the reference angle `theta`. A pinned map
therefore makes boundary field lines straight in the input angle, so VMEC's
`lambda` must vanish there. This tangential constraint is extra, because the
fixed-boundary problem constrains only `xi.n`. For a non-straight-field-line
input angle the resulting error does not converge away.

`ideal_seed_3d_init(..., angle_mpol=M, angle_ntor=N)` keeps the wall pinned
and relabels the frozen field. With `psi(s, theta, phi) = (s, theta + eta, phi)`
the frozen form becomes its pull-back

    b' = psi^* b = (F/2 pi) ds^d(theta + eta) - chi'(s) ds^dphi
       = b + (F/2 pi) ds^d eta,

linear in `eta`. In the seed channels `chi_(u,v) += -(F/pi) eta_phi (u, v)`
and `b3 += (F/pi) eta_theta`. The field lines of `b'` are straight in
`theta + eta` with the same iota.

- **Unknowns.** The coefficients of `eta = sum Re/Im c_mn (u + i v)^m
  exp(-i n nfp phi)` for `m = 0, 1 <= n <= N` and `1 <= m <= M, |n| <= N`,
  two real coefficients per pair. The harmonic extension `(u+iv)^m` is regular
  at the axis, so `b'` is smooth and fixed by the trace `eta(rho=1)`. It adds
  no interior freedom, which the map already owns.
- **Same energy and problem.** For `1 + eta_theta > 0`, checked at every
  quadrature point, `b'` is the pull-back of `b` under a surface-preserving
  diffeomorphism. It is exactly closed, tangent to the surfaces, and carries
  the same toroidal flux (`oint d eta = 0`), poloidal flux and iota on every
  surface, with unchanged `p(s)`. The state `(X, eta)` has physical field
  `X_* b' = (X o psi^-1)_* b`, the field of `Y = X o psi^-1`, with energy
  `W[Y]` of the same frozen-in problem. `Y` maps the reference boundary onto
  the same wall with poloidal reparametrisation `psi^-1`. Every
  orientation-preserving poloidal reparametrisation of the wall at fixed
  physical `phi` has this form, so the union over `eta` of the pinned problems
  is the fixed-boundary problem with tangential sliding. The wall never moves,
  so every discrete state is an admissible ideal state on the fixed
  interpolated domain and the discrete energy is an upper bound up to
  quadrature. Sliding wall nodes lack this property, because the minimiser
  bulges the edges outwards.
- **Gauge.** The `m = n = 0` constant is omitted, since a rigid shift of
  `theta` is an exact null. Toroidal labels stay physical (position gauge,
  `omega = 0`), so the relabelling is purely poloidal. Interior relabellings
  belong to the map.
- **Reachability.** The exact equilibrium has straight boundary field lines in
  `theta* = theta_in + lambda(theta_in, phi)`. Hence `eta(rho=1) = lambda` up
  to a constant, with `X = X_PEST o psi`, reproduces it for any input angle
  with geometric `phi`, provided the `M, N` series resolves `lambda`
  (spectrally for an analytic boundary).

The leaves `eta, eta_theta, eta_phi`, the form increment, and `dw/db`,
`d2w/db2`, `d2w/dv db` through the chart jets come from
`gen/gen_ideal_field_angle.f90` and `gen/gen_ideal_map.f90`. The generators
prove that the mode derivatives are exact angle derivatives, the increment is
closed, field lines are straight in `theta + eta`, and the energy is
homogeneous of degree 2 in `b`. `milca_ideal_map` appends the coefficients
after the node and axis unknowns and adds dense angle rows to every cell block
(`hessian_angle`). The Newton, LDL^T and trust-region path is unchanged, with
the angle step capped like the rotation.

`M` is at most about half the number of boundary nodes. A larger `M` lowers
the energy by using high harmonics to compensate discretisation error. The
option is off by default. On 3D references that are ideal saddles (constant
iota 2, the sheared m8n4 case) a toroidal `N > 0` opens the saddle and Newton
leaves for a lower-energy helical state.

## Winslow interior

With `winslow = .true.` the interior of every toroidal plane is the Winslow
map of the cross-section (`milca_winslow_seed`). The plane coordinates X of
the interior nodes minimise

    E = int |A|_F^2 / det A dy,    A = dX/dy,

the Dirichlet energy of the inverse map y(X) per reference area. E is finite
only for det A > 0. The minimiser exists and is injective exactly when the
section is bounded by a Jordan curve, so boundaries whose harmonic extension
folds are seeded without an axis guess. A plane is admitted only if the
polygon through its boundary nodes is simple, a sampled test of the curve.
Otherwise the seed returns
`WINSLOW_NOT_SIMPLE` and the initializer `IDEAL_MAP_BAD_INPUT`. A failed solve
on an admitted plane gives `IDEAL_MAP_FOLDED`.

A folded start is untangled with the regularised determinant

    h = (det + sqrt(det^2 + eps^2))/2 = eps^2 / (2 (sqrt(det^2 + eps^2) - det)),

whose second form, used where det < 0, avoids cancellation. FortSym proves
the forms equal. eps starts at the section area per reference area and is
reduced to 0 (Escobar et al., Comput. Methods Appl. Mech. Engrg. 192, 2775
(2003)). The energy grows like 1/h, so quadrature weights must be positive.
The map's symmetric degree-7 rule has a negative centroid weight, through
which a folded centroid lowers the energy without bound. The plane therefore
uses a collapsed Gauss-Legendre rule of degree max(7, 2p + 1). A nonfinite
energy or gradient fails the plane. Newton with exact FortSym Hessians
(`gen/gen_winslow_seed.f90`) and Levenberg-Marquardt damping stops at a
gradient of 1e-10 times the energy per section length, judging steps below the
energy roundoff by the gradient norm. A clockwise section is solved reflected.
Plane solutions are projected onto the toroidal modes of the map by least
squares.

Reference sections: a perturbed circle returns to the conformal map, and the
bean boundary z + 0.4 z^2 + 0.15 conj(z)^2, whose harmonic extension folds,
is admitted with positive determinants, a doubled boundary is rejected as not
simple, and the STELLOPT helias boundary is admitted on 48 boundary nodes.

`ideal_seed_disk_mesh` builds the common P2/P3 reference mesh. Generated
leaves include primal, JVP and VJP. The seed is a candidate: sampled admission
is not a whole-cell enclosure, and neither a continuous state or derivative
bound nor a successful equilibrium solve follows from it.

## Native D8 consumers

The case registry admits `landreman_3d_nested` and `issan_3d_nonsymmetric`
(eps=0.5, delta=1/64, `TAU=0` for Landreman and `0.4` for Issan) through
`run_boundary_profile_equilibrium`. The caller supplies one
`equilibrium_3d_driver_t` with Fourier boundary, toroidal profiles, flux and
independent oracle parameters. `nested_integer_driver` takes boundary
projection, toroidal flux and profiles from
`nested_seed_boundary`/`nested_seed_profile` (`milca_nested_seed_input`)
without importing interior oracle fields. Only the integer family is admitted
as a D8 case. The Landreman-Paul QA fixture prescribes current, which this
iota-driven consumer cannot reproduce.

`map_3d_equilibrium` keeps the map and frozen form in the common field
interface, evaluates cylindrical B, pressure and the poloidal-flux label, and
solves the geometric inverse to sample physical points. It rejects a frozen
form inconsistent with the candidate's quadrature data. Generated field and
inverse leaves supply JVP and VJP, and FortSym proves all nine cofactor
inverse identities. It is a candidate evaluator without continuous bounds.

The D8 consumer checks the attained free reduced-gradient coefficient norm
against the Newton tolerance even when the solver reports success after
stalling. This norm is neither the D3 dual norm nor an a posteriori estimator.
Reports give B and p RMS errors and, for the integer family, the maximum label
error on a 3-by-24-by-24 grid in candidate coordinates, sampled diagnostics
rather than volume norms. Force and estimator effectivity are not available.
With reversed iota the equilibrium still converges
but to a field with order-one B error, which the reference comparison detects.

## Continuation and phase gauge

`ideal_map_prolong` transfers common interior Fourier modes between meshes
with the same reference domain, frozen profiles and field periods. For
phi-fixed maps it keeps the fine initializer's physical wall and its new
Fourier harmonics. Both maps use the same increment gauge. Interpolation does
not establish convergence or a continuous error bound.

Fixing the toroidal coordinate leaves a continuum relabelling. In
`(s,theta,phi)`, `theta -> theta + f(s)` with `f(1)=0` fixes wall and
pressure. Its Jacobian is a shear of determinant one that preserves the frozen
density `(0,iota(s)*bt(s),bt(s))`. FortSym proves that composing any map
Jacobian with this shear preserves its determinant and its product with the
frozen density, so physical field and energy are invariant in the continuum.
Finite-element interpolation need not preserve this gauge, and near-null phase
directions may slow damped Newton convergence. The continuum identity
establishes neither a discrete nullspace nor quadratic Newton convergence.
