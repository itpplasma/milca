# Lessons: global ideal-MHD stability

Global ideal-MHD stability of fixed- and free-boundary equilibria is specified
in [stability.md](../stability.md#global-3d-ideal-mhd-stability-p1e). delta W
is the ideal-MHD potential energy, xi the plasma displacement, and the hybrid
space the radial pair of a continuous normal component and discontinuous
tangential components of one degree less.

References: exact uniform-cylinder spectra (fast and slow roots from the zeros
of the Bessel derivative J_m'), the independent cylinder oracle of
[s0-spectrum.md](../s0-spectrum.md) and its analytic m = 1 limit
omega^2 -> -3.

## Discretisation defects

- **Axis scaling of Fourier coefficients.** Dividing harmonic m of R and Z by
  rho^m before the radial fit amplifies rounding by up to rho^-32. In the
  geometric angle about an elliptic axis the odd harmonics vanish only like
  rho, so the divisor rho^m moves the chart off its flux surfaces. The divisor rho^k with k = min(m, 2 - mod(m, 2)) keeps the parity and
  is valid in every regular angle (`ideal_flux_tokamak_field`).
- **Harmonic-major numbering.** Numbering unknowns harmonic by harmonic gives
  a bandwidth of the matrix size. Radial-major numbering makes the matrix
  banded.
- **Spectral pollution from physical components.** With (xi_r, xi_theta, xi_z)
  as unknowns, the divergence (r xi_r)'/r is not in the space of the
  tangential terms, and spurious eigenvalues fill the gap between the Alfvén
  point and the first fast mode, where the exact spectrum is empty. The
  contravariant densities sqrt(g) xi^i = (r xi_r, xi_theta, r xi_z) make
  r div xi = X' + i(m T + kz Z) exact in the derivative space and remove them
  (gap count of `ideal_cylinder_uniform`).
- **Lagrangian form outside H1.** The Hessian of the frozen-in energy uses the
  full gradient of xi, including radial derivatives of the discontinuous
  tangential densities, and is wrong in the hybrid space. The Eulerian form
  needs only div xi and tangential derivatives and is assembled there. The
  Lagrangian form remains a check for H1 fields
  (`ideal_dw_pinch_equivalence_and_derivatives`).
- **Node-wise slip on a curved wall.** A point sliding along a curved wall
  stays on it only with a second-order normal shift, on which the wall force
  does work, so without this curvature term the slip stiffness is wrong at
  order one. Even with the term, the interpolated slip between nodes is not
  tangent, the discrete wall bulges and nothing restores an expanding plasma,
  which gives spurious unstable modes where the radial spacing at the wall is
  finer than the poloidal one. The slip tau(s) X_s on each wall edge X(s) with
  linear tau is tangent to the discrete wall everywhere and removes them, and
  the eigenvalue approaches the oracle from above. Clamping the wall also
  removes them but overestimates the eigenvalue.
- **Toroidal displacement as third unknown.** Applying the frozen-in Hessian
  to all three components in the adiabatic term misses the gamma = 0 value in
  the limit gamma -> 0. A parallel displacement beta B, on which the frozen-in
  Hessian does not act, recovers it. The cause of the first result is open.

## Resolution limits

- **Unstructured mesh for a near-marginal internal kink.** On quality
  triangulations the fixed-boundary kink converges only at second order. A
  flux-aligned ring mesh, whose radial spacing is independent of the poloidal
  one, converges much faster. The largest radial spacing away from q = 1
  matters more than packing at q = 1.
- **One-sided harmonic window.** With iota < 0 the resonant harmonics of
  n = 1 have positive m. Truncation is Ritz-monotone, so a missing sideband
  can turn an unstable equilibrium stable, and narrow windows give
  chart-dependent stability. The window needs sidebands on both sides
  (`ideal_flux_tokamak_invariance`).
- **Flux-grid spacing.** The current of an EQDSK-type input comes from second
  derivatives of the interpolated flux, so force balance converges only as
  h^3.5 in the flux-grid spacing.

## Inconsistent input data

- **Under-resolved equilibrium current.** States sampled from coarse cubic
  Grad–Shafranov elements onto a flux grid
  ([vrmhd-torus.md](../vrmhd-torus.md)) have a chart current that violates
  force balance at order one relative to grad p, which produces unstable n = 1
  eigenvalues in a stable low-beta control. An unstable count that grows under
  refinement and differs between charts indicates the input, not physics. A
  stability result reports the force residual of its chart.

## Wrong limit or reference in a check

- **Search restricted to one mode family.** With nfp field periods the
  toroidal harmonics form nfp decoupled families n = n0 mod nfp. With two
  periods even n are periodic and odd n antiperiodic over a period. Assembling
  any list of n over one period aliases the coupling between families, and a
  search in n in nfp Z alone misses the antiperiodic family, which on the
  sheared Landreman case holds the m = 1, n = 3 helical core displacement.
  `flux_space_init` rejects mixed families and aliased n
  (`ideal_flux_family`).
- **Symbolic proofs blind to the current term.** The exact identities of
  `gen_ideal_dw` (uniform medium, plane waves) contain no current or
  pressure-gradient terms, so a sign error in the current term passes them.
  Integrating both energy forms on a force-balanced screw pinch exposes it,
  and the check fails without force balance.

## Rules

- A slip condition on a curved wall is imposed on the whole discrete wall, not
  at its nodes, and carries the curvature term of the wall force.
- The displacement is discretised through its contravariant densities, so that
  the divergence is exact in the tangential space.
- Every observable with an exact gap in its spectrum gets a gap count.
- A symbolic identity covers only the terms it contains. The remaining terms
  are checked with an integral identity on an equilibrium.
- A 3D equilibrium is called stable only after searching every mode family,
  n0 = 0, ..., nfp/2. An energy minimiser in one family sees nothing of the
  others.
