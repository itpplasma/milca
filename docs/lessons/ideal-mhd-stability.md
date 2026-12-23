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

- **Equilibrium accuracy for an O(eps^4) balance.** The toroidal internal
  kink is decided at order (r1/R0)^4, so force errors far below those that
  matter for external modes move its marginal point. Measured force residuals
  |j x B - grad p|/max|grad p| of charts for a circular torus at R0/a = 10:
  EQDSK grid 641 x 801 (cubic spline, Solov'ev) 4e-4; spline-Fourier map
  equilibrium (quintic, 8 to 16 elements, spline or harmonic lambda) 1e-2,
  not falling with the elements, because a Ritz minimiser satisfies force
  balance only weakly; spectral Grad-Shafranov reference
  (`circular_gs_chart`) 1e-6. Report the chart's residual beside every
  near-marginal result.

## Resolution limits near marginal points

- **Krylov residual at |omega^2| ~ 1e-8.** Close to marginal the unstable
  eigenvalue sits next to the stable continuum that ends at zero on the
  resonant surface, and the residual test of the shift-invert iteration,
  relative to the eigenvalue, is below the rounding of the fast branch: it
  never converges. Bisection on the Sylvester inertia of K - sigma M finds
  the eigenvalue to any relative accuracy above that rounding
  (`toroidal_benchmark_internal_kink_q0_limit`).
- **Layer narrower than the cells.** The ideal internal kink has a layer of
  width ~ gamma/(k_par' v_A) at q = 1. When it is narrower than the cell
  there, the growth rate falls below its converged value and the marginal
  point moves up (Ritz): at R0/a = 10, q0 = 0.9 and beta_p1 = 0.29 a mesh of
  48 cells packed 20:1 gives 1.4e-5 and 96 cells 2.1e-5, while from
  beta_p1 = 0.40 up 48 and 64 cells agree to 0.4 %. Extrapolate the marginal
  point from resolved growth rates. A marginal point from under-resolved
  growth rates (48 and 64 cells at q0 = 0.9) came out 0.227, 0.03 above the
  resolved 0.199.
- **Spurious unstable continuum modes under strong packing.** At the chart's
  force residual of 1e-6 the stable continuum that ends at zero on q = 1 is
  pushed below zero once the cells there become very small: at R0/a = 10 the
  inertia counts 2 to 52 negative eigenvalues with 128 cells packed 100:1 or
  more, or with 192 to 256 cells, where only the internal kink is unstable;
  up to 144 cells packed 50:1 count exactly one. Require the count of one,
  and do not refine beyond it.
- **Curvature of the growth rate near marginal.** The internal-kink growth
  rate is slightly concave in beta_p^2 (Fig. 6 of Kerner et al. 1998), so a
  line through points far above the marginal point puts it too low: at
  q0 = 0.99 points at beta_p = 0.45 to 0.65 gave 0.254 against the 0.276 of
  the analytic curve. Use points just above marginal, as Kerner does, and the
  parabola through them; report the change to the line through the lowest
  two.
- **Marginal points close to the axis.** At q0 = 0.99 (q = 1 at
  sqrt(psibar) = 0.14, R0/a = 10) the growth rate just above marginal has
  omega^2 ~ 2e-11, where the inertia count of K - sigma M scatters by about
  1 % in the growth rate between equivalent runs and 112 cells already show a
  spurious second unstable mode. The marginal beta_p then carries about
  0.005 of numerical scatter; points nearer the axis need a better-conditioned
  pencil or a chart with a smaller force residual.
- **Harmonic window depends on the angle.** The m = -1..3 window that
  Kerner et al. (1998) use for the n = 1 internal kink in their coordinates
  leaves it stable in the PEST angle at R0/a = 10 (q0 = 0.99 and 0.975 up to
  beta_p = 0.45); m = -3..9 converges the growth rate to 0.5 %.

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

## Benchmark sources and rounding

- **Energy-split gap at the chart's accuracy.** The five intuitive terms of a
  toroidal eigenfunction sum to the Eulerian delta W only up to the
  equilibrium accuracy of the chart, because the identity uses force balance:
  on the Solov'ev torus of Kerner et al. (1998), Table 2, the gap is 7e-7 in
  the PEST and 1e-9 in the Hamada chart and does not fall with the radial
  mesh. A falling gap is
  therefore no test; bound it instead (`toroidal_benchmark_energy_balance`).

- **Rounding floor of the dense pencil solve.** Its eigenvalues are accurate
  to about 1e-16 times the largest eigenvalue, which the fast branch puts at
  1e5 to 1e7 on fine meshes. Distances to an accumulation point (the slow
  modes of Table 3.1 of Gruber & Rappaz, down to 9e-8) and O1 thresholds near
  zero (1e-4 omega_A^2 in a straight tokamak with a/R0 = 1e-3) fall below it.
  Refinement then makes them worse. Use a/R0 >= 1e-2 for marginal points.
  The rounding signature is an absolute value independent of the physical
  scale (`cylinder_benchmark_step_current`). The Rayleigh quotient of a
  computed eigenvector, accumulated in quadruple precision, is correct to
  second order in the eigenvector error and removes the floor: the Table 3.1
  distances then converge to 0.3 units of the fourth digit
  (`cylinder_benchmark_homogeneous`).
- **Printed profiles of reference cases.** Test case F of Gruber & Rappaz
  prints c2 in B_theta (3.41) but c2^2 in p and q (3.42), and a pressure
  prefactor that violates force balance. The axes of Fig. 3.9 decide it: c2^2
  in B_theta and p from (3.1). The other reading misses the published growth
  rate by a factor of 1.8. Check printed profiles against their figure panels
  and against force balance before blaming the solver. Printed equations and
  tables carry misprints too: (3.33) lacks a square on 1 + gamma p, and the
  analytic n = 4 entry of Table 3.1 is 2.4873e-6, not 2.491e-6.

## Averaged stellarator cylinder

- **Quoted resonant radius.** The iota polynomial of Carreras et al. (2001)
  reaches 1/2 at r = 0.50090, not at the quoted r_s = 0.497. A flat spot of
  width 0.004 centred at 0.497 leaves a steepened gradient at the resonance
  and halves the critical beta (about 0.0035 instead of 0.0068 for (6; 3));
  centred at the computed surface it reproduces Figs. 8 and 12. Place flat
  spots at the computed resonance.
- **Marginal jump at the resonance.** At the marginal point the ideal
  displacement jumps where F = 0; bending and drive stay finite there, the
  kinetic energy does not. Splitting the space at the resonance makes the
  critical beta converge with the element degree; a continuous space
  converges only linearly in the local spacing (1e-5 in beta at the paper's
  spacing 4e-5).
- **Suydam limit not reachable by refinement.** Near the Suydam limit the
  marginal mode oscillates on a scale exp(-pi/sqrt(D - 1/4)), so the
  smooth-profile threshold decreases only logarithmically with the mesh
  (1.19, 1.14, 1.11 times the limit for m = 4 at spacings 1e-4, 1e-5,
  1e-6). Check the criterion by growth well above it, not by convergence.


## VMEC states

- **Near-axis current.** The field reconstructed between the first surfaces of
  a VMEC state carries a current of order |B|/(rho a) (0.33 m^-1 at
  rho = 0.07 on the LHD vacuum field, against 2e-4 m^-1 at rho = 0.7).
  Radial cells finer than VMEC's grid near the axis turn it into spurious
  unstable modes whose number grows under refinement. A rigid core at
  s = 0.03 removes them on the vacuum field. Check the vacuum field of the
  same boundary before a beta scan.
- **Compression in the VMEC angle.** For n /= 0 families the marginal point
  does not depend on gamma, but only if the parallel displacement can cancel
  the compression. In the VMEC angle the harmonics it needs lie outside a
  window that resolves the normal displacement, so gamma = 5/3 left the LHD
  n = 2 family stable where gamma = 0 and TERPSICHORE found it unstable.
- **Truncated harmonics hide interchange modes.** The densities
  sqrt(g) xi^i carry the factor 1/B^2 in Boozer angles, so a displacement
  constant along the field needs many harmonics. With 36 harmonics the
  densities gave LHD at beta_0 = 3.86 % no unstable mode, the unknown
  B^2 sqrt(g) xi^rho gave Lambda = -1.790e-3 and TERPSICHORE -1.800e-3. Use
  `aligned=T` for pressure-driven modes.
- **TERPSICHORE model switch.** MODELK = 0 is ideal MHD with a reduced kinetic
  energy, MODELK = 2 with the physical one. Tag 1.2 integrates the tangential
  part of the physical kinetic energy to zero
  ([repair](https://github.com/krystophny/terpsichore/pull/5)). The
  current smoothing DELTAJP = 4e-2 of PPPL-3092 lowers |Lambda| of LHD at 3.86 % by 26 %,
  1e-5 is converged.
- **m = 0 in TERPSICHORE.** The code reads m = 0 only from table rows with n > 0. A row
  -n without a row n loses the harmonic (0, n). On the W7-X variant this lowered
  |Lambda| by 16 % and looked like a difference between the codes. Compare the number of
  harmonics that both codes use.
- **Surfaces of the VMEC state.** Compare codes on at least 301 surfaces. At 99
  TERPSICHORE deviates by 5 % on LHD at 3.86 % from its value at 301, and the QA vacuum
  field shows spurious unstable modes.
- **Straight-field-line chart of a VMEC state.** The chart theta* = theta +
  lambda uses second derivatives of lambda, which carry the radial error of
  the VMEC grid. On the LHD vacuum field it gave 49 spurious eigenvalues below
  -1e-4 omega_A^2 with 99 surfaces and none with 301. Rerun the vacuum check
  whenever the chart or the VMEC grid changes.
