# Lessons: drift-kinetic transport

Scope: neoclassical toroidal viscosity (NTV), the torque that a
non-axisymmetric perturbation delta B of a tokamak field exerts on each
species, with its heat flux and offset rotation, the axisymmetric transport
matrix (bootstrap current, parallel flows, radial electric field E_r from the
force balance), and finite orbit width on the canonical Maxwellian. Equations
and switches are in [drift-kinetics.md](../drift-kinetics.md) and
[drift-kinetics-extensions.md](../drift-kinetics-extensions.md).

References: [NEO-2](https://github.com/itpplasma/NEO-2) in its quasilinear
tokamak version NEO-2-QL for collisional NTV and axisymmetric transport,
[NEO-RT](https://github.com/itpplasma/NEO-RT) for collisionless resonant
transport with thin orbits, and the POTATO orbit code in the NEO-RT repository
for exact guiding-centre orbits.

Notation: s is the normalised toroidal flux, theta and phi the Boozer angles,
b = B/B_0 with B_0 the (0, 0) harmonic, xi = v_par/v the pitch, nu the
deflection frequency, q = 1/iota, G and I the covariant Boozer field
components, Omega_tE the E x B rotation frequency. The *kernel* is MILCA's
monoenergetic NTV solve at one speed: the Legendre-Fourier kernel
(`milca_dk_ntv`), its spectral-element counterpart on the orbit-class mesh
(`milca_dk_hp`, "hp"), and the finite-width kernel, which runs the hp solver
on exact orbits (`milca_ntv_orbit_geometry`). The *thin* kernel neglects the
orbit width. f_10 is the axisymmetric (n = 0) solution on which the perturbed
operator acts.

## Formula and missing terms

- **Mirror source direction.** NEO-2-QL solves two quasilinear sources besides
  the toroidal-derivative drive: the rest of the perturbed radial drift (the
  *drift source*) and the perturbed mirror and collision operators acting on
  f_10 (the *f_10 source*). The mirror part of the f_10 source needs the
  derivative of delta B/B_0 along the field line at fixed field-line label,
  i (m - n q), not the theta derivative i m. With i m the sources remove a
  large fraction of the torque. In the 1/nu limit the two sources must add up
  to a parallel derivative, which is the check.
- **Drift factor in the drift source.** The term -2 (delta B/B) d_theta ln B
  belongs to the drift source.
- **Surface measure.** In Boozer angles b.grad theta = k b, and a flux-surface
  average weights with 1/(b b.grad theta) = 1/(k b^2). A phase-space measure
  with 1/(k b) needs the further 1/b in the torque weight. Constant and Boozer
  streaming are compared separately (`dk_hp_ntv_reference`).
- **Moving quadrature split.** The collision operator between species a and b
  splits its speed quadrature at v = v_th,b, which moves with the temperature
  of b. The temperature derivative of that block contains the boundary term of
  the moving split, which is O(1) between species.
- **Precession with shear.** On a sheared Boozer equilibrium the exact orbit
  precession equals the thin bounce average only with NEO-2-QL's current and
  shear drift term. Without it the precession is off by up to a factor 2
  (`boozer_orbit_shear`).
- **Canonical drive and f_10 source.** To first order in orbit width, the
  canonical-Maxwellian drive differs from the local one by exactly the sum of
  the drift and f_10 sources. The finite-width kernel therefore reproduces the
  thin kernel with both sources off. The collisional f_10 source has no
  finite-width counterpart.
- **In-surface potential drive.** Besides the radial E x B drift of Phi_1, the
  magnetic drift on the Phi_1 part of dF/dpsi at fixed total energy and the
  parallel electric field acting on the gradient response are of the same
  order, as in SFINCS. Each omitted term conserves density or adds a source
  outside the continuity check, so a conservation identity does not test
  completeness.
- **Isotropic part at x = 0.** A speed basis that sets the isotropic part to
  zero at x = 0 is invisible to drives and fluxes but loses density to first
  order in the element width. Condensing the isotropic x = 0 node, whose test
  row carries collisions only with lumped masses, restores exact density
  conservation. A defect that halves with the element width at high polynomial
  order points to a boundary condition, not to resolution. Exact conservation
  can leave the density mode damped only by parallel streaming, which degrades
  the conditioning of an iterative solver.
- **Finite-width bounce frequency.** At finite orbit width the parallel velocity
  vanishes at the mirror while the poloidal magnetic drift continues.
  Splitting the bounce quadrature at the mirror misses poloidal reversals and
  overestimates the frequency. The integration follows the complete return at
  fixed energy, magnetic moment and toroidal momentum.
- **Boozer regularity factor.** The radial factor s^p of a Boozer harmonic uses
  p = min(|m|, 12 + modulo(|m|, 2))/2 with |m|, not the signed m, so that
  equivalent harmonics stay symmetric.

## Conventions of the references

- **Null modes at rational surfaces.** In the local Lorentz model at zero
  electric field, a pitch-independent function constant along closed field
  lines lies in the collisionless and collisional nullspace. A global density
  border removes only one such mode. At \(q=4/5\) with three field periods and
  resolved \(\cos(12\theta-15\zeta)\), MILCA and SFINCS both return finite,
  resolution-dependent radial coefficients despite LU success. The analytic
  null-mode action and a reciprocal-condition check reject such a solve.
  Nonzero incompressible electric drift removes this null mode. Agreement on a
  coarse grid can hide the singularity.
- **Drift weight.** NEO-2-QL and NEO-RT weight drift and drive with
  (1 + xi^2)/b, grad-B plus low-beta curvature drift. The grad-B part alone is
  (1 - xi^2)/b. Both are switchable in MILCA.
- **Streaming.** Boozer angles have b.grad theta = k b, not a constant.
- **Collision model switch.** In NEO-2-QL `isw_lorentz = 1` selects the
  monoenergetic mode, not pitch-angle scattering at every energy.
- **Normalisation.** NEO-2 normalises the flow coefficients of every species
  with the electron temperature. Its D_3j, the parallel-flow responses to the
  gradients A_j, follow from MILCA's flow coefficients d(a, b, 3, j) as
  D_3j = -2 kappa q G d(a, b, 3, j), with kappa = iota B_0/(G + iota I).
- **Toroidal direction.** NEO-2 counts Omega_tE and the toroidal rotation V_phi
  along the direction in which the covariant toroidal field component is -G of
  the Boozer file.
- **Perturbation convention.** The perturbation files hold
  delta B = Re sum_m (bmnc - i bmns) e^{i(m theta + n phi)}, the kernel
  Re sum_m c_m e^{i(m theta - n phi)}, so c_{-m} = (bmnc + i bmns)/B_0 and the
  rotation enters the kernel as -Omega_tE.
- **Left-handed files.** q < 0 occurs and keeps its sign.
- **SFINCS pivoting.** SFINCS sets the MUMPS pivoting threshold CNTL(1) to
  1e-6. Its direct solves are then inaccurate without warning, more so with
  `includePhi1 = readExternalPhi1`, whose explicit zeros change the pivot
  order, and the response is then not linear in Phi_1. The MUMPS default
  `-mat_mumps_cntl_1 0.01` restores small residuals. The true residual of a
  reference solve is checked, not only the solver status.

## Resolution

- **Energy resonances.** In strong rotation the resonance of E x B and magnetic
  precession enters and leaves the trapped region inside the ion energy range
  and puts kinks into the energy integrand. Fixed Gauss-Laguerre rules do not
  converge, adaptive panels do. A kink-aligned grid whose detection threshold
  finds no kinks silently reproduces the uniform grid, so a refinement is
  checked for having acted.
- **hp rows across the precession reversal.** The trapped rows of the hp mesh
  do not follow the levels of the conserved pitch and cut across the resonance
  where the precession reverses.
- **Speed grid at finite E_r.** The incompressible E x B parameter of a speed
  node, Phi' G/((G + iota I) v), is largest at small speed, so the ion flux at
  finite E_r needs speed elements resolved near x = 0. On the synthetic
  surface of `dk_ambipolar_convolution` at 3 kV/m, 8 elements of order 6 on
  [0, 6] miss the energy convolution by 0.6 %, 16 elements by 2e-5. At zero
  E_r both agree to 3e-7.
- **FGMRES rounding floor.** On large surface grids the energy-coupled solver
  stagnates just above its relative tolerance 1e-10 (1.04e-10 at 25 x 25
  points, 60 polynomials, 48 speed-species modes). `surface_transport`
  accepts a stagnated iterate whose true residual is below 10 times the
  tolerance.
- **Low collisionality.** The cost sits in theta, not in Legendre degree, and
  the finite-nu corrections go like sqrt(nu) or nu, so limits are extrapolated
  from several nu.
- **Reference resolution.** NEO-2 needs about four times its default resolution
  for converged monoenergetic coefficients, and its pitch grid is not converged
  at inverse aspect ratio 0.01.

## Limits used in checks

- **Paired sources.** At small orbit width the finite-width kernel agrees with
  the thin kernel with both sources off, not with only the drift source on.
- **Thin-orbit scaling.** Scaling the mass at fixed temperature keeps the
  poloidal Mach number v_E B/(v B_pol) fixed, so the E x B energy change across
  the orbit never vanishes. The thin limit scales temperature and E_r together.
  The relative deviation then falls linearly with orbit width over minor
  radius, for both signs of the rotation.
- **Rotation sign.** On an up-down symmetric equilibrium the thin torque barely
  depends on the sign of Omega_tE, so it cannot fix the sign of E x B in the
  orbits. A case whose thin torque changes with the sign can.
- **Inductive drive.** The varying part of eps B is a parallel gradient in the
  Boozer measure, and its linear response is a density without flow. A
  zero-mean potential therefore cannot test the Boltzmann factor of the
  inductive drive. A potential with nonzero mean can.

## Input data

- **Device Boozer files.** |B| computed from the file geometry can differ from
  the tabulated |B|, and so can G, so dB/ds cannot be validated on such a file.
- **Cancelling outputs.** Where ion flows cancel to a small fraction of their
  terms, relative differences do not measure agreement.

- **Mode tables per surface.** Some Boozer files list a different set of
  (m, n) harmonics on every surface (the ICNTS W7-X file `w7x-sc1.bc` of the
  SFINCS repository). The libneo reader rejects them.
  `benchmarks/ambipolar-w7x/uniform_bc.py` writes the union of the modes with
  the missing harmonics set to zero.

## Rules

1. Every term gets an oracle written from its defining equation and a limit in
   which its effect is known. A test of the implementation against itself does
   not count.
2. Terms that belong together are switched and checked together.
3. Thin-orbit limits scale energy and E_r together, never the mass alone.
4. A reference's switches, weights, normalisation and directions are read from
   its source, not inferred from flag names.
5. MILCA and the reference both carry a resolution ladder. Energy integrands
   with resonances use adaptive panels. A refinement is checked for having
   acted.
6. Device input is checked for internal consistency before a difference is
   attributed to the physics.
7. Sign checks use a case whose result changes with the sign.
8. Reference inputs are chosen so that each term moves the observable.
9. Root finding uses Newton steps on generated residuals with exact tangents,
   as the differentiability principle of [DESIGN.md](../../DESIGN.md) requires.
