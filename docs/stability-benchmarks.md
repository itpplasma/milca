# Stability benchmarks

Published and own reference cases of the [flux-coordinate
solver](stability-flux-coordinates.md). A short comparison is in the [user
guide](../doc/user/mhd/stability.md#comparison-with-other-codes). Numbers in
brackets are the [sources](stability.md#sources), (S3.n) are equations of the solver.

The status follows the [rule for comparisons](error-control-strategy.md#comparison-of-two-results).

| Case | Compared with | Result | Status |
|---|---|---|---|
| [cylinders and tori](#reproduced-benchmarks) | theory, ERATO, MARS, TERPSICHORE | reproduced, exceptions listed | verified, exceptions open |
| [LHD](#lhd-fixed-boundary-benchmark-n--2-family) | TERPSICHORE | 0.4 % at beta_0 = 2.97 %, 0.03 % above, extrapolated in the surfaces | verified |
| [W7-X variant](#w7-x-low-iota-high-mirror-variant-n--2-family) | TERPSICHORE | within 0.6 % with 39 and with 89 harmonics | verified |
| [W7-X, low iota to standard](#w7-x-from-low-iota-to-the-standard-high-mirror-variant) | CAS3D [43] | same modes and ratio at zero well, only weak modes from a well of 0.4 % on | agreement in trend, eigenvalues not comparable |
| [precise QA, ideal](#precise-quasi-axisymmetry) | TERPSICHORE | 0.1 % (n odd), 0.7 % (n even) | verified |
| [precise QA, free edge](#free-edge-of-the-precise-quasi-axisymmetric-stellarator) | TERPSICHORE | 0.2 % with \|n\| <= 13 and a wall at twice the edge. The gap closes with the mode table | verified |
| [W7-A](#w7-a-tearing-and-ballooning-modes) | CASTOR3D, NIMSTELL, JOREK, M3D-C1 | tearing 0.5 %, with viscosity 0.4 % of JOREK, ballooning 1 % of NIMSTELL | undecided: published rates without a band |
| [rotating ellipse, tearing](#tearing-mode-of-a-rotating-ellipse) | CASTOR3D | within 2.4 % with an ideal wall, 3.8 % without a wall | undecided: the equilibrium alone allows 1.4 %, with viscosity M3D-C1 is 1.6 % below and JOREK 7 % above MILCA |
| [rotating torus](#tearing-mode-of-a-rotating-torus) | M3D-C1 | change of the tearing rate by rotation within 0.8 % | verified |
| [tearing mode, saturation](#saturation-of-a-tearing-mode) | JOREK | energy 0.6 to 1.7 % above JOREK from 4 to 18 ms with 16 rings of degree 3 and the same viscosity law | undecided: 1 % of the energy is not explained |
| [error field against rotation](#penetration-of-an-error-field) | own quasi-linear cylinder | rotation stops 2.8 % earlier at R_0 = 20 a, of which 2 % are toroidal, field and rotation afterwards within 1.2 % | verified |
| [tearing mode in full MHD](#tearing-mode-of-a-cylinder-in-full-mhd) | own reduced-MHD solution | linear rate, energy and decay rate of the island of a long cylinder within 0.1 %, 0.1 % and 1 % | verified |
| [the same in a torus](#tearing-mode-of-a-torus-in-full-mhd) | flux-coordinate solver, own cylinder | linear rate within 0.06 %, energy of the island at R_0 = 10 a within 0.2 % of the cylinder | verified |
| [the same in a stellarator](#tearing-mode-of-a-rotating-ellipse-in-full-mhd) | flux-coordinate solver | linear rate of a rotating ellipse within 0.6 %, saturated energy 17 % above reduced MHD | linear rate verified, energy known to 10 % |
| [pressure-driven modes in full MHD](#pressure-driven-modes-of-a-torus-in-full-mhd) | flux-coordinate solver | linear rates of a tokamak at n = 2 and 4 within 1.0 to 1.6 %, 4.3 % at n = 2 with low viscosity. Energies up to saturation within 3 % on 12 and 16 rings | undecided: the extrapolation to zero diffusion explains part of the 4.3 %. Saturation without a second code |
| [quasi-helical](#quasi-helical-interchange-4-4) | CASTOR3D | within 2.4 % | undecided: the source rounds iota_0 |
| [Hessian of the map energy](#hessian-of-the-map-energy) | own second route | torus 1.3e-6, precise QA energies converge to each other | verified |
| [the same with anisotropic pressure](#hessian-of-the-map-energy) | straight pinch, own radial eigenproblem | torus within 2e-4 of the pinch in the limit of large aspect ratio, for T_perp = T_par and 3 T_par | verified |
| [firehose and mirror limits](#hessian-of-the-map-energy) | dispersion relation of a uniform plasma | growth rate within 7e-4, compressional modes within 1e-3, growth on the unstable side only | verified |
| [external kink, resistive wall](#external-kink-with-a-resistive-wall) | analytic dispersion relation, M3D-C1 | within 0.6 % of the relation for wall times of 1 to 1e4 Alfven times, cylinder: M3D-C1 within 0.3 % of the radial problem in its own elements at 1e2, 10 and for 100 m, tokamak within 0.3 % at 1 and 10 and 1 % without a wall and at 1e2, where M3D-C1 is extrapolated to vacuum | verified |
| [feedback coils](#feedback-coils) | straight ellipse with filaments | within 5e-5 v_A/R0 for real and complex gains | verified, kinks of a tokamak and a rotating ellipse without a second code |
| [vertical instability](#vertical-instability) | straight ellipse | within 6e-4 without a wall, with an ideal and with a resistive wall | verified |
| [vertical mode of a stellarator](#vertical-mode-of-a-stellarator) | energy of Fu, Phys. Plasmas 7, 1079 (2000) | external transform at the limit 0.2695 against 0.2697 of the total, extrapolated in deformation, pitch and 1/R_0 | verified |
| [vacuum matrix, beta limit](#vacuum-matrix-and-beta-limit-against-dcon-and-gpecjl) | DCON, GPEC.jl | vacuum eigenvalues within 3e-4 on a tokamak and W7-X, beta limits within 0.3 % | verified |
| [TFTR supershot with beam ions](#tftr-supershot-with-beam-ions) | TRANSP, STBAL, PEST, published | internal kink unstable as with PEST, ballooning limit at 1.35 times the pressure against about 1.3, stored energy 4 % high | agrees within the reading of the figures: ±6 % in energy, ±0.03 in the limit, and one digit of the published limit |
| [thin conductors](#thin-conductors-against-thincurr) | ThinCurr | 100 decay times within 6e-5 and response at 1 kHz within 5e-5 on 48 cells | verified |
| [device report](#stability-report-for-precise-quasi-axisymmetric-coils) | none, own prediction | precise QA coils at 10.7 m and 0.9 % beta: ideally unstable with every wall | prediction |
| [local ballooning](#local-ballooning-limit) | COBRAVMEC | within 0.7 % on LHD, W7-X, W7-A and precise QA | verified |
| [precise QA, resistive](#quasi-axisymmetric-resistive-modes) | M3D-C1 | within 1.2 % at two viscosities, extrapolated in the time step, of which 0.7 % come from 16 toroidal planes | accepted |

## Reproduced benchmarks

MILCA reproduces the following published ideal-MHD stability results.
`test_cylinder_benchmarks` solves the cylinder cases on
`milca_ideal_cylinder` (dense LAPACK spectrum of the same pencil);
`test_toroidal_benchmarks` solves the toroidal cases on
`milca_ideal_flux_tokamak` (PEST angle, sparse shift-invert spectrum and
LDL^H inertia); `test_averaged_interchange` solves the averaged stellarator
cylinder on `milca_averaged_interchange` (below). The tolerance is that of the source (accuracy stated there,
spread of the published codes or of the extrapolated limits, or the reading
resolution of a figure); the numerical uncertainty of MILCA (change over the
last refinement) must stay below a third of it. Units of [15]: mu0 = rho =
r_p = B_z = 1.

| Test | Case | Reference value | Tolerance |
|---|---|---|---|
| `cylinder_benchmark_homogeneous` | homogeneous cylinder, p = 0.05, gamma = 5/3, k = -0.5, m = 1 (test A of [15], Sect. 3.2.1) | Alfven point k^2 = 0.25, slow accumulation 1/52, analytic column of Table 3.1 (n = 4: 2.4873e-6 from the dispersion relation, a misprint in the table; (3.33) needs (1 + gamma p)^2 under the root) | one unit in the fourth printed digit, for the quartic and for MILCA's slow modes (quadruple-precision Rayleigh quotients of the dense eigenvectors); no eigenvalue in the exact gaps |
| `cylinder_benchmark_density_continuum` | test A with rho = 1 - 0.1 r^2 (test B, Sect. 3.2.2) | Alfven continuum [k^2, k^2/0.9], slow continuum | edges to the resolution; no eigenvalue outside the bands |
| `cylinder_benchmark_free_kink_wall` | free-boundary kink, jz = 1, wall at r = 4 (test C, Sect. 3.2.3, 3.7.3) | fifth unstable mode omega^2 = -9.018e-4 | +-0.01e-4 (spread of the extrapolated limits) |
| `cylinder_benchmark_internal_kink` | internal kink, k = -0.2, c1 = 2/7, c2 = 10/7 (test F, Sect. 3.2.6, 3.7.4), B_theta = c1 r/(1 + c2^2 r^2) and p from (3.1) (the c2 of (3.41) and the prefactor of (3.42) are misprints, fixed by Fig. 3.9), gamma = 5/3 assumed | omega^2 = -5.87e-5 (linear), -5.88e-5 (quadratic elements) | +-0.02e-5 |
| `cylinder_benchmark_kink_scans` | fixed-boundary kink scans over \|kq\| = 0.4/jz, m = 1 and 2 (tests D, E, Figs. 3.7-3.8), gamma = 5/3 assumed | ratio of the maxima of Gamma^2/omega_A^2 about 7 (caption of Fig. 3.8) | 5 %. Not reproduced: the figure maxima 0.0102 +- 0.0002 at \|kq\| = 1.00 (D) and 0.00147 +- 0.00003 (E); MILCA gives 0.01060 at 0.985 and 0.001503 at 1.996, for every gamma in [0, 2] at least 0.0105 at 0.984 |
| `cylinder_benchmark_kruskal_shafranov` | uniform-current straight tokamak, n = 1 ([34], (11.185)) | marginal q_a = 1 | 1 % in q_a |
| `cylinder_benchmark_flat_current` | flat current with edge jump, wall at infinity ([34], (11.193)) | unstable for m - 1 < nq_a < m | 1 % in q_a |
| `cylinder_benchmark_flat_current_wall` | the same with a conducting wall ([34], (11.217)-(11.221)) | lower band edge m - 1 + (a/b)^2m | 1 % in q_a |
| `cylinder_benchmark_step_current` | step current ([34], (11.201)-(11.203), Fig. 11.36) | lowest stable q_a = 2 for 1 < q0 < 2 | 1 % in q_a |
| `cylinder_benchmark_zpinch_sausage` | Z-pinch p = p0/(1 + r^2)^nu, gamma = 2 ([34], (11.48)-(11.50)) | marginal nu = 2 | exact, extrapolated in the mesh |
| `cylinder_benchmark_hard_core_pinch` | hard-core Z-pinch p = K(r^2 - r_c^2)/r^5, gamma = 5/3 ([34], (11.57)-(11.72)) | beta limits m = 0: 0.628, m = 1: 0.609 (k -> infinity), equilibrium 0.861 | three digits |
| `cylinder_benchmark_kinetic_norm` | real spectrum; sign of the lowest eigenvalue independent of the kinetic-energy norm ([1], Sec. II) | property | exact |
| `cylinder_benchmark_incompressible_marginal` | marginal point independent of compressibility for F /= 0 ([1], App. B) | marginal jz equal for gamma = 0, 5/3, 1e3 | exact, within the bisection |
| `cylinder_benchmark_scaling_rayleigh` | invariance of the normalised eigenvalue under B, length and density scaling; Rayleigh quotient of each eigenvector | property | rounding |
| `toroidal_benchmark_solovev_1` to `_3` | fixed-boundary Solov'ev tori ([33], (2.7)-(2.8), b = 0), epsilon = 1/3, (n, q0, E) = (2, 0.3, 2), (2, 0.7, 2), (3, 0.75, 1) | lambda_hat = 1.255, 0.284, 0.05384 ([32], Table 2); ERATO / MARS / TERPSICHORE 1.26 / 1.26 / 1.25, 0.284 (all three), 0.0541 / 0.0533 / 0.0538 ([7], Table I, (12)); q(1) and (lambda_hat q(1))^2 of [32], Table 1; ERATO 14 x 15 upper value -1.5883 ([33], Sect. 11.1); n and -n identical | 1 % of the published value, for [7] of the mean of its three codes (code spread, [32] p. 287); MILCA's third case lies 1.25 % above the MARS value 0.0533 and within 0.3 % of the other two |
| `toroidal_benchmark_energy_balance` | energy balance of the unstable n = 2 eigenfunction of the second Solov'ev case in the PEST and Hamada angles ([37], Sect. 4.1) | 2 delta W = omega^2 at unit kinetic energy; the five intuitive terms sum to it, each the same in both charts | 1 % (spread of the converged columns of [37], Table 4.1) |
| `averaged_interchange_dispersion_relation` | averaged stellarator cylinder ([38], (9)), region I of its Fig. 5 (iota = iota0, parabolic p) with the matching r Phi'/Phi = 1 at r_s - W/2, M = 20, (m; n) = (6; 3), W = 0.1, 0.0095, 0.004 | growth rate (15) with z_m1 the first zero of z J_m' - J_m (14); critical beta (19); stabilising width (18); beta_c/beta_S = (2 z_m1)^2 (21) | 1e-9 relative (analytic within the model) |
| `averaged_interchange_suydam_limit` | the same model, iota = 0.32(1 + 2.2 r^2 - 0.46 r^4 + 2.5 r^6), p = 1 - r^2 ([38], p. 991) | Suydam limit (20), with the r^2 iota' curvature of (7) restored; converged unstable modes (m; m/2), m = 2 to 32, at 1.5 times that limit | 1e-12 relative; growth converged to 1e-3 |
| `averaged_interchange_flat_spot_beta` | the same with an (8) flat spot of width W at the iota = 1/2 surface, r = 0.50090 (the paper quotes 0.497) | critical beta of (m; m/2), m = 2 to 10 ([38], Fig. 12, read; its top two tick labels swapped): W = 0.004: 0.0058, 0.0063, 0.0068, 0.0072, 0.0076; W = 0.0095: 0.0067, 0.0078, 0.0087, 0.0095, 0.0104 | +-0.0002 (reading). Not reproduced: W = 0.0095, m = 4 (MILCA 0.00755); MILCA lies 0.00007 to 0.00025 below every W = 0.0095 point |
| `averaged_interchange_flat_spot_width` | the same, (6; 3) | stabilising W at beta0 = 0.006, 0.0069, 0.0088: 0.0019, 0.0040, 0.0100 ([38], Fig. 10, read); d beta_c/dW against differences | +-0.0002. Not reproduced: 0.0069 and 0.0088 (MILCA 0.00432, 0.01053); the paper's own Figs. 10 and 12 differ by 0.0003 in W at the 0.0069 point |
| `toroidal_benchmark_internal_kink_q0_limit` | toroidal internal kink, circular, R0/a = 10, p and current ~ 1 - psibar ([32], Sect. 5), q0 = 0.975, 0.95 | analytic curve of [32], Fig. 5, at MILCA's sqrt(psibar1) | 0.02 in beta_p. Not reproduced: the q0 -> 1 limit 0.3 ([32], p. 289) = sqrt(13)/12 ([34], (12.110)); at q0 = 0.99 (sqrt(psibar1) = 0.14) MILCA lies 0.015 to 0.021 below the curve, and the deviation grows towards the axis (printed) |
| `toroidal_benchmark_internal_kink_q1_radius` | the same at q0 = 0.9, 0.85, 0.8, 0.705 | analytic curve of [32], Fig. 5; minimum below 0.2 where q(1) = 2; rise beyond sqrt(psibar1) = 0.55 | 0.02 in beta_p |

The straight-tokamak cases use a cylinder of length 2 pi R0 with k = -n/R0,
zero pressure and B_z for force balance. Their growth rates follow from
(11.172) of [12] and the kinetic energy of the displacement
xi = xi_a (r/a)^(m-1):
omega^2/omega_A^2 = (q - m)[(m - 1 + m Lambda)(q - m) + q + m]/(m q^2),
compared after Richardson extrapolation in (a/R0)^2. Marginal points are
bisections of the O1 count.

The averaged stellarator cylinder (`milca_averaged_interchange`) is the
current-free reduced-MHD model of [38], (2)-(9): the helical field-line
curvature is averaged (Greene-Johnson), dOmega/dr = eps^2 M (4 r iota +
r^2 iota'), and a single helicity Phi(r) exp(i(m theta - n z/R0)) with
F = n - m iota obeys

\[
\gamma^2\!\int\!\Big(r\Phi'^2+\frac{m^2\Phi^2}{r}\Big)dr
=\beta_0\!\int\!\frac{m^2 d\,\Phi^2}{r}dr
-\int\!\Big(r\big((F\Phi)'\big)^2+\frac{m^2F^2\Phi^2}{r}\Big)dr,
\qquad d=-\tfrac12\,p'M(4r\iota+r^2\iota'),
\]

whose Euler-Lagrange equation is (9) (expanding (F Phi)' gives its
coefficients (m iota'/r + m iota'') F); r is in units of a, gamma in units
of R0 sqrt(mu0 rho)/B0, p in units of p(0), and eps cancels. Continuous
Lagrange elements give three band forms. The critical beta is the marginal
point itself, the largest eigenvalue of the pencil (drive, bending), found by
bisection on the band Cholesky factorization (Sylvester) and refined by
inverse iteration; no growth rate is extrapolated. At the marginal point the
ideal displacement may jump at F = 0, so the space may be split there. The
derivative of beta_c with respect to the flat-spot width is the
Hellmann-Feynman quotient and drives a Newton iteration for the stabilising
width. The smooth-profile threshold approaches the Suydam limit only
logarithmically in the mesh (the marginal mode localizes on an exponentially
small scale), so the Suydam check uses the growth well above it.

## Toroidal reference equilibria

The equilibrium is (2.7)-(2.8) of [33] with b = 0:
psi = (psi_s/a^2)[(X^2 - 1)^2/4 + X^2 Z^2/E^2], T = 1, a = 1/3, in units of
the axis radius and the vacuum field there, so q0 = E a^2/(2 psi_s) and
-p' = 2 (psi_s/a^2)(1 + 1/E^2) with p = 0 on the wall. lambda_hat of (5.1)
of [32] is sqrt(-omega^2) with rho = 1. The printed q(1) of Table 1 of [32]
checks this form independently of the stability solve. The lowest eigenvalue
is the one nearest a shift below which the LDL^H inertia counts nothing; the
uncertainty is the change between the two finest radial levels plus the
change from widening the harmonic window, and must stay below a third of the
1 % tolerance.

**Reference equilibrium of the internal kink.** The marginal beta_p1
of the toroidal internal kink is an O(eps1^4) balance (eps1 = r1/R0), so the
chart must hold force balance far better than an EQDSK grid allows (about
4e-4 relative on a 641 x 801 Solov'ev grid); the spline-Fourier map
equilibrium of [spline-fourier-map.md](spline-fourier-map.md) reaches only
about 1e-2 pointwise, because its Ritz solution satisfies force balance
weakly. The test therefore builds its own reference
(`test/support/circular_gs_chart.f90`): the circular fixed-boundary
Grad-Shafranov problem in polar coordinates about the geometric centre,
Chebyshev in r on [-1, 1] with u(-r, t) = u(r, t + pi) times a uniform angle
grid ([36], Program 29), with p = p0 (1 - psibar) and
d(F^2/2)/dpsibar = -k (1 - psibar - b R0^2), b = p0/k. Then Delta* u =
lambda (b (R^2 - R0^2) + 1 - psibar): the flux-surface mean of the current
density stays ~ 1 - psibar ([32], (5.2)) and only the dipolar part grows with
the pressure, so q(r) hardly moves in a beta scan. Newton on (u, lambda) with
the bordered row u(axis) = -1 converges to rounding; Psi then fixes q(0) with
F(1) = R0. The PEST chart traces surfaces along rays from the axis, takes q
and theta* as periodic quadratures and represents R, Z (Fourier in theta*,
divided by rho^k, k = min(m, 2 - mod(m, 2))) and q as Chebyshev series in
s = rho^2 = psibar. Its field equals the GS field to 1e-10 and its force
residual |j x B - grad p|/max|grad p| is about 1e-6.

The internal-kink tests use R0/a = 10, p = p0 (1 - psibar) and a current
density ~ 1 - psibar ([32], (5.2)); beta_p is (5.3) of [32]:
2 (<p>_A - p(psi1))/<B_p>^2, with <p>_A the area average of p inside the
q = 1 surface psi1 and <B_p> = L/(closed integral of dl/B_p) the flux-surface
average of the poloidal field on it (other averages differ at
O((r1/R0)^2)). The abscissa is sqrt(psibar) at q = 1. The lowest eigenvalue
lies within 1e-7 of the stable continuum that ends at zero on q = 1, where
the Krylov residual test cannot converge; it is found by bisection on the
LDL^H inertia, and every run must count exactly one negative eigenvalue.
The harmonics are m = -3..9; the window m = -1..3 of [32] leaves the
internal kink stable in the PEST angle. As in Fig. 6 of [32], the growth rate
at three beta_p just above the
marginal point is extrapolated in beta_p^2 to zero; it is slightly concave
there, so the root is that of the parabola through the three points, and the
uncertainty is its change from 96 to 128 cells (packed at q = 1, width
ratio 50) plus its change to the line through the two lowest points. The
reference is the analytic curve of Fig. 5 of [32] at MILCA's own
sqrt(psibar1), read from the figure; Fig. 5 is flat at 0.300 for
sqrt(psibar1) < 0.03, the q0 -> 1 limit sqrt(13)/12 of [34], (12.110). The
deviation of MILCA from that curve, extrapolated to sqrt(psibar1) -> 0, is
printed but does not reach the limit (see the table). The large-aspect-ratio energy of [35]
(`bussac_critical` of `test/support/rm_mhd_oracles.f90`) is not used as a
reference: it neglects corrections of relative order r1/R0 and 1 - q0.

## Landreman's sheared exact equilibrium

The sheared family of Landreman's exact equilibria [22] (eps = 1.2,
lambda = 1.6, S = 1.4, delta = 0.14, two field periods, mu0 = 1,
`examples/nested-oracles/landreman-sheared.nml`) is a **Mercier-unstable
exact equilibrium**. `milca_nested_flux` presents it as a flux-coordinate
equilibrium: the chart is the oracle's surface map, B, grad B and p are the
exact fields, and psi', iota and the stream function follow from B on the
chart (`nested_flux_field`). The CTest `nested_flux_study` (label slow)
evaluates the properties below. rho is the oracle label sqrt(psi_label/delta),
and growth rates are in the oracle's units with density 1.

- **Transform.** iota = 2.799647 on the axis and 2.810439 at the edge, a
  0.39 % variation, with no surface iota = 3.
- **Mercier and well.** D_Merc < 0 on every surface. D_well dominates,
  d2V/dpsi2 > 0 with the pressure falling outward, a magnetic hill at every
  radius, and d2V/dpsi2 = 563.6 on the axis from the near-axis expansion.
- **Unstable modes.** Both mode families have unstable global modes, the
  antiperiodic family (odd n) at the lowest harmonic windows, with the
  dominant mode in (m, n) = (2, -5) and a second mode (1, -3), a helical
  core displacement delta psi ~ cos(theta* - 3 zeta) that is antiperiodic
  over a field period (m iota + n = -0.2, no resonant surface). The periodic
  family (even n) contains the (2, 3)-per-field-period saddle found by the
  map lane ([benchmarks/nested/README.md](../benchmarks/nested/README.md)).
  The axisymmetric control eps = 0 is also unstable, so 3D shaping is not
  needed for instability at these parameters (the control is not at fixed
  beta).
- **Drive.** In every unstable mode the pressure-curvature term supplies the
  drive and the parallel-current term is small. These are not primarily
  current-driven kinks but the instability that the local interchange
  (Mercier) criterion predicts.
- **Resolution.** On a Mercier-unstable equilibrium the unstable count grows
  with the resolved mode numbers (O1 note). Finite-window values are Ritz
  upper bounds on the lowest eigenvalue of each family, not a converged
  spectrum.

The volume-averaged beta 2<p>/<B^2> with zero edge pressure is 24.5 % here
and 26.3 % for eps = 0.

The instability does not invalidate the equilibrium as an exact benchmark of
force balance. An energy-minimizing equilibrium solver need not recover such
an unstable stationary point (a saddle of the energy), while a force-residual
root finder may. The failure of the former on this case is not by itself a
defect.

Open: the converged ideal spectrum per family (harmonic window and
resolution beyond m = 8), whether the (1, -3) mode or a high-m Mercier mode
dominates in the continuum limit, free-boundary effects, and the nonlinear
evolution (saturation, rearrangement, reconnection), which the linear
energy principle does not determine.

## LHD fixed-boundary benchmark (n = 2 family)

**Case.** Nakamura et al. [42]: boundary of their Table I (LHD with the axis
shifted 15 cm inward, M = 10 periods), zero net current on every surface,
p = p_0 (1 - s^2)^2 (their Eq. 3, s the normalised toroidal flux), fixed
boundary, beta_0 = 2 mu_0 p_0/B_0^2 and Lambda of (S3.6) with R_0 = 3.9 m.
Table I has Z_10 < 0, so theta runs clockwise, and theta -> -theta gives the
VMEC input. VMEC++ with 301 surfaces (mpol = 10, ntor = 6, ftol 1e-14) gives
iota = 0.43 on the axis and 1.17 at the edge at beta_0 = 3.86 %, the range of
Fig. 2 of [42]. Both codes use gamma = 0, Boozer angles and one Fourier set:
MILCA the harmonics exp(i(m theta + n zeta)) with (m, 2) for m = 0 to 15,
(m, -8) for m = 0 to 9 and (m, 12) for m = 2 to 11, which are the rows
n = -2, 8, -12 of TERPSICHORE's phase m theta - n phi. MILCA has the rigid core
at s = 0.003, the aligned unknowns and 48 radial cells.

**Units.** TERPSICHORE prints w = omega^2 mu_0 rho in T^2/m^2, so

\[
\Lambda = w\,\frac{R_0^2}{B_0^2} = w\left(\frac{R_0^2}{F}\right)^2, \tag{S3.25}
\]

F in T m. The factor is 14.8 for this case.

**Result.** Lowest Lambda, dominant harmonic (3, 2) in every entry:

| beta_0 (%) | TERPSICHORE [42], Table III | TERPSICHORE, reduced kinetic energy, DELTAJP = 4e-2 | TERPSICHORE, perpendicular kinetic energy, DELTAJP = 1e-5 | MILCA |
|---|---|---|---|---|
| 0 | - | stable | stable | stable |
| 2.97 | -4.30e-4 | -3.60e-4 | -6.14e-4 | -6.03e-4 |
| 3.86 | -1.39e-3 | -1.32e-3 | -1.800e-3 | -1.790e-3 |
| 4.72 | -2.19e-3 | -2.27e-3 | -2.495e-3 | -2.484e-3 |
| 5.55 | -2.44e-3 | -2.68e-3 | -2.252e-3 | -2.240e-3 |

- MILCA and TERPSICHORE solve the same problem in the last two columns. TERPSICHORE is lower by the same
  1.0e-5 to 1.2e-5 at every beta_0, the error of its radial mesh, which is that of the equilibrium:

| beta_0 (%) | TERPSICHORE, 151 | 301 surfaces | extrapolated | MILCA, 151 | 301 surfaces | extrapolated | difference |
|---|---|---|---|---|---|---|---|
| 2.97 | -6.406e-4 | -6.139e-4 | -6.051e-4 | -6.059e-4 | -6.035e-4 | -6.028e-4 | 0.38 % |
| 3.86 | -1.831e-3 | -1.800e-3 | -1.790e-3 | -1.803e-3 | -1.793e-3 | -1.789e-3 | 0.03 % |
| 4.72 | -2.538e-3 | -2.495e-3 | -2.481e-3 | -2.510e-3 | -2.488e-3 | -2.480e-3 | 0.02 % |
| 5.55 | -2.311e-3 | -2.252e-3 | -2.232e-3 | -2.277e-3 | -2.243e-3 | -2.232e-3 | 0.02 % |

- The extrapolation is of second order. At 2.97 % and 601 surfaces TERPSICHORE gives -6.073e-4, its two changes have the ratio 4.04,
  and MILCA gives -6.030e-4. MILCA runs here with the settings of `milca_terpsichore`.
- The harmonic (0, 2) belongs to the set. TERPSICHORE reads m = 0 only from the rows
  n > 0. Without it |Lambda| falls by 0.5 to 4 %.
- [42], Sec. VII, uses the reduced kinetic energy. TERPSICHORE in that setting
  agrees with the published column to 16 %, 5 %, 3 % and 10 %. [42] gives neither
  its resolution nor its value of DELTAJP.
- At beta_0 = 2.07 % the mode is marginal: -3.0e-6 in [42], -2.9e-5 in
  TERPSICHORE and above -1e-6 in MILCA.

**Settings that change the result** at beta_0 = 3.86 %:

| Setting | Lambda |
|---|---|
| MILCA, rigid core at s = 0.03, 24, 48, 96 cells | -1.7495e-3, -1.7636e-3, -1.7641e-3 |
| MILCA, densities as unknowns, 48 cells | stable |
| MILCA, core at 0.03, more m (57 harmonics); also n = -18, 22 (24 cells) | -1.7503e-3; -1.930e-3 |
| TERPSICHORE, DELTAJP = 4e-2, 4e-3, 4e-4, 1e-5, 1e-8 | -1.34e-3, -1.72e-3, -1.792e-3, -1.800e-3, -1.800e-3 |
| 99 instead of 301 surfaces, MILCA and TERPSICHORE | -1.776e-3 (core at 0.03) and -1.888e-3 |

DELTAJP smooths the parallel current at the rational surfaces. TERPSICHORE's
perpendicular kinetic energy (MODELK = 2) needs the repair of R1.

**Equilibrium resolution.** In the vacuum field MILCA counts 6 eigenvalues
below -1e-6 on 151 surfaces with 96 cells (lowest -2.2e-6) and none on 301.

The states are Mercier-unstable around iota = 2/3 (D_Merc down to -0.35), so the
number of unstable modes grows with the resolved mode numbers (O1 note). The
table compares one mode on one Fourier set.

Open: the n = 3 family with the profile of Eq. 4 of [42] against CAS3D.

## W7-X low-iota high-mirror variant (N = 2 family)

**Case.** Nührenberg [43]: boundary of Table II (N_P = 5), mass profile
m(s) = 1e-2 (1.5 - 9 s^2 + 12 s^3 - 4.5 s^4) of Table V row B, zero net
current, <beta> = 1 % (VMEC betatotal), fixed boundary. VMEC++ with 301
surfaces (`w7x_vmecpp.py`, mpol = 12, ntor = 8) gives iota = 0.671 on the
axis, a minimum of 0.669 near s = 0.1 and 0.827 at the edge ([43]: about 2/3 to
0.818). R_0 = 10 m, the factor of (S3.25) is 950. Harmonics (m, -2), (m, 3),
(m, -7) with m = 0 to 12, gamma = 0, aligned unknowns, 24 cells.

**Result.** The lowest mode of both codes is (3, -2), centred near s = 0.17. It
reaches the axis, so MILCA's rigid core (displacement zero for s < s_c)
stabilises it. The value converges as s_c goes to zero:

| | s_c | Lambda |
|---|---|---|
| MILCA | 0.05 | -2.65e-4 |
| MILCA | 0.03 | -5.04e-4 |
| MILCA | 0.02 | -6.68e-4 |
| MILCA | 0.01 | -7.97e-4 |
| MILCA | 0.003 | -8.43e-4 |
| MILCA | 0.001, 0.0001, 0.00001 | -8.460e-4, -8.462e-4, -8.466e-4 |
| TERPSICHORE, 151, 301, 601 surfaces | none | -9.11e-4, -8.58e-4, -8.42e-4 |

- MILCA counts 4 eigenvalues below -1e-5 for every s_c from 0.03 to 0.001. Only the
  lowest one is compared. At s_c = 0.001 it is the same with 48 cells.
- With s_c = 0.03 the value is -5.028e-4 with 24, 48 and 96 cells. It is
  -4.36e-4 when the Boozer transform keeps |n| <= 6 periods and unchanged
  between 10 and 14.
- With 89 harmonics ((m, -2), (m, -7), (m, -12) to m = 20, (m, 3) to 14, (m, 8)
  to 10) Lambda is -1.249e-3 (s_c = 0.001) in MILCA and -1.314e-3, -1.258e-3 and -1.245e-3
  in TERPSICHORE on 151, 301 and 601 surfaces.
- The harmonics (0, 3) and (0, 8) carry 16 % of this value. Without them MILCA gives
  -1.039e-3 and TERPSICHORE -1.051e-3. TERPSICHORE reads m = 0 only from the rows n > 0,
  so the row n = -3 needs a row n = 3 with m = 0, which `milca_terpsichore` adds.
- The densities as unknowns give no eigenvalue below -1e-6.
- CAS3D [43] normalises with a non-physical kinetic energy, whose formula is not printed. Its
  eigenvalues are therefore compared through their ratio. MILCA on 601 surfaces, s_c = 1e-4, gamma = 0:

| Norm | harmonics | (3, -2) | (12, -8) | ratio |
|---|---|---|---|---|
| CAS3D | extrapolated below and above 139 | -5.339e-4 | -1.0143e-3 | 1.90 |
| kinetic energy | 104 | -9.04e-4 | -1.055e-3 | 1.17 |
| kinetic energy | 188 | -1.257e-3 | -1.142e-3 | 0.91 |
| int (xi . grad s)^2 dV, own unit | 104 | -1.559e-2 | -1.086e-2 | 0.70 |
| int (xi . grad s)^2 dV, own unit | 188 | -1.964e-2 | -1.146e-2 | 0.58 |

- Both codes find the same two modes, and (12, -8) needs the harmonics of the higher multiples. Neither
  norm gives the ratio of CAS3D, so [43] does not test the eigenvalues of MILCA.

## W7-X from low iota to the standard high-mirror variant

**Case.** Nührenberg [43], Sec. III C: boundaries (1 - T) Table II + T Table IV, <beta> = 5 %, mass profile C of Table V, zero net current.
From T = 0 to 1 the magnetic well of the vacuum field deepens from 0.03 % to 1.1 % ([43]: 0 to 1.1 %). In [43] the configuration is stable
from a well of about 0.4 % on. VMEC++ with 99 surfaces (`w7x_vmecpp.py`), gamma = 0, 32 to 48 cells, no harmonic
beyond those listed. The eigenvalues of [43] are read from its Fig. 8 and have their own unit, 1e-4 of a non-physical kinetic energy:

| T | well (%) | mode | CAS3D [43], 60 harmonics | MILCA, Lambda (1e-4) | harmonics |
|---|---|---|---|---|---|
| 0 | 0.03 | (6, -4) | -28 | -14.5 | 41 |
| 0 | 0.03 | (3, -2) | -16 | -8.3 | 38 |
| 0.12 | 0.15 | (19, -13) | -16 | none, none, -22.3, -28.9 | 45, 89, 128, 224 |
| 0.12 | 0.15 | (16, -11) | -13 | none, none | 85, 119 |
| 0.235 | 0.28 | (10, -7) | -10 | -7.4, -8.1, -15.2, -17.3 | 56, 78, 133, 226 |
| 0.235 | 0.28 | (13, -9) | -1 | (20, -14) instead, -4.7 | 75 |
| 0.35 | 0.40 | (18, -13) | -3 | none, none, (25, -18) near the axis instead, -3.1 | 89, 127, 223 |
| 0.35 | 0.40 | (22, -16) | -2 | not searched | |
| 1 | 1.1 | | none | none, none | 101, 107 |

- **Agreement in trend.** Both codes find the same modes at T = 0 with the same ratio of the two eigenvalues (1.75 and 1.76), modes of
  higher order at larger T, and only weak modes from a well of 0.4 % on. MILCA's Mercier criterion at s = 0.3 changes sign at 0.34 %.
- **Not a test of eigenvalues.** For T > 0 the values of MILCA change by a factor of 2 between 60 and 200 harmonics, and the set of 60 harmonics
  of [43] is printed for another equilibrium only. [43] also flattens the pressure at iota = 5/7, which these equilibria do not.
- "None" counts to -1e-7 for the largest number of harmonics. The force balance at T = 1 is not converged (error 8 % of the pressure gradient,
  1 to 3 % for T <= 0.35).

## Precise quasi-axisymmetry

**Case.** Boundary of Landreman and Paul [55] with two field periods, zero net
current, p = p_0 (1 - s), fixed boundary, VMEC++ with 301 surfaces
(`qa_vmecpp.py`). R_0 = 1 m, the factor of (S3.25) is 0.865 at <beta> = 1 %. The
profile has no magnetic well at finite beta and D_Merc < 0 on every surface. Two
families: n odd and n even, m <= 14, |n| <= 5, gamma = 0.

| <beta> (%) | family | MILCA | TERPSICHORE | mode |
|---|---|---|---|---|
| 0 | odd, even | no eigenvalue below -1e-6 | none | |
| 1 | odd, first parity | -7.101e-3 | -7.096e-3 (PARFAC = 0) | (12, -5) |
| 1 | odd, second parity | -7.099e-3 | -7.095e-3 (PARFAC = 0.5) | (12, -5) |
| 1 | even, first parity | -2.862e-3 | -2.847e-3 (PARFAC = 0) | (5, -2) |
| 1 | even, second parity | -3.007e-3 | -2.986e-3 (PARFAC = 0.5) | (5, -2) |

The families n_0 = 0 and nfp/2 are their own complex conjugates, so the displacement splits
into two parities. MILCA computes both in one run when the table holds (m, n) and (-m, -n),
TERPSICHORE the one of PARFAC. The modes with n even reach the axis. The rigid core at
s_c = 0.001 changes their eigenvalue by 0.2 % against s_c = 1e-5, the one at 0.01 by 2.7 %.

With gamma = 5/3, n even and s_c = 0.01 the lowest eigenvalue is -8.064e-4 for
|n| <= 4 with m <= 14, 20 and 26, mode (5, -2), and -7.452e-3 for |n| <= 8 with
m <= 24, mode (19, -8), 23 eigenvalues below -1e-6. It is converged in m and not
in n.

From <beta> = 2 % the spectrum has no converged lowest eigenvalue. TERPSICHORE's
value diverges as DELTAJP goes to zero (3 %, n odd, eigenvalue in 1/m^2:
-2.0e-3, -1.6e-2 and -9.7e-2 with DELTAJP = 4e-2, 1e-3 and 1e-5 on 99
surfaces), because the unsmoothed resonant parallel current is singular at the
rational surfaces inside the plasma. MILCA counts more than 1000 eigenvalues
below -1e-6.

On 99 surfaces the vacuum field with (m, -3), m = 4 to 11, (m, -5), m = 8 to 14,
s_c = 0.01 and 16 cells has no eigenvalue below -1e-6.

**Variant with a magnetic well.** Landreman and Paul also publish a boundary optimized for a well in the vacuum field, `new_QA_well` in their
[data](https://doi.org/10.5281/zenodo.5645413). Same profile and current, 199 surfaces, harmonics as above, gamma = 0:

| <beta> (%) | magnetic well (%) | n odd | n even |
|---|---|---|---|
| 0 | 0.5 | none below -1e-6 | -1.8e-5 |
| 1 | 3.2 | none | -1.7e-5 |
| 2 | 5.9 | none | -2.0e-5 |
| 3 | 8.4 | none | -9.0e-4, (5, -2) |

- Up to 2 % the well removes the unstable modes with low mode numbers of the precise boundary (-7.1e-3 and -3.0e-3 at 1 %). The value of -2e-5 for even n is there without
  pressure too, where every mode is stable, and is the same with 24 and 48 cells. It is the error of the equilibrium, not an instability.
- At 3 % the transform on the axis has fallen to 0.395. The surface iota = 0.4 lies in the plasma and its (5, -2) mode is unstable.
- Odd n at 1 % stays stable with |n| <= 11 and m <= 32.
- The Mercier criterion is violated on every surface from 2 % on, because the resonant parallel current outweighs the well.
  Localized modes of higher order are therefore still unstable. With |n| <= 11 and m <= 32, 26 of them appear for odd n at 2 %, the lowest a
  (12, -5) mode with -7.9e-4.

**Three equilibrium codes.** <beta> = 1 %, gamma = 5/3, growth rate in 1/s for 1e20 deuterons per m^3,
inputs in `examples/stability`. The error is the largest surface mean of |(J x B - grad p)_rho|/|p'|
on s = 0.1 to 0.9.

| | VMEC++, 199 surfaces | MILCA, m <= 10, n <= 8 | GVEC, m <= 10, n <= 8 |
|---|---|---|---|
| error | 0.024 | 0.001 | 0.004 |
| fixed edge, (12, -5) | 1.2454e5 | 1.2456e5 | 1.2461e5 |
| free edge, (7, -3) | 1.7883e5 | 1.7888e5 | 1.7905e5 |
| ballooning, s = 0.1 | 8.079e4 | 8.080e4 | 8.095e4 |
| ballooning, s = 0.5 | 1.842e5 | 1.843e5 | 1.838e5 |
| ballooning, s = 0.9 | 2.354e5 | 2.358e5 | 2.353e5 |

MILCA solves for the [smooth state](spline-fourier-map.md#smooth-state). GVEC leaves this equilibrium with more iterations
([rippled minimum](spline-fourier-map.md#unstable-decks)).

## Free edge of the precise quasi-axisymmetric stellarator

**Case.** The equilibrium above at <beta> = 1 %, 301 surfaces, n odd, gamma = 0. The
plasma edge moves ([free plasma edge](stability-flux-coordinates.md#free-plasma-edge)).

**Distant wall.** Ideal wall in both codes, the edge with its harmonics m > 0 multiplied by 2. Lambda with
R_0 = 1 m and B_0 = 1.075 T.

| edge | n, m | MILCA | TERPSICHORE | difference |
|---|---|---|---|---|
| fixed | \|n\| <= 5, m <= 14 | -7.095e-3 | -7.096e-3 | 0.01 % |
| free | \|n\| <= 5, m <= 20 | -1.6299e-2 | -1.5245e-2 | 6.9 % |
| free | \|n\| <= 9, m <= 20 | -1.6963e-2 | -1.6644e-2 | 1.9 % |
| free | \|n\| <= 13, m <= 24 | -1.6969e-2 | -1.6933e-2 | 0.2 % |

- The free edge more than doubles the lowest eigenvalue. With |n| <= 5 the mode is
  (7, -3) and with |n| <= 9 it is (12, -5).
- The difference comes from the vacuum. TERPSICHORE expands the vacuum potential in
  the harmonics of the mode table, which overestimates the stabilizing vacuum energy.
  MILCA's boundary integral has no such truncation. The gap closes as the table
  grows and has one sign, as that cause requires.
- TERPSICHORE changes by less than 0.1 % between the walls at 2 and 3 and between 16
  and 32 radial vacuum cells. MILCA changes by 3e-4 between 48 x 24, 72 x 36 and 96 x 48
  points on the edge per field period and by less than 1e-4 between 10, 16 and 24 radial cells.
- MILCA is converged in the table: |n| <= 9 instead of 5 adds 4 %, |n| <= 13 and m <= 24 add 0.04 %.

**Ideal wall.** Edge harmonics m > 0 multiplied by b in both codes, |n| <= 5,
m <= 14, mode (7, -3):

| b | MILCA | TERPSICHORE | difference |
|---|---|---|---|
| no wall, 2 | -1.630e-2 | -1.521e-2 | 7.1 % |
| 1.6 | -1.596e-2 | -1.514e-2 | 5.4 % |
| 1.4 | -1.550e-2 | -1.487e-2 | 4.3 % |
| 1.3 | -1.496e-2 | -1.448e-2 | 3.3 % |
| 1.2 | -1.390e-2 | -1.362e-2 | 2.1 % |
| 1.1 | -1.149e-2 | -1.145e-2 | 0.4 % |
| fixed edge | -7.095e-3 | -7.096e-3 | 0.01 % |

- No wall stabilizes the mode. At b = 1.2 the growth rate falls by 8 % and at 1.1
  by 16 %, still 27 % above the fixed edge.
- The codes approach each other with a nearer wall. The rest at a distant wall is the short table |n| <= 5, as above.
- MILCA changes by less than 1e-4 between 48 x 32 and 72 x 48 points per period at
  b = 1.6 and between 64 x 48 and 64 x 64 at b = 1.3. TERPSICHORE changes by up
  to 0.2 % with the spacing of its vacuum surfaces.

**Resistive plasma.** Same equilibrium, edge free, n = -3 and -5, gamma = 0, no viscosity. The rate gamma R_0/v_A of the
(12, -5) mode approaches the ideal one linearly in eta: 0.1177 at 1e-6 and 0.1089 at 1e-7 against 0.1078.
A wall at b = 4 changes neither the ideal nor the resistive rate in six digits.

## W7-A tearing and ballooning modes

**Case.** Patil et al. [56], Sec. IV A and IV B: boundary, toroidal flux and
current profile of the VMEC input in the JOREK documentation, VMEC++ with 199
surfaces (`w7a_vmecpp.py`). R_0 = 1.99 m, B_0 = 2.372 T, protons at
2e20 m^-3, so v_A/R_0 = 1.8386e6 s^-1. iota = 1/2 lies at s = 0.588. Adiabatic index
5/3, uniform resistivity, fixed ideal wall. CASTOR3D solves the same full-MHD
eigenvalue problem, JOREK a reduced model. The published rates are read from the
figures of [56], with an uncertainty of about 0.5 %.

**Tearing mode (2, -1),** p = p_a (1 - 0.99 s), growth rates in s^-1:

| p_a (Pa) | eta (Ohm m) | MILCA | CASTOR3D | JOREK [56] | JOREK, own run |
|---|---|---|---|---|---|
| 1 | 1.938e-7 | 3.70e3 | 3.71e3 | 3.3e3 | 2.8e3 |
| 1 | 1.938e-6 | 1.076e4 | 1.075e4 | 1.05e4 | 1.053e4 |
| 1 | 1.938e-5 | 1.617e4 | 1.625e4 | | 1.624e4 |
| 10 | 1.938e-6 | 1.047e4 | 1.047e4 | 1.025e4 | |
| 100 | 1.938e-6 | 8.20e3 | 8.22e3 | 7.42e3 | |

The own JOREK runs use model 183 of [R9] and the VMEC++ equilibrium. Twice the
toroidal planes give the same rate at 1.938e-6, half the time step changes it by
0.4 % at 1.938e-5. The inputs written by `milca_jorek from-milca` give 1.054e4 at
1.938e-6. The run at 1.938e-7 lies 16 % below the published value, not
explained.

MILCA has 63 harmonics (n = -1, -6, 4, -11, 9), 64 cells packed around iota = 1/2
and a rigid core at s_c = 0.003. 32 cells, s_c = 0.001 and 139 harmonics change
the rates by less than 0.5 % at eta >= 1.938e-6. At 1.938e-7 they change by up
to 1.2 % with 63 harmonics. The 139 harmonics on 32 cells give 3.59e3 there and
are not resolved radially.

At 100 Pa compression lowers the rate: with adiabatic index 0 it is 1.06e4.

With the uniform kinematic viscosity nu at p_a = 1 Pa and 1.938e-6 Ohm m, growth rates in s^-1:

| nu (m^2/s) | MILCA | JOREK, own run | difference |
|---|---|---|---|
| 0 | 1.074e4 | 1.053e4 | 1.9 % |
| 0.1 | 7.670e3 | 7.680e3 | 0.1 % |
| 0.3 | 5.757e3 | | |
| 1 | 3.612e3 | 3.627e3 | 0.4 % |
| 3 | 1.891e3 | | |

The viscosity of JOREK's model 183 is nu divided by the squared field, matched on the magnetic axis
(`milca_jorek from-milca`). Its magnetic and kinetic energies grow at the same rate at the end of the runs.

**M3D-C1, open.** The three-dimensional version at nu = 0.1 m^2/s with the toroidal field free at the wall gave 5.66e3, 6.36e3 and 6.83e3 1/s
with time steps of 0.65, 0.32 and 0.16 us (`isplitstep = 1`, `imp_mod = 0`, `thimp = 1`). The cause of the dependence on the time step is this
time advance. It adds thimp dt L v to the force, with the operator L of ideal MHD and the velocity v. In the resistive layer, where the
force of ideal MHD and the resistive diffusion almost cancel, this is not small although gamma dt is 2.5e-3. With `imp_mod = 1`, the default of
M3D-C1, the term is dt L (v_new - v_old) and smaller by the factor gamma dt.

The (2, -1) mode of a cylinder with R_0/a, eta, nu and time steps of W7-A shows this in the two-dimensional version. Exact are Chebyshev points in r,
with the time advance of M3D-C1 or without an error in time
([script](../benchmarks/stellarator-stability/README.md)). Rates in units of 1e-4 v_A/a, 2.780 for small time steps. A time step of 20 a/v_A is
0.57 us in W7-A:

| time advance | dt (a/v_A) | exact in r | 858 triangles | 3432 | 13728 |
|---|---|---|---|---|---|
| `imp_mod = 0` | 20 | 2.532 | 1.331 | 2.180 | 2.499 |
| `imp_mod = 0` | 10 | 2.651 | 1.532 | 2.390 | |
| `imp_mod = 1` | 20 | 2.781 | 2.279 | 2.761 | |
| `imp_mod = 1` | 40 | 2.780 | | 2.736 | 2.776 |
| `imp_mod = 1` | 80 | 2.768 | | 2.671 | |
| `imp_mod = 1` | 160 | 2.711 | | 2.512 | |

- With `imp_mod = 1` M3D-C1 agrees within 0.15 % on the finest mesh and within 0.7 % on 3432 triangles with the step of 20.
- With `imp_mod = 0` the errors of step and mesh add up to half of the rate. They fall more slowly than in proportion to the step on the coarse mesh,
  as in W7-A. Extrapolations from such runs are not reliable.
- The error for `imp_mod = 0` follows thimp dt, as the added force does. On 3432 triangles thimp = 0.6 with a step of 20 gives 2.340, between 2.390 and 2.180 of
  thimp = 1 with 10 and 20. A step of 40 with thimp = 1 gives 1.885.
- W7-A on 858 triangles and 40 planes with a step of 1.3 us gives 5.6e3 1/s with `imp_mod = 1`, from the magnetic energy, and from the kinetic energy the same within 1.2 % at
  the end. The run with `imp_mod = 0` before it covers 0.16 ms, in which the kinetic energy still falls, so it gives no growth rate.
- MILCA has 7.67e3 1/s. In the cylinder this mesh lowers the rate by 18 %. Corrected for that, M3D-C1 would have 6.8e3 1/s. The remaining 11 % have no shown cause yet.
- Open is W7-A with `imp_mod = 1` on 3432 triangles, which the cylinder needs for 1 %. A step of 1.3 us takes 20 s on 80 cores and the run about
  270 steps, 120 of them with `imp_mod = 0`, which damps the Alfven waves of the initial state.
- On 40 cores M3D-C1 had not made a time step after 6 minutes, because `zernike_polynomial` calls itself twice per order, `vmec_interpl` scales all flux surfaces for
  every point, and the initial noise has 40000 waves. With a loop that gives the same polynomials, only the four surfaces that enter, and one wave as
  the initial state (`icsym = 3`), the time steps begin after about 4 minutes. Patch, inputs and histories are in the
  [benchmark data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/stellarator-stability/growth/m3dc1-time-advance).

**Ballooning mode, n = 10,** (p_a, p_b) = (5 kPa, 1 Pa) and (10 kPa, 100 Pa),
p = p_a - (p_a - p_b) s, growth rates in 1e5 s^-1:

| p_a (kPa) | <beta> (%) | eta (Ohm m) | MILCA | NIMSTELL | CASTOR3D | JOREK [56] |
|---|---|---|---|---|---|---|
| 5 | 0.112 | 1.938e-7 | 1.033 | 1.041 | 0.982 | 0.923 |
| 5 | 0.112 | 5.814e-7 | 1.640 | 1.643 | 1.584 | 1.572 |
| 10 | 0.227 | 1.938e-7 | 2.055 | 2.072 | 1.973 | 2.007 |
| 10 | 0.227 | 5.814e-7 | 2.778 | 2.79 | 2.677 | 2.72 |

- MILCA has 97 harmonics up to |n| = 15. The set up to |n| = 20 gives the same
  four digits, more radial cells change the rates by at most 0.3 %.
- Modes with n = 15 grow at nearly the same rate, some faster. Patil et al. find
  the same and follow n = 10.
- [56] states <beta> = 0.11 % and 0.21 %. The 10 kPa state has 0.227 % here, not
  explained.

## Axisymmetric torus in the stellarator solver

**Case.** Solov'ev torus of Fu et al. [7] and Kerner et al. [32] with R_0/a = 3, elongation 2 and q_0 = 0.3, fixed
edge, n = 2, adiabatic index 5/3 (`solovev_vmecpp.py`). VMEC++ with 301 surfaces reproduces R B_phi = 1 and
q = 0.523 at the edge from the boundary, the pressure and iota. `mhd_stability` uses m = -12 to 40 and 48 cells.

| Solver | field periods | gamma R_0/v_A | eigenvalues below -1e-4 |
|---|---|---|---|
| MILCA, VMEC++ equilibrium | 1 | 1.2544 | 12, both signs of n |
| MILCA, VMEC++ equilibrium | 2 | 1.2544 | 12, both signs of n |
| MILCA, VMEC++ equilibrium | 5 | 1.2544 | 6 |
| MILCA, tokamak chart | none | 1.2558 | |
| Kerner et al. | none | 1.255 | |
| ERATO, MARS, TERPSICHORE | none | 1.26, 1.26, 1.25 | |

The 0.1 % between the first rows and the tokamak chart comes from the VMEC++ equilibrium. On the
state of the [map solver](#hessian-of-the-map-energy) the stellarator solver gives 1.2556.

## Hessian of the map energy

**Case.** The spline-Fourier map minimises W = int (B^2/2 mu0 - p) dV at frozen fluxes, so its Hessian K is
the second variation at adiabatic index 0. The displacement across B of the field-line label theta + lambda,

    xi = dx - x_theta dlambda/(1 + lambda_theta),   x^T M x = int |xi - b (b . xi)|^2 dV,

gives K x = omega^2 mu0 rho M x (`milca_map_spectrum`). It shares no energy expression with the
flux-coordinate solver. The modes have the field periods and the stellarator symmetry of the map.

**Solov'ev torus,** n = 2, 12 cubic elements, m <= 12 (`map_spectrum_torus`):

| Solver | omega^2 R_0^2/v_A^2 |
|---|---|
| map Hessian | -2.883989 |
| tokamak chart, analytic equilibrium | -2.883985 |
| mode of the map in the flux-coordinate energy | -2.883989 |

**Precise QA,** 1 % beta. The lowest eigenvalue decreases with the range of n (-2.9e-3, -5.0e-3 and
-8.2e-3 for |n| <= 4, 6 and 8 in Boozer angles, m <= 17), and the angle of the map needs more harmonics
than these. The lowest eigenvalues of the two solvers therefore have no common limit. Instead the
lowest mode of the map enters the flux-coordinate energy on the same state, 8 elements:

| Harmonics of the map | map Hessian | flux-coordinate energy | difference |
|---|---|---|---|
| m <= 8, \|n\| <= 6 | 1.2986e-2 | 1.4497e-2 | 1.5e-3 |
| m <= 10, \|n\| <= 8 | 3.8361e-3 | 3.8854e-3 | 4.9e-5 |
| m <= 12, \|n\| <= 10 | 3.1347e-3 | 3.1300e-3 | 4.7e-6 |

- `map_spectrum_qa` repeats the first two rows with the boundary rounded to 1e-3 m.
- With 16 elements and more the smooth state has one unstable direction, the mode (5, -2). The minimiser then
  leaves it for a displaced state of lower energy without unstable directions. A stability analysis
  needs the smooth stationary state, which is continued from 8 elements.

**Anisotropic pressure.** Torus of radius 1 and minor radius e with T_perp = t T_par,
p_par(s) = 0.1 (1 - s) at B = 0.8, iota e = 0.6 - 0.3 s, mode m = 1, n = 0.45/e. As e -> 0 it is a straight pinch
with B(0) = 1, whose radial eigenproblem is solved separately from the second variation of int (B^2/2 - h(s, B)) dV
(`map_spectrum_pinch`). omega^2 mu0 rho e^2, 24 cubic elements:

| t | pinch | torus - pinch, e = 0.075 | 0.0375 | 0.01875 | extrapolated in e^2 |
|---|---|---|---|---|---|
| 1 | -4.2427e-3 | 1.76e-4 | 4.34e-5 | 1.13e-5 | 6e-7 |
| 3 | -5.7853e-3 | -6.21e-4 | -1.43e-4 | -3.49e-5 | 1.2e-6 |

The flux-coordinate solver has the same energy in its [own form](stability-flux-coordinates.md#anisotropic-pressure). For the mode of the map at e = 0.075 it
gives -6.406543e-3 against -6.406542e-3. Its growth rates, extrapolated from e = 0.0375 and 0.01875, against the straight pinch solved from the
linearised force (`anisotropic_pinch.py`), in v_A/a with v_A of the field on the axis:

| t | case | iota e | pinch | relative difference |
|---|---|---|---|---|
| 1 | ideal | 0.6 - 0.3 s | 6.51360e-2 | -2.1e-5 |
| 3 | ideal | 0.6 - 0.3 s | 7.60607e-2 | -7.8e-5 |
| 1 | eta = 1e-3 mu0 a v_A | 0.6 - 0.3 s | 7.71912e-2 | -1.2e-5 |
| 3 | eta = 1e-3 mu0 a v_A | 0.6 - 0.3 s | 8.79016e-2 | -5.5e-5 |
| 1 | free edge | 0.3 + 0.3 s | 3.64767e-1 | -5.0e-6 |
| 3 | free edge | 0.3 + 0.3 s | 3.84487e-1 | -9.5e-6 |

The solver needs a rigid core of s <= 1e-5 for these modes, which shift the axis. A core of s = 1e-3 lowers the ideal rate by 1 %.

**Firehose and mirror limits.** A uniform field B = 1 in a cylinder of radius 1 with a uniform species p_par(B), T_perp = t T_par at 0.8 B, has with

    tau = 1 - (p_par - p_perp)/B^2,   sigma = 1 + (dp_perp/dB)/B

shear modes at omega^2 = tau k^2 and compressional modes at tau k^2 + sigma j^2, j a zero of J_m'. The first grow for tau < 0, the second for
sigma < 0. `map_spectrum_limits` has k = 0.45, tori with e = 0.0094, 0.0047 and 0.0023 and orders e and e^2 extrapolated, since tau and sigma vary by
e over the section:

| t | tau | sigma | mode | straight, omega^2 | torus | growth |
|---|---|---|---|---|---|---|
| 0.5 | 0.05 | 2.06 | compressional, m = 1 | 6.97837 | 6.97851 | none |
| 0.5 | -0.05 | 2.17 | shear | -0.010125 | -0.010119 | firehose |
| 0.5 | -0.1 | 2.22 | shear | -0.020250 | -0.020237 | firehose |
| 3 | 1.12 | 0.5 | compressional, m = 1 | 1.92110 | 1.92112 | none |
| 3 | 1.21 | 0.1 | compressional, m = 1 | 0.58402 | 0.58341 | none |
| 3 | 1.26 | -0.1 | compressional | unbounded in j | -3.7e4, the highest j of the mesh | mirror |

The mirror mode of this model has no fastest wavelength. Its growth rate is that of the mesh and only its limit has a meaning, `mirror_margin` of the
[steady plasma](steady-plasma.md#fast-ions). In a plasma the gyroradius limits j.

## External kink with a resistive wall

**Case.** Cylinder of [63] with uniform current, no pressure and uniform density: length 2 pi R_0 with
R_0 = 10 m, plasma radius r_0 = 0.8825 m, safety factor q_0 = 1.1, thin wall at r_w = 1.2 m,
(m, n) = (2, 1). An ideal wall there stabilizes the mode. tau_A = sqrt(mu_0 rho) R_0/B_0,
tau_w = mu_0 sigma d r_w/2 with the conductivity sigma and thickness d of the wall. The reference is the
[relation (L)](stability.md#reference-cases), which holds for large R_0. The MILCA values are for R_0 and
2 R_0, extrapolated in 1/R_0^2 (`resistive_wall_kink`). The vacuum is that of a torus of radius R_0.

| tau_w/tau_A | gamma tau_A, R_0 | 2 R_0 | extrapolated | (L) | difference |
|---|---|---|---|---|---|
| 1 | 2.686e-1 | 2.982e-1 | 3.080e-1 | 3.074e-1 | 0.2 % |
| 10 | 7.219e-2 | 8.940e-2 | 9.513e-2 | 9.539e-2 | -0.3 % |
| 1e2 | 7.623e-3 | 9.645e-3 | 1.0319e-2 | 1.0379e-2 | -0.6 % |
| 1e3 | 7.628e-4 | 9.654e-4 | 1.0329e-3 | 1.0389e-3 | -0.6 % |
| 1e4 | 7.628e-5 | 9.654e-5 | 1.0329e-4 | 1.0389e-4 | -0.6 % |

Without inertia (L) gives gamma tau_w = 1.04, reached from tau_w/tau_A = 1e2.

**M3D-C1.** The same cylinder without curvature, complex 2D version, n = 1, wall from 1.18 to 1.22 m, ideal outer
boundary at 5 m, B_z uniform, pressure balancing the pinch, plasma resistivity 1e-7 mu_0 a_0 v_A with a_0 = 1 m.
The toroidal field is free at the outer boundary (`iconst_bz = 0`), the pressure outside the plasma is p_o in
B^2/mu_0 at 1 T. At R_0 = 10 m the length of the cylinder matters. `cylinder_wall_kink.py` has the exact incompressible solution
for it, which gives (L) to 1e-4 at 1000 m:

| tau_w/tau_A | (L) | exact, 10 m, thin wall | exact, wall and boundary of M3D-C1 |
|---|---|---|---|
| 10 | 9.539e-2 | 9.727e-2 | 9.575e-2 |
| 1e2 | 1.0379e-2 | 1.0614e-2 | 1.0415e-2 |

r_c is the radius where the resistivity rises from that of the plasma to that of the vacuum (0.975 m unless given), nu the
viscosity (1e-5 at 1e2, 1e-6 at 10) and p_o the pressure outside the plasma (1e-4). `cylinder_wall_kink_elements.py` solves the
radial problem in the variables, weak form, elements and radii of the mesh of M3D-C1, and independently with a vector potential.
gamma tau_A of M3D-C1 with the error of its time step removed (see below):

| tau_w/tau_A | cells at the wall | points around it | M3D-C1 | its elements in r | vector potential |
|---|---|---|---|---|---|
| 1e2 | 2.5 mm | 96 | 1.0553e-2 | 1.0541e-2 | 1.0431e-2 |
| 1e2 | 2.5 mm | 384 | 1.0526e-2 | 1.0541e-2 | 1.0431e-2 |
| 1e2 | 1.25 mm | 96 | 1.0543e-2 | 1.0498e-2 | 1.0431e-2 |
| 1e2 | 1.25 mm | 192 | 1.0471e-2 | 1.0498e-2 | 1.0431e-2 |
| 1e2 | 1.25 mm | 384 | 1.0474e-2 | 1.0498e-2 | 1.0431e-2 |
| 1e2 | 0.625 mm | 384 | 1.0431e-2 | 1.0476e-2 | 1.0431e-2 |
| 10 | 2.5 mm | 96 | 9.551e-2 | 9.531e-2 | 9.428e-2 |
| 10 | 2.5 mm | 384 | 9.526e-2 | 9.531e-2 | 9.428e-2 |
| 10 | 1.25 mm | 96 | 9.546e-2 | 9.498e-2 | 9.428e-2 |
| 10 | 1.25 mm | 384 | 9.491e-2 | 9.498e-2 | 9.428e-2 |

- The elements of M3D-C1 have continuous second derivatives at the vertices, so the current density cannot jump at the faces of
  the wall, and the rate is too high in proportion to the cells there. With the current free to jump the radial solution is
  1.0455e-2 and 9.465e-2 on every mesh.
- With 96 points around the wall the cells are 78 mm long and 1.25 mm thin, and the rate does not follow the radial elements below
  2.5 mm. With 192 or 384 points it does within 0.3 %. Cells of half the size in the plasma change nothing.
- At 0.625 mm the table shows 0.4 % less than the radial elements, and its agreement with the vector potential is a coincidence of
  two errors. More than half of it is the error of the next item: with `eta_vac` = 0.1 the run gives 1.0456e-2, 0.2 % below the elements. They tend to
  1.0455e-2, not to 1.0431e-2, because of the missing induction outside the wall (below).
- M3D-C1 leaves out the time derivative of the field outside the wall, and with it a surface term of the toroidal flux
  at the outer face. This raises the rate by 0.2 % at 1e2 and 0.4 % at 10, and by less than 0.05 % at 100 m.
- Viscosity, outer pressure, resistivity and density of M3D-C1 change the exact rate by 0.2 % at 1e2 and lower it by 1.5 % at 10.
- With 96 points the rate also moved by up to 1.6 % with the outer pressure, r_c and the resistivity. With 384 points and 2.5 mm it
  follows the radial elements (1e2, without Ohmic heating except in the first row):

| r_c | nu | p_o | plasma resistivity | M3D-C1 | its elements in r |
|---|---|---|---|---|---|
| 0.975 m | 1e-5 | 1e-5 | 1e-7 | 1.0555e-2 | 1.0542e-2 |
| 1.025 m | 1e-6 | 1e-5 | 1e-7 | 1.0482e-2 | 1.0508e-2 |
| 1.025 m | 1e-6 | 1e-5 | 1e-6 | 1.0506e-2 | 1.0511e-2 |

- **Time step.** The weight of the new time level is 0.6 (`thimp`). Its first-order error raises the rate by 0.1 gamma dt. The rate
  gamma follows from the one of the run, g, by exp(g dt) = (1 + 0.4 gamma dt)/(1 - 0.6 gamma dt). In the tokamak this maps 4.118 at
  dt = 5 and 4.038 at dt = 1 both to 4.021 in 1e4 1/s.
- **Resistivity outside the wall.** There M3D-C1 has no induction, so its resistivity `eta_vac` cannot change the rate of the modelled mode.
  The rate of the code falls with it nevertheless, by about 2e-6 in units of v_A per m at `eta_vac` = 1, the default. That is 1.9 % at 100 m, 0.2 %
  at 1e2 and 10 m, and would be 0.02 % at 10. Use `eta_vac` = 0.1. gamma tau_A at 1e2 and 100 m, nu = 1e-7, p_o = 1e-7, plasma resistivity
  1e-8, diffusion of density and heat 1e-10, 384 points. `eta_max`, by default `eta_vac`, is the resistivity between r_c and the wall:

| r_c | cells at the wall | `eta_vac` | `eta_max` | M3D-C1 | its elements in r | difference |
|---|---|---|---|---|---|---|
| 0.975 m | 2.5 mm | 1 | 1 | 1.0088e-2 | 1.0288e-2 | -1.9 % |
| 0.975 m | 2.5 mm, 768 points | 1 | 1 | 1.0078e-2 | 1.0288e-2 | -2.0 % |
| 0.975 m | 2.5 mm | 0.1 | 1 | 1.0289e-2 | 1.0288e-2 | 0.0 % |
| 0.975 m | 2.5 mm | 0.1 | 0.1 | 1.0269e-2 | 1.0273e-2 | 0.0 % |
| 0.975 m | 2.5 mm | 0.01 | 0.01 | 1.0265e-2 | 1.0253e-2 | 0.1 % |
| 0.975 m | 1.25 mm | 0.1 | 0.1 | 1.0230e-2 | 1.0231e-2 | 0.0 % |
| 1.025 m | 2.5 mm | 1 | 1 | 1.0033e-2 | 1.0262e-2 | -2.2 % |
| 1.025 m | 2.5 mm | 0.1 | 0.1 | 1.0234e-2 | 1.0257e-2 | -0.2 % |

  Rounding or the tolerance of the linear solve would act like this, which of them does is not known. Density diffusion and heat conduction of
  1e-8 instead of 1e-10 lower the rate at 100 m by 1.1 %. Half the time step and the regularisation at the axis do not change it. The kinetic energy
  needs 12 growth times to follow the mode, the magnetic energy 7.
- Changes of the rate at 1e2 and 10 m with 96 points: -0.1 % without Ohmic heating, less than 0.05 % for adiabatic index 1
  instead of 5/3, 0.4 % for 10.
- The plasma stays a good conductor up to r_c and carries no current beyond r_0. With r_c = r_0 the projection of the step on
  the mesh leaves a resistivity of up to 1e-3 inside the plasma. For r_c between them its tail makes the rate depend on
  the resistivity.
- The density falls to 0.01 beyond r_0. With uniform density the fluid between plasma and wall lowers the rate.
- The velocity and the field are advanced together (`isplitstep = 0`). The split advance lowers the rate at 1
  by 10 % at 0.25 tau_A and by 40 % at 2 tau_A on a 15 mm mesh.

**Circular tokamak.** R_0 = 5 m, a = 1 m, F = 5 T m, q = 1.15 on the axis, wall at 1.3 a, no rotation
(`tokamak_vmecpp.py`). tau_A = R_0/v_A = 5e-6 s. Both codes read the same equilibrium. MILCA uses an ideal plasma in
vacuum and a thin wall, M3D-C1 a wall of 1 cm, resistivity 1e-7, viscosity 1e-6, `iconst_bz = 0` and a plasma of density
0.01 and pressure p_o outside the edge. Growth rates of the (2, -1) kink in 1e4 1/s:

| tau_w/tau_A | MILCA | M3D-C1, finest run | extrapolated | difference |
|---|---|---|---|---|
| no wall | 7.318 | 7.140 | 7.25 | -1.0 % |
| 1 | 6.654 | 6.499 | 6.63 | -0.3 % |
| 10 | 4.114 | 4.007 | 4.11 | -0.1 % |
| 1e2 | 0.944 | 0.944 | 0.942 to 0.953 | -0.3 to 0.9 % |

The rates of M3D-C1 are without the error of the time step. Each row of the next table changes one setting, the last column
is the sum of the linear extrapolations to vacuum, no viscosity, a thin wall and an infinitely fine mesh:

| tau_w/tau_A | cells at the wall 2.5, 1.25, 0.625 mm | outside density 0.01, 0.02 | p_o = 1e-4, 2e-4, 4e-4 | viscosity 1e-6, 1e-7 | added in total |
|---|---|---|---|---|---|
| no wall | | 7.125, 7.034 | 7.125, 7.098 | | 0.11 |
| 1 | 6.517, 6.504, 6.499 | 6.504, 6.428 | 6.504, 6.475 | 6.504, 6.532 | 0.13 |
| 10 | 4.06, 4.021, 4.007 | 4.021, 3.989 | 4.021 at 2e-4, 3.970 at 4e-4 | | 0.10 |

- The plasma outside the edge lowers the rate most. At 1 a lower density of 0.005 is unstable numerically and p_o = 5e-5 gives
  6.519. At 10 p_o = 1e-4 lets a second, faster mode into the kinetic energy.
- Ten times less resistivity changes the rate at 1 by less than 0.01 %.
- At 10 a wall of 2 cm lowers the rate by 0.028, so a thin one adds as much. At 1 this is not known.
- 1e2, dependence on mesh and p_o:

| mesh (mm) | p_o = 5e-4 | 2e-4 | 1e-4 | 5e-5 | 2e-5 | 2e-5, viscosity 1e-7 |
|---|---|---|---|---|---|---|
| 7.5 | 0.911 | 0.941 | 0.951 | 0.965 | 0.970 | |
| 5 | | | 0.940 | | 0.953 | 0.956 |
| 3.75 | | | 0.933 | | 0.946 | 0.949 |

- Extrapolation at 1e2: the last column gives 0.928 or 0.940 on an infinitely fine mesh, for an error of first or second
  order, without the error of the time step 0.5 % less. A thin wall adds 0.010, an outer boundary at infinity instead of 4 a 0.004, both from
  the thin-wall relation, no outside pressure 0.003. An outside density of 0.03 changes the rate by 0.1 %.
- The mode at 1e2 is close to marginal. 1 % in the rate without a wall changes it by 5 %.
- With the toroidal field held at the outer boundary (`iconst_bz = 1`), which is no property of a wall, M3D-C1 gives 0.86 at
  1e2.
- MILCA reads the circle of the wall from a file, because a wall scaled from the edge is not the circle of M3D-C1 and gives 0.3 % more at 10.
  Its rates are the same to 4 digits with 32 and 48 radial cells. At 1e3 it gives 0.101.

**Stellarators.** Wall at b times the edge, growth rates between the limits without a wall and with an ideal
wall. Precise QA at <beta> = 1 % and 1.056 T on the axis, 64 x 32 points on the edge, ideal plasma of density 1e-7 kg/m^3, adiabatic index 0,
harmonics n = -5, m = 6 to 16 and n = -3, m = 2 to 12, b = 1.1. Rotating ellipse without pressure,
resistivity 1e-5 Ohm m, tearing mode (2, -1) of `examples/stability/tearing_resistive_wall.nml`, b = 1.3.

| Conductance (S) | QA, gamma (1/s) | ellipse, gamma (1/s) |
|---|---|---|
| no wall | 3.265e5 | 1822.3 |
| 1e-2 | | 1822.3 |
| 1 | 3.263e5 | |
| 1e2 | 3.155e5 | 1814.4 |
| 1e3 | 2.966e5 | 1770.8 |
| 1e4 | 2.901e5 | 1703.3 |
| 1e5 | 2.892e5 | |
| 1e7 | 2.891e5 | 1681.6 |
| ideal wall | 2.891e5 | 1681.6 |

The rates fall monotonically with the conductance and stay between the two limits, as the bounds
[(W2)](stability.md#bounds-on-the-growth-rate-with-a-resistive-wall) require. The ellipse meets both limits to 2e-5.

**Family n = 0 plus multiples of the periods.** Its fields can link the torus, so the wall also carries net currents. Rotating ellipse without
pressure, ideal plasma of density 3.34e-7 kg/m^3, n = 0, +-2 and +-4 with |m| <= 10, b = 1.3, growth rates in 1/s:

| Conductance (S) | closed wall | triangulated wall |
|---|---|---|
| no wall | 1322.1 | |
| 1 | 1318.7 | |
| 1e2 | 1308.9 | |
| 1e3 | 1262.6 | 1263.2 |
| 1e4 | 1183.6 | 1182.5 |
| 1e6 | 1155.8 | |
| ideal wall | 1155.5 | |

The triangulated wall has other unknowns for all currents, the net ones included, and an opening of 1e-3 degrees. With 1e-6 Ohm m the plasma
grows with 1307.3 1/s without a wall and 1170.2 1/s with the wall of 1e4 S.

**Wall with openings.** The circular tokamak above with five equal openings, one per 72 degrees of toroidal angle,
ideal wall at 1.3 a, 48 x 24 cells per period, width of the openings rounded to cells. Outboard openings are centred at the poloidal angle 0:

| Opening, poloidal x toroidal (degrees) | open part | gamma (1e4 1/s) |
|---|---|---|
| closed wall | 0 | stable |
| 45 x 45, outboard | 8.3 % | stable |
| 30 x 72, outboard slit around the torus | 8.3 % | stable |
| 90 x 72, outboard slit | 25 % | 1.69 |
| 90 x 72, inboard slit | 25 % | stable |
| 180 x 72, outboard slit | 50 % | 4.93 |
| 360 x 15, gaps between five separate parts | 25 % | 1.00 |
| 360 x 45, gaps between five separate parts | 67 % | 5.98 |
| no wall | 100 % | 7.32 |

- All rates lie between the closed wall and no wall. The kink is strongest outboard, so the same slit inboard keeps it stable.
- The outboard slit of 90 degrees gives 1.695, 1.671 and 1.655 on 48 x 24, 72 x 36 and 96 x 48 cells.
- With conductivity times thickness 1e3, 1e4, 1e5, 1e6 and 1e7 S that slit gives 2.931, 1.951, 1.726, 1.698 and 1.695, the closed wall
  0.610, 0.0633, 0.00637 and 0.000637 up to 1e6 S. The closed wall slows the kink to the wall time, the slit leaves it on the Alfven time.

**Shorted coils.** The same tokamak without a wall, ideal conductors of 2 cm radius on the surface at 1.3 a:

| Conductors | gamma (1e4 1/s) |
|---|---|
| none | 7.32 |
| 10 to 80 poloidal rings | 7.32 |
| 10 loops, outboard, 90 degrees x 36 degrees | 6.89 |
| 4 x 10 loops around the section | 6.22 |
| 8 x 10 loops | 5.60 |

A poloidal ring links only the toroidal flux, which this kink leaves unchanged. The loops link the radial field and slow it.

## Vertical instability

**Case.** Force-free tokamak with elliptic section, semiaxes a = 1 and b = 1.6, uniform iota = 0.5, family n = 0, inside a
confocal elliptic wall. In the limit of large R0 the plasma shifts rigidly. The elliptic coordinate mu of the edge is
\(\mu_0\), that of the wall \(\mu_w\), and a frozen-in plasma gives

\[
\frac{\gamma^2R_0^2}{v_A^2}=\iota^2\left(1-\frac ab S\right),
\]

with S = 1 without a wall and \(S=\coth(\mu_w-\mu_0)\) for an ideal wall. A thin wall with the product s of vacuum permeability,
conductivity and thickness has the jump \([\partial_\mu\psi]=\gamma s h\psi\) of the perturbed flux function, h the length
per angle, and S follows from a small matrix in the harmonics of the angle. Growth rates \(\gamma R_0/v_A\), s in units of \(R_0/(a v_A)\):

| wall semiaxis along Z | s | R0 = 20 | 40 | extrapolated | straight | difference |
|---|---|---|---|---|---|---|
| no wall | | 0.30400 | 0.30550 | 0.30600 | 0.30619 | -6e-4 |
| 2.4 | ideal | stable | stable | stable | stable | |
| 2.4 | 10 | 0.12804 | 0.12867 | 0.12888 | 0.12894 | -4e-4 |
| 2.4 | 100 | 0.01910 | 0.01925 | 0.01930 | 0.01931 | -5e-4 |
| 3.5 | ideal | 0.19900 | 0.19913 | 0.19918 | 0.19919 | -5e-5 |
| 3.5 | 10 | 0.22866 | 0.22885 | 0.22891 | 0.22893 | -9e-5 |
| 3.5 | 100 | 0.20350 | 0.20363 | 0.20367 | 0.20368 | -5e-5 |

- Values of the test `vertical_stability`, from an equilibrium in memory to the growth rate.
- The solver has a rigid core of radius \(\sqrt{s_c}\). It lowers \(\gamma^2\) by 9e-4 at \(s_c=10^{-4}\) and by 1e-4 at \(10^{-5}\).
- A plasma of resistivity 1e-4, 1e-5 and 1e-6 in units of \(\mu_0av_A\) grows more slowly than the ideal one by 15 %, 4.0 % and 0.6 % with the wall at 2.4 and s = 10.
- A plasma that shifts rigidly in the same wall grows 2.8 % more slowly at R0 = 4 without a wall and 1.1 % with it
  ([circuit model](vertical-stability.md#comparison-with-other-calculations)).
- **Open:** no other code at low aspect ratio. The vacuum with its wall currents is verified there against coaxial filaments
  (`resistive_wall_linked`).

## Vertical mode of a stellarator

**Case.** An external transform stabilises the vertical mode of an elongated plasma. G. Y. Fu, Phys. Plasmas 7, 1079 (2000), eq. (15), gives for a
rigid shift of a straight plasma of elongation \(\kappa\) without a wall, here divided by its kinetic energy,

\[
\gamma^2=\frac{\iota}{\kappa^2}\left[(\kappa^2+1)\,\iota_c-(\kappa+1)\,\iota\right]\frac{v_A^2}{R_0^2},\qquad
\iota=\iota_c+\iota_{ext},\qquad \frac{\iota_{ext}}{\iota}>\frac{\kappa^2-\kappa}{\kappa^2+1}\ \text{stable},
\]

and for the horizontal shift the same with \(1/\kappa\). The states have half axes 1 and 1.6 m, uniform current and density, no pressure, and an edge
deformed by 5 to 10 cm that turns once per period
([script](../benchmarks/state-stability/vertical_stellarator.py)).

**Growth rates** at R_0 = 40 m with ten periods, \(\gamma R_0/v_A\):

| deformation [m] | \(\iota_{ext}/\iota\) | MILCA | (15) | |
|---|---|---|---|---|
| 0.1 | 0.105 | 0.2429 | 0.2392 | vertical |
| 0.1 | 0.190 | 0.0932 | 0.0918 | vertical |
| 0.1 | -0.133 | 0.2989 | 0.2955 | vertical |
| 0.1 | -0.416 | 0.1240 | 0.1234 | vertical |
| 0.1 | -0.644 | 0.1072 | 0.1062 | horizontal |
| 0.07 | 0.055 | 0.2606 | 0.2594 | vertical |
| 0.07 | 0.141 | 0.0771 | 0.0772 | vertical |
| 0.07 | -0.061 | 0.2884 | 0.2866 | vertical |
| 0.07 | -0.265 | 0.0844 | 0.0841 | vertical |

The rate follows the larger of the two laws. The deviation falls with the deformation, from 1.6 to 0.5 %. It grows where a law meets its limit, for
instance to 3.5 % at 0.07 m and 0.224, and to 5 % at 0.1 m and -3.6.

**Limit.** \(\iota_{ext}/\iota\) where \(\gamma^2=0\), theory 0.2697:

| R_0 [m] | periods | 0.1 m | 0.07 m | 0.05 m |
|---|---|---|---|---|
| 40 | 10 | 0.2693 | 0.2650 | 0.2632 |
| 80 | 10 | 0.2756 | 0.2712 | 0.2695 |
| 80 | 20 | 0.2702 | 0.2664 | |
| 160 | 20 | 0.2759 | | |
| 80 | 5 | 0.2769 | | |
| 160 | 10 | 0.2772 | | |

(15) leaves out the next orders in the deformation, in the pitch N/R_0 and in 1/R_0. All three are even: a mirror image, half a
turn of the deformation or the other side of the torus changes nothing. A fit linear in their squares meets all eleven values to 2e-4 and gives 0.2695
without them. Without the last two lines it gives the same and predicts both to 1e-4. Their pitch is half the smallest of the others.

- The energies of the plasma and the vacuum nearly cancel at the limit, so the axial grid of the vacuum matters. At R_0 = 80 m,
  0.07 m, ten periods (arguments `NVZ CASE` of the script):

| `nvz` | asymmetry of the vacuum matrix | \(\gamma R_0/v_A\) at 0.238 | limit |
|---|---|---|---|
| 16 | 3e-2 | 0.0157 | 0.2541 |
| 32 | 5e-3 | 0.0234 | 0.2703 |
| 64 | 2e-5 | 0.0238 | 0.2712 |

- **Open:** pressure, a wall and a stellarator with published growth rates.

## Feedback coils

**Vertical instability.** The ellipse above without a wall, four coils at \((\pm1.5,\pm2.2)\) with the voltage -G times the flux of loops at
\((\pm1.1,\pm1.6)\), and four shorted coils at \((\pm0.8,\pm1.9)\). The reference replaces the torus by straight filaments beside the
ellipse, whose harmonics decouple in elliptic coordinates. Rates and G in \(v_A/R_0\):

| G | R0 = 20 | 40 | extrapolated | straight | difference |
|---|---|---|---|---|---|
| 0 | 0.04712 | 0.04759 | 0.04775 | 0.04779 | 4e-5 |
| 0.02 | 0.03764 | 0.03809 | 0.03823 | 0.03827 | 4e-5 |
| 0.1 | -0.02053 + 0.01087 i | -0.02033 + 0.01093 i | -0.02026 + 0.01094 i | -0.02025 + 0.01096 i | 2e-5 |
| 0.3 | -0.06630 + 0.04847 i | -0.06637 + 0.04874 i | -0.06639 + 0.04883 i | -0.06642 + 0.04885 i | 4e-5 |
| 0.1 + 0.1 i | 0.01101 - 0.05845 i | 0.01145 - 0.05871 i | 0.01159 - 0.05879 i | 0.01163 - 0.05882 i | 5e-5 |

- Values of the test `vertical_stability_feedback`, harmonics up to |m| = 10. R0 = 40 and 80 leave 0.5e-5 to 2.4e-5.

**External kink.** The [circular tokamak](#external-kink-with-a-resistive-wall) of 5 m with a wall of 1e6 S at 1.3 a. Ten loops per turn at 1.2 a
inside the wall drive ten coils at 1.5 a outside, in 1, 4 or 8 rows around the section (`saddle_loops.py`). Coils of 2 cm radius and
1e-5 Ohm/m. Growth rates of the (2, -1) kink in 1/s, G real and in 1/s:

| G | 1 row, 60 degrees | 4 rows | 8 rows |
|---|---|---|---|
| 0 | 6.17 | 6.09 | 6.06 |
| 1e2 | 5.58 | 3.20 | 1.43 |
| 3e2 | 5.01 | 1.74 | -1.48 |
| 1e3 | 4.49 | 1.17 | -1.60 |
| 1e4 | 4.18 | 0.97 | -1.70 |

- Eight rows stabilise the kink from G = 149 1/s on. 36 x 40 and 48 x 56 cells of the wall give 148 and 149.
- One row does not at any gain, because it holds the flux only on the outboard side. Phases between 60 and 300 degrees raise the rate at
  G >= 1e3. The phases phi and -phi give the same rate, as they must in a plasma that is symmetric about the midplane.

**External kink of a stellarator.** A rotating ellipse with two field periods, R_0 = 5 m, semi-axes 1.15 and 0.85 m, zero pressure and
iota = 0.95 - 0.25 s^3 (`examples/stability/rotating_ellipse_feedback.nml`). The (2, -1) kink grows at 8.4e4 1/s without a wall. With an ideal wall
at 1.3 a all odd n up to 7 are stable. Wall and coils as above, 8 rows of 10 loops that follow the rotating ellipse. The shape couples the odd n,
here -3, -1, 1 and 3. Growth rates in 1/s against the cells of the wall, poloidal times toroidal in one period:

| G | 48 x 40 | 48 x 60 | 48 x 80 |
|---|---|---|---|
| 0 | 2.88 | 2.88 | 2.88 |
| 1e2 | -1.38 | -0.55 | -0.77 |
| 2e2 | -1.49 | -1.49 | -1.49 |
| 1e3 | -1.65 | -1.65 | -1.64 |
| 1e4 | 3.5 | -1.75 | -1.74 |

- The coils stabilise the kink from G = 72 1/s on.
- A wall that is too coarse next to the loops, 0.1 m away, does not shield them from the coils outside, and the closed loop becomes unstable.
  40 cells per period, 0.39 m long, are enough up to G = 1e3 and not at 1e4. The n = 3 modes of a circular torus grew at 252 1/s with 40 cells around
  the torus and decayed at -2.0 with 80. The rate without voltage and the asymmetry of the vacuum matrix, 4e-3, do not show this error.
- The wall has to leave a margin. A profile that is stable up to 1.2 a grows at 28 1/s with the resistive wall there, and no gain from 1e2 to 1e4 stabilised it.
- A current that does not vanish at the edge, iota = 0.95 - 0.2 s, drives a (7, -5) kink that the wall does not reach. n <= 3 does not show it.
- **Open:** no other code. The [QA device](#stability-report-for-precise-quasi-axisymmetric-coils) is unstable with an ideal wall, which feedback
  cannot change.

## Tearing mode of a rotating ellipse

**Case.** Kocbay [59], Sect. 4.3: two field periods, major radius 10 m, minor radius 1 m, F = 6.5 T m,
mass density 3.344e-7 kg/m^3, uniform resistivity, q = 2 at 86 % of the minor radius. Boundary and q
are read from the vector graphics of the report (`ellipse_vmecpp.py`). It prints neither the pressure, here zero,
nor the density profile, here uniform, nor the sense of the rotation, here c = 1. v_A/R_0 = 1.0026e5 1/s.

Growth rates in 1/s of the fastest (2, -1) mode, MILCA with n = +-1 and +-3 on VMEC++ equilibria with 199, 399 and
799 surfaces:

| eta (Ohm m) | edge | 199 | 399 | 799 | CASTOR3D | JOREK [59] |
|---|---|---|---|---|---|---|
| 5e-5 | ideal wall | 681 | 653 | 640 | 645 | 667 |
| 5e-6 | ideal wall | 388 | 383 | 373 | 376 | 430 |
| 5e-7 | ideal wall | 128 | 125 | 120 | 117 | 269 |
| 5e-5 | free | 1690 | 1690 | 1702 | 1696 | 1754 |
| 5e-6 | free | 657 | 657 | 665 | 656 | 768 |
| 5e-7 | free | 198 | 196 | 199 | 191.5 | 407 |

- Below 5e-6 Ohm m MILCA confirms CASTOR3D. JOREK is twice as fast there.
- (2, -1) and (-2, 1) are in one family and couple through the harmonic (4, -2) of the equilibrium, which is
  resonant at q = 2. The mode splits into a pair, 640 and 559 1/s at 5e-5 Ohm m with an ideal wall. The equilibrium does
  not resolve this resonance, so the pair changes with the number of surfaces: 681 and 422 1/s with 199.
- With n = -1 and -3 alone the rate is 463 1/s instead of 681.
- 80 instead of 48 cells and n = +-5 change the rates by less than 0.6 %, 12 x 8 instead of 8 x 6 VMEC harmonics by less than 0.1 %.
- With c = -1 the rates with an ideal wall are 476, 317 and 110 1/s.
- At 5e-8 Ohm m the search returns no converged mode.
- The circular torus with the same q gives 628 and 366 1/s with an ideal wall and 1600 and 628 1/s with a free edge
  at 5e-5 and 5e-6 Ohm m. Figs. 4.7 and 4.9 of [59] show about 620 and 360 (JOREK), 1600 and 630 (CASTOR3D).

**Viscosity.** eta = 5e-5 Ohm m, ideal wall, 799 surfaces, growth rates in 1/s:

| nu (m^2/s) | MILCA | JOREK, own run | difference |
|---|---|---|---|
| 0 | 640 | 667 [59] | 4.2 % |
| 0.0652 | 610 | 650 | 6.6 % |
| 0.154 | 573 | 616 | 7.5 % |
| 0.5 | 459 | 489 | 6.5 % |

- JOREK model 183 with 41 radial surfaces, viscosity matched on the axis as for
  [W7-A](#w7-a-tearing-and-ballooning-modes). 81 surfaces give 648 1/s at 0.0652 m^2/s.
- **Outside the tolerance of 5 %:** with viscosity JOREK is 6.5 to 7.5 % above MILCA. On the circular torus with the same
  settings and nu = 0.154 m^2/s JOREK is 2 % [below MILCA](#tearing-mode-of-a-rotating-ellipse), as its reduced equations require. The excess therefore belongs to the
  (4, -2) resonance of the ellipse equilibrium.
- JOREK does not hold its start state. The energy of its n = 2 field rises by 1 % in the 14 ms before the mode appears, while the background of
  MILCA's reduced evolution changes by 1e-5. [M3D-C1](#tearing-mode-of-a-rotating-ellipse) is 1.6 % below MILCA.
- A plasma that slides along the wall changes MILCA from 459 to 460 1/s at 0.5 m^2/s, a Crank-Nicolson step changes JOREK by
  0.08 %. MILCA on the GVEC equilibrium that JOREK uses gives 560 1/s, on VMEC++ 573.

**Reduced equations on the ellipse.** `reduced_tearing` on the equilibrium with 399 surfaces, eta = 5e-5 Ohm m, ideal wall, growth
rates in 1/s against full MHD on the same equilibrium:

| nu (m^2/s) | reduced: degree 3, n <= 5, 8 rings | 12 rings | degree 2, n <= 5, 10 rings | n <= 3 | full MHD | JOREK, n <= 3 |
|---|---|---|---|---|---|---|
| 0 | 653 | 654 | 649 | | 653 | 667 [59] |
| 0.154 | 579 | 581 | 572 | 568 | 573 | 616 |

- The reduced equations change the rate by 1.4 % at most and harmonics above n = 3 by 0.8 %. Neither explains why JOREK is 6 % faster with
  viscosity.

**Circular torus.** Same q, F and density, ideal wall on the edge, eta = 5e-5 Ohm m, nu = 0.154 m^2/s, uniform
pressure p. Growth rate of the magnetic energy in M3D-C1, complex 2D version with the toroidal field free at the wall
(`iconst_bz = 0`), in v_A at 1 T over 1 m. The time step dt is in the inverse unit:

| p (B^2/mu_0 at 1 T) | dt = 10 | 5 | 2.5 | 1.25 | dt -> 0 | MILCA | difference |
|---|---|---|---|---|---|---|---|
| 1e-7 | 2.827e-4 | 3.182e-4 | 3.372e-4 | 3.469e-4 | 3.57e-4 | 3.57e-4 | 0 % |
| 1e-6 | 2.346e-4 | 2.754e-4 | 2.945e-4 | | 3.14e-4 | 3.16e-4 | -0.6 % |

- The changes halve with dt, which gives the limit. A finer mesh changes the rate by 0.1 %.
- A uniform pressure stabilizes the mode through compression. MILCA gives 3.60e-4 at p = 0, 1.99e-4 at 3e-6 and
  0.72e-4 at 1e-5.

**JOREK on the circular torus.** Model 183 (reduced MHD), p = 0, 41 radial surfaces, against the
[reduced model of MILCA](reduced-mhd-nn2.md#evolution) (`reduced_tearing`, elements of degree 3, 10 to 12 rings) with the same
wall condition, zero vorticity. Both codes read the same rotational transform. Growth rates in 1/s:

| R0 (m) | nu (m^2/s) | JOREK | MILCA, reduced | difference | MILCA, full MHD |
|---|---|---|---|---|---|
| 10 | 0 | 615.7 | 614.9 | -0.1 % | 629.0 |
| 10 | 0.0155 | 607.6 | 606.6 | -0.2 % | 620.8 |
| 10 | 0.1546 | 545.3 | 543.3 | -0.4 % | 558.5 |
| 20 | 0.1546 | 237.0 | 236.4 | -0.3 % | 239.3 |
| 40 | 0.1546 | 49.2 | 49.0 | -0.4 % | 55.7, 49.4 with slip |

- The reduced equations lower the rate by 2.3 % at 10 m and 1.2 % at 20 m. At 40 m the slip of the plasma along the wall
  matters, 11 % by `cylinder_tearing.py R0 0.1546 8e-4 slip` (below), 0.3 % at 20 m and nothing at 10 m.
- The energy of the poloidal field agrees to 1e-5.
- The equilibrium decides at this level. JOREK's file at 10 m has q = 2.593 on the edge, the file of the other sections
  2.588, which changes the reduced rate by 0.3 to 0.5 %. The reduced model has a constant R B_phi. Its current follows from its own
  Ampere's law, and 0.3 % less current on the axis lowers the rate by 2.4 %.
- Half the time step changes the rate of JOREK at 20 m by less than 0.1 %. 81 radial surfaces give 49.2 at 40 m, 81 radial
  or 96 poloidal ones 545.8 and 545.2 at 10 m.

**Exact cylinder.** The circular torus straightened to a cylinder of length 2 pi R0, solved to 2e-4 by `cylinder_tearing.py`
(Chebyshev collocation, independent of both codes). M3D-C1 with the toroidal field free at the wall (`iconst_bz = 0`), R0 = 10 m,
p = 1e-7, rates in v_A at 1 T over 1 m:

| nu (m^2/s) | dt = 10 | 5 | 2.5 | dt -> 0 | exact | difference |
|---|---|---|---|---|---|---|
| 0.150 | 3.237e-4 | 3.596e-4 | 3.784e-4 | 3.97e-4 | 3.983e-4 | -0.3 % |

- With `iconst_bz = 1`, the setting of the M3D-C1 runs below, the boundary condition holds the toroidal field at the wall and
  the rates are 3.152e-4, 3.480e-4 and 3.617e-4, 3 to 4 % lower. An ideal wall fixes only the normal field.
- MILCA has no cylinder. Its torus at p = 0 and nu = 0.01546 m^2/s approaches the cylinder. Twice the cells or a wider
  packing at the resonance change the torus by 0.02 % at 20 m:

| R0 (m) | MILCA torus (1/s) | exact cylinder (1/s) | difference |
|---|---|---|---|
| 10 | 618.8 | 671.60 | -7.86 % |
| 20 | 293.4 | 301.14 | -2.57 % |
| 40 | 103.3 | 104.12 | -0.83 % |

**Error of the nested equilibrium on the ellipse.** iota = 1/2 is resonant with the (4, 2) harmonic of the equilibrium, two
field periods. Nested surfaces need a current sheet there, on the layer of the tearing mode. Growth rates in 1/s of
`examples/stability/tearing.nml` (eta = 1e-5 Ohm m, no viscosity, same stability settings) on equilibria of MILCA:

| harmonics of the map | 4 | 8 | 16 | 32 radial elements |
|---|---|---|---|---|
| m <= 6, n <= 4 | 1128 | 1111 | 1098 | 1103 |

| harmonics of the map | 3 | 6 | 12 | 24 radial elements |
|---|---|---|---|---|
| m <= 3, n <= 2, without (4, 2) | 1118 | 1117 | 1123 | 1119 |

- With (4, 2) the rate scatters by +-1.4 % and does not converge, without it by +-0.3 %. dR/ds of (4, 2) at the surface even changes
  sign between 8, 16 and 32 elements. VMEC++ gives 1122.
- The equilibrium alone therefore limits this case to 1.4 %. The larger differences of JOREK and M3D-C1 are open.

**M3D-C1 on the ellipse.** Three-dimensional version, eta = 5e-5 Ohm m, nu = 0.154 m^2/s, growth rates in the same unit:

| dt = 5 | 2.5 | 1.25 | dt -> 0 | MILCA | JOREK, own run |
|---|---|---|---|---|---|
| 2.98e-4 | 3.285e-4 | 3.46e-4 | 3.65e-4 | 3.71e-4 | 3.98e-4 |

The toroidal field is free at the wall (`iconst_bz = 0`). The limit is the quadratic through the three time steps, 1.6 % below MILCA.
The line through the last two gives 3.64e-4. At dt = 1.25 the slopes of the magnetic and the kinetic energy still differ by 0.5 %.

## Tearing mode of a rotating torus

**Case.** The circular torus of the [last section](#tearing-mode-of-a-rotating-ellipse) at p = 1e-7 B^2/mu_0, rotating rigidly around
its axis of symmetry with Omega. MILCA drops the centrifugal force. In M3D-C1 the density stays uniform in time, so that the
centrifugal force cannot drive the mode. M3D-C1 with the toroidal field free at the wall (`iconst_bz = 0`). Growth rate
relative to Omega = 0:

| Omega (rad/s) | MILCA (1/s) | relative | M3D-C1, dt = 5 | relative | difference |
|---|---|---|---|---|---|
| 0 | 557.4 | 1 | 3.220e-4 | 1 | |
| 50 | 554.0 | 0.994 | | | |
| 100 | 543.5 | 0.975 | | | |
| 200 | 498.6 | 0.894 | 2.865e-4 | 0.890 | -0.5 % |
| 300 | 407.2 | 0.730 | 2.333e-4 | 0.725 | -0.8 % |

- Both codes slow the mode by the Coriolis force in proportion to Omega^2 at small Omega.
- With the toroidal field held at the wall (`iconst_bz = 1`) M3D-C1 gives 0.881 and 0.701, 1.5 and 4 % below MILCA. An
  ideal wall fixes only the normal field.
- The M3D-C1 rates still fall by 0.3 and 1.2 % over the last half of the runs at 200 and 300 rad/s.
- MILCA alone: a parallel viscosity of 1, 100 and 1e4 m^2/s gives 557.4, 557.4 and 550.2 1/s. Above 500 rad/s it finds no converged mode.

**Precise QA.** The [resistive case](#quasi-axisymmetric-resistive-modes) with eta = 3.545e-4 Ohm m, nu = 846 m^2/s, density 1e-7 kg/m^3, MILCA
alone:

| Added term | gamma (1e4 1/s) | frequency (1e4 rad/s) |
|---|---|---|
| none | 9.220 | 0 |
| rotation, 2e4 rad/s | 6.341 | 10.60 |
| rotation, 5e4 rad/s | 3.639 | 28.29 |
| ion drift, ions with 10 % of the pressure | 9.218 | -0.175 |
| 30 % | 9.195 | -0.524 |
| 50 % | 9.150 | -0.869 |
| parallel viscosity, 8.46e3 m^2/s | 9.222 | |
| 8.46e4 m^2/s | 9.237 | |
| 8.46e5 m^2/s | 9.360 | |

With half the pressure in the ions the drift lowers the rate by 0.8 %. A rotation of 2e4 rad/s lowers it by 31 %.

## Saturation of a tearing mode

**Case.** The (2, -1) mode of the [circular torus](#tearing-mode-of-a-rotating-ellipse) at R_0 = 10 m, p = 0, eta = 5e-5 Ohm m,
nu = 0.1546 m^2/s, from its growth to the saturated island. A loop voltage holds the current of the equilibrium. Both codes solve
reduced MHD with toroidal modes n <= 3 and the same rotational transform: JOREK model 183 with 41 x 48 bicubic elements
and time steps of 0.17 ms, MILCA `reduced_tearing` (`examples/stability/tearing_evolution.nml`) with 8 to 16 rings of elements
of degree 2 and 3. JOREK's energies are scaled to the energy 5.035e4 J of the equilibrium field in MILCA.

Energy of the poloidal field in n = 1 (J). The time counts from the passage through 0.1 J:

| time (ms) | JOREK | degree 2, 8 rings | 10 | 14 | 16 | degree 3, 8 rings | 12 | 16 | 12 with nu B^2 |
|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.727 | 0.796 | 0.779 | 0.751 | 0.750 | 0.750 | 0.738 | 0.737 | 0.734 |
| 6 | 0.445 | 0.567 | 0.530 | 0.488 | 0.484 | 0.489 | 0.465 | 0.460 | 0.456 |
| 8 | 0.326 | 0.451 | 0.409 | 0.365 | 0.360 | 0.363 | 0.340 | 0.337 | 0.333 |
| 10 | 0.347 | 0.460 | 0.421 | 0.383 | 0.380 | 0.378 | 0.360 | 0.359 | 0.353 |
| 12 | 0.412 | 0.498 | 0.469 | 0.440 | 0.438 | 0.434 | 0.422 | 0.422 | 0.416 |
| 14 | 0.432 | 0.510 | 0.485 | 0.458 | 0.456 | 0.454 | 0.443 | 0.442 | 0.437 |
| 16 | 0.412 | 0.503 | 0.474 | 0.443 | 0.440 | 0.440 | 0.424 | 0.423 | 0.419 |
| 18 | 0.398 | 0.496 | 0.464 | 0.430 | 0.426 | 0.426 | 0.409 | 0.407 | 0.402 |
| 20 | 0.398 | 0.496 | 0.464 | 0.430 | 0.427 | 0.426 | 0.409 | 0.408 | 0.403 |

- Both codes reach the same sequence of overshoot, minimum and damped oscillation around the saturated island.
- Refinement of the mesh lowers the energy at every time after the peak, with degree 3 by up to 0.9 % from 12 to 16 rings.
- The viscous force of JOREK's reduced model grows like nu B^2, that of MILCA is uniform. A variant of MILCA with the law of JOREK (last column) lies 0.7 % lower after
  4 ms, 2 % after 8 to 10 ms and 1.5 % after 18 ms. 16 rings with this change are 0.6 to 1.7 % above JOREK from 4 to 18 ms. This rest is not
  explained. The time step of MILCA, its kinetic terms left out and the linear rate (0.2 %) do not contribute.
- MILCA settles at 0.415 J with 16 rings and 0.416 J with 12. JOREK oscillates between 0.387 and 0.423 J from 22 to 34 ms.
- The oscillation around the saturated island has [613 rad/s](reduced-mhd-nn2.md#growth-rates) in MILCA and 575 to 617 rad/s in JOREK.
- JOREK with 81 radial elements, 96 poloidal ones or half the time step changes its energies by 0.1 % up to 20 ms. Later the run with 81
  radial elements oscillates differently, 0.423 J instead of 0.404 J after 24 ms.
- n <= 2 instead of n <= 3 changes the energy after 20 ms by 7 % with 8 rings of degree 2. More than n <= 3 is not tested.

**In a stellarator.** The same evolution of the (2, -1) mode of the [rotating ellipse](#tearing-mode-of-a-rotating-ellipse) with an ideal wall,
eta = 5e-5 Ohm m, nu = 0.154 m^2/s and zero pressure. The equilibrium itself has 48 J in n = 2.

| elements | toroidal modes | linear rate (1/s) | energy in n = 1 (J) | in n = 3 (J) | at (ms) |
|---|---|---|---|---|---|
| degree 2, 8 rings | n <= 4 | 563 | 0.636 | 5.1e-3 | 30 |
| 8 | n <= 6 | 563 | 0.688 | 5.0e-3 | 30 |
| 8 | n <= 8 | 563 | 0.713 | 5.0e-3 | 20 |
| 12 | n <= 4 | 575 | 0.642 | 6.5e-2 | 30 |
| 16 | n <= 4 | | 0.545 | 4.3e-3 | 20 |
| degree 3, 8 rings | n <= 4 | 579 | 0.547 | 4.1e-3 | 30 |
| 8 | n <= 6 | 579 | 0.589 | 4.0e-3 | 20 |
| 12 | n <= 4 | 580 | 0.533 | 4.3e-3 | 29 |

- The mode saturates as in the circular torus. The linear rate of the flux-coordinate solver is 573 1/s in full MHD.
- The saturated energy is known to about 10 %: degree 3 with 12 instead of 8 rings lowers it by 2.5 %, and n <= 6 instead of n <= 4 raises it by 8 %.
  In the circular torus with the same q it is 0.416 J.
- With 12 rings of degree 2 the energy in n = 3 keeps growing. 16 rings and degree 3 do not show this, so it belongs to the mesh.
- The saturated island is stable. The 16 eigenvalues of the final state next to 100 1/s (degree 3, 8 rings, n <= 4) are all damped,
  the slowest pair with -4.1 1/s at 116 rad/s. Turning the island is no longer free as in the circular torus, so no eigenvalue is zero.
- No other code has been run for this case.

## Penetration of an error field

**Case.** Circular tokamak without pressure, a = 1 m, 1 T, q = 1.2 (1 + (r/0.7 m)^2), resistivity and viscosity 1e-5 a v_A. The plasma rotates with
4e3 (1 - r^2/a^2)^2 rad/s. An m = 2, n = 1 field grows at the edge from 0 to 1 mT in 0.1 s
(`examples/stability/error_field.nml`). The [reference](../benchmarks/error-field/README.md) is a cylinder with one helical harmonic, solved with
finite volumes in r.

| R_0 = 20 a | rotation at q = 2 halved | resonant field at 0.1 s | rotation at 0.1 s over the initial one |
|---|---|---|---|
| cylinder, 300 cells | 78.3 ms | 2.527e-4 T | 0.0511 |
| `reduced_tearing`, 12 rings of degree 3 | 76.1 ms | 2.556e-4 T | 0.0508 |
| 8 rings of degree 2 (test `reduced_tearing_error_field`) | 74.4 ms | 2.561e-4 T | 0.0467 |

**Toroidicity.** Rotation, resistivity, viscosity and field proportional to 1/R_0 and time proportional to R_0 leave the cylinder unchanged. Resonant
field after a fifth of the time with a fiftieth of the error field, 8 rings of degree 4, against the cylinder:

| R_0/a | 20 | 40 | 80 |
|---|---|---|---|
| difference | 2.07 % | 0.53 % | 0.11 % |

- The difference falls with (a/R_0)^2 and vanishes in the cylinder. A resonant field 2 % larger halves the rotation 2 % earlier. That leaves
  0.8 % of the time for the mesh.
- Without rotation the resonant field agrees within 0.06 %.
- Twice the cells change the cylinder by 1e-4.

## Tearing mode of a cylinder in full MHD

**Case.** The (2, 1) mode of a cylinder of length 2 pi R_0 with q = 1.5 (1 + (r/0.7)^4)^(1/2), S = 3.33e4, a magnetic Prandtl number
of 0.1 and constant temperature (`examples/stability/helical_tearing.nml`), from its growth to the saturated island. Units: minor radius,
axial field and Alfven time. `helical_evolution` solves [full MHD](vrmhd-cylinder.md#program). The reference is reduced MHD with other
elements, Fourier harmonics and time steps (`benchmarks/reduced-mhd/helical_tearing.py`). Reduced MHD is the limit of a long
cylinder, in which rates scale like 1/R_0 and energies like 1/R_0^2 at fixed S/R_0.

Full MHD at R_0 = 10. Energy of the poloidal field per length in the harmonic (2, 1):

| elements | linear rate | peak energy | saturated energy | rate at which the island settles |
|---|---|---|---|---|
| degree 2, 8 rings | 1.3383e-3 | 9.154e-7 | 7.9e-7 to 8.1e-7 | -1.920e-4 |
| 12 | 1.3659e-3 | 8.716e-7 | 7.80e-7 to 7.81e-7 | -1.894e-4 |
| 16 | 1.3681e-3 | 8.706e-7 | 7.790e-7 | -1.884e-4 |
| degree 3, 10 rings | 1.3669e-3 | 8.711e-7 | 7.794e-7 | -1.896e-4 |
| reduced MHD, 5 harmonics | 1.3599e-3 | 8.774e-7 | 7.769e-7 | -1.880e-4 |

The saturated energies are extrapolated from t = 24000 to 30000. With 8 and 12 rings the energy depends on the position of
the island on the mesh.

Linear rates with 12 rings of degree 2 and saturated energies, scaled to R_0 = 10:

| R_0 | linear rate | saturated energy (rings) |
|---|---|---|
| 5 | 1.3936e-3 | 7.850e-7 (12) |
| 10 | 1.3659e-3 | 7.790e-7 (16) |
| 20 | 1.3590e-3 | 7.772e-7 (16) |
| reduced MHD | 1.3599e-3 | 7.769e-7 |

- The energy differs from reduced MHD by 1.0 %, 0.27 % and 0.04 % at R_0 = 5, 10 and 20, like 1/R_0^2. The reference changes by 0.5 % from 4 to 5
  harmonics.
- **Island in its own cylinder:** stable. No positive rate next to 0, 5e-4 and 1.5e-3 (12 rings) except that of its rotation. Turning the island
  changes nothing, so this rate vanishes. The mesh leaves 7.8e-6 with 12 rings and 1.3e-6 with 16 at R_0 = 20.
- **Island in a cylinder twice as long:** unstable. Every second island grows and the others shrink, at 6.79e-4 in full MHD (12 rings)
  and 5.62e-4, 6.30e-4 and 6.73e-4 in reduced MHD with 2, 3 and 4 harmonics. The evolution does not show it because its fields repeat with the island.

## Tearing mode of a torus in full MHD

**Case.** The [cylinder](#tearing-mode-of-a-cylinder-in-full-mhd) bent to a circular torus with R_0 = 10 minor radii and the same current and pressure over
the poloidal flux (`examples/stability/toroidal_tearing.nml`), S = 3.33e4, magnetic Prandtl number 0.1, isothermal. `toroidal_evolution` uses
finite elements in the section and toroidal harmonics. `mhd_stability` uses flux coordinates and poloidal harmonics on an equilibrium with
the same pressure and q. Units: minor radius, toroidal field and Alfven time.

Linear rate of the (2, 1) mode at a pressure of 1.3e-6 B_0^2/mu_0 on the axis:

| elements | `toroidal_evolution` | difference from `mhd_stability`, 1.3058e-3 |
|---|---|---|
| degree 2, 8 rings | 9.116e-4 | -30 % |
| 12 | 1.2798e-3 | -2.0 % |
| degree 3, 8 rings | 1.2595e-3 | -3.5 % |
| 12 | 1.3050e-3 | -0.06 % |

- The cylinder rate is 1.367e-3.
- At 20 times the pressure the rates are 1.1717e-3 and 1.1398e-3, 2.8 % apart, and 0.3 % apart at 0.3 of the viscosity. The viscous stress of
  `toroidal_evolution` is traceless, that of `mhd_stability` is not.
- A small mode evolves at its eigenvalue: 1.8454e-4 against 1.8453e-4 on 5 rings of degree 2 (test `toroidal_evolution_evolution`).

**Saturation.** Same case, harmonics n = 0, 1 and 2, elements of degree 3, until t = 16000. Magnetic energy of n = 1:

| | peak | at t = 16000 | saturated | rate at which the island settles |
|---|---|---|---|---|
| torus, 8 rings | 5.47e-5 | 5.000e-5 | | |
| torus, 12 rings | 5.42e-5 | 4.956e-5 | 4.883e-5 | -1.95e-4 |
| cylinder of the same length | 5.47e-5 | | 4.895e-5 | -1.88e-4 |

- The saturated energy is extrapolated with an exponential from t = 14000 to 16000, 4.887e-5 from t = 12000. It differs from the cylinder by 0.2 %.

## Pressure-driven modes of a torus in full MHD

**Case.** A circular tokamak with R_0 = 10 minor radii, q = 1.92 on the axis and 4.8 at the edge (`examples/stability/pressure_tokamak.nml`), S = 1e5 on
the axis, resistivity proportional to T^(-3/2). The ideal modes n = 1, 2 and 4 are stable. `mhd_stability` has the same resistivity profile and no
diffusion of heat and particles. `toroidal_evolution` needs some, here equal diffusivities chi, extrapolated to zero from the two smallest.

Growth rates in units of 1e-3 v_A/a, with the Alfven speed v_A and the minor radius a, elements of degree 3 on 12 to 18 rings:

| n | Prandtl number | chi = 1e-6 | 1e-7 | 3e-8 | chi to 0 | `mhd_stability` | difference |
|---|---|---|---|---|---|---|---|
| 2 | 10 | 1.873 | 2.120 | 2.164 | 2.183 | 2.206 | -1.0 % |
| 2 | 1 | 2.899 | 3.495 | 3.560 | 3.588 | 3.748 | -4.3 % |
| 4 | 10 | 5.391 | 5.614 | | 5.639 | 5.728 | -1.6 % |
| 4 | 1 | 10.47 | 10.82 | | 10.85 | 11.01 | -1.4 % |

- `toroidal_evolution` adds 5 % of the axis pressure to keep the edge warm, 9 % at q = 2. This stiffens the plasma against compression.
  `mhd_stability` takes it through an adiabatic index of 1.82 instead of 5/3, which lowers its rates by 0.6 to 2.5 %.
- Two errors make the difference at n = 2 and Prandtl number 1 too large. 24 instead of 18 rings raise the rate by 0.6 %. The slope in chi grows toward
  zero, 0.65 per 1e-6 between 3e-7 and 1e-7 and 0.93 between 1e-7 and 3e-8, so the linear extrapolation is too low.
- Diffusion closes the spectrum. At chi = 1e-5 and Prandtl number 10, n = 4 grows at 3.20 and n = 6 at 1.27, against 5.39 and 5.00 at 1e-6.
- Uniform resistivity instead of the profile gives 1.955 instead of 2.261 at n = 2 and Prandtl number 10.
- Next to each other lie several unstable modes. At Prandtl number 1 a search that returned one mode found 3.07 at n = 2 and 8.41 at n = 4 instead of the
  fastest ones.

**Saturation.** The mode n = 4 at Prandtl number 10 and chi = 1e-5 with the harmonics n = 0, 4 and 8, energies in units of 1e-6 where the
magnetic field of the equilibrium has 98.2:

| time (a/v_A) | rings | field, n = 4 | flow, n = 4 | flow, n = 0 |
|---|---|---|---|---|
| 2500 | 12 | 37.3 | 13.1 | 25.8 |
| | 16 | 37.5 | 13.3 | 26.6 |
| 3000 | 12 | 22.3 | 8.3 | 88.1 |
| | 16 | 22.1 | 8.3 | 88.8 |
| 3500 | 12 | 15.1 | 6.2 | 43.3 |
| | 16 | 15.0 | 6.2 | 42.9 |
| 5000 | 12 | 11.8 | 5.7 | 15.6 |
| | 16 | 11.8 | 5.7 | 15.9 |
| 12000 | 12 | 6.8 | 5.4 | 20.2 |
| | 16 | 6.8 | 5.4 | 20.3 |

- With this dissipation the linear limit is a soft one. The field of the mode reaches 4e-7 of the energy of the equilibrium field and then falls by a factor of five.
- While the mode decays an axisymmetric flow grows, which at t = 3000 holds four times the energy of the mode's field.
- 8 rings are too few: a linear rate of 2.49e-3 instead of 3.20e-3, the peak at t = 3100 instead of 2500 and 28 % lower.
- n = 12 in addition changes the energies by less than 0.1 % (8 rings).

## Tearing mode of a rotating ellipse in full MHD

**Case.** A rotating ellipse with four field periods, major radius 10 m, minor radius 1 m and q = 2 inside the plasma
(`examples/stability/rotating_ellipse_four.nml`), eta = 5e-5 Ohm m, mass density 3.344e-7 kg/m^3, ideal wall, isothermal.
`stellarator_evolution` uses finite elements in the mapped section and the coupled toroidal harmonics up to n = `modes`. `mhd_stability` uses
flux coordinates on the same equilibrium. The surface q = 2 is not resonant with a harmonic of the shape.

Rate of the (2, -1) mode in 1/s at a viscosity of 0.1546 m^2/s:

| `modes` | degree 2, 9 rings | degree 2, 12 rings | degree 3, 8 rings | degree 3, 12 rings |
|---|---|---|---|---|
| 3 | | | | 511.1 |
| 5 | 508.8 | | 511.1 | 511.6 |
| 9 | 504.6 | 506.8 | | |
| 13 | 504.6 | | | |

- `mhd_stability` gives 502.3 with 32 cells and 503.3 with 48, extrapolated 504.3.
- `modes = 9` is needed. The equilibrium has the harmonics n = 4 and 8, and n = 8 couples n = 1 to 7 and 9.
- With 12 rings the rate is 0.5 % above `mhd_stability`. The mesh of degree 3 raises the rate by 2.7 at `modes = 5`, which gives 507.3 or 0.6 %.
- At a tenth of the viscosity 9 rings of degree 2 give 571.1 against 569.0, 0.4 % apart.
- The circular torus in the same program has 482.2 against 481.9.

Saturation with 9 rings of degree 2, magnetic energy outside the harmonics of the equilibrium in J:

| `modes` | peak | time of the peak (ms) | at 30 ms |
|---|---|---|---|
| 6 | 1.306 | 6.0 | 0.797 |
| 10 | 1.126 | 5.5 | 0.812 |
| 14 | 1.127 | 5.5 | |

- From 29.5 to 30 ms the energy changes by 0.03 % and 0.3 %.
- Reduced MHD (8 rings of degree 3, n <= 4) saturates at 0.70, known to 10 %. In the circular torus full MHD is 7 % above reduced MHD, here 17 %.
- Open: a finer mesh of the saturated state.

## Neoclassical tearing mode against JOREK

**Case.** The (2, 1) mode of a circular tokamak that only the bootstrap current drives (`examples/stability/neoclassical_tearing.nml`), with a
parallel heat diffusivity of 1e8 m^2/s. JOREK model 600 with its bootstrap current, 61 radial and 48 poloidal elements.

**Undecided.** The linear rate of JOREK cannot be read off:

- JOREK has a mode at r < 0.4 m that grows at 1.4e4 1/s with time steps of 0.03 ms and at 1.5e4 1/s with half of that. With 121 radial elements it hides the
  (2, 1) mode completely.
- The (2, 1) mode follows from a fit of three exponentials to the field outside of r = 0.4 m. The fit gives 620 to 1200 1/s, depending on the time
  window. MILCA gives 988 1/s for the reduced model.
- JOREK takes heat and current sources from the plane phi = 0 (models 303 and 600), so an island distorts them. Its saturated state is not
  a reference before this is repaired.

## Quasi-helical interchange (4, 4)

**Case.** Patil et al. [56], Sec. IV D: boundary of the quasi-helical configuration
of Landreman, Buller and Drevlak [57] with aspect ratio 6.5, |iota| with its
minimum iota_0 at s = 0.49, density 2.2e20 (1 - 0.909 s^5) m^-3, VMEC++ with 301
surfaces (`qh_vmecpp.py`). R_0 = 11.08 m, v_A/R_0 = 9.90e5 s^-1 at 2.5 % and
1.002e6 s^-1 at 5 %. Adiabatic index 5/3, no resistivity. [56] uses eta = 1.847e-8 Ohm m,
where the rate no longer depends on eta.

The equilibrium is unstable within its own field period, so an energy minimum
does not converge with resolution. MILCA therefore takes the [smooth state](spline-fourier-map.md#smooth-state)
with the boundary and profiles of the VMEC++ file (`nested_deck.py`), map harmonics m, |n| <= 10 and
start level 6, 6.

| iota_0 | <beta> (%) | MILCA, two (4, 4) modes (s^-1) | CASTOR3D (s^-1) | difference (%) | range for iota_0 +- 0.005 (%) |
|---|---|---|---|---|---|
| 1.02 | 2.5 | 6.23e4, 6.22e4 | 6.2e4 | +0.5 | 14 |
| 1.03 | 2.5 | 4.53e4, 4.51e4 | 4.5e4 | +0.7 | 19 |
| 1.02 | 5 | 1.074e5, 1.072e5 | 1.10e5 | -2.4 | 3.5 |
| 1.03 | 5 | 0.999e5, 0.998e5 | 1.005e5 | -0.6 | 3.5 |

- The last column is the slope between the two iota_0 times the rounding of iota_0 in [56],
  so the 2.4 % is accepted as input precision.
- Equilibrium: 1.077e5, 1.074e5 and 1.075e5 s^-1 with 10, 12 and 12 harmonics and three start
  levels at iota_0 = 1.02 and 5 %, 1.077e5 s^-1 with 12 and 16 instead of 8 elements.
- Stability: harmonics n = 4k with |k| <= 5 and m = k - 9 to k + 9. |k| <= 4 changes the (4, 4)
  rates by 0.6 % at most, two more m on each side by 0.1 %, 48 instead of 32 cells by less than 0.1 %.
- The VMEC++ state with 301 surfaces has a force error of 7.4 % and splits the pair to
  1.067e5 and 1.032e5 s^-1.
- (8, 8) and (12, 12) modes grow at up to 1.16e5 s^-1 at 5 %. Their rates still depend on the highest k, so they
  are not compared.

With adiabatic index 0 the same states have many (4, 4) modes near the axis, whose
eigenvalues depend on s_c. TERPSICHORE's lowest one, on |n| <= 8, lies among
them. This limit is not compared.

## Stability report for precise quasi-axisymmetric coils

The [report](stability.md) of step B7 for a plasma in the 16 published coils of the precise quasi-axisymmetric stellarator
([simsopt](https://github.com/hiddenSymmetries/simsopt), `biot_savart_opt.json`), scaled to major radius 10.7 m and 5.95 T.

**Safe verdict: unstable**, without a wall, with an ideal wall down to 1.1 times the plasma edge, and in the ballooning limit.

| State | Value |
|---|---|
| density | 1e20 (1 - s^5) m^-3 |
| electron and ion temperature | 8 (1 - s) keV |
| pressure on the axis, average beta | 256 kPa, 0.9 % |
| bootstrap current | 1.37 MA |
| rotational transform, axis and edge | 0.42, 0.58, largest 0.60 at s = 0.8 |
| mass density for the growth rates | 4.15e-7 kg/m^3 |

`nested_equilibrium` finds the free plasma edge and the bootstrap current together. The edge, pressure and transform are then
solved again with 16 radial elements and 8 x 8 harmonics. The mean force balance error is at most 4.4 % of grad p. With 8
radial elements it is 15 %, and the growth rates change by at most 1.5 %, for n even at b = 1.1 by 5 %.

**Ideal modes.** Largest growth rate in 1e4 1/s. The wall is the plasma edge with its harmonics m > 0 multiplied by b.

| b | n even, up to 4 | mode | n odd, up to 5 | mode |
|---|---|---|---|---|
| no wall | 5.99 | (7, -4) | 8.30 | (2, -1) |
| 1.5 | 5.66 | (7, -4) | 3.19 | (5, -3) |
| 1.3 | 5.18 | (7, -4) | 2.74 | (5, -3) |
| 1.2 | 4.46 | (7, -4) | 2.35 | (5, -3) |
| 1.1 | 1.55 | (7, -4) | 1.75 | (5, -3) |

- The external (2, -1) kink needs the free edge. A wall at 1.5 removes it. The pressure-driven modes inside the plasma remain.
- 24 and 48 radial cells agree to 1e-4.
- The table is a lower bound, because more n raise the rates. At b = 1.3 (1e4 1/s, 24 cells):

| largest n | n even | mode | n odd | mode |
|---|---|---|---|---|
| 4, 5 | 5.18 | (7, -4) | 2.74 | (5, -3) |
| the same with 5 more m on both sides | 5.51 | (7, -4) | 2.75 | (5, -3) |
| 6, 7 | 6.55 | (7, -4) | 2.78 | (5, -3) |
| 6, 9 with 8 more m | 6.95 | (7, -4) | 4.96 | (12, -7) |
| 8, 9 with 5 more m | 7.04 | (7, -4) | 4.95 | (12, -7) |

- The ballooning limit gives the upper end.
- A wall of finite conductivity lies between no wall and the ideal wall. Both are unstable on the ideal time scale, so its conductivity
  does not enter the verdict.
- Resistivity of 1e-9 to 1e-6 Ohm m changes the (5, -3) mode by less than 1 %, computed with 8
  radial elements of the equilibrium and 44 harmonics.

**Ballooning limit.** 16 field lines, 8 ballooning angles, 10 toroidal turns:

| s | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 0.95 |
|---|---|---|---|---|---|---|---|---|---|---|
| growth rate (1e4 1/s) | stable | 1.85 | 2.68 | 1.39 | 1.87 | 4.09 | 6.22 | 11.1 | 10.8 | stable |

**Expected behaviour, not in the verdict.** Ion drift, rotation and kinetic effects of thermal ions lower the rates of modes with
large n. Their size is not computed here. Fast ions and kinetic ballooning need their own test.

The coils were optimised for quasi-symmetry only, without a magnetic well, and at zero pressure.

Inputs and outputs: [device-qa](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/stellarator-stability/device-qa).

## Local ballooning limit

COBRAVMEC (STELLOPT `7db5c70d`) and MILCA read the same VMEC++ file and use the
same 16 field lines per surface, zeta_0 = 0 and lines through ten helical wells.
Listed is mu_0 rho gamma^2 (S3.31) in T^2/m^2, positive when unstable:

| Equilibrium | s | COBRAVMEC | MILCA | Difference |
|---|---|---|---|---|
| LHD, 3.86 % central beta | 0.1 | -3.301e-3 | -3.277e-3 | -0.7 % |
| | 0.5 | -3.022e-3 | -3.017e-3 | -0.2 % |
| | 0.9 | -1.4037e-2 | -1.4035e-2 | -0.02 % |
| W7-X variant, 1 % beta | 0.1 | -1.522e-5 | -1.520e-5 | -0.1 % |
| | 0.5 | -1.814e-5 | -1.810e-5 | -0.2 % |
| | 0.9 | -6.150e-5 | -6.139e-5 | -0.2 % |
| W7-A, 10 kPa | 0.1 | -7.834e-2 | -7.814e-2 | -0.3 % |
| | 0.5 | -6.786e-2 | -6.786e-2 | -0.01 % |
| | 0.9 | 3.564e-2 | 3.567e-2 | 0.1 % |
| precise QA, 1 % beta | 0.1 | 2.799e-3 | 2.801e-3 | 0.1 % |
| | 0.5 | 1.3640e-2 | 1.3641e-2 | 0.01 % |
| | 0.9 | 2.1837e-2 | 2.1839e-2 | 0.01 % |

- Precise QA at 1 % beta is unstable to ideal modes of high n on all five surfaces
  compared.
- The two forms of D show the force error of the equilibrium. They differ by at most 0.1 % for
  precise QA at 1 % beta and by 20 to 34 % at 4 %, where COBRAVMEC lies between them.
- On the W7-X example of VMEC++ (4 % beta, 99 surfaces) MILCA deviates from COBRAVMEC by
  0.3 to 1.7 % for s <= 0.5, 16 % at s = 0.75 and -13 % at s = 0.9. The two forms of D
  enclose the COBRAVMEC value at both outer surfaces.
- The quasi-helical equilibrium at 2.5 % beta is not converged at s = 0.5: gamma^2
  ranges from 1.04e-2 to 1.56e-2 between 101 and 601 VMEC++ surfaces and 10 to 14
  poloidal harmonics. The codes agree within 3 % on each file.

[`milca_cobravmec`](../benchmarks/stellarator-stability/README.md#local-ballooning-against-cobravmec)
runs the comparison.

## Thin conductors against ThinCurr

**Case.** Wall currents without plasma, triangulated surfaces with a surface resistance of 2e-5 Ohm. ThinCurr
(OpenFUSIONToolkit 26.12 [R12]) and `milca_thin_wall` read the same triangles, n cells along the short side. Plate 1 m x
1.5 m. Cylinder of radius 0.5 m and length 1.5 m, open at both ends. Torus of 3 m and 1 m radius, closed, with one port of
a quarter of the poloidal and an eighth of the toroidal turn, and cut into two parts.

| Conductor | tau_1 (s), n = 48 | first 100 decay times, largest difference at n = 16, 32, 48 | flux through a loop at 1 kHz, difference |
|---|---|---|---|
| plate | 7.1516e-3 | 8.1e-4, 1.3e-4, 4.3e-5 | 2.3e-5, 9.5e-6, 5.5e-6 |
| cylinder | 1.23963e-2 | 5.0e-4, 7.4e-5, 2.3e-5 | 8.0e-5, 3.7e-5, 2.3e-5 |
| torus | 7.9554e-2 | 6.5e-4, 9.5e-5, 3.2e-5 | 2.7e-4, 4.4e-5, 1.3e-5 |
| torus with a port | 7.5224e-2 | 6.9e-4, 1.0e-4, 3.6e-5 | 3.3e-4, 5.8e-5, 2.1e-5 |
| torus in two parts | 3.0181e-2 | 9.7e-4, 1.6e-4, 5.4e-5 | 1.7e-4, 7.4e-5, 4.7e-5 |

- The response is the flux of a coil through a loop with the conductor between them.
- MILCA alone converges with order 1.8 to 2.0. At n = 48 its own error is 3e-4 to 3e-3 for tau_1 and up to 5 % for tau_100.

Inputs: [benchmarks/thin-wall](../benchmarks/thin-wall/README.md).

## Vacuum matrix and beta limit against DCON and GPEC.jl

**Vacuum matrix.** W is the energy of the vacuum field in the harmonics of sqrt(g) B1^rho on the edge. DCON and its
successor GPEC.jl [R3] print it in the unit of MILCA, so absolute values are compared.

| Edge | wall | harmonics | largest difference of the eigenvalues |
|---|---|---|---|
| Solov'ev torus [58], DCON | none | n = 1, m = -15 to 11 | 2e-4 |
| | 0.24 | n = 1, m = -15 to 11 | 2e-4 |
| | 0.1 | n = 1, m = -15 to 11 | 2e-4 |
| W7-X standard, GPEC.jl | none | n_0 = 0, 1 and 2, three n each, m = -6 to 6 | 2e-4 |
| | 0.1 | n_0 = 1 and 2, three n each, m = -6 to 6 | 3e-4 |
| Edge of the tokamak below, GPEC.jl | none | n = 1, m = -6 to 6 | 4e-10 |
| | from a file | n = 1, m = -6 to 6 | 3e-9 |
| | none | n = 0, m = -6 to 6 without 0 | 4e-10 |
| | from a file | n = 0, m = -6 to 6 without 0 | 2e-9 |

- The wall has a constant distance to the edge, in units of half the extent of the plasma in R.
- For DCON the matrix contains the factors m - nq, in the PEST angle.
- On W7-X with the wall the largest eigenvalue converges slowest: GPEC.jl changes it by 7e-3, 2e-3 and 6e-4 between grids
  of 72 x 48, 96 x 64, 128 x 88 and 160 x 112 points per period, MILCA by 8e-4 and 8e-5 between 72 x 48, 96 x 64 and 120 x 80.
- For n_0 = 0 the fields that link the torus carry net currents. GPEC.jl leaves them out. `vacuum_matrix` keeps both as unknowns,
  and the benchmark program gives them their values of least energy, which are those without currents. GPEC.jl's row (0, 0) is
  singular and left out.
- The wall from a file has R = 0.98 + 0.5 cos(t + 0.3 sin t) m, Z = 0.725 sin(t + 0.05 sin 2t) + 0.02 sin 2t m. Each code alone: 96 x 16 and
  144 x 24 points of MILCA differ by 1.5e-8, 64 x 48 and 96 x 64 of GPEC.jl by 2e-7. Its 2D matrix with 512 points is off by 5e-5.
- A field without plasma current and pressure is stable with a free edge in both families of a rotating ellipse, for ideal and resistive
  modes, and kinks of both appear with a current (`state_stability_vacuum`). In the VMEC angle the (5, 2) kink is missed
  with |n| <= 2, in the Boozer angle it is found.

**Limits.** Ideal modes n = 1. The marginal point of DCON is the zero of its smallest energy, that of MILCA the zero of the
growth rate gamma, from p_0 - p_c = a gamma^2 + b gamma through three growth rates for the pressure limits p_c. The term in
gamma is the layer at q = 2:

| Case | Quantity | DCON | MILCA | difference |
|---|---|---|---|---|
| Solov'ev torus, q_0 = 1.9 | wall distance | 0.2415 | 0.2427 | 0.5 % |
| q_0 = 1.44 | wall distance | 0.194 | 0.196 | 0.8 % |
| q_0 = 1.35 | wall distance | 0.257 | 0.260 | 1.1 % |
| tokamak, no wall | central pressure (Pa) | 3.002e4 | 3.005e4 | 0.1 % |
| tokamak, wall at 0.3 | central pressure (Pa) | 4.742e4 | 4.746e4 | 0.1 % |
| tokamak without up-down symmetry, no wall | central pressure (Pa) | 2.695e4 | 2.702e4 | 0.3 % |

- The Solov'ev torus has a current at the edge and is unstable without a wall at every q_0. 1 % in the wall distance is
  0.2 % of the wall radius.
- The tokamak has R_0 = 1 m, a = 0.33 m, elongation 1.6, triangularity 0.2, B_0 = 1 T, the enclosed current
  360 kA (1 - (1 - s)^2) and the pressure p_0 (1 - s)^2. The limits are beta_N = 2.60 without a wall and 4.18 with it.
- The tokamak without up-down symmetry has triangularity 0.45 above and 0 below, otherwise the data of the row above.
- Growth rates without a wall, with 33 poloidal harmonics and 256 cells packed at q = 2 (`pack = 100, pack_w = 0.01`):

  | up-down symmetric, p_0 (Pa) | 3.02e4 | 3.05e4 | 3.1e4 | 3.2e4 |
  |---|---|---|---|---|
  | gamma (1/s) | 4.78e3 | 1.33e4 | 2.54e4 | 4.65e4 |
  | **not symmetric, p_0 (Pa)** | 2.72e4 | 2.74e4 | 2.8e4 | 2.9e4 |
  | gamma (1/s) | 4.92e3 | 8.80e3 | 1.70e4 | 2.68e4 |

  The fit through three of the rates gives the pressure of the fourth to 0.3 %, and p_c changes by 0.07 % with the choice.
  Without symmetry the plasma is stable at 2.70e4 Pa. At 2.72e4 Pa 55 harmonics or 400 cells change gamma by 3 %, which
  is 0.02 % in p_c.
- DCON ends the plasma at a normalised flux of 0.999. With 0.9999 its limit without symmetry falls from 2.697e4 to 2.693e4 Pa.
- Without symmetry the equilibrium needs a reference angle (`angle_elements = 16`). Without it the poloidal angle
  turns fast below the edge, the 401 surfaces of the file do not resolve it, and DCON's energy at 2.70e4 Pa changes from -0.012 to
  -0.006 between 160 and 320 surfaces instead of from -0.0048 to -0.0039.

`dcon_compare.py`, `vacuum_matrix.f90` and `gpec_vacuum.jl` in
[benchmarks/stellarator-stability](../benchmarks/stellarator-stability/README.md#dcon-and-gpecjl) make the inputs.

## TFTR supershot with beam ions

**Case.** Discharge 66887 in deuterium with 24.4 MW of beams and its projection to D-T, R. V. Budny, Nucl. Fusion 34, 1247 (1994). Half of the
pressure belongs to beam ions. TRANSP gives their energy along and across the field, 0.70 and 0.91 MJ, hence \(p_\perp/p_\parallel=0.65\).
Circle of \(R_0=2.45\) m, \(a=0.8\) m, 4.76 T and 1.65 MA. Pressure gradient, poloidal flux, minor radius, density and mean energy of the beam ions are
read from figures 3, 6, 8, 9 and 11, also the pressure of 1.7 kPa at the edge in D and 2.0 kPa in D-T, and q = 0.9 on the axis is from the text
([script](../benchmarks/state-stability/tftr_supershot.py)).

| | W [MJ] | beta [%] | beta_N |
|---|---|---|---|
| D, TRANSP | 3.42 | 0.783 | 1.85 |
| D, here | 3.57 | 0.852 | 1.97 |
| D-T, TRANSP | 3.69 | 0.842 | 1.99 |
| D-T, here | 3.86 | 0.922 | 2.13 |

- **Energy.** 4.3 % high in D. 2.9 % are volume: the solved surfaces shift outwards and hold more of it than the minor radius of figure 6 squared. With that radius and the
  volume of 31.3 m³ behind the table of the paper the gradient of figure 9 gives 1.4 % more than the table, and density times temperature of figures 3 and 8 gives 0.912, 0.904
  and 1.654 MJ of electrons, ions and beam ions against 0.91, 0.89 and 1.61 MJ.
- A value of figure 9 has a reading error of 0.016 MJ/m⁴, 2 % of its largest. If all of them lie too high or too low by this, W is 3.78 or 3.36 MJ in D and 4.07 or 3.65 MJ in D-T, on both sides of the published values.
- The paper gives beta with two mean squares of the field, 3 % apart.

**Stability**, n = 1 with a fixed edge and ballooning modes outside of q = 1. Factor of the pressure at the limit at fixed q:

| | published | isotropic, \((p_\parallel+2p_\perp)/3\) | isotropic, \((p_\parallel+p_\perp)/2\) | \(p_\parallel\ne p_\perp\) |
|---|---|---|---|---|
| D, ballooning | about 1.3 (STBAL) | 1.384 ± 0.028 | 1.348 ± 0.028 | |
| D-T, ballooning | | 1.211 ± 0.022 | 1.185 ± 0.022 | |
| D, internal kink | unstable (PEST) | 0.465 | 0.464 | 0.500 |
| D-T, internal kink | unstable (PEST) | 0.325 | 0.320 | 0.378 |

- The error of the ballooning limit is that of reading figure 9 as above. The limiting surface lies at \(s=0.81\), where the gradient is 0.122 MJ/m⁴. \((p_\parallel+p_\perp)/2\) is the
  pressure of [the equilibrium with beams](steady-plasma.md#when-an-isotropic-pressure-is-enough), and its limit rounds to the published one. \((p_\parallel+2p_\perp)/3\) is the energy and lies 3 % higher.
- The kink is listed without compression (`gam = 0`). With 5/3 it grows with 0.9e4 instead of 6.6e4 1/s in D and reaches the threshold of the search,
  \(\gamma R_0/v_A=10^{-3}\), at 0.76.
- \(p_\parallel\ne p_\perp\) raises the limit of the kink by 8 % in D and 18 % in D-T and lowers its growth rate by 9 and 11 %. The isotropic pressure
  errs to the safe side, as for the [external kink](steady-plasma.md#stability-of-the-state).
- The same pressure entered as thermal plasma and as fast ions with \(T_\perp=T_\parallel\) gives the same growth rate to 2e-4 and the same limit.
- Values from 32 radial elements and 192 cells. 16 and 96 change the limits by less than 1 % in D and up to 4 % in D-T, the growth rates by 1.3 and
  4 %.
- Inside q = 1 the ballooning limit depends on the gradient next to the axis, which figure 9 does not resolve. It moves from 1.21 to 1.08 in D-T with the mesh.
- The paper states neither how q follows the pressure nor an error of the limit, and the kinetic response of the beam ions is left out on both sides. A sharper test needs the numbers behind the figures.

## Quasi-axisymmetric resistive modes

**Case.** The [precise QA](#precise-quasi-axisymmetry) at 1 % beta, n even, wall at the
boundary with xi = 0, adiabatic index 5/3, uniform density. Resistivity eta,
kinematic viscosity nu, time and growth rates are in units of 1 m and the Alfven speed
at 1 T, those of M3D-C1. All even n couple. MILCA gives its fastest mode. M3D-C1 advances the
linearised equations with 16 toroidal planes of cubic elements per field period until the growth of the
kinetic energy is constant.

| eta | nu | M3D-C1, time step 2 | 1 | 0.5 | 0.25 | extrapolated to 0 | MILCA | difference |
|---|---|---|---|---|---|---|---|---|
| 1e-4 | 1e-3 | 0.00944 | 0.00979 | 0.00986 | | 0.0099 | 0.00996 | 1.0 % |
| 1e-4 | 3e-4 | 0.02397 | 0.02737 | 0.02950 | 0.03071 | 0.0320 | 0.0324 | 1.2 % |

- The toroidal field is free at the wall (`iconst_bz = 0`). The extrapolation is the quadratic through the last three time steps, the line
  through the last two gives 0.0319 in the second row. The split time advance lowers the rate at a finite step. The runs have `imp_mod = 0`, whose
  error is explained for [W7-A](#w7-a-tearing-and-ballooning-modes). `imp_mod = 1` avoids it.
- 32 toroidal planes raise the rate of the second row at time step 2 by 0.7 %, from 0.02397 to 0.02413. This leaves 0.5 % of its
  difference.
- The fastest MILCA mode of the second row is (13, -6), followed by (9, -4) with 0.0284.
- At eta = 1e-6 and nu = 1e-5 M3D-C1 becomes unstable numerically.
