# Q7: static screening hierarchy and Wigner -> Vlasov

Case Q7 of the [hierarchy campaign](hierarchy-campaign.md). Two slices share
the species record, the finite-T Fermi EOS and the free-streaming leaf. A
*bound* is rigorous, an *indicator* is not.

## Part 1: Debye -> finite-T Fermi -> Lindhard (`src/quantum/screening_hierarchy.f90`)

Model: homogeneous ideal 3D spin-two electron gas with a neutralizing
background, static linear response (ideal-gas RPA). A static local-field
correction, correlations and the dynamic response are out of scope.
Inputs `(n, T)` in the caller's reduced units map through `milca_species`
to `Theta, r_s, Gamma, lambda_D`. `milca_fermi_gas` supplies `mu` and
`k_s^2 = (e^2/eps0) dn/dmu` (charge `sqrt(g)`, `eps0 = 1/(4 pi)`).
Units inside: `kF = 1`, `EF = 1`, `x = q/(2kF)`,
`G(x) = -chi0(q)/N(0)`, `eps = 1 + kappa2 G(q/2)/q^2`,
`kappa2 = (kTF0/kF)^2 = 4/(pi kF aB)`.

- T = 0: closed-form Lindhard `F(x)` from four generated charts (series for
  `x <= 0.1` and `x >= 10`, two log charts without `abs`).
- Route A (momentum): `G = (1/2x) int r f(r) log|(r+x)/(r-x)| dr`.
- Route B (Maldague): `G = int w(e) sqrt(e) F(x/sqrt e) de`, `w = -df/de`,
  `e = s^2`, over the exact T=0 response.
- Both use composite Gauss-Legendre (12 and 20 nodes per panel) with
  geometric grading toward the log singularity (A) or the 2kF kink (B).
  Grading stops 4096 ulp short of the singular point. `|Q20 - Q12|` is an
  indicator. A single Gauss rule across the Fermi window is inaccurate at low
  theta, so the k_s quadrature of `milca_fermi_gas` splits at the Fermi
  surface ([fermi-gas.md](fermi-gas.md)).
- Truncation bounds (emitted as outward interval leaves):
  route A, `R >= 2x`: `f <= exp((mu-r^2)/theta)` and `log <= 4x/r` give
  `theta exp((mu-R^2)/theta)/R`. Route B, `smax^2 > mu`:
  `w <= exp(-(e-mu)/theta)/theta`, `F <= 1` and the tangent bound of
  `sqrt(e)` give `exp((mu-smax^2)/theta)(smax + theta/(2 smax))`.
- Screened test charge: `phi/phi_bare = 1 - (2/pi) int sin(qr) kappa2 G/(q(q^2+kappa2 G)) dq`.
  The q-truncation bound `4 kappa2/(3 pi qmax^4)` uses `G(x) <= 2/(3x^2)` for
  every theta. Lemma: for `y >= sqrt 2`, `F = sum y^(-2n-2)/((2n+1)(2n+3)) <=
  1/(3(y^2-1)) <= 2/(3y^2)`. On `[sqrt(2/3), sqrt 2]`, F decreases, and a
  400-cell partition check gives `F(y_a) <= 2/(3 y_b^2)`. Below that interval
  the bound is at least 1, which already dominates F. The Maldague average and
  `int w e^(3/2) = (3/2) int f sqrt(e) = 1` (fixed density) carry the lemma to
  finite theta. The G indicator propagates to first order.
- Derivatives: the generated leaves carry JVP/VJP. `d(k_s)/d theta` comes
  from `fermi_gas_jvp`. A theta-derivative of the full Lindhard `G(x, theta)`
  is not provided.

References: route A against the T=0 closed form and against route B,
`G(0)` against the Sommerfeld expansion (error O(theta^4)), theta^2 approach to
T = 0, the Boltzmann Dawson response `D(y)/y` at large theta, constant-G
inversion against the exact Yukawa potential, Friedel period `pi/kF`, and
`exp(-k_s r)` screening at high theta.

## Part 2: 1X1V Wigner-Poisson (`src/continuum/wigner_poisson.f90`)

Electrons (`q = -1`, `m = 1`) with a neutralizing background, periodic in x.
Units `omega_p`, `v_ref`, `lambda = v_ref/omega_p`,
`hbar = hbar omega_p/(m v_ref^2)` (= `hbar omega_p/T` for `v_ref = v_th`).
The grid is Fourier in x and periodic Fourier in v (eta). Strang step:

1. stream dt/2 exactly in (k, v) through the shared
   `milca_streaming_leaves:streaming_rotation` leaf,
2. Poisson: `Vhat_k = nhat_k/k^2` (`V = -phi`, `phi'' = n - 1`),
3. kick dt exactly in (x, eta): `fhat *= exp(i dt sum_k s_k(eta) Vhat_k e^{ikx})`,
   `s_k = 2 sin(hbar k eta/2)/hbar`, which is the shift `v +- hbar k/2`. The
   Vlasov limit uses `s_k = k eta` on the same grid,
4. stream dt/2.

Nyquist modes are filtered, and nothing else is. The Wigner function is
never clipped, and its negative mass is a diagnostic. The forward tangent
`d/d hbar` propagates through every substep (`wigner_kick_tangent`,
`wigner_phase_coefficient_jvp`), so the discrete JVP matches finite
differences.

The independent oracle (`src/continuum/wigner_dispersion.f90`) shares no
formula with the solver:

    eps = 1 - (1/(k^3 hbar)) sum_b w_b/(sqrt2 sigma_b) [Z(xi+) - Z(xi-)],
    xi+- = (omega/k +- hbar k/2 - u_b)/(sqrt2 sigma_b).

Z is integrated from `Z' = -2(1 + zeta Z)`, `Z(0) = i sqrt(pi)`, which gives
the Landau continuation. Newton finds the root, and the hbar-derivative is
the implicit `-eps_hbar/eps_omega`. A linear-prediction fit extracts
frequencies from the runs after ballistic phase mixing. Further references:
the classical Landau root 1.4157-0.1534i at k=0.5, the asymptotic Bohm-Gross
relation `omega^2 = 1 + 3k^2 sigma^2 + hbar^2 k^4/4` and its cold quartic
limit, and `||f_W - f_V||_2 = O(hbar^2)`. In the cold quartic the hbar^2 k^4
term stabilizes the two-stream instability at short wavelengths.

The Vlasov negative mass is pure numerics. It stays at roundoff until
nonlinear filamentation outruns the v grid, and refining v alone does not
delay that, so it serves as the resolution indicator. Momentum is conserved
only up to the Nyquist/periodic-v truncation once the dynamics is nonlinear.
A growth-rate slope fitted on a finite window keeps a residual transient, so
the root derivative is the reference. All errors in this part are indicators.

## Limits

- No rigorous enclosure for the Lindhard quadrature (singular integrands) or
  for the Wigner run, and no finite-basis residual bound for Wigner-Poisson.
- No static local-field correction and no interacting RPA/HF comparison.
- The quadrature and linear propagation terms are indicators. Strict tail
  arithmetic alone does not certify the full response.
