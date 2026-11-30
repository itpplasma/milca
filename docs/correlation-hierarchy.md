# Classical correlation hierarchy of the 3D OCP (H1a)

Classical part of campaign item H1 ([hierarchy-campaign.md](hierarchy-campaign.md)).
Reported intervals are statistical: one standard error from autocorrelation,
batch means or a jackknife over batches.

## Model and units

Classical one-component plasma (OCP): electrons, a uniform neutralizing
background and the bare Coulomb interaction in a periodic cube with tin-foil
Ewald sums. Wigner-Seitz units: `a = 1`, `e^2/(4 pi eps0) = 1`,
`n = 3/(4 pi)`, `L = (4 pi N/3)^(1/3)` and `beta = Gamma`, so
`beta v(r) = Gamma/r`. The Debye wavenumber is `kappa a = sqrt(3 Gamma)`
(scales from `milca_species`, generated leaf `ch_debye_wavenumber`). The
fluid range ends at freezing near Gamma = 175.

## Sampling

- Canonical Metropolis Monte Carlo (`src/classical/ocp_monte_carlo.f90`) with
  single-particle moves uniform in `[-d, d]^3`. The energy is the Ewald sum of
  `milca_coulomb_leaves` with parameters from `milca_ewald` at
  `real_cutoff = 0`: minimum-image real space, where every omitted image is at
  least `L/2` away and the shell bound covers it. The reciprocal sum runs over
  the cube `0 < |n|_inf <= nk`. A move costs O(N) for the real-space
  difference plus O(modes) to update `rho_k`. The energy change is exact for
  the truncated Hamiltonian.
- The same sampler serves the H1b finite-N cell (`mc_setup_cell`: general
  units, a real image cube for small N and the `milca_pair_law` Kelbg/Pauli
  addition, [quantum-classical-correlations.md](quantum-classical-correlations.md)).
- The step is tuned towards 40% acceptance during the first half of
  equilibration only. Per-chain diagnostics: equilibration trace, acceptance,
  integrated autocorrelation time `tau` (Sokal window), effective sample size
  and the drift of the incremental energy against a full recompute.
- Finite size: linear extrapolation of `u` in 1/N.
- Independent method: molecular dynamics from `milca_ocp` (PME,
  encounter-resolved splitting), isokinetic thermostat during equilibration
  only, NVE production. At the default OCP step MD fails closed (cluster
  check) at Gamma = 1, because the step defaults target `Lambda >> 1`. A
  quarter of the default step is used.

## Definitions

Normalized distributions `g2(r)` and `g3(r12, r13, r23)`, with
`h_ij = g2(r_ij) - 1`. Histograms are normalized by `N(N-1)/V^2` and
`N(N-1)(N-2)/V^3`. Because `S(0) = 0` for the OCP, the leading canonical 1/N
correction is this normalization alone, so the reported quantities are
`g2 (N-1)/N` and `g3 (N-1)(N-2)/N^2`. The raw `g2` tends to `1 + 1/N` at
large r, and omitting the correction biases the g2-route energy by order 10%
at N = 200, Gamma = 10.

- Kirkwood product `K = g12 g13 g23`. Cumulant-truncation reference
  `P = 1 + h12 + h13 + h23`.
- Connected triplet cumulant:
  `g3 = 1 + sum h + sum h h + h12 h13 h23 + c3`, that is,
  `c3 = g3 - K = K delta_K`.
- Kirkwood superposition defect `delta_K = g3/K - 1`.
- Ursell (BBGKY density) cumulant `U3 = g3 - P`, the part dropped by a
  hierarchy truncated after `g_2`.
- Reducible pair-product part `K - P`.
- Bin averages: g3 is averaged over the exact ideal measure
  `d3r2 d3r3 = 8 pi^2 r12 r13 r23 dr12 dr13 dr23` on the triangle domain.
  K and P are averaged over the same measure, so `c3` and `U3` carry no
  first-order binning bias. Bins have width 0.2a, and all sides are < 3a.
- Sizes:
  - `||h2||^2 = n int_{r<3a} h^2 d3r`;
  - `||X||^2 = n^2 int int_D X^2 d3r2 d3r3`, with D the triplet domain
    (all sides < 3a), for `X = c3, U3, K - P`;
  - rms defect `[int K V delta_K^2 / int K V]^(1/2)` over bins with
    `K > 1e-3`.

  Squared sizes are jackknife bias-corrected, which removes the
  `O(1/samples)` noise bias. A size is resolved when it exceeds twice its
  standard error. Otherwise only an upper limit is shown.
- Discretization indicators, reported apart from the statistical error:
  - triplet measure quadrature: 32 midpoint points per side in r12, r13,
    with r23 clipped exactly to the triangle range. A coarse rule (8 points)
    produces a spurious floor in `||c3||^2`.
  - resolution: `||c3||` from the same counts merged into 0.6a bins
    (`c3_sq_coarse`).
  - core sensitivity: sizes with all sides >= 0.4a (`*_outer`).

## YBG closures

The first YBG (BBGKY equilibrium) equation for the OCP, with the background
force included, reads

`-dw/dR = beta F(R) + n int beta F(r13) . R-hat [g3/g2 - 1] d3r3`,
`g2 = exp(-w)`.

Closures:

- (a) Exact. The right side equals the conditional mean total force
  `<F_1 . R-hat | r12 = R>` in the periodic box, sampled directly from the
  Ewald forces without binning g3. Bins with fewer than 20 pair samples are
  excluded.
- (b) Kirkwood (`c3 = 0`). The integral becomes
  `n int F(r13) g13 h23 d3r3`.
- (c) First order (`g3/g2 -> 1 + h13 + h23`). The integral becomes
  `n int F(r13) h23 d3r3`, the mean field of the screening cloud of
  particle 2. This is the Debye/Poisson-Boltzmann level and agrees with
  `U3 = 0` to first order in h. The strict `U3 = 0` form divides by `g12` and
  diverges where `g12 -> 0`.

The closures take the MC `g2` as input (one-shot, not self-consistent).
Before use, `h` is shifted on `r > L/4` so that it satisfies perfect
screening, `n int h = -1`, because a non-neutral hole produces a spurious
far-field force. The shift is reported as `neutral_mc + 1`. The integrals
use a midpoint rule in s and 32-point Gauss-Legendre in `mu` (leaf
`ch_ybg_force_moment`), with `w(L/2) = 0`. Outputs per closure:

- `||g - g_MC||` (n-weighted L2 over r < L/2) and the max norm;
- excess energy `beta u = int 2 pi n r^2 beta v h dr` (leaf
  `ch_excess_energy_density`) plus an HNC tail beyond `L/2`;
- Stillinger-Lovett moment `n int r^2 h d3r kappa^2/6 -> -1`.

Reduced models:

- HNC (`src/classical/ocp_hnc.f90`): Ornstein-Zernike with the Ng (1974)
  Ewald split of the Coulomb tail, a DST-I through the FortNum FFT and damped
  Picard iteration. Kernels are generated leaves.
- Debye-Hueckel `exp(-Gamma e^{-kappa r}/r)` and its linearization.

## Closure limits

- The exact-force YBG route reproduces the histogram g2 at the noise level.
  It checks the conditional-force estimator and the periodic YBG identity.
- The first-order (mean-field) closure fails from Gamma ~ 1. It over-counts
  the ion-sphere attraction and produces a spurious contact peak.
- Kirkwood holds to Gamma ~ 1. Its error follows the superposition-connected
  force `n int F(r13) c3/g12`, which is divided by small g12 and
  exponentiated, so three-body correlation controls the pair structure
  through the YBG route from Gamma of a few on. The self-consistent HNC stays
  accurate in u across the fluid range.
- The Ursell cumulant `U3` is as large as the pair products at every Gamma.
  `c3` grows faster than them but stays small against them in the fluid
  range.
- The Stillinger-Lovett moment carries an r^4 weight and is noise-dominated
  beyond Gamma = 1.

## Derivatives

`du/dGamma` uses the canonical fluctuation identity
`d<beta U>/dGamma = <U> - Gamma Var(U)`, an equation-level derivative of the
sampled measure (leaf `ch_energy_fluctuation_derivative`). The oracle is the
generated JVP of the literature fit. All generated leaves carry JVP/VJP.

## Oracles (CTest `correlation_hierarchy_h1a_oracles`)

- The MC Ewald energy against the tiled direct Ewald sum of `milca_nbody`
  (different alpha, real cutoff 2), within the truncation bound. The
  incremental energy after sweeps against a full recompute. MC forces against
  central differences.
- The N = 2 Metropolis chain: `<U>` against direct quadrature of the
  periodic pair Boltzmann factor.
- The triplet bin measure against the analytic two-ball overlap integral.
  Ideal gas: `g3 = 1` within statistics and K = P = 1.
- The first-order YBG closure with `h = A exp(-r^2)` against the analytic
  Gaussian-cloud force.
- HNC against the Caillol-Gilles values at Gamma = 0.1 and 1 (-0.0256885,
  -0.570455) and the Ortner value at Gamma = 0.01. The DST against a direct
  sine sum.
- The AR(1) autocorrelation time against its exact value. The JVP leaf of
  the literature-fit derivative against finite differences. The Debye leaves
  against their closed forms.

## Literature

- Potekhin & Chabrier, Phys. Rev. E 62, 8554 (2000): u_ex fit of Caillol
  (1999) and earlier MC data (generated leaf `ch_ocp_energy_fit`, whose JVP
  is the derivative oracle).
- Caillol, J. Chem. Phys. 111, 6538 (1999); Caillol & Gilles (HNC);
  Demyanov & Levashov, arXiv:2509.02390 (2025): tabulated MC u_ex
  (Gamma = 0.1: -0.0256975(35); 1: -0.571414(24); 10: -7.998170(16)) and HNC
  reference values.
- Ng, J. Chem. Phys. 61, 2680 (1974): HNC long-range renormalization.
