# Quantum versus classical finite-N correlations

## Question and setting

Diffraction, exchange and degeneracy change pair and three-body correlations
relative to the classical parent with the same N, periodic cube, uniform
neutralizing background, density and temperature. Electrons only, atomic units,
`r_s`, `Theta = kT/E_F` and `Gamma = g/(a kT)` from `milca_species`
(`a = r_s`). Then `Gamma = r_s/(1.8416 Theta)`, and the thermal wavelength
`lambda_T = (2 pi hbar^2/(m kT))^(1/2)` gives `lambda_T/a = 1.847 Theta^(-1/2)`,
a function of `Theta` alone.

## Models

- Classical parent (`src/classical/classical_cell.f90`): N point electrons with
  the shared Ewald energy (`milca_nbody`/`milca_ewald`). The energy is pairwise
  additive with the zero-mean Ewald pair potential `u` (Fourier `Q = 0`
  removed, as in the quantum Hamiltonian). Spin does not enter the classical
  Boltzmann weight. Spin labels are spectators, and a pair has equal spins
  with probability 1/2.
  - N = 2: the centre of mass integrates out. `p(d) = exp(-beta u(d))/Z` on
    the torus is integrated by the periodic midpoint rule (Z, Fourier
    moments) and by spherical Gauss rules (shell bins).
  - N = 3, 4: canonical Metropolis Monte Carlo with single-particle moves in
    the shared periodic-cell sampler (`src/classical/ocp_monte_carlo.f90`,
    `mc_setup_cell`: incremental Ewald with a real image cube chosen by the
    `milca_ewald` cost model). The Kelbg and Kelbg+Pauli laws are a declared
    short-range addition (`src/pairs/pair_law.f90`) on top of the Ewald Coulomb
    energy. Intervals are batch-means statistical errors
    (`milca_series_statistics`), never certified. The N = 2 quadrature with
    the independent two-body `milca_nbody` pair potential is the sampler's
    oracle.
- Exact quantum N = 2 (`src/quantum/quantum_pair_cell.f90`): centre of mass and
  relative coordinate separate exactly on the torus. The relative wave
  function is periodic or antiperiodic per axis according to the parity of
  the centre-of-mass momentum component (twist classes t = 0..3). Even and odd
  relative parity correspond to singlet and triplet. All eigenstates of the
  relative plane-wave basis `|kv|^2 <= kmax2` (units `pi/L`) are kept, with
  `kmax2` chosen so the cutoff kinetic energy is at least `tau kT` at the
  largest Theta (tau = 36). The cutoff indicator repeats the calculation with
  tau = 25.
- Many-electron cell for N = 3, 4 (`milca_jellium_cell`): every `(S_z, K)`
  sector is diagonalized densely (`jellium_full_spectrum`), so the canonical
  ensemble has no thermal truncation. The plane-wave cutoff (`|n|^2 <= c`) is
  the limiting approximation.
- Ideal fermions: `milca_fermion_ensemble` with fixed-N_sigma states, combined
  over all `S_z` with weights `Z_{N_up} Z_{N-N_up}`. The many-electron cell at
  coupling 0 is the ideal reference for three-body moments.

## Common estimators

Both mechanics use the same diagonal (position-space) quantities, which are
phase-space free and so mean the same thing classically and quantum
mechanically.

- Spin-summed shell-averaged pair function on equal shells inside
  `|r| < L/2`: `g_b = V/(N(N-1)) <sum_{i/=j} 1_b(r_ij)>/V_b`. Quantum spin
  channels `g_same`, `g_opp` use the normalization `2 (N/2)^2`. With spin-blind
  labels the classical channels are `g (N-1)/N`.
- Diagonal Fourier moments on `S = {Q = 2 pi n/L : 1 <= |n|^2 <= 3}`
  (26 vectors): `f2(Q) = <sum_{i/=j} e^{iQ.(x_i-x_j)}>/(N(N-1))` and
  `f3(Q1,Q2) = <sum_{i,j,k distinct} e^{i(Q1.x_i+Q2.x_j+Q3.x_k)}>/(N(N-1)(N-2))`
  with `Q3 = -Q1-Q2` in S (all ordered triples). For a homogeneous state at
  nonzero Q these are the Fourier coefficients of the Ursell (connected) pair
  and triplet cumulants of the diagonal densities. The norms are
  `c2 = rms_S f2` and `c3 = rms f3`. Classical Monte Carlo norms carry a
  jackknife bias correction. Quantum `f2`, `f3` come from the ensemble 2-RDM
  and the per-state 3-RDM entries. The quantum RDM cumulant `lambda3` removes
  the ideal exchange part and is a different quantity.
- Difference norm: `||Delta|| = (sum_b V_b Delta_b^2 / sum_b V_b)^(1/2)`.

## Decomposition

- total `Delta = g_q - g_cl`,
- (a) ideal part `g_{q,id} - 1`: exchange and degeneracy without interaction
  (the classical ideal finite-N gas has `g = 1` exactly),
- (b) interaction-induced part `(g_q - g_{q,id}) - (g_cl - 1)`: diffraction
  of the Coulomb hole plus interaction-exchange cross terms,
- (c) channels `g_same,q - g_cl/2` (exchange and diffraction) and
  `g_opp,q - g_cl/2` (diffraction only, N = 2 normalization).

## Semiclassical predictors

Generated leaves are in `gen/gen_quantum_classical.f90`.

- Wigner--Kirkwood (WK), leading order in hbar^2. Expanding the N-body Slater
  sum gives the configuration weight
  `w = 1 - (hbar beta)^2/(12 m) sum_i lap_i U + hbar^2 beta^3/(24 m) sum_i |grad_i U|^2`,
  with error O(beta^4) against the exact harmonic-oscillator density. For
  N = 2 it reduces to the relative coordinate with reduced mass `m/2`. With
  the Ewald potential, `lap_i U = 4 pi g (N-1)/V` away from contact, which is
  constant and cancels. The delta-function contact term multiplies
  `exp(-beta u) = 0`. The correction is therefore carried by the force term
  alone.
- Leading exchange: identical spin-1/2 pairs have equal spins with
  probability 1/2. The ideal same-spin factor is `1 - X(r)`,
  `X = sum_images exp(-|r + nL|^2/lambda^2)`, `lambda = hbar/(m kT)^(1/2)`, so
  the spin-averaged weight is `1 - sum_pairs X/2`.
- Predictor `g_pred` = classical ensemble reweighted by `w * (1 - sum X/2)`.
  The efficiency index is `||g_pred - g_cl|| / ||g_q - g_cl||` and the
  residual `||g_pred - g_q|| / ||g_q - g_cl||`.
- Kelbg potential `u_K = g [1 - exp(-x^2) + sqrt(pi) x erfc(x)]/r`,
  `x = r/lambda`, with contact value `sqrt(pi) g/lambda`. It replaces the
  minimum-image Coulomb term, and every other image adds the Gaussian-decaying
  excess. Kelbg+Pauli adds `-kT ln(1 - X/2)` per pair. The model error is
  `||g_model - g_q|| / ||g_cl - g_q||` (1 means no better than classical).

## Validity of the reduced models

- The classical limit is recovered outside the thermal wavelength. Inside,
  the quantum contact value `g_q(0)` stays finite while the classical value
  `exp(-beta u)` vanishes.
- The ideal exchange part depends on Theta only. Where the exchange hole and
  the Coulomb hole overlap, the interaction-exchange cross term is as large as
  either part. The opposite-spin (pure diffraction) channel dominates for
  Theta <= 1, the same-spin channel at high Theta and small r_s.
- Quantum delocalization suppresses the connected three-body moment `c3`
  below its classical value at equal N.
- First-order WK reweighting overshoots near contact, where
  `hbar^2 beta^3 |grad u|^2` is not small. It is useful for
  `lambda_T/a <~ 0.6`, or for strong repulsion with `lambda_T` below the
  Coulomb-hole size, and fails for Theta well below 1. Contact-bin reweighting
  is heavy-tailed in Monte Carlo.
- Kelbg alone omits exchange, which at high temperature is comparable to
  diffraction. The spin-averaged Pauli term of Kelbg+Pauli is wrong at low
  Theta, where the singlet dominates.

## Exact checks

The test `quantum_classical_h1b_oracles` checks:

- the Ewald energy is pairwise additive, independent of splitting parameter
  and cutoffs,
- classical N = 2 Monte Carlo agrees with the quadrature of `exp(-beta u)`
  within its statistical error,
- the classical g depends on Gamma alone,
- the N = 2 relative reduction reproduces the `S_z = 0` two-electron sector
  spectrum of the many-electron cell, and its ideal limit the canonical ideal
  fermions over all `S_z`,
- the WK weight error against the exact harmonic density scales as O(beta^4),
- the Ewald force and the off-contact Laplacian `4 pi g/V` agree with central
  differences,
- the Kelbg potential reaches Coulomb at large `r/lambda` and its contact value
  at 0,
- the diagonal `f2`, `f3` of a Slater determinant equal the brute-force Wick
  sum,
- the dense full-sector spectrum reproduces the block-Lanczos ground state,
- the shared sampler energy equals the independent two-body pair sum.

## Interpretation at tiny N

The cell holds every particle within about one Wigner-Seitz radius of all the
others, and S probes only the three longest wavelengths (`|Q| a` of about 3 to
6). Classical and quantum values share these finite-size constraints, so their
ratio and difference at fixed N measure how strongly diffraction, exchange and
degeneracy reshape the correlations. The absolute `c3`, its N dependence and
any Kirkwood or closure statement are not thermodynamic-limit quantities. The
change between N = 3 and N = 4 is a finite-size indicator, not a correction to
extrapolate.

Thermal values of the many-electron cell are valid only where the ideal
canonical occupation outside the plane-wave cutoff is at most 5 %. The
plane-wave cutoff of the many-electron cell is calibrated on N = 2 against
the exact cell, where the cutoff-to-cutoff change underestimates the true error.
There is no rigorous plane-wave remainder for the Coulomb cusp. The pair-law
addition is the same function in the sampler and in the N = 2 quadrature, so
the quadrature checks sampling and the Ewald part but not the Kelbg/Pauli
definition, which has its own leaf oracle.
