# Microscopic quantum experiments and validation

Plan for microscopic quantum cases that measure the approximations used to
reach larger systems. The classical counterpart is
[microscopic-many-body.md](microscopic-many-body.md#microscopic-teaching-and-verification-cases).

## Physical parent and comparisons

The parent is the antisymmetric finite-N Schroedinger equation or density
operator for spin-1/2 electrons with unscreened Coulomb interactions. Isolated
encounters serve scattering. Neutralized periodic 3D cells serve electron
gases. Every case declares mass, charge, hbar, preparation, spin sector,
geometry, background and boundary conditions, taken from the shared
species/unit record and the single symbolic Coulomb source
(`gen/milca_symbolic_physics.f90`). Nuclear motion, when present, is classical
or prescribed. Nonrelativistic electrostatics is the controlled domain. v/c,
x_F and the omitted electromagnetic physics are recorded, and QED is outside
the scope. No screened potential is inserted to demonstrate screening.

A microscopic quantum reference evolves the interacting state. Hartree, HF,
wave-packet, Wigner and fluid closures are separately identified
approximations. A classical finite-N ensemble is a different physical model:
its difference from quantum mechanics is the phenomenon being shown, not the
quantum solver's numerical error. Classical and quantum runs use the same
physical parameters and disturbance. For unexchanged Gaussian preparations
the positive initial Wigner law supplies the classical ensemble. For
antisymmetrized or degenerate thermal states the preparation difference is
recorded.

Bulk degeneracy and encounter diffraction answer different questions.
Degeneracy compares k_B T with E_F, or the density with the thermal
wavelength. Diffraction in one encounter compares the packet scale with the
spatial variation of the Coulomb field, measured by the Sommerfeld parameter
eta = g/(hbar v). High temperature makes encounters more quantum, not less:
at 10 keV the reduced thermal wavelength hbar/sqrt(m_e k_B T) is about
2.76 pm and the Landau length e^2/(4 pi eps0 k_B T) about 0.144 pm, while a
tokamak plasma is far from bulk degenerate. Other wavelength conventions
change these factors. A discussion of this short-range regime is
[Alharbi et al., PTEP 2026, 023J01](https://doi.org/10.1093/ptep/ptaf188).
Its mean-field model is not a reference for the finite-N cases here.

## Cases

Gate IDs QG0--QG8 are the plan names, Q/C/H IDs the case names.

| Gate | Case | Document |
|---|---|---|
| QG0 | Q0 periodic opposite-spin pair quench in an exact finite plane-wave sector | [quantum-reference-gallery.md](quantum-reference-gallery.md), [classical-pair.md](classical-pair.md) |
| QG0 | Finite-basis evolution residual bound (FortNum `fortnum_ode_residual_certificate`) | [quantum-evolution.md](quantum-evolution.md) |
| QG1 | Q1 two-body encounter in the relative coordinate, partial waves on a GLL FEM-DVR, product/singlet/triplet and classical ensemble; Q1b Rydberg packet | [coulomb-encounter.md](coulomb-encounter.md) |
| QG2/QG5 | Q2 Gaussian packet models M2--M4 (WPMD, two-determinant, relative TDVP, vMCG) against Q1 | [packet-models.md](packet-models.md) |
| QG3 | Q3 finite-N ideal fermions: canonical sums, exchange hole, density matrix, box EOS | [fermion-ensemble.md](fermion-ensemble.md) |
| QG4 | Q4 interacting N = 2--4 jellium cell, sector Lanczos, 1/2/3-RDMs, weak-kick evolution | [jellium-cell.md](jellium-cell.md) |
| QG5 | Q5 Hartree, RHF/UHF, Mermin, static TDHF/TDH in the Q4 basis | [mean-field-cell.md](mean-field-cell.md) |
| QG6 | Classical test-electron plasma with promotion of close quantum encounters to an l-local ring kernel | [hybrid-encounter.md](hybrid-encounter.md) |
| QG7 | Q7 Debye -> finite-T Fermi/Thomas--Fermi -> Lindhard static screening; 1X1V Wigner--Poisson -> Vlasov | [screening-wigner.md](screening-wigner.md) |
| QG8 | Q8 relativistic ideal Fermi EOS; nonrelativistic finite-T Fermi gas | [fermi-gas.md](fermi-gas.md) |
| H1b | Matched quantum-classical finite-N correlation map against (Gamma, Theta) | [quantum-classical-correlations.md](quantum-classical-correlations.md) |

## Physics lessons

**Visible encounter quantum structure comes from exchange.** Singlet and
triplet relative densities show standing-wave fringes in the encounter region,
spaced wider than lambda/2 = pi/k near the turning point where the local
wavelength grows, and the triplet nodal plane z = 0. The distinguishable (spin-unresolved)
density shows no fringes and agrees with the classical ensemble except for a
tunnelling tail inside the turning radius. Outgoing singlet/triplet angular
bins follow the plane-wave Mott oscillation cos(eta ln tan^2(theta/2)). A
quantum correction to a classical encounter picture is first an exchange
correction, then diffraction at eta <~ 1.

**Gaussian packet models fail for eta >= 1.** Exchange inside WPMD dynamics
has no effect because the parity images never overlap, so these models cannot
produce the Mott interference. For eta >= 3 the classical Wigner ensemble is
more accurate than the best packet model. Packet methods are admitted only for
eta < 1. Above that, a classical trajectory with a quantum encounter kernel is
cheaper and more accurate.

**The quantum Coulomb logarithm correction is universal.** Quantum minus
classical ln Lambda equals ln eta - Re psi(1 + i eta) for both a sharp cut
and Yukawa screening. The Yukawa-minus-cut offset ln 2 - 1/2 - gamma is the
same classically and quantum mechanically. The l-local ring kernel
chi_l = 2 atan(eta/(l+1)) is exact for momentum transfer and has a 10.6%
second-moment defect at eta << 1. Unpolarized exchange adds -ln 2/2 at
eta << 1. Plain Maxwellian velocity draws in collision Monte Carlo have
infinite variance, and naive velocity rotation at the detection sphere double
counts.

**Open-shell Hartree--Fock breaks translation symmetry.** For N = 3, 4 in the
jellium cell the UHF minima break translation symmetry and are non-aufbau. The
plane-wave determinant is a saddle, so the Temple bound does not apply. Static
TDHF tracks the exact N = 2 static response, while RPA overscreens. Mermin
thermal energies are dominated by the grand-canonical orbital ensemble. A
mean-field reference therefore reports its symmetry and ensemble, and
finite-cell comparisons need a canonical or thermodynamic-limit reference.

**Three-body cumulants are not small in the quantum cell.** The ratio
|lambda3|/|Gamma3| of the connected three-body RDM to the full three-body RDM
grows with r_s and, for N = 4, is dominated by multiplet mixing. A quantum
BBGKY closure at the pair level is an approximation to be measured.

**Quantum corrections to pair correlations are diffraction-dominated when
cold.** Outside the thermal wavelength the quantum-classical pair difference
is small. The ideal exchange part depends on Theta only, and for Theta <= 1
the opposite-spin (pure diffraction) channel dominates. Quantum
delocalization suppresses the connected three-body moment below its classical
value. The Wigner--Kirkwood hbar^2 plus exchange predictor fails at
Theta = 0.5. The Kelbg potential is a good reduced model at Theta = 0.5 for
r_s <= 2, and a spin-averaged Pauli term helps only at high Theta. Finite-N
three-body values are not thermodynamic-limit quantities.

**Smaller lessons.** The alternating power-sum recursion for canonical
fermion sums cancels catastrophically when cold, so the subtraction-free
recursion is used. Wigner--Poisson converges to Vlasov as O(hbar^2). The
finite-size energy of ideal fermions behaves as e_N - e_TL ~ 1/N.

## Position relative to quantum many-body practice

Exact diagonalization of N = 2--4 electrons in 19--27 plane-wave orbitals is
far below established electron-gas methods in particle number and basis size:

- diffusion Monte Carlo ground states for 54--250+ electrons (fixed node);
- full configuration interaction quantum Monte Carlo and coupled cluster for
  up to 54 electrons in thousands of plane waves, with basis extrapolation
  (Shepherd et al. 2012);
- neural-network wavefunctions for the homogeneous electron gas up to
  N = 128 (Cassella et al. 2023; Pescia et al. 2024);
- restricted, permutation-blocking and configuration path-integral Monte
  Carlo for the warm dense electron gas, with an ab initio
  exchange-correlation free-energy fit accurate to about 0.3%
  (Brown et al. 2013; Groth et al. 2017; Dornheim, Groth and Bonitz 2018);
- nonequilibrium Green functions in the time-linear G1--G2 form, a quantum
  BBGKY-type scheme with second-Born, GW and T-matrix closures
  (Schlünzen, Joost and Bonitz 2020).

The cell energies and response values here are not thermodynamic-limit
electron-gas references. Their purpose is:

1. matched classical and quantum calculations at identical N, cell,
   background, density, temperature and estimators, so the difference is
   attributable to hbar and splits into exchange, diffraction and
   interaction parts;
2. full one-, two- and three-body reduced density matrices and connected
   three-body cumulants with the same definitions in the classical and
   quantum cells, which is the quantity a pair-level truncation omits;
3. one foundation from classical particles through Vlasov, Wigner, mean field
   and exact finite-basis quantum mechanics, so reductions are tested against
   their parents.

Thermodynamic-limit references come from the literature above. The G1--G2
scheme is the external comparison for the quantum BBGKY step. The measured
three-body cumulants test its closures. Larger native quantum cells require
an orbital or Green-function method or a pinned external provider. Exact
diagonalization does not scale beyond about N = 4--6.

### Plasma-specific features

- **Degeneracy and encounter diffraction are independent.** Electron-gas work
  is organized by Theta = T/T_F and r_s. A hot fusion plasma has Theta of
  order 1e5--1e6 and Gamma of order 1e-5, yet its close encounters have
  eta = e^2/(4 pi eps0 hbar v) << 1: diffraction, not the classical 90-degree
  distance, sets the minimum impact parameter. Quantum mechanics then enters
  locally in rare binary encounters inside a classical collective bulk. The
  correction ln(eta) - Re psi(1 + i eta) and the hybrid encounters (QG6)
  address this regime. Dimensionally continued collision coefficients for it
  are given by Brown, Preston and Singleton (2005).
- **The correlation hierarchy has a small parameter at weak coupling.**
  With Lambda = n lambda_D^3 of order 1e7--1e9 in fusion conditions, pair
  correlations scale as 1/Lambda and pair-level truncation (Landau,
  Lenard--Balescu) is a controlled expansion. Warm dense and strongly coupled
  plasmas have no such parameter, and the Kirkwood superposition fails from
  Gamma of order 10. The relevant quantity is the closure error as a function
  of (Gamma, Theta, eta), which the matched maps measure and the adaptive
  correlation-order switch consumes.
- **Several species, attraction and nonequilibrium.** Real plasmas contain
  mobile, usually classical ions and electron-ion attraction with bound
  states and classical collapse, which jellium removes. The targets are
  collision operators, relaxation, response and transport rather than
  ground-state or equation-of-state accuracy.
- **Scale separation.** A fusion Debye sphere holds about 1e8 particles. The
  microscopic plasma itself is never simulated. Asymptotic reductions are
  validated on reduced-Lambda scans and local encounter references, and their
  model errors are carried upward.

## Remaining plan

Model-level derivations connecting these cases are planned in
[the theory map](theory-map.md). The direction is the quantum BBGKY/cumulant
hierarchy with adaptive correlation-order and classical/quantum switching
([adaptive-multiscale-uq.md](adaptive-multiscale-uq.md)). In order:

1. **Closures beyond the first YBG equation.** Self-consistent BGY--Kirkwood
   and the second YBG equation for g3, measured against the H1a Monte Carlo
   g2/g3. c3 resolution near contact.
2. **Basis-converged N = 3 reference.** Extend the three-electron cell to
   plane-wave cutoffs |n|^2 <= 4..6 (about 5e4 to 7e5 states) with total-spin
   symmetry, extrapolate in the cutoff with the known cusp tail, and publish
   the connected three-body cumulant with its error. N = 4 follows only with
   spin and point-group reduction and a faster ensemble RDM routine.
3. **Quantum BBGKY with measured cumulants.** The first RDM equation with the
   Q4 two-RDM, then pair-level cumulant truncations, compared against the Q4
   kick dynamics and the H1b map. Report the omitted lambda3 effect as a
   model-defect indicator. Compare closures with the G1--G2 scheme
   (second-Born, GW, T-matrix).
4. **Thermodynamic-limit references.** Finite-size and ensemble corrections
   of Q4/Q5 against PIMC/literature data for the uniform electron gas and the
   OCP, with canonical versus grand-canonical comparisons stated.
5. **Lindhard with local-field corrections.** Static LFC and an interacting
   RPA/HF comparison against the Q4 response, with a rigorous Lindhard
   quadrature enclosure where affordable.
6. **Collision kernels against the literature and in a production
   operator.** (a) Literature oracles: the NRL two-branch electron Coulomb
   logarithm, the Bloch identity
   psi(1) - Re psi(1 + i eta) = -eta^2 sum 1/(n(n^2+eta^2)), and the
   Gericke--Murillo--Schlanges and Brown--Preston--Singleton logarithms and
   stopping numbers. (b) The quantum-corrected logarithm in a production
   Landau/Rosenbluth operator, then Lenard--Balescu with dynamic screening,
   cross-checked against the C4 microscopic plasma. (c) Attractive
   electron-ion scattering with Z > 1 (validated against the Q1b continuum,
   Barkas-type asymmetry beyond leading order). (d) Exchange in the hybrid
   collision Monte Carlo. (e) Magnetized collisions when the gyroradius is
   below lambda_D. (f) Larger Lambda scans.
7. **Scalable packets only where validated.** Packet or orbital methods for
   100--10000 electrons only in regimes where Q2-type comparisons pass for the
   named observable, otherwise classical trajectories with quantum kernels.
8. **Adaptive switching.** Correlation-order and quantum promotion
   indicators (eta, Theta, c3 size, Kirkwood defect, lambda3 ratio) with
   lift/projection and interface-defect estimates, first in the QG6 setting.

Generic pieces go upstream: Gauss--Lobatto and Legendre rules are in FortNum.
The Z function, digamma/Riccati--Bessel, graded Gauss rules and series
statistics are FortNum candidates. Packet models need FortSym complex code
generation.

## Error estimates

Every requested observable, including correlations and gradients, has a
scale, an absolute floor and a default target of about 1% of that scale.
Roundoff in evaluating the bound receives a small fraction of the radius. A 1%
observable does not require a 1% full-state error, and a small diagnostic
residual alone does not imply it. Inexpensive indicators run continuously and
complete deterministic checks run at final and checkpoint observables.
Separate budgets cover numerical evolution,
spatial/orbital and domain truncation, Hamiltonian/force evaluation,
representation transfer, physical model reduction, input uncertainty and
sampling. Deterministic contributions combine by the triangle inequality.
Statistical intervals carry their sampling law and dependence assumptions.
Classical ensemble realizations, not individual correlated particles or
frames, are the sampling units.

For a normalized approximate wavefunction psi_tilde in the domain of the full
self-adjoint H, the residual is r = i hbar d_t psi_tilde - H psi_tilde.
Unitary stability gives

\[
e(t)\le e(0)+\hbar^{-1}\int_0^t\|r(s)\|\,ds,
\qquad
|\Delta\langle A\rangle|\le2\|A\|e(t)
\]

for bounded A and normalized states. The bound needs enclosed residual
integration and reconstruction, including singular Coulomb and omitted basis
components. Finite-basis residuals bound only the finite-basis error.
Unbounded energy or pointwise density needs additional regularity or moment
estimates, while integrated probability bins are bounded observables. The
Duhamel integral grows with the number of phase cycles while the true
distance saturates, so for packet models at eta = 10 it exceeds the trivial
bound 2. Goal-specific estimators are needed there.

An auxiliary DFT or HF residual bounds its own equation, not the interacting
many-electron parent. Q5 therefore evaluates the HF determinant in the parent
basis. Thermal-state errors use spectral/partition bounds or density-operator
estimates, not the pure-state formula. Small-system calibration does not
prove a large-system error bound, and two resolutions or agreement between
closures do not prove a remainder. Missing terms and failed bounds are
reported instead of a complete band. Production promotion requires the
declared numerical bound and the model applicability gate to close.

## Sensitivities and cost comparison

Parameter sensitivities cover impact parameter, packet width, coupling,
density or temperature where smooth. Spin choices, basis changes and
promotion events are discrete, so their derivatives are declared or marked
unavailable. Cost comparisons separate solve, error estimation, derivatives,
preparation and reuse, sampling and rendering, and compare models at matched
observable accuracy.

## Figure conventions

Spatial projections integrate the omitted coordinate. A slice states its own
normalization (Q1 normalizes each spin sector by its norm on the y = 0 slice).
Quantum density is probability, not trajectories. Classical plots state the
ensemble size and the role of each displayed realization. Conditional
densities state their conditioning bin and normalization. Comparisons use
equal scales and a shared clock. Model and statistical bands are styled
separately, and probability heatmaps carry bin or projection bounds.

## Primary references

- [Svensson et al.](https://arxiv.org/abs/2211.08560): restricted Gaussian
  trajectories, approximate Pauli interactions and near-linear scaling.
- [Angermeier and White](https://arxiv.org/abs/2104.03441): distinct
  packet-shape, exchange and correlation approximation errors.
- [Chabrier and Potekhin](https://arxiv.org/abs/physics/9807042):
  electron-ion thermodynamics from classical to degenerate regimes.
- [White](https://arxiv.org/abs/2410.23599): dynamical response limitations
  of an orbital-free density approximation.
- [Babbush et al., Phys. Rev. X 8, 011044](https://doi.org/10.1103/PhysRevX.8.011044):
  plane-wave electronic Hamiltonians.
- [Shepherd, Booth, Grüneis and Alavi, Phys. Rev. B 85, 081103(R) (2012)](https://doi.org/10.1103/PhysRevB.85.081103):
  full configuration interaction quantum Monte Carlo for the 54-electron gas.
- [Cassella et al., Phys. Rev. Lett. 130, 036401 (2023)](https://doi.org/10.1103/PhysRevLett.130.036401):
  fermionic neural-network wavefunctions for the electron gas.
- [Pescia et al., Phys. Rev. B (2024), arXiv:2305.07240](https://arxiv.org/abs/2305.07240):
  message-passing neural quantum states up to N = 128.
- [Brown, Clark, DuBois and Ceperley, Phys. Rev. Lett. 110, 146405 (2013)](https://doi.org/10.1103/PhysRevLett.110.146405):
  restricted path-integral Monte Carlo of the warm dense electron gas.
- [Groth et al., Phys. Rev. Lett. 119, 135001 (2017)](https://doi.org/10.1103/PhysRevLett.119.135001):
  ab initio exchange-correlation free energy of the warm dense electron gas.
- [Dornheim, Groth and Bonitz, Phys. Rep. 744, 1 (2018), arXiv:1801.05783](https://arxiv.org/abs/1801.05783):
  review of the uniform electron gas at warm dense matter conditions.
- [Schlünzen, Joost and Bonitz, Phys. Rev. Lett. 124, 076601 (2020)](https://doi.org/10.1103/PhysRevLett.124.076601):
  time-linear G1--G2 nonequilibrium Green-function scheme.
- [Brown, Preston and Singleton, Phys. Rep. 410, 237 (2005), arXiv:physics/0501084](https://arxiv.org/abs/physics/0501084):
  charged-particle stopping and Fokker--Planck coefficients without cutoffs.
