# Microscopic hierarchy campaign

## Goal

One physical foundation for every microscopic case, classical or quantum: the
same species/unit record, Coulomb definitions, splitting integrators,
configuration and result/provenance contract. On it, references quantify as
functions of the plasma parameters (Gamma, Theta, r_s, eta):

1. the size and influence of quantum effects (diffraction, exchange,
   degeneracy) relative to the classical finite-N parent,
2. the size and influence of correlations beyond the pair level
   (three-body cumulants, Kirkwood superposition defect) in classical and
   quantum systems,
3. the error of each reduced model (Gaussian packets, Hartree/HF, Wigner,
   Thomas-Fermi/Lindhard, Debye-Hueckel, Landau/Lenard-Balescu closures)
   against those references.

These references are the building blocks of a later BBGKY/cumulant hierarchy
and of adaptive classical/quantum and correlation-order switching
([adaptive-multiscale-uq.md](adaptive-multiscale-uq.md)).

## Foundation requirements (F)

- F1 species/units (`src/core/species.f90`): one record with charge, mass,
  hbar, Coulomb coupling g = q_i q_j/(4 pi eps0) in declared reduced units and
  an SI map. Physical scales (Bohr radius, Rydberg, Sommerfeld eta, Gamma,
  Theta, r_s, lambda_D, omega_p) are generated from this record, never retyped.
- F2 one Coulomb generator (`gen/gen_coulomb.f90`, symbolic definitions in
  `gen/milca_symbolic_physics.f90`): bare pair potential/force,
  uniform-sphere background, periodic Ewald real/reciprocal/self/background,
  jellium Fourier coefficient, radial partial-wave potential. Primal, JVP/VJP
  and strict interval leaves. All consumers use it.
- F3 one Hamiltonian splitting path (FortNum geometric Strang/KDK,
  `src/pairs/nbody.f90`) for every classical particle case: general N, tiled
  direct sum and Ewald periodic sum (`src/pairs/ewald.f90`, alpha and cutoffs
  from a tolerance with a shell-sum truncation bound), explicit
  encounter-resolved step control, no softening.
- F4 shared generator support (one emit helper, one FortSym revision source).
- F5 namelist configuration and FortIO NetCDF-4/HDF5 results with embedded
  literal/resolved configuration and provenance for every demo.
- F6 the generic Hermite/Bernstein ODE residual certificate lives in FortNum.
- F7 one plot style and one MP4/GIF
  pipeline.

## Case ladder

| ID | Case | Oracle |
|---|---|---|
| C0 | Two-body Rutherford encounter (relative coordinate) | Rutherford orbit, energy/angular momentum |
| C1 | Periodic two-electron quench ensemble | Ewald agreement, energy |
| C2 | Isolated electron cloud in neutralizing sphere | Gauss law, harmonic orbit |
| C3 | Periodic 3D OCP plasma oscillation ([ocp-microscopic.md](ocp-microscopic.md)) | finite-k dielectric response, Landau root |
| C4 | Emergent Debye shielding, Lambda scan | periodic screened Poisson Green function |
| C5 | g(r), S(k), triplet g3, Kirkwood defect vs Gamma | Debye-Hueckel limit, HNC, literature OCP |
| Q0 | Periodic opposite-spin pair quench | finite-basis certificate |
| Q1 | Two-electron Coulomb encounter, partial waves in the relative coordinate, singlet/triplet/classical, eta scan ([coulomb-encounter.md](coulomb-encounter.md)) | Coulomb wave functions, Mott formula, free Gaussian |
| Q1b | Attractive electron-proton Rydberg packet (oscillation, revivals) | hydrogen spectrum, Kepler period |
| Q2 | Gaussian/coherent-sum packet models vs Q1 ([packet-models.md](packet-models.md)) | Q1 reference |
| Q3 | Finite-N ideal fermions: exchange hole, canonical sums ([fermion-ensemble.md](fermion-ensemble.md)) | ideal-gas identities |
| Q4 | Interacting N=2..4 jellium cell, matrix-free Fock evolution, weak perturbation ([jellium-cell.md](jellium-cell.md)) | tiny-basis diagonalization |
| Q5 | Hartree/HF vs Q4 ([mean-field-cell.md](mean-field-cell.md)) | Q4 |
| Q7 | Debye/finite-T Fermi/Thomas-Fermi/Lindhard screening, Wigner -> Vlasov as hbar -> 0 ([screening-wigner.md](screening-wigner.md)) | analytic limits |
| Q8 | Relativistic ideal Fermi EOS | classical/NR/UR/Chandrasekhar limits |
| QG6 | Hybrid classical/quantum encounters ([hybrid-encounter.md](hybrid-encounter.md)) | Rutherford/Mott, ring kernel |
| H1a | Classical correlation map: pair and three-body cumulant size vs Gamma ([correlation-hierarchy.md](correlation-hierarchy.md)) | C5 references |
| H1b | Quantum-classical correlation difference vs (r_s, Theta) ([quantum-classical-correlations.md](quantum-classical-correlations.md)) | Q3, Q4 references |

## Order

1. F1-F4 foundation, F6 in FortNum, F7 plotting.
2. F5 I/O, Q1/Q1b, C3-C4, Q3-Q4.
3. Q2, Q5, Q7, Q8, C5, H1.
4. Regime map synthesis and doc consolidation.

## Open work

- Self-consistent BGY-Kirkwood, the second YBG equation and resolved c3.
- Exchange in the hybrid Monte Carlo of QG6.
- Continuum discretization bound for Q1.
- Rigorous Lindhard/Wigner enclosure for Q7.
- Goal-oriented estimator and regularized enrichment for Q2.
- Low-k-aware equilibration for C3/C4: weakly damped long-wavelength modes are
  not relaxed by a short thermostat phase.
- VJP of the KDK step and of the encounter-split step.
- Landau-rate fit for C3 at larger perturbation or larger ensemble, quiet
  start, jackknife interval of the C4 mean-profile fit.
- Converged Q4 thermal ensembles for N = 3, 4 at Theta = 0.5, Q4 response
  beyond q = (100), and a Q4 cutoff indicator calibrated against N = 2.
- Per-degree scaling of Q3 canonical sums for cold large-N states, which
  exceed the binary64 range.
- Ensemble RDMs for N = 4 at higher Theta and a cusp remainder for H1b.
- F5 in-file groups, generated schema, external-input hashes and hardware
  records.
- One classical sampler for H1a (`ocp_monte_carlo`) and H1b (`classical_cell`).
- Generic pieces move to FortNum: Z function, graded Gauss rules, complex
  digamma, Riccati-Bessel, series statistics. The FortNum upward Legendre-Q
  recurrence loses accuracy for large l near x = 1.

## Physics lessons

- Canonical fermion sums: the alternating power-sum recursion cancels
  catastrophically in the cold limit. The subtraction-free recursion is the
  production path, the alternating one only a cross-check.
- Fixed-step KDK heats a Lambda = 100 OCP through unresolved close encounters.
  The exact C2 near/far split with cluster-substepped near flow removes this.
- Chaos limits trajectory tangents of C3/C4 to a few 1/omega_p. Long-time
  derivatives need ensemble or invariant-measure statements.
- Quantum minus classical Coulomb logarithm equals ln eta - Re psi(1 + i eta)
  for both cut and Yukawa screening. The ring kernel chi_l = 2 atan(eta/(l+1))
  is exact for the momentum-transfer cross section but not for the second
  moment at eta << 1.
- Rate Monte Carlo over a Maxwellian needs velocity importance sampling:
  plain Maxwellian draws give infinite variance. Naive velocity rotation at a
  detection sphere double counts encounters.
- g2/g3 from finite-N canonical samples need the canonical 1/N normalization.
- One-shot YBG with sampled g2: the first-order closure fails from Gamma ~ 1,
  Kirkwood superposition degrades with Gamma and diverges near Gamma 30, HNC
  stays accurate in the energy.
- Open-shell jellium cells (N = 3, 4): UHF minima break translation symmetry,
  the plane-wave determinant is a saddle, and the Temple bound does not apply.
- Mermin finite-T HF differs from the exact canonical cell mainly through the
  grand-canonical orbital ensemble, not the interaction.
- Exchange in WPMD dynamics has no effect without parity-image overlap.
  Gaussian packet models fail at eta >= 3 for r0/sigma = 0.5.
- Wigner-Kirkwood corrections fail at Theta = 0.5. Kelbg is accurate at low T
  but fails at high T.
