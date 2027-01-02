# MILCA roadmap

**This is the only active priority list.** Issues not listed here are
backlog, not instructions to implement. Physics specifications and long-range
scope are in [DESIGN.md](DESIGN.md), [the capability catalogue](docs/capability-catalogue.md),
[the model graph](docs/model-graph.md), and the
[previous detailed milestone plan](https://github.com/itpplasma/milca/blob/94caec95e474bd23640278c5e03b50204943f369/ROADMAP.md).
Each item below names the document that holds its mathematics.

## Mission and division of work

MILCA is the group's fast-moving, independently verifiable **physics and numerics
laboratory**, not a requirement that everyone use one executable. Established
specialized codes (GORILLA, SIMPLE, NEO-2, MARS, BEAMS3D, VMEC++, etc.) are
independent products, competitors, consumers and scientific comparators.
Improve them through focused, independently evidenced upstream PRs. Their
maintainers decide adoption and review. Do not transfer MILCA implementations
into comparator codes just to obtain agreement.

The scientific target is **time and cost to a named observable at matched
physical model, accuracy and uncertainty**, not amount of code, number of
features or raw runtime alone. Keep the group's human effort on physics.

## Current work (ordered by priority)

The order of all magnetohydrodynamic work, with islands and transport, is in the [MHD roadmap](docs/mhd-roadmap.md). The
order of empirical models and of predictions with their error is in the [prediction roadmap](docs/prediction-roadmap.md),
which also divides the work between MILCA, TIAGO and the project repositories.
The [design roadmap](docs/design-roadmap.md) orders both by their use for rating and optimising stellarators and tokamaks.
Its list A comes first after the P0 gates, and its lists D, complete discharges, and E,
design, operation and teaching, run beside it.

The order follows what open-source codes already provide, after the P0 gates:

- **Tier A, no open-source code:** 3D full-MHD Alfvén eigenmodes and their
  kinetic drive with finite orbit width (P1h), steady equilibria with islands
  and stochastic regions from a transport closure (P1i, NN2), global
  gyrokinetic PIC (P1k), and derivatives through all of them.
- **Tier B, open source on CPU only or without derivatives:** island and
  relaxed equilibria (SPEC, SPECTRE, SIESTA), 3D ideal stability
  (TERPSICHORE, DCON), NTV and neoclassical transport (NEO-RT, NEO-2, SFINCS),
  global Vlasov gyrokinetics (GENE-X), resistive MHD (JOREK). MILCA's
  contribution here is speed and derivatives.
- **Tier C, open source on GPU or differentiable:** nested 3D equilibrium
  (DESC, MRX), flux-tube gyrokinetics (GX), drift-wave turbulence. P1b is
  kept to supply certified 3D states to tiers A and B.

Before a GPU port, the speedup potential of each hot kernel is measured on
the RTX PRO 6000 and the M3 Ultra against the multicore CPU, transfers
included. The measurement decides between GPU, CPU and a hybrid, and the
library infrastructure for that kernel is built when it is needed.

Every result is checked four ways, classified as in the
[benchmark atlas](docs/benchmarks.md):

- against a limiting case (class E or A0, with the ordering stated and the
  remainder scaling checked);
- against a second MILCA route, preferably another representation of the same
  model: particles against a continuum, Eulerian against semi-Lagrangian,
  the direct (Eulerian) map against the Lagrangian map;
- against an external code (class X);
- against published results of the same case, including those of codes
  that are not open source.

A second route that shares equations or generated kernels with the first is
correlated evidence, and the comparison states what the two share. Each
limiting case becomes a permanent atlas case.

| Result | Limiting case | Second MILCA route | External code |
|---|---|---|---|
| NN2 steady state (P1i) | ideal map and MRxMHD as χ∥/χ⊥ → ∞, with the island-interior defect scaling with (χ⊥/χ∥)^(1/2); vacuum island width at zero pressure | P1f time evolution relaxing to the same state; the Eulerian (A, chi) state against the Lagrangian map in the nested limit | JOREK relaxing in time to the same state |
| Full-MHD Alfvén modes (P1h A1) | reduced MHD as beta → 0; cylinder and TAE-gap analytic forms; ω → 0 equal to the P1e stability operator | reduced weak form (6) of [alfven](docs/alfven.md) | AE3D, STELLGAP, FAX |
| Kinetic drive (P1h A2) | thin orbits as rho* → 0; axisymmetric NTV at ω = 0 | prescribed-mode Monte Carlo particles (A3) against the action-angle continuum; linear phase of P1k | ALFVEX at zero orbit width, NEO-RT at ω = 0 |
| Gyrokinetics (P1j, P1k) | drift kinetics as k⊥ρ → 0; gyrofluid and gyromoment closures of [moment models](docs/moment-models.md); kinetic MHD for ω ≪ ω_b; ideal MHD Alfvén waves at low beta; analytic slab dispersion | PIC against Vlasov; Eulerian against semi-Lagrangian streaming; linear phase against the P1h A2 drive | GX in the flux tube, GENE-X globally |
| Resistive MHD (P1f) | ideal spectra of P1e as η → 0; tearing scaling with η | steady state of P1i | JOREK |



| Priority | Work package and next gate | Mathematics |
|---|---|---|
| **P0** | **Trustworthy gates:** the initial adaptive NTV mesh of an energy must respect the size limit, and nightly and equilibrium timeout failures are investigated. No accuracy or resource claim is accepted when its gate was bypassed. | [drift kinetics](docs/drift-kinetics.md) |
| **P1h** | **3D Alfvén eigenmodes, unified resonant transport and structure-preserving kinetic-MHD:** bridges P1a resonant transport (omega = 0) and P1e global 3D stability (omega = omega_A) on one structure-preserving FEEC and orbit base. Ordered in four rungs: (A1) 3D shear-Alfvén continua and gap eigenmodes via shift-invert, (A2) 3D orbit-spectrum action-angle response (omega = 0 NTV and omega = omega_A kinetic drive), (A3) prescribed-mode Monte Carlo energy exchange and loss, and (A4) self-consistent structure-preserving 3D FEEC/delta-f PIC hybrid for nonlinear saturation. Goal: an open stellarator energetic-particle Alfvén-eigenmode benchmark built like the ITPA-EP TAE benchmark, on published equilibria and inputs. Verified internally by three-way cross-method checks (action-angle/continuum vs. prescribed-mode Monte Carlo vs. self-consistent PIC/hybrid) and externally against published ITPA-EP TAE results and the open-source comparators STELLGAP, FAX and JOREK with its stellarator model (LGPL-3.0). | [Alfvén and kinetic-MHD](docs/stability-alfven.md), [drift kinetics](docs/drift-kinetics.md) |
| **P1i** | **MHD equilibrium without nested surfaces:** islands, stochastic regions, X-lines and open field lines, fixed and free boundary, as regions of one state (nested map, Beltrami/MRxMHD volumes, NN2 with anisotropic transport closure, vacuum exterior) with one Newton residual, its exact Jacobian and adjoint. Gates E6 to E10 and E12 of the [P1b procedure](#p1b-procedure), small cases first. Time at most that of SPEC, SPECTRE and SIESTA at the same accuracy. Supplies the 3D states of P1e, P1h, P1j and P1k in place of VMEC files. | [specification](docs/equilibrium-roadmap.md#equilibrium-without-nested-surfaces-p1i) |
| **P1k** | **Gyrokinetic particle in cell:** the P1j model with markers, control variates from the neoclassical f0 of P1a/P1d, mixed-variable pullback for the electromagnetic cancellation, FEEC deposition as the transpose of the gather. Same ladder as P1j, each rung checked against P1j. GK4 is the linear part of the P1h A4 gate. | [gyrokinetics](docs/gyrokinetics.md) |
| **P1e** | **Global 3D MHD stability with and without islands:** fixed- and free-boundary stability of 3D equilibria with nested surfaces, islands and stochastic regions that matches or exceeds the published capabilities of CAS3D, CASTOR3D, TERPSICHORE and DCON (unstable global modes, marginal points, stable spectra, wall and vacuum response), with certified errors, derivatives with respect to equilibrium and design parameters, and cost per observable at accepted accuracy as figure of merit. States with islands use the Jacobian of the same equilibrium residual under a declared constraint class. Each rung starts when the P1b gate of its equilibrium has passed. | [specification](docs/stability.md#global-3d-ideal-mhd-stability-p1e), [islands](docs/stability.md#stability-of-equilibria-with-islands), [stages](docs/stability.md#stages) |
| **P1a** | **NTV/neoclassical physics:** converge device-case observables (data outside the repository) with explicit model/convention match, resolution, error and cost, focused on unresolved resonant-ion discrepancies. Finish the energy-coupled kernel with finite orbit width on the hp orbit-class mesh and the torque density in real space. | [drift kinetics](docs/drift-kinetics.md), [collisions](docs/collisions.md) |
| **P1d** | **Drift-kinetic transport at NEO-2 feature parity, helical core first:** local 3D transport, bootstrap current and conductivity on general 3D surfaces without stellarator symmetry, the prescribed in-surface potential drive with local parallel current, helical-core geometry, quasineutral Phi_1, then the rest in dependency order. Each slice is checked against an analytic limit, a published result or SFINCS. | [drift kinetics](docs/drift-kinetics.md), [extensions](docs/drift-kinetics-extensions.md) |
| **P1j** | **Vlasov gyrokinetics (Eulerian and semi-Lagrangian):** electromagnetic full-f and delta-f gyrokinetics from one discrete field theory, flux tube to global 3D with and without nested surfaces, sharing model, geometry, fields and collisions with P1k. Ladder GK0 to GK7 from the slab to global stellarators. Time below GX and GENE-X at the same accuracy. | [gyrokinetics](docs/gyrokinetics.md) |
| **P1f** | **Visco-resistive MHD on the resistive time scale:** how the q profile of a driven tokamak core evolves and which stationary states it reaches, on the ladder of symmetry reductions of the one visco-resistive residual. Each rung runs as time evolution, Newton steady state and spectrum, checked against its parent and a published reference. Order: source-free axisymmetric torus (L2, gate RM-B11), loop-voltage ledger of the helical cylinder (L1, RM-B13), surface-averaged background (L0, RM-B12), torus with n = 0, 1 (L4). L3 and the mean-field closure LM wait for L4. Resistive spectra are the Jacobian eigenproblem of P1e. | [model ladder](docs/nonlinear-resistive-mhd.md#model-ladder-on-the-resistive-time-scale), [torus](docs/vrmhd-torus.md#steady-ohmic-state) |
| **P1b** | **3D equilibrium with nested surfaces, fixed and free boundary:** one residual and one state for every topology, in at most the time of the fastest comparator at the same accuracy (VMEC implementations, GVEC and DESC). Gates E1 to E5 and E11 of the [P1b procedure](#p1b-procedure); the island chain E6 to E10 and E12 belongs to P1i. Order by the [equilibrium roadmap](docs/equilibrium-roadmap.md) (P0–P6): verify the 3D flux map, compare it head to head with the Lagrangian map (its inverse) against VMEC++, and choose the ideal core from that. Every equilibrium provides its Jacobian and kinetic-energy mass to P1e. | [equilibrium roadmap](docs/equilibrium-roadmap.md), [free boundary](docs/free-boundary-theory.md), [islands](docs/island-equilibrium.md), [benchmark](https://github.com/itpplasma/benchmark_vmec) |
| **P1c** | **Drift-wave turbulence for the resonant-layer response:** spectra, correlation scales and transport coefficients at one rational surface. Next: stage DA beyond the homogeneous periodic box. | [drift turbulence](docs/drift-turbulence.md) |
| **P1g** | **Radiation collisions and QED:** relaxation and power balance of a hot magnetized electron-ion plasma with radiation at p-¹¹B and D-³He conditions and at runaway energies. Order and gate in the [first slice](#p1g-first-slice). | [QED and radiation](docs/qed-radiation.md#first-slice) |

Each campaign closes a specific observable-level verification gate before
adding adjacent scope. Unresolved discrepancies are documented explicitly.

### P0 and P1a open work

- Drift-kinetic transport: a finite-width counterpart of the collisional f_10 source, trapped rows of the hp mesh aligned with the conserved-pitch levels across the precession-reversal resonance, and solver conditioning checked before the x = 0 density-conservation condensation moves into the pitch-element NTV solver ([lessons](docs/lessons/drift-kinetic-transport.md)).
- Finite orbit width at the plasma edge: today an energy node is dropped when any sampled orbit of its psi* surface leaves the Boozer file, and with energy coupling the speed grid then ends below the thermal speed, so pedestal surfaces (s >= 0.7 in AUG cases) fail with status 4. Next: orbits that leave form a range of hp mesh rows (levels of mu_hat). Make those rows an absorbing loss region (f = 0) with its loss flux and torque, so collisions scatter into it as into a loss cone. Gate: the thin-orbit limit unchanged, the lost fraction converged in the mesh and against an analytic loss-cone case, then the collisional pedestal NTV of an AUG n = 1 B-coil case (data outside the repository) against NEO-RT (thin orbits) and POTATO (collisionless finite orbits) ([drift kinetics](docs/drift-kinetics.md)).
- Collision interface: model selection and batch apply first, jvp and certificate-bound actions when a capability needs them. A small Fortran descriptor becomes the single source of capability reporting at the first executable collision stage. Hirshman-Sigmar and Sugama are later named choices, not prerequisites for nonlinear Landau. Novelty of the certified full-orbit relativistic collision hierarchy is an open prior-art question ([collisions](docs/collisions.md)).

### P1b procedure

The comparators are the VMEC implementations VMEC++, VMEX, PARVMEC and
VMEC2000, the nested codes GVEC and DESC, the island codes SPEC and SPECTRE
(multi-region relaxed MHD) and SIESTA, all run on the same input, and the
island and stochastic-region codes HINT and PIES through their published
results. The scoreboard is an
equilibrium benchmark, not yet public, that
runs every code on the test inputs of all their repositories, plus the island
cases below. Accuracy is the deviation of physical outputs (volume, magnetic
energy, axis, iota profile, B on the boundary, island width and phase) from a
resolution-converged MILCA reference of the same case, with each comparator's
deviation from it recorded. Residuals of different codes are not compared.
Time is wall time including setup, on the same node and thread count. A case
MILCA cannot take is classified as unsupported input, conversion failure,
solver failure or timeout. G-gates are those of
[islands](docs/island-equilibrium.md#verification-ladder-before-machines).

E1 to E5 and E11 (nested) and E6 to E10 and E12 (islands) are two chains,
each in order. E4 needs only E2, E11 needs E1, and E12 needs E7 and E11. A
failed gate is recorded with its cause, not relaxed, and the convergence gates
of the non-nested (NN1, NN2), island and Beltrami lanes stay.

| Gate | Case | Comparators | Passed when |
|---|---|---|---|
| E1 | every fixed-boundary deck of the benchmark: prescribed iota or current, all VMEC profile types, adiabatic pressure | VMEC++, VMEX, PARVMEC, DESC, GVEC | each deck converges or carries a classified failure; outputs within the reference's estimated error |
| E2 | Landreman-Paul QA and QH, a shaped tokamak | VMEC++, VMEX, PARVMEC, GVEC, DESC | G6; time at most the fastest comparator's at the same accuracy (G-speed) |
| E3 | prescribed toroidal current I(s), bootstrap-like on QA | VMEC++, DESC | iota and current within the reference's estimated error |
| E4 | nested free boundary: finite pressure from a displaced seed, a stellarator with coil currents, then the coil currents reconstructed | VMEC++ with refined mgrid, GVEC with coils; Biot-Savart and virtual casing | Newton converges without stalls; the vacuum-field error converges with the plasma mesh; G8 |
| E5 | every free-boundary deck of the benchmark | VMEC++, VMEX, PARVMEC | as E1 |
| E6 | islands, fixed boundary: classical stellarator with 1/2 and 3/5 islands; the fixed-boundary QA vacuum case of SPECTRE's paper | SIESTA, SPECTRE | G7; O- and X-points within the estimated error |
| E7 | ideal limit and current constraint with islands: the ideal-limit sequence of [islands](docs/island-equilibrium.md#execution-order), prescribed I(s) | SIESTA; SPEC with prescribed current (Baillod et al., J. Plasma Phys. 87, 905870403, 2021) | residual floor reported along the sequence; island observables within the estimated error |
| E8 | islands, free boundary: classical stellarator at finite beta | SPECTRE | G8 and G7 |
| E9 | island divertor and stochastic edge: LHD n = 1 resonant perturbation; the stochastic edge of the CFQS stellarator | SPECTRE on closed field lines; HINT and PIES published results | G10 for LHD; CFQS against published HINT field-line plots; open-field-line cases by internal convergence only |
| E10 | machine resolution: matrix-free actions, mode-block preconditioning, hp refinement at islands | SPECTRE, SIESTA | time and memory at matched island observables at most those of the fastest comparator |
| E11 | profiles as the frozen flux form (0, chi'(s), Phi'(s)) with chi'^2 + Phi'^2 > 0 instead of iota and Phi: axisymmetric reversed-field pinch through its reversal surface Phi' = 0, then a single-helical-axis pinch state | VMEC2000 with LRFP (poloidal-flux label); SPEC for the helical state | as E1; reversal surface and helical axis within the estimated error |
| E12 | n = 0 resonance: tokamak with iota through zero, where every n = 0 displacement is resonant; inertia of the constrained Hessian at the iota = 0 surface under refinement, then the state with n = 0 islands (ideal current sheet and relaxed) | PARVMEC (nested state); SPEC | inertia reported under refinement; island observables as E6 |

| E13 | inertia of the constrained energy Hessian as a stability statement: an analytic Mercier-unstable state, tokamak internal and external kinks with known thresholds, a stellarator against published CAS3D or TERPSICHORE growth rates | CAS3D, TERPSICHORE, DCON (published results) | inertia under refinement separates resolved low-n modes (count fixed) from the high-n continuum (count grows); no spurious unstable or missing modes on the known cases |

Every new equilibrium gate includes a realistic B_phi/B_pol >= 10, a
low-shear case and degree >= 3, removes null directions by constraints from
the first version, and states a cause only with the run that isolates it.

Every equilibrium carries a certificate ([equilibrium
roadmap](docs/equilibrium-roadmap.md#equilibrium-certificate)): residual,
the change under one refinement step, the inertia of the exact energy
Hessian, Mercier and ballooning flags, and on request the comparison with the
non-nested lane. Only a result that passes all of them is reported as a
stable converged equilibrium. A deck without a stable equilibrium is reported
as such, with the number of unstable directions, and is compared with other
codes only at matched resolution, never in an accuracy or speed gate.

### P1b open work

Ideal core and formulation choice:

- Flux map against Lagrangian map: the decisive comparison for the ideal formulation, with the Lagrangian map's cost above VMEC++ in 3D fixed boundary and its shell folds on strongly shaped decks as the weaknesses to address. A shared treatment of stiff parameters (continuation driver, merit function tolerating the curved constraint) serves flux map and NN2.
- Direct flux map ([flux map](docs/flux-map.md)):
  - a rule for the solver mode (minimise or stationary) per run, since minimising W can leave the target branch,
  - the cause of the negative Hessian eigenvalues of the sheared Landreman case that grow with toroidal resolution (pressure-driven instability unbounded in n or a pressure-term defect), with the Mercier criterion of the two analytic states,
  - the force-balance floor of the Landreman family beyond 4 cells,
  - eta_B parity with VMEC++ at degree 3 or 4, including the rise near the CTH axis,
  - gauge rows for the soft k(s) directions that keep the 3D factorisation sparse,
  - a toroidal basis with local support or a Krylov solver before time comparisons with VMEC++,
  - a stable 3D projection of B_phi (candidate: commuting projection in mixed form),
  - section meshes whose correspondence does not slide with phi, with a certificate between planes,
  - QH against a third code, QA and QH axis at degree 3 on more planes, Hessian of W equal to the ideal delta W at gamma = 0,
  - QI decks, a non-symmetric equilibrium, free boundary and region coupling,
  - Lagrangian map: Newton step limit and map folding at fine resolution, degree-3 energy order 4 instead of 6,
  - a literature search on prior work on the direct map before publication.
- Regions at separatrices and X-lines: the flux map ends at a chosen good surface s = s_i inside each separatrix, and NN2, Beltrami or vacuum fills the layer, X-lines, open field lines and chaotic volumes. Interface conditions (B.n = 0, continuous tangential A, balance of p + B^2/2, a transport-flux law) are derived from the variation of the shared interface, with s_i an unknown that the mesh follows. Open: choice of s_i and a review of NN2 against these needs. Diverted axisymmetric tokamaks stay in the Grad-Shafranov lane ([flux map](docs/flux-map.md)).
- Spline-Fourier map: periodic B-splines in theta and phi, resolution ladders and error control, prescribed current and an application test of the free boundary in the direct map, the QA benchmark against VMEC++, and the MFS source fit on the CTH-like deck ([spline-Fourier](docs/spline-fourier-map.md)).
- Eulerian 3D (A, chi): gates G1 (vacuum torus, `vacuum_torus_3d_gate_g1`) and G2a (Solov'ev with fixed labels, `eulerian_solovev_labels_gate_g2a`) have tests. Open: a mesh-independent AMS iteration count in G1, G2 (Solov'ev against the spline GS solver), G3 (low-beta stellarator against VMEC++ and GVEC) and a QA free boundary against VMEC++. G2 and G3 decide the inf-sup option ([Eulerian 3D](docs/eulerian-3d.md)).
- Oracles: iota profiles through zero, integrated sensitivities and quadrature bounds ([oracles](docs/nested-oracles.md)).
- Nested comparison: the full matched-accuracy gate, nonzero toroidal modes in the common-core map adapter, face currents in the comparator force norm, independent D7 readback of iota and toroidal flux, a QA current-driven nested initializer, GVEC and DESC references of the prescribed-iota QA deck ([nested](benchmarks/nested/README.md), [label QA](benchmarks/label-qa/README.md)).
- Device decks: the ATF triangle-Fourier end state that differs from sf-REF, and an extended reference ladder for QH beta 5 % before it gates accuracy ([devices](benchmarks/devices/README.md)). Heliotron beta 10 % is Mercier-unstable on 95 % of its surfaces and has no energy minimum: each refinement admits more helical modes and lowers W. NCSX is Mercier-unstable beyond s ≈ 0.45. Both leave the accuracy gates and become test cases of the stationary solve with inertia. The deck reader honours MPOL and NTOR or rejects decks with coefficients beyond them (li383 lists modes to m = 6, |n| = 4 under MPOL = 4, NTOR = 3, and the extra coefficients move its boundary by up to 24 mm).
- Unstable decks ([unstable decks](docs/spline-fourier-map.md#unstable-decks)): the pressure limit of the stationary solve on NCSX, a fold check beside the inertia (the minimiser can report no negative direction while its Newton step folds the map), and the inertia of the free-boundary trust region with its gauge and slice rows removed.
- Fixed-boundary time-to-accuracy ladder against VMEC++, DESC and GVEC on the stable cases (W7-X standard, precise QA and QH, the exact cases where they are stable), run on aCluster with wall time measured inside the memory guard. Next: make the spline-Fourier inverse map converge at levels 4 to 6 on li383 and NCSX (on li383 it ends at a higher energy than every other code), take the reference from an independent converged code where the finest MILCA run is not converged, fix the GVEC start whose Jacobian changes sign on every deck but precise QA and W7-X, rerun DESC level 4 with more than 12 h, and rerun li383 with the #624 reader.
- Harness: D8 cross-lane transfers, common D7 oracle comparisons, free-B reductions and D5 identities ([harness](docs/equilibrium-harness.md)).

Non-nested and island lanes:

- NN2: first pressure transport or weak field-line constraints with tangent/adjoint semantics, coupled to the D3 equation with conserved flux and helicity. Gates: offset-start finite-pressure island, pressure flattening, Landreman closed-form finite-pressure 3D. M3/M4/M6 remain required ([non-nested](docs/equilibrium-nonnested.md)).
- NN2 ideal limit: chi_par/chi_perp from 1e3 to 1e9 on fixed mesh ladders with extrapolated island observables and rates. Finite-pressure islands require monotone flattening and width above the critical width. Fall back to an asymptotic-preserving form if refinement fails near 1e12. Open: a field-aware anisotropy estimator, the inf-sup analysis of the saddle system, a phi-aliasing bound ([NN2](docs/equilibrium-nonnested-nn2.md)).
- Driven cylindrical island: O/X classification and phase, width exponent 0.5 ± 0.05 and a prefactor gate over the amplitude ladder, registered only after mesh, Fourier and current-regularisation ladders fix the reference limit. Open: the cause of the NN2 sign reversal on the original profile ([driven island](docs/island-driven-cylinder.md)).
- Multi-region relaxed lane (MRxMHD): Beltrami regions on spline-Fourier maps between ideal interfaces, exact interface Jacobian, SPECTRE decks in and out, gates M1 to M5 against the SPECTRE fork and Biot-Savart ([MRxMHD](docs/equilibrium-mrxmhd.md)).
- Current sheets at rational surfaces in the spline-Fourier map: steps CS0 to CS7, from analytic pinch cases and the published case of Lazerson et al. against SPEC, SPECTRE and `milca_mrxmhd`, through tokamaks with resonant perturbations against GPEC and `gs_response_3d`, to a stellarator ([plan](docs/current-sheet-equilibrium.md#9-plan-for-the-toroidal-solver)).
- Island seed: equation-level tangent of the seed and the root derivative dr_mn = -d iota / iota' ([island seed](docs/island-seed.md)).
- Mapped NN1: a matrix-free M2(K) apply by FFT in phi, then NN2 with the same K, NN3 from the N4 shell or an N1 map, and a fixed-boundary rotating-ellipse comparison with SPEC/SPECTRE ([mapped NN1](docs/nn1-mapped-3d.md)).
- The projected force stays a diagnostic until a Leray Schur solve or the potential form makes it usable as residual ([force](docs/nonnested-force.md)).
- Metriplectic relaxation: Hiptmair-Xu preconditioning of the H(curl) block, parallel mass and preconditioner solves, mapped phi-dependent metric and finite pressure, relaxation on the reduced energy for the FB3D saddle, the helical Chandrasekhar-Kendall branch ([metriplectic](docs/metriplectic-relaxation.md)).
- W7-X coil box: finer rings and more modes per period to resolve the thin stochastic bands ([coil box](benchmarks/coil-box-w7x/README.md)).
- Error estimators at a small fraction of the solve cost for NN1, NN2, D3 and Ampere sheet solves, with the equilibrated estimator's global serial factorisation replaced by a local or parallel path ([benchmarks](docs/benchmarks.md)).

Free boundary (exterior interface X of the [equilibrium roadmap](docs/equilibrium-roadmap.md)):

- References are cases with a known answer: the vacuum flux surface traced in the coil field ([QA and HSX](benchmarks/free-boundary-reference/README.md), [CTH-like](benchmarks/traced-vacuum-surface/README.md)), the manufactured rotating ellipse, the exact Solov'ev deck and HSX at beta 1 % held by its virtual-casing field ([exact](benchmarks/free-boundary-exact/README.md)). VMEC2000 and VMEC++ are comparators, not references: on QA and HSX with coils both stay millimetres from the traced surface at every number of surfaces.
- Open, in order:
  1. Start dependence of the pressure balance: from the exact boundary the Newton solver ends 0.05 mm (HSX at beta 1 %) to 1.3 mm away, from the modes m ≤ 2, |n| ≤ 2 of it 1.9 to 4.7 mm, and reports convergence in both ([test F](benchmarks/exterior-solvers/README.md#test-f-full-free-boundary)). Measure how much of it is the truncation in the start's poloidal angle, fix the angle (item 4), and report the truncation as an error. The energy trust region has the same defect at finite pressure, 3.3 to 4.6 mm on HSX.
  2. Point sources: the source surface must enclose the singularities of the continued exterior field (mirror images of nearby coils, foci of elongated sections), which the default section scaled by alpha 0.6 does not on QA, HSX or the rotating ellipse (benchmarks/exterior-solvers). A source surface from the section shape, image unknowns for nearby coils, then the coupled solve on the three cases.
  3. HSX: the Newton boundary stays about 1 mm from the traced surface while the flux-surface closure converges, and the error is not radial. Test the coil-field interpolation, the vacuum grid and the boundary angle, first on a small manufactured case with HSX-like shaping.
  4. Boundary angle: a default angle and a transfer of the closure surface into the map that does not widen the boundary spectrum (QA and HSX at map modes (10, 6), (14, 10), (16, 12)).
  5. Energy trust region: on the CTH-like deck it ends 0.006 mm from the traced surface at m = 12. Open: finite pressure from a start where the coil field has no vacuum flux surface, and its cost against Newton.
  6. Nyström exterior: a correction patch that scales with the grid step (the fixed patch leaves a first-order error floor), then the time split against BIEST at equal grid ([exterior benchmark](benchmarks/exterior-solvers/README.md)).
  7. Comparison on the manufactured ellipse and the exact Solov'ev deck: point sources, line and dipole sources, the CEMV direction, the multi-region relaxed lane, DESC, GVEC and SPECTRE; then the measured pros and cons of each vacuum variant in [spline-Fourier](docs/spline-fourier-map.md#free-boundary).
  8. The far start on every deck, time below VMEC++ at better accuracy on every free-boundary deck, the certificate with gate E13, and retiring the old Newton path.
  9. Defect: a 181 × 181 × 54 mgrid gives a wrong Newton step.
- Exterior: chart-free 3D Calderon operators on curved panels, the 3D slide gauge on all modes, merit acceptance in one frozen scaling, a discrete Kantorovich certificate, the Landreman eps > 0 benchmark, the figure-8 curve chart, and a bound on A_h + S_h > 0 with sparse inertia of S_red ([theory](docs/free-boundary-theory.md), [exterior](docs/nonnested-exterior-operators.md)).
- Coils and decks: FortSym-generated segment Biot-Savart with shape derivatives, and an inverse API with adjoint and Gauss-Newton loop ([derivatives](docs/differentiability.md)).
- Exact Solov'ev: boundary error on coarse meshes worse than VMEC at equal time, a non-monotone mesh error, the shell vacuum, the folded map on the CTH-like deck ([exact](benchmarks/free-boundary-exact/README.md), [spline-Fourier](benchmarks/free-boundary-sf/README.md)).
- The pressure-jump surface current sheet becomes an interface term in the Grad-Shafranov free-boundary solver, and comparisons with p(1) ≠ 0 state their edge model ([lessons](docs/lessons/free-boundary-equilibrium.md)).

Grad-Shafranov and inputs:

- Up-down asymmetric, X-point and beta-limit analytic gates, a certified audit at a few tens of percent of the solve, free-boundary application with mesh refit and inverse problem, shape derivatives ([Grad-Shafranov](docs/grad-shafranov.md)).
- Imported EQDSK states are re-solved natively and compared. Reading and convention defects are fixed in libneo. MRX is the performance target of the non-nested branch. Force-balance families, Boozer/Hamada tests and posterior sampling beyond Laplace mixtures wait for a concrete need ([inference](docs/equilibria-inference.md)).

Performance:

- GPU: FortSparse factorisation cost first, then the complete map element action resident on the GPU, batched GS cut-quadrature, FortSparse CUDA SPD kernels for eligible GS blocks and an FP32 preconditioner with FP64 refinement. Acceptance: setup + Newton + residual + estimator time at matched 1–3 % accuracy with unchanged claim strength, and a GPU equilibrium passing the FP64 D3/Repin pipeline ([GPU plan](benchmarks/equilibrium-gpu/README.md)). No GPU speed claim before setup-inclusive and repeated-solve costs at equal error ([CUDA GS](benchmarks/gs-cuda-solve/README.md)).
- Mixed precision (GMRES-IR) in the production GS solve ([CPU precision](benchmarks/cpu-precision/README.md)).

### P1c open work

- Drift turbulence: stage DA with warm gyrofluid ions and the sound wave, then the single-helicity sheared slab (step 2a) and the 3D shear-periodic slab (step 2b) with a conservative non-periodic radial discretisation, then stage K (kinetic local dispersion as quasilinear provider). Linear spectrum precedes each nonlinear run. Target: one saturated 256² HW run to 10³ time units within minutes on one node ([drift turbulence](docs/drift-turbulence.md)).
- Moment-model ladder: Hasegawa-Mima, Hasegawa-Wakatani, interchange/blob, minimal ITG gyrofluid, electromagnetic drift-Alfven, Scott/Kendl-compatible gyrofluid, each with a linear benchmark and an exact invariant ledger before turbulence ([moment models](docs/moment-models.md)).
- Kinetic layer: the KIM electromagnetic versus electrostatic difference in the constant-psi Delta, the ideal limit, comparison with MEPHIT's kinetic hybrid and a device case, then the toroidal KL2 response ([kinetic layer](docs/kinetic-layer-response.md)).
- Coupled comparisons hold the background fixed while changing response feedback, then allow bulk relaxation separately ([coupling](docs/coupling.md)).

### P1e procedure

1. **Clean room.** All P1e work follows "Source provenance (strict)" in
   [AGENTS.md](AGENTS.md).
2. **Specification first.** Extend [docs/stability.md](docs/stability.md)
   with a capability matrix of the four reference codes taken from their
   publications, the model hierarchy, the target observables and their
   acceptance tolerances. Tolerances are frozen before an implementation is
   measured.
3. **Shared base.** Pointwise mathematics is generated by FortSym. Spaces and
   assembly use FortFEM, factorization and inertia FortSparse, generic
   numerics FortNum and derivatives FortAD. Generic gaps are repaired in the
   owning library. The MILCA-owned ideal-MHD energy derivation that replaces
   the pinned external generator comes first.
4. **Verification ladder.** Analytic and asymptotic limits first, then
   published tokamak and stellarator results. Open-source TERPSICHORE and
   DCON/GPEC are running comparators, closed codes enter through published
   results only. Each rung is a frozen gate, and discrepancies are recorded
   rather than fitted.
5. **Performance.** Measured on the clusters at accepted accuracy, with the
   CPU path as reference and CUDA optional. Generic speedups go to the owning
   library.
6. **Sources.** Each capability lists the publications and open-source
   repositories (commit and licence) it was built and validated from.

### P1e open work

- **Stability of actual stellarators.** Coils, profiles and conductors in, growth rates per mode family out, each with its numerical uncertainty: without a wall (worst case), with an ideal wall (best case) and with the real wall where these two do not decide. Whether a device counts as stable is decided without a wall and without stabilizing effects that are unproven in experiment ([safe verdict](docs/stability.md#safe-verdict)). The table lists the open tasks. Each passes its limiting cases (L), then its second MILCA route (M), then the open-source code (C), then the published result (P), with case, settings, values and tolerances in the [reference cases](docs/stability.md#reference-cases). Steps B0 to B7 and S are specified in [docs/stability.md](docs/stability.md#steps).

  | Nr. | Task | Step | Checks |
  |---|---|---|---|
  | | **A. Trust in the solver** | | |
  | 1 | resistive modes of precise QA with the current of force balance: agree with M3D-C1 at two viscosities ([results](docs/stability-benchmarks.md#quasi-axisymmetric-resistive-modes)), open is C2 (a), whose [error of the time step](docs/stability-benchmarks.md#w7-a-tearing-and-ballooning-modes) is explained, on 3432 triangles | B0 | L4, M1, C2 (a) then (b) |
  | | **B. Free edge and ideal wall** | | |
  | 8 | free edge of a resistive plasma: comparison with M3D-C1 and JOREK | B2 | C2 (c), C3 |
  | 9 | vacuum for the family with n = 0: done, agrees with GPEC.jl ([results](docs/stability-benchmarks.md#vacuum-matrix-and-beta-limit-against-dcon-and-gpecjl)) | B1 | L1, L10, C4 |
  | 10 | ideal wall of any shape from a file: done, vacuum matrix and beta limit agree with GPEC.jl and DCON ([results](docs/stability-benchmarks.md#vacuum-matrix-and-beta-limit-against-dcon-and-gpecjl)) | B3 | L1, M2, C1, C4 |
  | | **C. Conductors** | | |
  | 11 | closed thin resistive wall: done, cylinders of 10 and 100 m within 0.3 % between M3D-C1 and the radial problem in its elements, tokamak within 0.3 % at wall times of 1 and 10 and 1 % at 1e2 ([results](docs/stability-benchmarks.md#external-kink-with-a-resistive-wall)) | B4 | C2 (d), N3 |
  | 12 | ports, separate parts and coils as conductors: conductors alone agree with ThinCurr, open is a second code with plasma | B5 | M2, M3, C6, N4 |
  | 13 | feedback coils: vertical mode agrees with straight filaments, open is a second code with plasma | B5 | L2 with a feedback current on the wall harmonic, zero gain equals task 12, N4 |
  | | **D. Device report** | | |
  | 14 | bootstrap current in the free-boundary equilibrium: done with the formula for quasi-symmetry in fixed and free boundary ([results](docs/bootstrap-current.md)), open are a reference for a stellarator with coils and the drift-kinetic current in the loop | B7 | formula against the drift-kinetic current, sum of driven and bootstrap current prescribed gives the same equilibrium |
  | 15 | report for precise QA with public coils | B7 | M1 to M6, C1, C2 |
  | 16 | report for a device with public coils, wall and profiles | B7 | M1 to M6, C1, C2, then the measured limit as plausibility |
  | 17 | sensitivity to profiles, coil errors and error fields | B7, MD8 of the [derivative plan](docs/differentiability.md#plan-for-magnetohydrodynamics) | M10, spread against re-solved random errors |
  | 18 | time to a converged rate below that of TERPSICHORE at equal error | S10 | C1 |
  | | **E. Expected behaviour, never part of the verdict** | | |
  | 19 | flow, diamagnetic drift, parallel viscosity | B6 | L7, L8, M7, C2 (e), N2 |
  | 20 | kinetic ballooning modes | new | limit of vanishing drift and gyroradius against B0a, then N5 |
  | 21 | fast-ion drive of Alfvén modes | [P1h](#p1h-stages-and-benchmarks) A2, A3 | gates of A2 and A3 |
  | | **F. Islands** | | |
  | 22 | convergence of the relaxed equilibria (#571, #843) | S9 | L9, C7 |
  | 23 | stability with islands: slab, cylinder, tokamak | S9 | L9, M9, C7, P3 |
  | 24 | island divertor | S9b | M9, linear phase of JOREK or M3D-C1 on the same state |
  | | **G. Design** | | |
  | 25 | derivatives of all MHD solvers for design, engineering tolerances and diagnostic inversion | MD1 to MD9 of the [derivative plan](docs/differentiability.md#plan-for-magnetohydrodynamics), S5 | M10, gate of each step |
  | 25a | the three uses end to end: coil design with a growth-rate constraint, random coil errors, inversion of synthetic signals in TIAGO | after 25 | examples 1 to 3 of the plan |
  | 26 | certified bounds on eigenvalues | S4 | exact spectra of rung R1 inside the bounds |
  | 27 | nonlinear outcome of an unstable mode by hand-over of the state to JOREK or M3D-C1 | new | M8, linear rate of the receiving code within the tolerance of C2 or C3 before the nonlinear run |
  | | **H. Comparison codes** | | |
  | 28 | JOREK: cause of the deviation on the rotating ellipse below 5e-6 Ohm m and on W7-A at 1.938e-7 Ohm m | with 8 | C3, N1, [defect procedure](docs/stability.md#defects-in-comparison-codes) |
  | 29 | JOREK: ideal wall with free boundary, run with `develop` that contains iterorganization/JOREK#65 | with 8 | C3 with an ideal wall |
  | 30 | M3D-C1: numerical instability at low viscosity on precise QA (the slower growth came from the time step and too few planes), growth of slow modes lowered by the [resistivity outside the wall](docs/stability-benchmarks.md#external-kink-with-a-resistive-wall) | with 1 | C2 (b), defect procedure |

  Order: 1, 8, then 11, 14 and 15 as the first complete result, then 9, 10, 12, 13 and 16 to 18. Blocks A to D decide whether an ideal or resistive mode limits a device. E to G follow D, except 22, which is independent. H runs beside the task it names. Pellets, disruption loads, runaway electrons and turbulence are not part of this list.

  The list is completed with published data, open-source codes and own calculations only. No task waits for a code that is not open source or for input from its authors. Where a published case lacks input, MILCA defines an [own case](docs/stability.md#own-public-cases) with complete public input and runs the open codes on it.

  Without a complete published reference are 13 for a stellarator, 19 in three dimensions, 20 and 24. They rest on limits, the second route and open codes on own cases, and their reports say so. 16 starts when coils, wall and profiles of one device are public, and 15 is the final device report until then.
- Displacement energy D5: xi jets on the shared axisymmetric core and the per-n basis compared with the pulled-back map Hessian, then the gauge complement, the n = 0 prescribed-q Schur reduction and D6 vacuum/surface terms before any external-kink threshold. The strip-current response operator is identified with this operator ([ideal xi](docs/ideal-xi.md)).
- S0 spectrum: general displacement spaces and gauge complements, vacuum/surface assembly, coupled-poloidal toroidal spectra, toroidal DCON comparison, continuous spectral certification. The global KS3 lift and D6 boundary terms precede free-boundary thresholds. Fixed-wall kink acceptance: CTest gates of at most 60 s and below 1 % relative growth-rate error against the cylinder ([S0](docs/s0-spectrum.md)).
- Free-boundary stability against DCON on a device state with a matched equilibrium, and the second unstable pair of the bent-cylinder kink checked on an exact toroidal equilibrium.
- The unit-sheet normalization of the GS response calibration needs refined sampling and controls before it enters a qualified coupled response ([qualification](docs/response-qualification.md)).
- Ballooning beta estimate: a WebAssembly target-toolchain benchmark before any real-time claim. The P1e ideal cylinder and energy-principle solvers are its later comparators ([ballooning](docs/ballooning-beta.md)).

### P1h stages and benchmarks

Ordered after P1e S1/S3 and P1a orbit-mesh gates ([specification](docs/stability-alfven.md)):

1. **A1, 3D Alfvén continua and gap modes:** shift-invert targeting on MILCA's linearised ideal-MHD operator and a continuum extractor on 3D equilibria. Gate: analytic cylinder and circular-tokamak continua and TAE gap, the omega -> 0 limit against TERPSICHORE and AGNI, then STELLGAP and FAX on the Landreman-Paul QA and W7-X equilibria. Status: continua match ALFVEX and STELLGAP on CTOK, QA, W7-X and the precise QA, and reduced-MHD gap modes match ALFVEX on W7-X and the ITPA case ([alfven](docs/alfven.md)). The ITPA TAE in full ideal MHD agrees with CAS3D's frequency to its last digit ([alfven](docs/alfven.md#full-ideal-mhd)). The omega -> 0 limit uses the operator that P1e compares with TERPSICHORE. The full compressible ideal-MHD continuum (shear Alfvén and slow) on 3D surfaces reduces to the reduced continuum at low beta and shows the Alfvén-sound hybridization at 4 % on W7-X ([alfven](docs/alfven.md#full-ideal-mhd-continuum)). The global operator takes field-aligned unknowns with `B^2 D^rho` as radial unknown in Boozer angles, and its stable spectrum lies on that continuum on the Solov'ev torus and on W7-X ([alfven](docs/alfven.md#global-modes)). The first full-MHD gap mode of W7-X at low beta matches reduced MHD to 3e-4 to 5e-4 at every sideband truncation; with `|k| <= 5` it lies at 111.44 kHz, and the reduced sideband ladder converges to about 111.37 kHz. Open: full-MHD gap modes at finite beta and their comparison with ALFVEX, the difference of a few percent of the lowest-k_par branches, AGNI, and the AE3D bending-block and assembly corrections (ORNL-Fusion/AE3D#6, #7).
2. **A2, 3D orbit-spectrum action-angle response (omega = 0 and omega = omega_A):** bounce and transit frequencies and mode harmonics along MILCA's 3D guiding-centre orbits, with several |B| minima per field line, and the shared pitch-layer broadening operator. Gate: at omega = 0 NEO-RT NTV torque and superbanana plateau in axisymmetry and the near-quasisymmetric limit of Catto, Tolman and Parra (2023), at omega = omega_A the published ITPA-EP TAE delta W_k, frequency and growth rate (Könies et al. 2018). Status: axisymmetric thin orbits reproduce NEO-RT's collisionless torque to 4e-4. The ITPA growth rate with finite orbit width, gyro-ring FLR and the benchmark's F0 of s lies in the published bands up to 600 keV ([alfven](docs/alfven.md)). 3D surfaces: wells with several |B| minima per field line and their bounce time, second invariant, radial and binormal drift, verified by the Northrop identities <s_dot> tau = dJ/dalpha/(Z e psi') and <alpha_dot> tau = -dJ/ds/(Z e psi') to 2e-6. The 1/nu effective ripple of the 3D wells matches NEO within 0.2 to 0.9 % on W7-X after the booz_xform phase fix itpplasma/NEO#6 ([alfven](docs/alfven.md#1nu-transport-of-the-wells)). Open: the bounce-averaged equation with binormal drift (sqrt(nu) and superbanana-plateau layers, gated by Calvo et al. 2017 and published KNOSOS and DKES results), resonances and torque of 3D wells, the superbanana plateau and the near-quasisymmetric limit, delta W_k and the frequency shift, the temperature dependence of the zero-orbit-width rate against CAS3D-K (0.63 at 52 keV to 1.27 at 346 keV on the full-MHD mode; ALFVEX agrees with MILCA once precession and gradient weight are aligned), the growth-rate fall-off above 600 keV, and the NTV torque with finite orbit width: on NEO-RT's golden record the resonant passing ions sit about 0.1 in s off their label surface, the thin-orbit models spread from 0.87 to 1.085 of NEO-RT, and `orbit_width` gives -0.100 N m, about half of NEO-RT, at kappa_c = 1e-5 ([drift kinetics](docs/drift-kinetics.md#passing-resonance-of-the-neo-rt-golden-record)).
3. **A3, prescribed-mode Monte Carlo harness:** guiding-centre ensembles pushed in the A1 eigenmodes, collisionless and with pitch-angle collisions. Gate: at delta B/B << 1e-5 the energy-exchange rate gamma = -<dE/dt>/(2 E_wave) converges at 1/sqrt(N_p) to the A2 gamma, at delta B/B ~ 1e-4 to 1e-3 resonance width, Chirikov overlap and wall losses against SIMPLE and ASCOT5.
4. **A4, self-consistent 3D FEEC/delta-f PIC hybrid (built as P1k, gate GK4):** the pusher coupled self-consistently to FortFEM by pullback electromagnetic delta-f PIC or an FEEC MHD-kinetic hybrid. Gate: linear phase equal to A2, A3 and the published ITPA-EP TAE results, nonlinear saturation against JOREK and JOREK3D and by replaying the saved A4 field trace through A3, which separates PIC noise, pullback and deposition defects from physical saturation.

### P1i to P1k requirements

1. **MILCA-native design.** Each approach in the published codes is listed
   with its origin and weakness, and the chosen combination is argued in the
   specification. Clean room as in [AGENTS.md](AGENTS.md).
2. **FortSym and generated kernels.** Pointwise mathematics is generated by
   FortSym and emitted by FortGen for CUDA and Metal behind a thin C launch
   layer.
   Generic gaps are repaired in the owning library first
   ([library work](docs/gyrokinetics.md#library-work)).
3. **GPU where it pays.** The speedup potential of each hot kernel is
   measured first. Kernels that win stay on the device from the first rung,
   and the others run on the CPU or as a hybrid. The FP64 CPU path is the
   reference. Precision is chosen per kernel against that
   reference, since the RTX PRO 6000 runs FP64 at a small fraction of FP32
   and the M3 Ultra GPU has none.
4. **Differentiable.** Every solve is an operation with value, JVP and VJP
   (`fortad.op`), device pointers and stream, exposed to JAX, Warp and
   PyTorch and through ISO_C.
5. **3D without penalty in reduced variants.** 1D, 2D, axisymmetric and flux
   tube are compile-time reductions of the 3D kernels. Each reduced variant
   runs within 1.05 times a kernel generated only for it.
6. **Own equilibria.** Geometry comes from P1b and P1i states with their
   certificates. VMEC and Boozer files enter only as matched inputs of
   comparators.
7. **Performance at matched accuracy.** Setup-inclusive wall time to the
   stated accuracy, on this Mac and on sCluster GPU nodes, below every
   open-source comparator of the class. Closed codes enter through published
   results only.
8. **Small first.** A rung moves to a larger case only when every gate of the
   smaller case has passed.

### GPU order

The requirements above hold for every code in this table. Value, forward and
reverse derivative of a code are built in the same step, never afterwards.

| Order | Code | Has to reproduce | Derivatives | Time to beat |
|---|---|---|---|---|
| 1 | Nonlinear flux tube (P1j), electrostatic with one kinetic species first, then kinetic electrons and magnetic fluctuations | linear modes of `milca_gk_line`, zonal-flow residual, free-energy balance, heat flux of the cyclone base case and of published stellarator cases | of linear modes and quasilinear fluxes by the adjoint equation. Of time averages by a method with a stated error: that of a single long run grows without bound | GX on the same card at the same error of the heat flux |
| 2 | Guiding-centre markers, one pusher for alpha particles, beams and neutral-plasma tallies ([orbits without collisions](docs/markers.md)) | the CPU pusher orbit by orbit before chaos sets in, loss fractions within their standard errors | of single orbits by the variational equation. Of loss fractions and tallies by a method for averages with its standard error | SIMPLE, FIRM3D and ASCOT5 per marker and lost time at the same energy error |
| 3 | Drift-kinetic solver of a surface with the full collision operator (P1d) | fluxes and bootstrap current of the CPU solver to its solver tolerance | the transposed solve reuses the factors of the primal one | SFINCS at the same discretisation error: reached in QA, QH and W7-X ([runs](benchmarks/neoclassical-surfaces/README.md#gpu)). MONKES by its published times, for it has no licence |

Each row starts with the measured share of its hot kernels in a full run. A
kernel without a gain on the GPU stays on the CPU, and the row records it.
The gate of a row is a full run at matched accuracy, transfers, setup and all
reported errors included, on the GPU, on one CPU node and with the codes of
the last column.

### P1f open work

- RM-B11 on the circular torus: loop voltage 2π eta ⟨J·B⟩/(F⟨R⁻²⟩) equal to the applied voltage on every surface within 1e-3, agreement with L0 and with the large-aspect-ratio flow at R0/a = 10, drift below 1e-3 over 1e4 tau_A from the GS state, agreement within 1 % with Bates-Montgomery (1998) at low Hartmann number by independent test-side code. Shafranov, lift, Bussac internal-kink, Winsor GAM and Suydam checks as specified. Whether the loop-voltage source switch stays after RM-B11 is open ([torus](docs/vrmhd-torus.md)).
- L1 helical cylinder with the loop-voltage ledger RM-B13 ([cylinder](docs/vrmhd-cylinder.md)).
- Wall-slab island RM-B5: refinement, critical-point checks, ledgers and regime checks before a rate comparison with the Rutherford slope 1.22 eta Delta' ([island benchmark](docs/vrmhd-island-benchmark.md)).
- H(div) velocity (design study): mixed family (k, k+1, k+1) with facet terms for tangential jumps and weak no-slip, adopted only after it passes the unchanged spectral, energy, nullspace and damping gates. Facet assembly goes to FortFEM ([section](docs/vrmhd-section.md)).

### P1g first slice

1. Tree-level QED kernels (e-i and e-e bremsstrahlung, Møller, Compton, pair creation and annihilation) generated by FortSym and checked against closed forms to rounding.
2. Relativistic bremsstrahlung loss rates by direct integration, against published fits within their stated accuracy.
3. Radiation friction, then the full radiation collision operator with a declared photon distribution and the measured defect of the friction-only reduction.
4. Thermal pair balance against Svensson (1982), optically thick end first.
5. p-¹¹B and D-³He power balance from published reactivities against bremsstrahlung and synchrotron losses with a declared wall reflection coefficient.

Every step after 2 reports its defect against its parent. Open: electron
temperatures below the ion temperature in the p-¹¹B balance
([QED](docs/qed-radiation.md#first-slice)).

## Next work (start small, after a P0 gate is stable)

1. **P1d — first independent Monte Carlo/continuum check:** a common Lorentz
   or Ornstein–Uhlenbeck collision model, an analytic limit, a MILCA
   continuum implementation and an *independent* GORILLA_APPLETS stochastic
   implementation, which is not rewritten with MILCA kernels. Converge mesh,
   timestep and sample count and compare the same weak observable with
   discretisation error, stochastic uncertainty and model mismatch kept
   separate. Test-particle trajectories are not assumed to implement a full
   linearized multispecies Landau operator ([benchmarks](docs/benchmarks.md)).
2. **P2 — evidence-to-fix automation:** a failed analytic, cross-method or
   cross-code case produces a minimal reproducer, discrepancy classification,
   evidence record, targeted test and optionally a proposed upstream PR.
   Reuse the [benchmark atlas](docs/benchmarks.md), fo and Fortyard's
   [testing-at-scale design](https://github.com/lazy-fortran/fortyard/blob/main/doc/testing-at-scale.md),
   without a new universal verification framework.
3. **P2 — comparisons only where physics needs them:** NTV regime limits,
   established transport codes, the collision hierarchy and native-field
   orbit coupling. Each independently validated slice is promoted on
   scientific demand.
4. **After P1g, in this order:** nuclear reaction rates N3-N4 for D-T, D-³He
   and p-¹¹B ([nuclear reactions](docs/nuclear-reactions.md)), electron-positron
   plasmas with positronium formation and the positron species in the kinetic
   models ([pair plasmas](docs/pair-plasmas.md)), the real-time
   QED reference in Fock space (Q0, [QED](docs/qed-radiation.md)), the
   self-gravitating many-body slice G2-G3 on the shared fast-multipole code,
   then the dark-matter hypotheses (cold, warm, self-interacting, fuzzy,
   QUMOND), post-Newtonian dynamics, cosmology and general relativity
   ([gravity](docs/gravity.md)). MILCA is the differentiable forward model of
   a later, separate inverse code for Bayesian comparison of dark-matter and
   gravity hypotheses with observations.

## Verification atlas and certification

- Every applicable reduction with an analytic or semi-analytic answer becomes a permanent atlas case with executable configuration, plotted against the general model's limiting case with both bands. Atlas and cross-code comparisons carry equal weight. Reference leaves are FortSym-generated Fortran with FortNum verified operations, no Python postprocessor ([benchmarks](docs/benchmarks.md)).
- Atlas order: R0 with characteristic/Poisson cases, harmonic collisions B0-B3, circular/helical fields P0/P1/G0, exact nonlinear equilibria, Coulomb references C0-C6, neoclassical asymptotes with device geometry, reduced/transient responses. Geometry ladder: slab, cylinder, circular torus, shaped analytic tokamak, classical helical field, device. The JSON catalogue gets a Fortran reader when R0 needs it. Null fields forbid promotion. Every island or stochastic case declares its topology analysis first, and the first Zhang-Zhu-Hegna case reproduces a published case verbatim ([benchmarks](docs/benchmarks.md)).
- Test-field and frozen-background limits stay in the atlas ([coupling](docs/coupling.md)).
- Certification targets useful certified-continuous results. Lean is optional and downstream, with small reusable theorems and a small trusted core, never the HPC solver. Certificate gates for unknown solutions: bounded reflecting Fokker-Planck with compatible sources, then general nonlinear self-consistent VPFP after a local inverse/existence argument ([certification](docs/certification.md), [steady laboratory](docs/steady-laboratory.md)).
- Next bounded FP case: the weighted OU problem with constitutive-defect estimator and weighted Poincaré constant. Equilibrated-flux estimators, continuous goal adjoints and Onsager certificates follow ([adjoints](docs/adjoints-structure.md)).
- Certificate cost: lower the certified-total factor of general transport, add solve-only and uncertified baselines with identical sampling, and compare Bernstein and strict-box evaluators by cost and achieved width ([general transport](docs/general-transport.md), [streaming](docs/streaming-comparison.md), [Fermi gas](docs/fermi-gas.md)). Solve, certificate and plotting time are measured separately ([gallery](docs/chapter-gallery.md)).
- Benchmark sources are pinned before activation: a PETSc version with its exact equations, the smallest LeanCert operations for R0, archived NEO-2/CQL3D/COGENT/KAMEL cases, an equilibrium input and production benchmark for the device envelope ([references](docs/references.md)).

## Shared numerics and upstream repairs

Each item is repaired in the owning library with a reproducer and then pinned.

- **FortNum:** complex digamma/trigamma, Riccati-Bessel recurrences, classical deflection quadrature and backward recurrence for legendre_q at large l ([hybrid encounter](docs/hybrid-encounter.md)), time-series statistics ([correlation hierarchy](docs/correlation-hierarchy.md)), the GLL rule and associated Legendre recurrence ([Coulomb encounter](docs/coulomb-encounter.md)), the plasma dispersion function and graded Gauss rules ([screening](docs/screening-wigner.md)), the Newton-Krylov driver and a CG negative-curvature return, Meurant-Tichy CG bounds for SPD subsolves ([adjoints](docs/adjoints-structure.md)).
- **FortFEM:** generic P3 triangle Hessians ([Grad-Shafranov](docs/grad-shafranov.md)), curved-panel Calderon operators and near-pair quadrature cost, allocation-free point evaluation and commuting seed projection ([non-nested](docs/equilibrium-nonnested.md)), Fourier-block divergence ([force](docs/nonnested-force.md)), matrix-free M2(K) by FFT ([mapped NN1](docs/nn1-mapped-3d.md)), batched multi-field gather, facet assembly ([section](docs/vrmhd-section.md)), sum factorization and partial assembly when a workload needs them ([references](docs/references.md)).
- **FortSparse:** parallel csc_matvec ([mapped NN1](docs/nn1-mapped-3d.md)), reusable workspace for complex CSC matvec ([S0](docs/s0-spectrum.md)), factorisation cost, LDLT for full Newton sequences and an FP32 preconditioner with FP64 refinement ([GPU plan](benchmarks/equilibrium-gpu/README.md)).
- **P1i to P1k:** the GPU, particle, gyroaverage and derivative work in FortGen, FortSym, FortNum, FortSparse, FortFEM and FortAD listed in [gyrokinetics](docs/gyrokinetics.md#library-work).
- **FortSym:** the sqrt(3*one) folding defect ([correlation hierarchy](docs/correlation-hierarchy.md)), complex-arithmetic code generation ([packet models](docs/packet-models.md)), transcendental enclosure emission and AD-to-DAG integration ([references](docs/references.md)).
- **fortplot:** fill-between and error-bar semantics, clipping at the axes, text annotations, log ranges below 1e-25 and missing TeX glyphs ([gallery](docs/chapter-gallery.md)).

## Interfaces and portability

- Results: in-file groups for input, provenance, state and certificates, a schema generated from the Fortran definitions, a validate/resolve/inspect CLI, hashes of external inputs, hardware/runtime records, derivative and ledger variables. An optional Python server and TypeScript frontend follow a stable schema.
- Compilers: gfortran, ifx, nvfortran and LLVM Flang, each supported only when the tests compile and run with it. Releases support offline pinned cluster builds.
- Browser (WASM) builds are unverified until the dependency ports exist ([ballooning](docs/ballooning-beta.md), [edge density limit](docs/edge-density-limit.md)).

## Verification and integration rules

These habits make a landing informative, none of them is a gate. MILCA lands
fast and finds the remaining errors when it is applied in depth.

1. **Different evidence, not duplicate implementations:** challenge a result by
   analytic/asymptotic limits, conservation/adjoint/reciprocity identities,
   independent symbolic derivation, discretization, Monte Carlo versus
   continuum, established codes and ultimately observations as applicable.
   Shared equations, generated kernels, inputs and historical derivations are
   *correlated evidence*. Record exactly which physical models intersect.
2. **A test must be able to fail:** failing-before/passing-after
   reproducers, convergence and resolution sweeps, mutation/counterexample
   searches, boundary and sign checks. A golden record or two solvers using
   the same symbolic expression is not independent truth.
3. **Benchmark observable-first:** pin model, conventions, solver revision,
   input, geometry, tolerance, random seed, hardware and actual result status.
   Report continuous error bounds, empirical discretization estimates,
   statistical uncertainty and model mismatch separately. A disagreement is
   allowed to remain *unresolved*.
4. **AI investigates continuously:** generate tests, minimize failures,
   check paper formulas and errata, compare independent CAS systems (including
   FortSym/SymPy/Mathics), diagnose regressions and propose upstream repairs.
   No agent may alter production code *and* silently redefine its authoritative
   benchmark or mathematical acceptance condition.
5. **Review scientific risk, not lines or AI authorship:** automatically
   integrate low-risk, well-tested mechanical changes and audit samples. Demand
   independently checkable evidence for numerical changes. Escalate new physics,
   unresolved high-impact result changes, reference/oracle changes and
   publication claims. External maintainers always choose their own process.
6. **Continuous verification, bounded cost:** affected tests immediately,
   cross-method/downstream tests after integration, expensive reference and
   device tests in a resource-limited background queue, and complete
   evidence for published claims. A passing cached result is valid only for its
   correctly identified full input/toolchain closure. Track stale and failed
   tests and repair the test harness rather than silently relaxing the gate.

## Admission and delivery

Implement the **smallest complete scientific slice** with a named question and
an explicit mathematical model, and land it. Independent oracles, convergence
and error status, certificates and time/memory at matched accuracy are added as
the slice is applied. Record what is missing rather than waiting for it. Keep
derivations, reference inputs, reproducible commands and provenance.

Generic numerics belong in FortNum/FortSparse/FortFEM/FortSym/FortIO and
interchange in libneo as defined in [AGENTS.md](AGENTS.md). Maintain independent
specialized reference implementations. Established codes are not required to
depend on MILCA.

## Differentiable stellarator neoclassics

Step A5 of the [design roadmap](docs/design-roadmap.md). It builds on the 3D monoenergetic coefficients, the Sugama-Nishimura thermal
coefficients and the bootstrap coefficient in
[drift-kinetics.md](docs/drift-kinetics.md).

1. **Derivatives everywhere.** JVP and VJP for `mono_coefficients_3d`, the
   thermal coefficients and the bootstrap current, with respect to the field
   spectrum, iota, I/G, collisionality and the profiles, checked against finite
   differences, extending the axisymmetric `mono_coefficients_jvp`.
2. **All benchmarks.** The published ICNTS values, collisionality below 1e-3,
   MONKES and DKES on stellarator and further published configurations, NEO-2,
   and BOOTSJ, NCLASS and PENTA as the bootstrap models in use, so that the
   differences from them are known.
3. **A model equivalent to NEO** (effective ripple and 1/nu transport of the
   TU Graz NEO code), with better numerics and full differentiability,
   benchmarked against NEO.
4. **A model equivalent to rabe** (Grassler et al. 2026, bootstrap current
   in the long-mean-free-path limit), with better numerics and full
   differentiability, benchmarked against rabe.
5. **Drop-in use.** An optional bootstrap provider for THRIFT next to BOOTSJ,
   DKES, NCLASS and PENTA, agreed with the THRIFT developers, so that THRIFT
   users can switch models without writing code. Values only on that path,
   derivatives through TIAGO and optimisation.

No upstream pull requests to NEO or rabe for now.

## Future, not active

All other families (comprehensive 3D kinetic response, generalized orbit framework, radiation transport beyond P1g, microscopic/quantum extensions and
broad multifidelity automation) are **future capability choices**, even where
pieces already run. Their requirements are in the
[previous staged plan](https://github.com/itpplasma/milca/blob/94caec95e474bd23640278c5e03b50204943f369/ROADMAP.md)
and the domain specifications. One starts only when a live physics question
and available verification evidence justify moving it into the current table.
Their next steps:

- **Transport:** the closure-fidelity ladder from empirical to fully coupled, with an ASTRA-like equilibrium/transport alternation early (first instance: rung L0 of P1f). KAMEL's profiles → response → quasilinear tensor → balance pattern reproduced in memory with QL-Balance/KAMEL as independent oracles. Turbulence spectra along orbits start from a prescribed spectrum and an analytic resonance limit. Goal-oriented adjoints later steer refinement and fidelity, and multifidelity UQ keeps model-error status separate ([transport](docs/transport-multiscale.md)).
- **Species and moments:** gyrofluid/Landau-fluid and gyromoment branches, kinetic electrons against prescribed ions first. Adaptive model selection stays a labelled heuristic until proven observable-error bounds exist ([species](docs/species-models.md)).
- **Representations and PIC beyond P1k:** a periodic 1X1V electrostatic teaching PIC with tested conservation, variational/geometric PIC with FEEC spaces for long-range fields, direct PIF against NUFFT, generated primal/JVP/VJP from the first implementation. Ladder: free streaming, single-mode Poisson, short self-consistent Vlasov-Poisson. A generic particle runtime is extracted only after repeated independent consumers ([representations](docs/representations.md), [streaming](docs/streaming-comparison.md)).
- **Microscopic classical:** C3/C4 and the Debye-volume scan Lambda = 100 to 10000 at L = 4 lambda_D with separate mean-response, fluctuation and estimator gates, then self-consistent BGY-Kirkwood and the second YBG equation, S(k, omega) and dielectric response, microscopic collision coefficients (M6), a few particles in a magnetic field (M1), relativistic/Darwin/retarded interactions (M2) on demand ([many-body](docs/microscopic-many-body.md), [correlation hierarchy](docs/correlation-hierarchy.md)). Open per case: OCP quiet start, near/far split VJP, PME self-force estimate and ensemble-mean sensitivities ([OCP](docs/ocp-microscopic.md)), a rigorous Ewald remainder and trajectory sensitivities ([classical pair](docs/classical-pair.md)), force, time and stability budgets for a certified cloud ([cloud](docs/microscopic-cloud.md)).
- **Quantum:** angle-local exchange and an exact energy-exchange kernel in the hybrid Monte Carlo, a Yukawa-consistent hybrid ([hybrid encounter](docs/hybrid-encounter.md)), a rigorous continuum bound and enclosed eigenvectors for the Coulomb encounter ([Coulomb](docs/coulomb-encounter.md)), adaptive packet spawning with a goal-oriented estimator ([packets](docs/packet-models.md)), a static local-field correction and RPA/HF comparison with screening error control at 10–20 % ([screening](docs/screening-wigner.md)), a cusp remainder, ensemble RDMs and a better contact estimator ([correlations](docs/quantum-classical-correlations.md)), an SI-input tangent API and cheaper Fermi certificates ([Fermi gas](docs/fermi-gas.md)), GHF, thermal UHF, RPAx and a proved spectral gap ([mean-field cell](docs/mean-field-cell.md)), per-degree scaling of the canonical recursion ([fermion ensemble](docs/fermion-ensemble.md)), symmetries and QMC/PIMC comparison ([jellium](docs/jellium-cell.md)), matrix-free evolution and a Hamiltonian-defect ledger ([evolution](docs/quantum-evolution.md)), the 7/19/27-state Fock reference with explicit error status ([Fock](docs/quantum-fock.md)).
- **Radiation:** native reduced rungs R0-R4, with the non-LTE spectral problem R5 behind a provider interface and R4 angular transport native only for a focused case ([radiation](docs/radiation.md)).
- **Edge density limit:** substitution check of the equilibrium density, the fold of the hot branch, scans in power, impurity fraction and transport length, an L_Z(T) fit to an identified dataset, then a 1D edge heat equation and radiation-zone/thermo-resistive island coupling on shared operators ([edge density limit](docs/edge-density-limit.md)).
- **Reacting and partially ionized plasmas:** ladder from a homogeneous reaction network through swarm coefficients, a drift-diffusion front, dielectric charging, neutral-flow coupling and kinetic versus reduced EEDF to a cross-domain case, with photoionization first as a nonlocal reduced source ([reacting plasmas](docs/reacting-partially-ionized.md)).
