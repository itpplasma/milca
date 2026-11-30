# Theory map of verified model reductions

The theory map connects every model MILCA solves to its parent by an explicit,
checked derivation, from the microscopic parents to the reduced models, with
assumptions, orderings, remainders and errata recorded. A model error can then
be traced to the step that introduced it. The numerical certificates
([certification.md](certification.md)) decide whether a solution belongs to
its model. The theory map decides whether the model is the intended one and
what each reduction dropped. The model defects measured by the microscopic
campaign ([hierarchy-campaign.md](hierarchy-campaign.md)) are the empirical
side of the same question.

## Scope

The map covers the plasma physics used by MILCA, by its consumers (e.g.
NEO-2, SIMPLE, MEPHIT, TIAGO) and by the lectures, each model a node connected
to the microscopic parents by checked edges. A typical end-to-end chain is

  many-electron Schrödinger (nonrelativistic electrostatic limit of QED)
  -> two-body Coulomb scattering -> quantum Coulomb logarithm
  + classical N-body -> BBGKY -> Lenard--Balescu -> Landau
  -> Rosenbluth Fokker--Planck -> linearized operator with
  momentum-conserving terms -> drift-kinetic (guiding-center) ordering
  -> NEO-2-type linearized collision operator in its Legendre/Laguerre
  representation,

with every edge derived and checked and every numerical stage certified, so
that the operator of a production neoclassical code is traceable to quantum
mechanics. A gap in such a chain is an explicit open item, never an implicit
assumption.

Literature results are reproduced, not relied on: a cited theorem is
restated with its hypotheses and solution concept, then reproduced by
FortSym algebra, executable oracles and MILCA defect experiments, and by Lean
or a complete written proof in our notation. Disagreements with the source
become errata. Layout:

- `theory/claims/` one file per claim (node, edge or step);
- `theory/intake/` preserved literature sources and scoped intake notes;
- `theory/reviews/` independent audits;
- `theory/history/` claim DAG, decision log of rejected routes, errata;
- `theory/derivations/` FortSym derivation programs run in CI;
- `proof/` the Lean package, extended per claim.

## Shared map with the courses

The node and edge registry (ids, names, key equations, orderings, course
coverage) lives in the public plasma Skript (`map/plasma-models.yaml`) and is
rendered there as an interactive page
(https://krystophny.github.io/plasma-skript/map/index.html, deep links
`#node-<id>` and `#edge-<from>--<to>`) for the Plasma Physics, Fusion Physics and Kinetic Theory
courses, whose derivations are checked with SymPy. MILCA does not copy the
registry. Its claims, FortSym derivations, Lean proofs and defect experiments
attach to the same node and edge ids. The public map shows MILCA status as text
only and does not link into this repository. Where a course SymPy derivation
and a MILCA FortSym derivation cover the same edge, each is an independent
oracle for the other.

## Objects

- **Node:** a model with its state variables, equations, invariants and
  structure (Hamiltonian/Poisson bracket, conservation laws, H-theorem,
  Onsager symmetry), its domain and the physical constants it keeps.
- **Edge:** a reduction from a parent node with
  - small parameters and their ordering (e.g. epsilon = rho/L,
    1/Lambda, hbar/(p L), Knudsen number);
  - the derivation steps, each an identity or an expansion at a stated order;
  - what is dropped, the remainder order, and the validity conditions
    (uniformity, time scales, secular terms);
  - which invariants and structure survive exactly, approximately, or not;
  - the source (textbook/paper, page and equation) it is checked against;
  - the numerical companion experiment in MILCA that measures its defect.
- **Solution concept per node:** function spaces and the notion of solution
  (strong/classical, weak, renormalized in the DiPerna--Lions sense,
  H-solutions for Landau with Coulomb interaction, measure-valued for N-body
  empirical measures). A step proved for smooth solutions is recorded as such,
  and its use where only weak or renormalized solutions are known is a
  separate claim. Weak formulations are also the link to the FEEC
  discretizations.
- **Formulation level per edge:** whether the reduction is performed on the
  action or bracket (Low Lagrangian, gyrokinetic field theory,
  metriplectic/GENERIC structure for collisions) or on the equations. Action-
  and bracket-level reductions carry exact energy-momentum conservation and
  the H-theorem into the reduced model. Equation-level truncations must state
  which they lose.

## Skeleton

Classical branch:

1. Maxwell--Lorentz N-body (relativistic) -> Darwin -> electrostatic N-body.
2. N-body -> Klimontovich -> BBGKY hierarchy (exact).
3. BBGKY -> Vlasov (mean field, 1/Lambda -> 0), -> Lenard--Balescu (weak
   coupling, pair cumulant, Bogoliubov time-scale separation), -> Landau
   (static screening cutoff), -> Boltzmann (short-range). Landau ->
   Rosenbluth Fokker--Planck.
4. Equilibrium BBGKY -> YBG equations -> closures (Kirkwood, HNC,
   Debye--Hückel).
5. Magnetized branch: full orbit -> guiding center (Lie-transform
   perturbation theory) -> drift kinetics -> gyrokinetics (gyrokinetic
   ordering, delta-f and full-f) -> gyrofluid/gyromoments.
6. Moment branch: kinetic -> moment hierarchy -> closures (Chapman--Enskog,
   Braginskii, Grad, Landau-fluid) -> two-fluid -> resistive and ideal MHD.
7. Linear response: Vlasov -> dielectric function -> Landau roots,
   Bohm--Gross and cold limits.

Quantum branch:

1. Nonrelativistic electrostatic many-electron Schrödinger/von Neumann
   equation, the nonrelativistic electrostatic limit of QED in a box
   ([QED and radiation](qed-radiation.md)).
2. -> quantum BBGKY for reduced density matrices -> cumulant truncations,
   Hartree/TDHF, quantum Lenard--Balescu, Uehling--Uhlenbeck, and the G1--G2
   nonequilibrium Green-function closures (second Born, GW, T-matrix).
3. -> Wigner representation -> Vlasov as hbar -> 0 (Moyal expansion).
4. Two-body: Schrödinger -> partial waves -> Coulomb scattering kernel ->
   quantum Coulomb logarithm (Bloch correction ln(eta) - Re psi(1 + i eta)).
5. Equilibrium: ideal Fermi gas -> Thomas--Fermi -> Lindhard/RPA ->
   correlated references, Wigner--Kirkwood and Kelbg as semiclassical limits.

Cross edges link the branches (Wigner -> Vlasov, quantum -> classical
collision kernels, Kelbg pair statistics). MILCA cases attach to nodes as
numerical companions: H1a to step 4, Q1/QG6 to quantum step 4, Q7 to quantum
step 3, C3 to classical step 7, H1b to the quantum-classical cross edges.

## Levels of justification

Each step and edge carries the highest of these levels it has reached: stated with assumptions
and source, algebra checked symbolically by independent engines, known limits
reproduced, defect measured by a MILCA companion experiment across its
regime, a literature theorem reproduced here, or formally proved in Lean.
Literature theorems to be reproduced include the mean-field limits of
Dobrushin, Braun--Hepp and Lazarovici--Pickl, the Hartree limits of
Erdős--Yau, Rodnianski--Schlein and Pickl, the Lions--Paul semiclassical
Wigner limit, Lanford's short-time Boltzmann theorem and partial gyrokinetic
limits. Where no rigorous justification is known (for example the derivation
of the Landau equation from many-body Coulomb dynamics, or uniform-in-time
validity of many asymptotic models) the step stays formal and says so. A
discrepancy with the cited source is an erratum with the corrected statement.

Asymptotic steps record their method (multiple scales, matched asymptotics
for boundary layers such as sheaths, Lie-transform perturbation theory), the
solvability conditions at each order, checks for secular terms, and the time
scale on which the expansion holds. The algebra of each order is
machine-checked. An algebra check does not prove an analytic step:
interchanging limits, uniform validity of an asymptotic series, existence of
solutions, secular growth and remainder estimates need either a formal proof
or an explicit unproved-assumption entry.

## Overlap checks of the QED, nuclear and gravity branches

Every pair of models that describes the same physics in a common regime is
checked against each other there: the reduction's small parameter goes to
zero, the two must agree to that order, and the defect is measured.
Validation against measurements follows where published data exist.

QED and radiation ([QED and radiation](qed-radiation.md)):

| Edge (parent -> child) | Small parameter | Check |
|---|---|---|
| Feynman-rule amplitudes <-> closed-form cross sections (Q1) | none, identity | Møller, Bhabha, Compton, annihilation, Breit-Wheeler and Mott agree at scattered kinematics, spinor completeness, Ward identity, crossing annihilation <-> Breit-Wheeler (`qed_tree_level`) |
| Q1 -> Thomson, Rutherford, Mott | photon energy/m c², v/c | Klein-Nishina total -> 8π/3 r_e², Mott -> Rutherford, totals by quadrature against the Klein-Nishina, Breit-Wheeler and Dirac formulas |
| Q1 bremsstrahlung -> Kramers | Born parameter Z α c/v, v/c | gauge invariance and soft-photon theorem (`qed_bremsstrahlung`), nonrelativistic Born spectrum and thermal power with Gaunt factor 2√3/π, defects ∝ p² and θ, ultrarelativistic Bethe-Heitler as E grows (`qed_bremsstrahlung_rates`), measured thin-target spectra |
| Q1 electron-electron bremsstrahlung -> thermal power | none, quadrature, θ | eight-diagram amplitudes integrated over the three-body phase space and a Juttner pair distribution against the fit of Svensson (1982) (`qed_ee_power`) |
| Beliaev-Budker test coefficients -> Rosenbluth, cold background | theta, background temperature/test energy | kernel null vector and symmetry, detailed balance on a Juttner background, nonrelativistic Rosenbluth diffusion, cold-background limit (`beliaev_budker_coefficients`) |
| Q2 -> relativistic Landau/Beliaev-Budker -> Landau | 1/ln Λ, momentum transfer | small-angle limit of the Møller/Bhabha/Mott kernels gives the existing operators' coefficients (Braams-Karney) |
| Q0 -> Q1 | coupling α, box size | tree-level and one-loop amplitudes recovered in a box at increasing size and cutoff |
| Q0 -> many-electron quantum mechanics | v/c, photon modes | Coulomb-gauge QED with photons removed gives the electrostatic Hamiltonian of the quantum branch |
| strong-field QED -> Q3 Landau-Lifshitz | quantum parameter χ | emitted power of the quantum synchrotron rate (locally constant field) -> classical radiation reaction as χ -> 0: Gaunt factor 1 - (55√3/16)χ + 48χ², pair creation by a photon reaches the saddle-point rate (3√3/(16√2))χ e^{-8/(3χ)} with an O(χ) defect (`strong_field_emission`) |
| Q3 Landau-Lifshitz -> synchrotron friction | radiation rate / gyrofrequency | electron pushed through many gyrations drifts at the gyro-averaged rates (`radiation_reaction`) |
| Q4 full radiation collision operator -> friction only | ratio of radiative to Coulomb scattering | defect of the friction-only reduction across temperature, density and field |
| Q2/Q4 + Q5 -> Q6 loss rates | optical depth, gradient length | emissivities of the kinetic model against published bremsstrahlung and synchrotron loss fits, Trubnikov's reflection formula against angular transport |
| Q5 slab transport -> thin emission and blackbody | optical depth τ | escaping synchrotron power reaches the Juttner Larmor power for τ -> 0 at any wall reflectivity and the blackbody flux of both walls for τ >> 1 (`synchrotron_transport`) |
| Q1 Klein-Nishina -> Thomson and Kompaneets | photon energy/m c², θ | thermal Compton energy exchange reaches the Thomson gain 4θK₃/K₂ per scattering, the recoil −ε and 4θ − ε (`thermal_compton`) |
| pair equilibrium (Q2, optically thick) | n/n_degenerate, T_e/m c² | Fermi-Dirac pairs reach the Juttner density and mass action when nondegenerate and 3ζ(3)θ³/(2π²) when ultrarelativistic, γγ → e⁺e⁻ in a Wien gas equals thermal annihilation (`pair_equilibrium`) |
| pair balance (Q2) | T_e/m c², optical depth | Svensson (1982) equilibria |
| hydrogenic recombination -> positronium formation | reduced mass | exact 1s capture (Stobbe and Milne) reproduces hydrogen at 10⁴ K, 1.58e-13 cm³/s, and its threshold limit, positronium is 4 α_H at twice the temperature (`positronium_formation`) |

Nuclear reactions ([nuclear reactions](nuclear-reactions.md)):

| Edge | Small parameter | Check |
|---|---|---|
| pionless EFT <-> Reid potential for pp | momentum/pion mass | S_pp(0) and Λ² agree within the EFT order ([pp fusion](pp-fusion.md), [EFT](pp-fusion-eft.md)) |
| N0/N1 -> N2 R-matrix -> N3 S factor | energy range of the fit | S(E) of the microscopic model against R-matrix fits and measured cross sections (D-T, D-³He, p-¹¹B) |
| N3 -> Maxwellian reactivity | none, quadrature | integrated Bosch-Hale S factor against their reactivity fit (`fusion_reactivity`), p-¹¹B from the S factor of Wang et al. (2026) against Nevins-Swain (2000) and Sikora-Weller (2016) |
| N4 non-Maxwellian kernels -> N3 | distance of f from a Maxwellian | beam-target reactivity averaged over a beam Maxwellian returns the N3 reactivity, cold-target limit sigma(E_cm) v_b (`fusion_beam_target`) |
| N5 nuclear elastic -> Coulomb | nuclear/Coulomb amplitude ratio | interference-free Rutherford limit at low energy and large impact parameter |
| plasma screening -> quantum plasma | coupling Γ, degeneracy | Salpeter weak-screening enhancement from the screening hierarchy |

Gravity ([gravity](gravity.md)):

| Edge | Small parameter | Check |
|---|---|---|
| G0 general relativity -> G1 post-Newtonian | v²/c², G M/(r c²) | binary orbits and perihelion advance, 3+1 against Einstein-Infeld-Hoffmann |
| G1 -> G2 Newtonian | v²/c² | 1PN corrections vanish at the stated order |
| G2 N-body -> G3 Vlasov-Poisson | 1/N | Plummer-sphere equilibrium (energies 3π/64 and -3π/32, virial ratio and half-mass radius, `plummer_equilibrium`), Jeans growth rate, cold collapse, two-body relaxation time against the Chandrasekhar operator |
| gravity <-> plasma many-body code | sign of the coupling | the same fast-multipole and Ewald sums with reversed sign reproduce the Coulomb results with charges of one sign |
| fuzzy dark matter -> cold dark matter | ħ/(m L v) | Schrödinger-Poisson -> Vlasov-Poisson through the Wigner map (as the quantum branch's Wigner -> Vlasov edge) |
| fuzzy-dark-matter soliton (Schrödinger-Poisson ground state) | none, identities | virial theorem 2K + W = 0, ε M = K + 2W, scaling ψ -> λ²ψ(λr), r_1/2 M = 3.925 (`fuzzy_dark_matter_soliton`) |
| self-interacting -> cold dark matter | σ/m | collision operator off reproduces collisionless dynamics |
| QUMOND -> Newtonian | a₀/g | with ν = 1 the second Poisson solve returns Φ_N to round-off, for g_N ≫ a₀ the correction is ∫(ν − 1) g_N dr, spherical (Plummer) and Kuzmin-disk fields obey the exact algebraic relation, deep-MOND v⁴ = G M a₀ (1 + √y), two masses: projection and flux identities (`qumond_limits`) |
| AQUAL -> Newtonian | a₀/g | high-acceleration limit is Newtonian gravity |
| G4 fluids -> G3 kinetic | Knudsen number | Jeans instability of the fluid against the kinetic growth rate: the kinetic root reaches the cold-fluid limit γ = 1 − (3/2)k² and vanishes as √(2/π)(1 − k²) at the Jeans length (`test_jeans`) |
| Ornstein-Uhlenbeck kinetic response -> collisionless and collisional limits (KL0) | nu/(k_par v_T), k_par v_T/nu | susceptibility functions against a Hermite-basis solution of the same equation with all conservation models, the plasma dispersion function as nu -> 0 and the closed form at k_par = 0 (`ou_susceptibility`), KiLCA closed forms |

Cross-branch overlaps: the relativistic collision operators sit in both the QED
and the classical collision hierarchy. Reaction products of N4 are sources of
the kinetic models whose radiation losses come from Q6, and cooling (Q6)
enters self-gravitating fluids (G4). Each coupling is checked by conservation
of energy and particle number across it.

## Tools: FortSym first, Lean selectively

FortSym is the primary engine. It drives several algebra engines behind one
representation, compares their zero tests, carries an assumption context,
computes series, and generates the numerical leaves of the code. A reduced
equation that is checked symbolically is then the one that is compiled.
Derivation scripts are Fortran generators like the existing ones and run in CI.

FortSym extensions, added upstream when a step needs them:

- noncommutative operator algebra: commutators, creation/annihilation
  operators, truncated Moyal star products;
- multi-parameter asymptotic series with ordering bookkeeping;
- Poisson brackets, symplectic forms and Lie transforms (guiding center,
  gyrokinetics);
- velocity-space Gaussian integrals and moments, gyroaverages (Bessel
  functions), the plasma dispersion function;
- tensor/index calculus, distributions (delta, principal value) for
  Klimontovich and Landau;
- export of a machine-readable step record (assumptions, order, residual,
  engine agreement) and, where possible, a proof trace.

Lean proves what algebra cannot: the logical structure and the analytic steps
of selected reductions, and the theorems that numerical certificates rely on.
Mathlib's PDE and asymptotic-analysis coverage is thin, so a full
formalization of, say, gyrokinetics is not a realistic target. Lean targets:

- structure of collision operators: conservation of number, momentum and
  energy, and the H-theorem of the Landau form;
- the unitary Duhamel bound and the Hermite/Bernstein residual theorems used
  by the quantum and ODE certificates;
- finite-order Moyal/Wigner identities and the hbar^2 Wigner -> Vlasov
  remainder in a simple setting;
- series identities such as Re psi(1 + i y) = -gamma + y^2 sum 1/(n(n^2+y^2))
  behind the Bloch correction;
- existing certificate theorems (contraction, SPD and adjoint bounds).

Where both apply, FortSym does the computation and emits the identity, and
Lean checks it (ring and field normalization, or a certificate of the
rewriting) rather than re-deriving it.

## First milestones

Each milestone pairs a derivation with a MILCA experiment:

- T1 Vlasov linear response -> dielectric function -> Landau root,
  Bohm--Gross and cold limits (C3, Q7).
- T2 Wigner -> Vlasov at O(hbar^2) via the Moyal expansion (Q7).
- T3 partial-wave momentum-transfer sum -> quantum Coulomb logarithm and the
  Bloch identity (Q1, QG6), with NRL, Gericke--Murillo--Schlanges and
  Brown--Preston--Singleton as literature checks.
- T4 first equilibrium BBGKY equation -> YBG -> Kirkwood/HNC closures (H1a).
- T5 Lorentz force -> guiding-center drifts and the magnetic-moment invariant
  to first order, then the gyrokinetic ordering.
- T6 Lenard--Balescu -> Landau -> Rosenbluth, conservation and H-theorem,
  with a Lean target for the structural identities.
- T7 drift kinetics -> radially local DK in (theta, alpha, lambda, x) with
  the finite-shear term -> bounce-averaged precession (NEO-RT Om_tB, shear
  on/off) and the quasilinear switch set
  ([DK0](../theory/derivations/drift-kinetics-dk0.md),
  [drift-kinetics.md](drift-kinetics.md)).
- T8 linearised resistive-viscous two-fluid MHD per n -> frozen-in limit
  A = xi x B0 and the static ideal current closure, slab layer -> FKR
  constant-psi Delta_layer, ideal limit -> Glasser-Greene-Johnson sheet
  ([response-unified.md](response-unified.md),
  [T8](../theory/derivations/response-r2-r4.md)): co-moving Ohm's law and
  ideal gauges, static ideal closure, constant-psi RI/VR layers (FKR,
  Cole-Fitzpatrick, SLAYER limit) and the pressure-tensor interface. Remaining: gyroviscous
  drift-MHD vorticity, Frieman-Rotenberg force terms, xi_par term of
  delta W_k, Glasser-Greene-Johnson sheet limit.

Errata against cited textbooks or papers are recorded next to the derivation,
with the exact reference and the checked correction.
