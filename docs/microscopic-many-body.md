# Microscopic relativistic many-body reference

A reference hierarchy beneath the continuum kinetic models, not the production
representation for macroscopic plasma calculations.

## Classical parent model

The deepest classical model is the multispecies relativistic
Maxwell--Lorentz many-body system: particle worldlines coupled to the
electromagnetic field. For particle \(i\) of species \(s\),

\[
\dot{\mathbf x}_{si}
=
\frac{\mathbf p_{si}}{\gamma_{si}m_s},
\qquad
\gamma_{si}
=
\sqrt{1+\frac{|\mathbf p_{si}|^2}{m_s^2c^2}},
\]

\[
\dot{\mathbf p}_{si}
=
q_s
\left[
\mathbf E(\mathbf x_{si},t)
+
\mathbf v_{si}\times\mathbf B(\mathbf x_{si},t)
\right],
\]

with microscopic sources

\[
\rho(\mathbf x,t)
=
\sum_{s,i}q_s\delta(\mathbf x-\mathbf x_{si}),
\qquad
\mathbf j(\mathbf x,t)
=
\sum_{s,i}q_s\mathbf v_{si}
\delta(\mathbf x-\mathbf x_{si}),
\]

and the full Maxwell equations. Relativistic Vlasov--Maxwell/FK is the highest
continuum mean-field reference, not the deepest microscopic model.

## Covariant action and self-field prescription

The covariant particle-field action is

\[
S
=
-\sum_{s,i}m_sc\int ds_{si}
-\sum_{s,i}q_s\int A_\mu\,dx^\mu_{si}
-\frac{1}{4\mu_0}\int F_{\mu\nu}F^{\mu\nu}\,d^4x.
\]

Variation yields Maxwell plus relativistic Lorentz dynamics. The self-field of
a point charge is singular, so three parts are kept distinct:

- exact mutual interparticle electromagnetic interaction;
- independent free electromagnetic field data;
- the selected self-force/radiation-reaction prescription.

Collision and correlation validation for tokamak conditions needs mutual
interaction but not radiation reaction. Where radiation reaction matters,
Landau--Lifshitz or another named regularized/renormalized model is a separate
physical choice. A numerically softened point charge is a different
microscopic model.

## Electrodynamic fidelity ladder

\[
\boxed{
\text{nonrelativistic Coulomb N-body}
\rightarrow
\text{relativistic Coulomb/electrostatic N-body}
\rightarrow
\text{relativistic Darwin N-body}
\rightarrow
\text{full Maxwell--Lorentz N-body}
\rightarrow
\text{direct retarded Lienard--Wiechert reference}
\rightarrow
\text{radiation-reaction extension}.
}
\]

Coulomb admission requires small \(v/c\), small \(\omega L/c\) and negligible
radiative loss on the observation interval, each with a model-remainder
status. Coulomb and Darwin are reduced models and benchmarks. The endpoint is
full relativistic Maxwell--Lorentz.

Direct Lienard--Wiechert evaluation is a field-eliminated formulation under a
retarded, no-incoming-radiation condition. It is not more fundamental than the
Maxwell initial-value problem, which may contain independent radiation.

## Statistical-reduction hierarchy

For the microscopic empirical distribution

\[
f_K(z,t)
=
\sum_i\delta(z-z_i(t)),
\]

the Klimontovich equation is exact. Ensemble averaging introduces fluctuation
correlations. Equivalently, the \(N\)-particle Liouville density generates the
BBGKY hierarchy. Write

\[
f_2(1,2)
=
f_1(1)f_1(2)+g_2(1,2),
\]

and similarly higher cumulants \(g_3,\ldots\), with a declared marginal
normalization (fixed-number marginals carry finite-\(N\) combinatorial
corrections). The reductions branch:

\[
\boxed{
F_N
\rightarrow
(f_1,g_2,g_3,\ldots)
\rightarrow
\left\{
\begin{array}{l}
\text{mean-field limit: Vlasov/continuum FK},\\
\text{weak-correlation closures: Balescu--Lenard/Landau/BB},\\
\text{retained correlations: cumulant/mean-force models}.
\end{array}
\right.
}
\]

Different closures take different asymptotic limits, so this is not a linear
accuracy ladder. The microscopic solver tests those limits directly.

Collective polarization, plasma oscillation and collisionless phase mixing
already occur in self-consistent Vlasov theory without a binary collision
operator. A resolved two-body encounter is a different observation from
collective mean-field motion. Landau describes accumulated small-angle
encounters in its kinetic limit. Balescu--Lenard also retains dielectric
dressing of weak correlations. Neither resolves irreducible three- or
higher-particle correlations. BBGKY is the hierarchy, not an effective
collision operator. A collision operator added to resolved interacting
particles needs a derived split that prevents double counting.

## Quantum many-body methods

The classical correlation hierarchy can use methods from quantum many-body
physics, and the quantum branch uses the reduced-density-matrix hierarchy
directly:

- reduced density/marginal hierarchies;
- cumulant/cluster expansions;
- pair-correlation and Jastrow-like ansatzes;
- dynamic low-rank factorizations;
- tensor trains/hierarchical Tucker;
- Green-function/response formulations;
- center-of-mass/relative-coordinate localization.

For example,

\[
g_2(z_1,z_2)
\approx
\sum_{\alpha=1}^r
a_\alpha(z_1)b_\alpha(z_2)
\]

can make an explicit pair-correlation model tractable, at the cost of an
explicit truncation defect.

## Exact particles versus macro-particles

A marker with charge \(wq\) representing \(w\gg1\) physical particles changes
fluctuation amplitudes, close collisions and pair correlations:

\[
\boxed{
\text{PIC/PIF macro-particles are not exact microscopic coarse graining.}
}
\]

A finite blob changes short-range interactions unless its form factor is part
of the declared model. The physical finite-\(N\) model keeps the physical
particles and accelerates force evaluation, not particle count.

## Fast interaction algorithms

Electrostatic and periodic hierarchy:

1. direct \(O(N^2)\) pair sum as the small-\(N\) oracle;
2. FMM/treecode with controlled force error;
3. Ewald/spectral-Ewald/P3M for periodic long-range Coulomb interaction;
4. near/far decompositions with exact or controlled near encounters and
   accelerated smooth far fields.

For full electrodynamics, large-\(N\) production evolves Maxwell fields
locally instead of summing retarded pairs. Direct retarded
Lienard--Wiechert interaction is a small-\(N\) oracle. Space-time FMM,
hierarchical retarded kernels or exact near pairs with field-mediated far
interaction compete with the field solve at matched error.

An FMM approximation with verified tolerance changes numerical error. A
macro-particle changes the physical finite-\(N\) model.

## Species

The microscopic state is multispecies through \((m_s,q_s,N_s)\).
Electron-electron, electron-ion, ion-ion, impurity, pair-plasma and energetic
minority interactions need no separate collision formula. External fields,
walls or radiation couple through the same contracts as the continuum models.

## Microscopic observables

- two-body deflection and cross sections;
- pair correlation \(g_{ab}(r)\);
- static structure factor \(S_{ab}(k)\);
- dynamic structure factor \(S_{ab}(k,\omega)\);
- dielectric response \(\epsilon(k,\omega)\);
- force and velocity autocorrelation functions;
- Green--Kubo diffusion, conductivity, viscosity and heat conductivity;
- slowing-down and pitch-angle diffusion;
- multispecies momentum and energy equilibration;
- magnetized collision and finite-Larmor corrections.

These connect microscopic dynamics to kinetic collision and transport
closures. Temperature relaxation alone does not validate a closure.

## Classical cases

Shared code: the species and unit record (`src/core/species.f90`), the
symbolic Coulomb, uniform-sphere and Ewald source
(`gen/milca_symbolic_physics.f90`), Ewald parameters chosen from a tolerance
with a shell-sum truncation bound (`src/pairs/ewald.f90`) or PME, and one
general-N FortNum Strang kick-drift-kick integrator (`src/pairs/nbody.f90`)
with tiled direct and Ewald sums, an encounter-resolved step and fail-closed
coincidence checks. No softening is used.

| ID | Case | Document | Oracle |
|---|---|---|---|
| C0 (M0) | Two-body repulsive Coulomb encounter against a neutral contact | [interaction-laboratory.md](interaction-laboratory.md) | Rutherford deflection, energy and angular momentum |
| C1 | Periodic classical two-electron quench ensemble, matched to the quantum Q0 pair | [classical-pair.md](classical-pair.md) | statistical simultaneous bin intervals |
| C2 | Isolated 32-electron cloud in a neutralizing sphere, with and without an impurity | [microscopic-cloud.md](microscopic-cloud.md) | Gauss law, harmonic orbit |
| C3 (M3) | Periodic 3D3V OCP plasma oscillation from paired perturbed/unperturbed runs | [ocp-microscopic.md](ocp-microscopic.md) | linear Vlasov, Landau root, Bohm--Gross |
| C4 (M4) | Debye shielding around a weak impurity, L = 4 lambda_D | [ocp-microscopic.md](ocp-microscopic.md) | periodic screened-Poisson Green function |
| H1a (M5/M7) | OCP correlation hierarchy: g2, S(k), g3, Ursell U3, c3, Kirkwood defect, YBG closures, HNC, Gamma = 0.1..30 | [correlation-hierarchy.md](correlation-hierarchy.md) | Potekhin--Chabrier energies, tabulated MC |

Physics constraints on C3 and C4:

- A uniform translation in a periodic OCP is not a charge-separation
  oscillation.
- At L = 4 lambda_D the smallest wave number has k lambda_D = pi/2, so the
  warm box is compared with its full finite-k response, never with the cold
  Langmuir limit.
- Exponential screening must emerge from the particles. The isolated Yukawa
  curve is an overlay with a finite-box model difference. Linear response
  holds only outside the nonlinear radius |qQ|/(4 pi eps0 k_B T). The
  responsive species defining lambda_D are stated.
- A weak repulsive impurity in an electron OCP avoids classical attractive
  collapse. Mobile ions are a separate population model.
- Single-trajectory tangents are meaningful for a few plasma periods only,
  because the position-tangent norm grows at a rate of order omega_p.
  Ensemble-mean sensitivities need a linear-response or shadowing estimator.

## Correlations beyond the pair level

From the OCP correlation hierarchy ([correlation-hierarchy.md](correlation-hierarchy.md)),
sampled by canonical Metropolis Monte Carlo with exact incremental Ewald sums:

- On triangles with sides below 3a the Ursell function U3 is as large as the
  pair products at every Gamma, but most of it is
  Kirkwood superposition. The superposition-connected c3 is small and grows
  with Gamma.
- In the first YBG equation the exact conditional mean force reproduces g2,
  the first-order closure fails from Gamma ~ 1, Kirkwood superposition fails
  in the energy above Gamma ~ 1, and HNC stays accurate.
- Finite-N canonical marginals need the 1/N normalization, the closure input
  needs the perfect-screening projection, and the triplet measure needs exact
  triangle clipping (coarse quadrature gives a spurious floor in
  \(\|c_3\|^2\)).

A pair-level closure with superposition is adequate for Gamma <~ 1, a
self-consistent closure (HNC or beyond) is required above, and c3 and the
Kirkwood defect are the indicators for correlation-order promotion. The
quantum analogue is in
[quantum-microscopic-validation.md](quantum-microscopic-validation.md#findings-that-change-the-plan).

## Adaptive near/far, correlation and quantum refinement

A controlled interaction split

\[
G=G_{\rm near}+G_{\rm far}
\]

lets far interactions use FMM/Ewald/P3M or a Maxwell field solve while rare
near encounters use direct high-accuracy pair dynamics.

In a hot nondegenerate electron plasma a rare encounter can be promoted to a
quantum two-body scattering problem when a diffraction indicator such as
\(\lambda_{\rm dB}/b\) becomes large, and returned as an asymptotic outgoing
classical state or transition kernel if the coarse-graining assumptions hold.
[hybrid-encounter.md](hybrid-encounter.md) does this for test electrons in a
Maxwellian background: encounters with eta < 1 and impact parameter below a
partial-wave switch radius b_s are promoted to an l-local quantum ring kernel
with exact Kepler lift and projection.

Local-pair promotion does not cover Fermi degeneracy or exchange. For
\(\Theta=T/T_F\lesssim O(1)\) the promoted object is a region or species
quantum state (Wigner, HF, quantum kinetic).

BBGKY correlation order can be adaptive: estimate the omitted \(g_{k+1}\)
defect of a hierarchy kept through \(g_k\), and activate a richer correlation
model or a direct microscopic box where its observable-weighted effect
matters. Near/far matching, quantum/classical promotion and correlation-order
switching all carry explicit interface and information-loss errors
([adaptive-multiscale-uq.md](adaptive-multiscale-uq.md)).

## Computational scope

The microscopic branch resolves a statistically meaningful local volume over
microscopic lengths and times and connects its observables to continuum
closures. A low-\(N_D\) surrogate is not the microscopic tokamak plasma. It
tests asymptotic scaling and closure convergence.

### Debye-volume conventions

\[
\Lambda_s=n_s\lambda_D^3,\qquad
N_{D,s}=\frac{4\pi}{3}\Lambda_s,\qquad
N_s=\Lambda_s(L/\lambda_D)^3.
\]

The responsive species and Debye-length convention are fixed per scan. A
coupling scan varies physical density, temperature and charge consistently.
Larger weights on fewer markers are a different finite-\(N\) experiment.

Independent scan axes:

| Axis | Measured quantity | Interpretation |
|---|---|---|
| Collective mean response | Mean potential, screening length, plasma frequency, dielectric response | Convergence toward the matching continuum limit |
| Finite-particle fluctuations | Density variance, force fluctuations, normalized correlation and structure spectra | Declared finite-\(N\) physical dependence |
| Effective collisions | Drift/diffusion, short-time increments, correlation integrals | Normalized rates under the closure's hypotheses |
| Geometry and boundaries | \(L/\lambda_D\), periodic images, radial observation window | Finite-domain effects separate from coupling |
| Estimator and averaging | Independent ensembles, autocorrelation, averaging time | Statistical uncertainty and bias separate from numerical error |

The independent-count fluctuation scale \(\Lambda^{-1/2}\) is an estimate,
not a confidence interval for an interacting plasma. Temporal samples are
correlated, and radial bins are not independent observations. The averaged
potential, not a frame's particle picture, is compared with the equilibrium
screening prediction. A thermostat changes the dynamical model.

Mean response can converge before fluctuation amplitudes or collision rates
match the target plasma. The weak-coupling rate is schematically
\(\nu/\omega_p\sim C\ln\mathcal L/\Lambda\), with
\(\ln\mathcal L=\ln(b_{\max}/b_{\min})\), where the cutoffs and \(C\) depend
on species, model and convention. Replacing it by \(\ln\Lambda\) is an
asymptotic illustration, not a calibrated rate. An \(O(\Lambda^{-1})\)
finite-coupling correction must be derived or checked for the chosen
observable. Normalized structure factors can keep a nontrivial screened
limit, so not all correlations vanish as \(\Lambda\to\infty\).

For \(n_e=10^{20}\,\mathrm{m}^{-3}\), \(k_BT_e=10\,\mathrm{keV}\), electrons
only: \(\lambda_{De}=74.3\,\mu\mathrm m\), \(\Lambda_e=4.1\times10^7\),
\(N_{D,e}=1.7\times10^8\). Low-\(\Lambda\) boxes can validate the collective
limit without reproducing this case's collision rate or noise.

### Dimensionality and boundaries

The microscopic box is 3D3V. A planar projection, radial histogram or
spherical average is an observable, not a constraint on the motion. A line or
sheet of point charges interacting through \(1/r\) is a different constrained
model. A shell or slab reduction requires derived interactions,
phase-space measures and a model-error statement.

Periodic Coulomb needs the periodic Green function, neutralizing background,
potential gauge and electrostatic boundary convention. Minimum image or
cut-off \(1/r\) is a different force law. The periodic oracle uses a checked
Ewald or equivalent sum before accelerated P3M/FMM actions are compared.
Numerical force tolerance is distinct from physical softening, excluded self
force, particle shape and finite-domain model errors
([Debye response](https://farside.ph.utexas.edu/teaching/plasma/lectures/node7.html),
[LAMMPS long-range conventions](https://docs.lammps.org/kspace_style.html)).

### Trajectory bounds

Pair-force antisymmetry, the energy-gradient identity and Rutherford
scattering are the initial gates of an interaction. A periodic action also
needs checked reciprocal and real-space tails, background and self terms.
Close encounters, minimum separation and domain or chart events define the
derivative and certification domain. Pair forces are tiled, and the logical
all-pairs matrix is never stored.

A conserved numerical energy or an enclosed instantaneous force is not a
trajectory bound. A deterministic trajectory band needs derived stability
amplification and integration and force remainders. Statistical intervals,
finite-domain effects and closure differences stay separate.

## Relation to the quantum branch

Within classical plasma physics, Maxwell--Lorentz many-body dynamics is the
bottom of the hierarchy. The quantum branch covers degeneracy,
exchange and diffraction, Wigner and quantum kinetic models,
reduced-density-matrix and cumulant methods. In hot fusion plasmas quantum
diffraction can set the short-distance cutoff for close electron encounters
while collective Debye-scale dynamics stays classical. The classical branch
validates the classical closure, and the quantum branch quantifies where it
fails. QED effects (pair creation and annihilation, quantized radiation,
strong-field cascades, radiative corrections) are external
([quantum-plasma.md](quantum-plasma.md)).
