# Collision models and discrete structure

Extends the [design](../DESIGN.md) and the
[certification contract](certification.md). Numerical leaves follow the
[fortsym policy](tooling.md).

## Independent choices

The [microscopic branch](microscopic-many-body.md) separates collective
response, resolved binary encounters and connected higher-particle
correlations. Screening and plasma oscillations are testable with Coulomb
particles or collisionless mean-field equations without a collision closure.
BBGKY is the marginal hierarchy. Landau, Balescu--Lenard and Beliaev--Budker
are effective operators with distinct asymptotic hypotheses. A resolved pair
interaction and an imposed collision term for the same pair double count.

The physical collision model, its nonlinear or linearized action, the discrete
conservation and entropy treatment, and the certificate scope are separate
choices. Each changes a stated mathematical or numerical contract. A
conservative discrete update is not a continuous-solution certificate. An
accurate enclosure for a simple model is not a bound on omitted physical
effects.

The GENE-X
[collision module](https://phoenix-public.pages.mpcdf.de/genex/module/op_coll_m.html)
has a common collision base with BGK, LBD, Lorentz and FPL types on grid and
spectral implementations. MILCA borrows only this operator hierarchy. Its
gyrokinetic equations and discretizations differ in scope from the full-orbit
relativistic target here.

## Operator family table

`N_s` is the particle number of species `s`, `P` the total kinetic momentum and
`K` the total kinetic energy of an isolated collision system. Entropy
statements refer to positive admissible distributions and the exact specified
closure. Sources, prescribed reservoirs, momentum boundaries and fields can
change the balances. Application cost is qualitative. Certificate difficulty
also depends on domain, norm and stability regime.

[Structural contracts](adjoints-structure.md) declare weighted adjoints,
collision sign, invariant complement, entropy and Onsager–Casimir scope for
each construction. Removing a nullspace does not alone prove a uniform Coulomb
whole-velocity spectral gap. The derivative of fixed-target Krook can be
self-adjoint and dissipative without physical pair conservation. Nonlinear
models need their actual linearization or bracket, not blanket adjoint flags.

| Model or action | Purpose and physics | Conditional structure | Omitted physics or restriction | Work and certification hurdle |
|---|---|---|---|---|
| `none` | Collisionless reference | Zero collisional moments | All collisions | No collision work. Kinetic and field certification can still be hard |
| `krook` | Fixed-target relaxation | Target-dependent balances | Coulomb rates and reaction | Local. Source/reservoir theorem |
| `bgk` | Moment-matched relaxation | `N_s,P,K`, entropy for the chosen conservative construction | Detailed drag/diffusion | Moments and local action. Multispecies target/entropy proof |
| `lorentz` | Angular scattering in a prescribed heavy background | Test-species number and speed-dependent energy | Slowing down and field-particle reaction. Momentum reservoir | Sparse angular action. Frequency/domain bounds |
| `lbd` | Lenard–Bernstein/Dougherty drag and isotropic diffusion | Pair conservation and entropy for a specified valid closure | Coulomb high-energy rates and anisotropic diffusion | Local FP. Moment coefficients and discrete correction bounds |
| `hirshman_sigmar` / `sugama` | Reduced linearized moment/friction model | Conservation and adjoint/entropy properties under the selected formulation | Exact nonlinear Coulomb kernel | Moment response. Model-specific linear stability |
| `landau_test` | Nonrelativistic differential/test-particle action | Number. Exchange with fixed reservoir | Field-particle reaction and nonlinear correction | Fixed-background coefficients. Continuous transport/diffusion bounds |
| `landau_field_only` | Integral/field-particle diagnostic | Meaningful in its paired decomposition | Not a standalone physical evolution model | Perturbation potentials. Diagnostic identity bounds |
| `landau_linear` | Full first-order Coulomb action | Linearized invariants and entropy dissipation around an appropriate equilibrium | Quadratic perturbation term | Potential response. Constrained linear stability |
| `landau_nonlinear` | Full nonrelativistic small-angle closure | `N_s,P,K`, H-theorem under its assumptions | Relativity, detailed dressing, hard close encounters | Nonlinear potentials. Derivatives and infinite complements |
| `bb_test` / `bb_field_only` | Relativistic test/field components | Reservoir or diagnostic structure as above | Other decomposition components | Relativistic coefficient/potential bounds |
| `bb_linear` | First-order Beliaev–Budker action | Relativistic linearized invariants under stated equilibrium assumptions | Quadratic perturbation term | Relativistic constrained stability |
| `bb_nonlinear` | Relativistic small-angle production closure | Relativistic `N_s,P,K`, H-theorem | Detailed dielectric dressing and hard collisions | Nonlinear relativistic potentials and complements |
| `balescu_lenard` | Dynamically screened weak correlations | Invariants/H-theorem for the specified admissible model | Strong close collisions. Not automatically relativistic | Dielectric/resonance work and stability bounds |
| Matched screened/hard | Defined overlap-subtracted closure | Must be derived and proved | Higher correlations still closed | Screening, scattering, overlap and closure analysis |
| Mean-force closure | Effective equilibrium correlations | Model-specific equilibrium and balances | Nonequilibrium higher correlations approximated | Pair data and applicability estimates |
| Truncated BBGKY | Explicit low-order correlations in a small reference problem | Depends on truncation and boundary model | Higher hierarchy terms | High-dimensional reference and remainder theorem |
| Direct classical N-body/MD | Resolved pair interactions for small strongly coupled reference systems | Microscopic Hamiltonian invariants for the declared pair potential/integrator | Quantum effects. Impractical for large kinetic systems | Pairwise/long-range force accuracy, finite-size/statistical connection to continuum observables |

Krook is `C=-nu(f-F_target)` with a prescribed target. Matching the target
normalization does not conserve number for arbitrary `f`. The relevant moment
must agree or a reservoir supplies the difference. BGK recomputes the target
from moments. Relativistic BGK needs a compatible relativistic target and
invariant construction, not a reused nonrelativistic Maxwellian.

Lorentz scattering uses a documented normalization, for example
`C=(nu_D(p)/2) Delta_Omega f`, with degree-`l` eigenvalue `-nu_D(p) l(l+1)/2`.
A bounded manufactured frequency gives an early oracle. Physical
low-momentum behavior and the `v^-3` asymptote need their own domain treatment.
Angular diffusion conserves radial energy but exchanges momentum with the
prescribed background.

The [improved Sugama model](https://arxiv.org/abs/1906.07427) is a reference
for reduced linearized friction-flow relations and conservation. Its
adjointness and entropy properties hold only under its precise equilibrium,
species and collisionality assumptions.

## Microscopic closure oracle

A multispecies relativistic Maxwell--Lorentz finite-\(N\) reference produces
collisions and correlations from mutual electromagnetic interaction, without an
imposed collision operator. It measures slowing-down, pitch-angle diffusion,
momentum and temperature relaxation, pair correlations, structure factors,
dielectric response and Green--Kubo transport. These are compared with Landau,
Beliaev--Budker, Balescu--Lenard and mean-force closures at matched
dimensionless parameters.

Two-particle scattering is the smallest oracle. Debye shielding is a collective
oracle: a weak test charge is screened by the microscopic plasma itself, not by
an inserted Yukawa pair potential.

The connection runs through Klimontovich/Liouville and the BBGKY marginals and
cumulants \(g_2,g_3,\ldots\). Explicit pair-correlation closures may use
low-rank or tensor representations and carry their own truncation error. See
[microscopic-many-body.md](microscopic-many-body.md).

## Quantum collision corrections

The classical hierarchy fails at short distance or high degeneracy. Separate
named quantum models are:

- quantum-diffraction corrections and cutoffs,
- exchange symmetry,
- Pauli blocking,
- Uehling--Uhlenbeck-like kinetic operators,
- quantum Lenard--Balescu and dielectric closures,
- quantum mean-force and correlated closures.

A hot tokamak plasma is strongly nondegenerate, yet quantum diffraction can
still set the short-distance collision scale. A degenerate stellar or dense
plasma requires Fermi occupations and blocking throughout the kinetic closure.
Every quantum correction states its statistics, dispersion, screening and
collision assumptions and keeps its classical limit as an oracle. See
[quantum-plasma.md](quantum-plasma.md).

## Shared pair primitive

For Landau or Beliaev–Budker with fixed masses, charges, pair coefficients and
Coulomb-logarithm prescription, the bilinear primitive `Q_ab(g_a,k_b)` is the
action on species `a` with potentials generated by species `b`.

For `f_a=F_a+h_a` and `f_b=F_b+h_b`, bilinearity gives exactly

$$
Q_{ab}(f_a,f_b)=Q_{ab}(F_a,F_b)+Q_{ab}(h_a,F_b)
+Q_{ab}(F_a,h_b)+Q_{ab}(h_a,h_b).
$$

The test-particle action is `Q_ab(h_a,F_b)`, the field-particle action
`Q_ab(F_a,h_b)`, the linear action their sum and the nonlinear correction
`Q_ab(h_a,h_b)`. The species action sums over partners. The full nonlinear
operator is `sum_b Q_ab(f_a,f_b)` and never passes one species array as both
arguments of a cross-species pair.

The background term `Q_ab(F_a,F_b)` vanishes only for a reference that is a
collisional equilibrium. Maxwellian species with unequal temperatures or drifts
exchange momentum and energy, so a nonequilibrium reference keeps this term.
Spatially varying backgrounds can also leave orbit, field or source residuals
that the perturbation form keeps.

The test action is differential in its first argument because the background
potentials are fixed. The field action depends nonlocally on the perturbation
through its potentials, even when these come from differential radial solves.
This differential/integral split is the one compared with NEO-2-like codes.
`field_only` is a diagnostic, not a physical collision closure.

A Coulomb logarithm or other pair coefficient that depends on `f` breaks
bilinearity, and its variation enters the Jacobian and the certificate. The
self-consistent dielectric of Balescu–Lenard and moment-dependent LBD/BGK
coefficients likewise need additional terms.

For fixed coefficients,

$$
DC(F)h=\sum_b[Q_{ab}(h_a,F_b)+Q_{ab}(F_a,h_b)].
$$

Bilinear composition, a fortad JVP through fortsym emission and a
finite-difference diagnostic are compared. Agreement detects wiring or
derivative errors but does not prove that the common formula is the intended
continuous operator, so exact harmonic, equilibrium and pair-exchange oracles
remain. An entropy theorem for linearized perturbations is distinct from a
nonlinear H-theorem for arbitrary signed `h`.

## Discrete conservation treatment

Ulbl, Michels and Jenko
([Contrib. Plasma Phys., doi:10.1002/ctpp.202100180](https://onlinelibrary.wiley.com/doi/full/10.1002/ctpp.202100180))
use a number-conserving finite-volume LBD form with modified mixing quantities
that enforce discrete momentum and energy conservation to arithmetic precision.
Their gyro-averaged formula does not transfer to full-orbit momentum
coordinates.

A flux or metric-bracket discretization has the right nullspace by
construction. Otherwise the raw invariant defects `delta I_k=<psi_k,C_h>` are
measured with the solver's discrete moment functionals. With correction
functions `chi_j` and `B_kj=<psi_k,chi_j>`,

$$
B\lambda=-\delta I,\qquad
\widetilde C_h=C_h+\sum_j\lambda_j\chi_j.
$$

A correction is minimal only with respect to a declared norm and admissible
subspace. The small constrained system must be solvable with sufficient
conditioning. Unequal species grids require paired correction and scaling.
Species particle number, total vector momentum `p` and energy use the physical
quadrature measure. Energy is `p²/(2m_s)` for nonrelativistic and
`(gamma_s-1)m_s c²` for relativistic models.

In a complete harmonic basis, number and energy sit in degree zero and momentum
in degree one. The correction may be supported there if radial and species
constraints permit. Only the paired total exchange vanishes, not each species'
exchange moment.

A test-particle or Lorentz reservoir model exchanges momentum or energy by
design, and imposing closed-system invariants changes its physics. Its metadata
forbids closed-system conservation modes. Conservative
projection does not preserve positivity, entropy dissipation, adjointness or
consistency automatically. Each claimed property is proved for the corrected
operator, and a failed property is a separate capability gap.

The certifier bounds the correction relative to the continuous operator,
including its derivative where needed. A conservative corrected discrete root
is not a root of the continuous equation, so the correction defect enters the
residual and stability budget. Floating-point moment cancellation is a
diagnostic. Rigorous arithmetic encloses the remaining balance error.

## Interface and metadata

The interface exposes model selection and batch `apply`, then `jvp` and
certificate-bound actions. The implementation is selected outside hot loops. A
collision kernel knows pair data, basis or grid and local distribution inputs,
not Newton, MPI decomposition, time driver, plotting or file formats. One pair
implementation serves the nonlinear, linear, test and field actions.

A run's capability record holds:

- model identity and version, pair coefficient prescription, reference state,
  action, kinematics and physical applicability,
- expected invariants and entropy or adjoint claims with assumptions and
  theorem identities, reservoir exchanges and diagnostic-only restrictions,
- discrete scheme and correction, its proven properties, and measured balance
  defects separate from continuum identities,
- generated-kernel provenance, CPU/CUDA support and independent test status,
- certificate support for a named domain and norm, and for the run the verified
  proof level, radius or tube, observables and unmet obligations.

A backend-level `certified=true` flag is insufficient because a supported
certifier can fail for particular data, resolution, reference or stability
margin. Physics fidelity, discrete structure and run-specific proof strength
are separate fields, and an unimplemented or failed case is never reported as
certified.

## Mixed species and reservoirs

Species representation and pair physics are separate choices with a
compatibility gate. FK–DK/GK pairs require the coordinate transforms,
phase-space measures, spatial and velocity effects of the reduction, and field
action. A lift/parent-pair/projection construction is a starting expression,
not a proof that arbitrary projections preserve the coupled physics. Pair
balances use the model's invariant functionals and field contributions.
Conservative correction cannot repair an inconsistent model. See
[hybrid coupling](species-models.md#mixed-collision-pairs).

Fixed finite-temperature ions are a prescribed collision distribution. A
charge-only neutralizing background is not. Electron self-collisions keep their
closed invariants, and electron–reservoir momentum and energy transfer is
reported, not projected to zero. Evolved ions keep the reservoir limit as a
comparison.

## Certified model differences

For matching inputs and observables, independent certified intervals `I_i`
give differences `I_j-I_i` between Lorentz, test-particle (TP), full
linearized, nonlinear Landau and Beliaev–Budker (BB) predictions, and between
screening or matching choices. Claiming a tracked solution family rather than
a difference of two solutions needs a branch correspondence theorem.

TP versus TP plus field-particle isolates that choice if all other definitions
are fixed. Nonlinear versus linearized keeps the same reference, forcing and
perturbation conventions. Landau versus BB changes kinematics as well as
collisions. Nonrelativistic Balescu–Lenard versus BB is not a pure screening
comparison. Model differences bound real-plasma error only with an additional
model-reduction theorem.
