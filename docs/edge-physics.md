# Edge, reactions, neutrals and surfaces

## Independent choices

Edge/SOL/divertor calculations use the same species, bulk, field and time
operators as core calculations. Add independent choices for cross-field
transport, neutral transport, reactions, radiation, sheath treatment and
material surfaces. There is no separate `edge_mode` physics implementation.
Geometry is physical Cartesian space with optional charts and field-line
maps, as specified in [geometry](geometry.md). Nested surfaces are optional,
and open lines, islands, stochastic regions, separatrices and X-points are valid
physical domains. Field-line maps must terminate correctly at material walls.

| Axis | Intended choices |
|---|---|
| Plasma | Fluid/Braginskii, PK, DK, GK, FK; compatible bulk models |
| Cross-field transport | Prescribed flux; diffusive/convective closure; resolved fluctuations |
| Neutrals/gas | Fixed, reaction-diffusion, multispecies/compressible fluid, deterministic kinetic, DSMC/Monte Carlo |
| Reactions | Effective/EEDF rates, collisional-radiative/internal-state networks, distribution-aware rates, differential kernels |
| Radiation | Optically thin; opacity/escape; grey/multigroup/moment transport; angular/provider path |
| Sheath | Analytic/kinetic boundary closure; locally resolved FK/Poisson layer |
| Surface | Conductor/dielectric; surface charge; absorption/reflection; recycling/pumping; sputtering/emission; reactive coverages |

Edge quantities on the transport time scale (wall heat and particle loads,
impurity content, radial electric field) are solved as steady states of the
transport equations, kinetic where closures fail, with Newton--Krylov on the
residual rather than by time integration. Time-resolved turbulence enters only
through its transport, from a closure or a resolved provider, where the
steady model misses the observable. Gyrofluid and gyromoment models precede
gyrokinetics in the edge for the same reason
([model family](model-family.md)): each step up the hierarchy is taken only
where the cheaper model's error bound fails.

A prescribed turbulent transport closure and resolved turbulence must have a
defined scale partition, otherwise transport is double-counted.
Their closure error is separate from numerical error. A fluid exhaust model
and a kinetic sheath patch must exchange matching particle, charge, momentum,
energy and electromagnetic boundary fluxes. Spatial model adaptation requires
a derived interface and a reduction bound, not merely a changed array layout.

## Scope and ownership

The edge layer covers steady and transport-time-scale plasma edge,
scrape-off layer (SOL), divertor, neutral, impurity and wall physics. It is
not a turbulence code by default. Turbulence enters as described above.

| Concern | Owner |
|---|---|
| Meshes, finite-element spaces, quadrature, traces, residual/JVP/VJP assembly, solvers | FortFEM and the other generic libraries ([tooling](tooling.md)) |
| Species, equations, closures, reactions, sheath and wall physics, scenarios, coupling, diagnostics | MILCA |
| Charged and neutral characteristics, Monte Carlo and continuum | MILCA |
| Atomic and surface data | data files in documented formats, read by MILCA |

MILCA has no runtime dependency on other edge, neutral or tracer codes.
Other codes exchange fields, plasma backgrounds, walls, sources and tallies
with MILCA through documented data formats, and benchmark comparisons use the
same formats. The generic libraries do not depend on MILCA.

Each edge kernel is a small module with its own test, so that it can be
reused elsewhere by hand. The first kernels live in `src/edge/`:

| Module | Content |
|---|---|
| `milca_edge_species` | `edge_species_t`: the shared `species_t` with charge in units of e, plus proton and nucleon counts and the internal energy of the bound state |
| `milca_edge_reactions` | mass-action network with per-event proton, nucleon, charge and energy ledger, sources and their derivatives |
| `milca_edge_rate_table` | tabulated rate coefficient k(T_e, n_e) with derivatives |
| `milca_edge_surfaces` | named boundary and material surface regions |
| `milca_edge_background` | prescribed background B1: two-point model with floating sheath on slab, cylinder and torus field lines ([edge background](edge-background.md)) |
| `milca_edge_background_wall` | triangulated B1 walls with sheath particle and energy flux densities |
| `milca_edge_wall_slab`, `milca_edge_wall_mc` | thermal test ions between absorbing walls, continuum and Monte Carlo ([wall loads](edge-wall-loads.md)) |

A reaction r with reactant counts \(\mu_{ar}\) and product counts
\(\pi_{ar}\) has the event rate and sources

$$R_r=k_r\prod_a n_a^{\mu_{ar}},\qquad S_a=\sum_r(\pi_{ar}-\mu_{ar})R_r,$$

so \(k_r\) has the unit \(\mathrm{m}^{3(m_r-1)}\,\mathrm{s}^{-1}\) with
molecularity \(m_r=\sum_a\mu_{ar}\). A network accepts a reaction only if
protons, nucleons and charge balance and the energy ledger

$$\sum_a(\pi_{ar}-\mu_{ar})E_a+Q_r^{\rm th}+Q_r^{\rm rad}=0$$

closes, with species internal energies \(E_a\) and the per-event energies
\(Q_r^{\rm th}\) released to the thermal pool and \(Q_r^{\rm rad}\) to
radiation. The network returns \(\partial S/\partial n\) and
\(\partial S/\partial k\) for implicit solves. Rate tables are interpolated by
FortNum cubic splines, which are C², and queries outside the tabulated domain
are rejected.

## Neutral transport and practical references

Neutral atoms and molecules are ordinary populations with zero charge and
appropriate mass/internal states. The same hierarchy also supports reacting
heavy gas through reaction-diffusion and multispecies compressible flow before
a kinetic/DSMC description is needed. A deterministic kinetic neutral equation
uses streaming plus elastic, charge-exchange and reaction operators. It shares
physical geometry, reconstruction, sources and output with charged species,
without a Lorentz force.

MILCA solves neutral transport with its own formulations: Monte Carlo
tracing along characteristics, and continuum fluid or kinetic models. The
two check each other. Published kinetic-neutral results and open codes such as
[KN1DPy](https://github.com/PlasmaFAIR/KN1DPy) are the external references.
A deterministic Boltzmann neutral model is a later certificate goal.

Monte Carlo sampling produces statistical uncertainty. A confidence interval
is never labelled a deterministic enclosure. A coupled plasma result cannot
claim a deterministic certificate for the full neutral/plasma problem unless
all neutral contributions used by the theorem have deterministic bounds.
Possible partial results include certification conditional on an explicitly
prescribed neutral source, with the source's statistical uncertainty reported
separately. A fixed random seed improves reproducibility, not mathematical
certainty.

## Species and reaction graph

Explicit charge states `X^0,...,X^Z` form the parent representation. Each can
have its own transport model. Coronal equilibrium, bundled charge states and
other population reductions are declared closures with reconstruction rules,
so 75 full tungsten distributions need not be evolved.

A reaction has reactants/products, stoichiometry, internal-state changes,
rate or differential cross-section data, product distributions and reservoir
exchanges. With signed stoichiometric coefficients `nu_ar`, number-density
sources obey

$$S_a=\sum_r\nu_{ar}R_r.$$

Check charge and nuclei conservation algebraically from every reaction record.
Momentum and energy require the velocity-resolved products and internal
energies as well. Stoichiometry alone cannot prove those balances.
Charge exchange may leave each population's particle count unchanged while
exchanging its velocity distribution, so a zero net stoichiometric source must
not suppress its kinetic collision action.

Hydrogen isotope benchmarks begin with atoms and ions. Introduce molecules,
molecular ions, negative ions and vibrational/electronic states when required
by the chosen dissociation, MAR/MAD or detachment case. Reaction definitions
must distinguish isotopes and specify units, thresholds and binding energies.
Impurities enter through the same species/reaction/transport path.

## Atomic-data fidelity

| Level | Data and action | Acceptance requirement |
|---|---|---|
| A0 | Effective rates `n_e n_X K(T_e,n_e)` | Declared electron distribution assumption and table domain |
| A1 | State-resolved collisional-radiative population equations | Level coverage, transition balance and stiffness bounds |
| A2 | Cross sections integrated against distributions | Correct measures, thresholds and rigorously enclosed quadrature |
| A3 | Differential reaction kernels | Product distributions and pair/reservoir momentum/energy exchange |

The ADAS [ADF11](https://open.adas.ac.uk/adf11) format supplies derived effective
ionization, recombination, charge-exchange and radiated-power data classes.
[ADF04](https://open.adas.ac.uk/adf04) holds resolved level/rate collections
whose included channels vary by file. Inspect the actual dataset comments.
An effective Maxwellian rate is not an arbitrary-distribution cross section
and cannot in general be inverted uniquely to recover one. Differential product
kernels need additional data when the chosen source does not contain them.

Atomic, molecular and surface data are kept apart from the code. Kernels
read them through one data interface, and each source format has a reader
that maps it onto that interface, so any dataset a user holds (ADAS ADF
files, EIRENE-format fits, LXCat cross sections, own tables) plugs in without
code changes. The repository ships readers, fetch scripts and owned fits of
published formulas, never third-party data files. The default data set is
fetched at build or install time from sources whose terms allow commercial
use and redistribution, such as the IAEA
[CollisionDB](https://db-amdis.org/collisiondb/) and
[pwiDB](https://db-amdis.org/pwidb/) (CC BY 4.0). Sources with narrower terms
are never fetched by default. Users who hold the rights point MILCA at their
copy and are responsible for using it within its licence.

Tests use the fetched default data and analytic or owned fits. Tests on other
datasets read them from a user-supplied path and are skipped when it is
absent. Normalize records without silently changing their physical
assumptions. Record dataset version/hash, source, licence, units, validity
range, isotope, interpolation/fit definition and uncertainty information for
every run. Generate owned interpolation, quadrature and reaction kernels
through fortsym, and repair missing generic capabilities upstream.

For stationary targets, a distribution-aware rate can have the form

$$R=n_X\int f_e(\mathbf p)\sigma(E(\mathbf p))|\mathbf v(\mathbf p)|\,d^3p.$$

For moving targets use the appropriate relative velocity and two-population
integral. A relativistic process needs its derived flux/cross-section
convention. Non-Maxwellian electrons do not automatically justify evaluating
a Maxwellian rate at their moment temperature.

## Sheath and surface operators

Separate the plasma-to-sheath coupling from the material response. Cheap
Bohm/sheath and transmission closures, intermediate kinetic closures and
locally resolved FK Debye layers are distinct models. Global core resolution
need not resolve a local Debye sheath, but omitted sheath/interface effects
need explicit bounds before certifying a larger-domain observable.

A surface operator maps incoming traces and material state to outgoing
traces, reservoir exchanges and material evolution. Use oriented physical
normals: incidence has `v·n<0` for the outward plasma-domain normal, with
incident flux weighted by `|v·n|`. Momentum distributions use the same physical
measure as the plasma. The surface state can initially be a material label
and fixed temperature, with evolving inventory, composition and temperature
added later.

Introduce absorption, specular/diffuse reflection, neutralization, recycling,
pumping, sputtering, secondary/thermionic/field/photoelectron emission,
dielectric surface charge, reactive coverages, deposition/etching and
desorption only when a benchmark requires them. A sputtering yield depends on incident energy
and angle and must be paired with a normalized emitted-particle distribution.
Emitted atoms become ordinary neutral species that can ionize and return to
the wall. The reaction/transport code has no special tungsten-only branch.

Recycling bookkeeping counts nuclei: one returned molecule contains two
hydrogen nuclei. Track returned, implanted, retained and pumped inventory,
along with external replenishment. Charge deposited in a wall must appear in
a declared current balance or external circuit. An evolving wall potential
uses a specified capacitance and total currents, or consistently uses their
per-area counterparts.

## Energy and uncertainty accounting

Include binding/excitation energies, photon energy, wall deposition,
reflected/sputtered energy and external heating/pumping/open-boundary fluxes.
An optically thin loss is energy exported to a named radiation reservoir.
The closed-system balance, when its assumptions hold, contains plasma,
neutrals, internal states, radiation and material energy. Driven/open cases
report the complete ledger rather than forcing every subsystem to conserve
its energy independently.

A certificate encloses the solution of the stated reaction/table/surface
model. Roundoff and interpolation/quadrature error can be bounded separately
from physical data uncertainty. Missing experimental uncertainty is not zero
uncertainty. A theorem robust over an input-data interval must establish its
premises uniformly over that interval. A numerical band for one nominal table
does not cover all physically plausible rates or surface yields.

## Benchmark progression

Start with an exactly balanced homogeneous reaction or neutral free-streaming
case. Then add a slab recycling boundary, charge exchange, a sheath benchmark,
a reduced transport/neutral coupling case, and finally a physical-device
exhaust comparison. Each increment retains earlier limit curves and their
whole enclosures in generated plots. Statistical error bars use a different
legend and never substitute for guaranteed bands.

The broader weakly/partially ionized formulation is specified in
[reacting-partially-ionized.md](reacting-partially-ionized.md), and radiation
fidelity in [radiation.md](radiation.md).

SOLPS-ITER, EMC3-EIRENE, SOLEDGE3X-EIRENE, GBS, GRILLIX and BOUT++/Hermes
are planned references for their overlapping fluid/exhaust models. XGC,
GENE-X, Gkeyll, PICLS and COGENT are planned kinetic/GK comparisons. This list
does not assert identical equations or existing certified solutions.
[GENE-X](https://genex.ipp.mpg.de/about) and
[XGC](https://xgc.pppl.gov/html/general_info.html) already provide important
kinetic edge precedents. TCV-X21 is a planned experimental comparison whose
measurement uncertainty remains distinct from numerical certification.
