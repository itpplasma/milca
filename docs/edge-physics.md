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
| `milca_edge_line_kinetic`, `milca_line_heat` | drift kinetics along open lines of the 3D mesh ([page](edge-line-kinetics.md)) |
| `milca_ion_line` | kinetic ions along open lines with mirror force and potential ([page](edge-ion-kinetics.md)) |
| `milca_edge_impurity_*` | trace impurities: sources, forces, charge states, cross-field transport, walls ([impurities](edge-impurities.md)) |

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

### Data interface

A dataset `atomic_data_t` (`src/edge/atomic_data.f90`) is one process
$y(x,s)$ with its derivatives $\partial_x y$ and $\partial_s y$:

| Quantity | $y$ | $x$ | $s$ |
|---|---|---|---|
| rate coefficient | $K$ (m$^3$/s) | $T_e$ (eV) | $n_e$ (m$^{-3}$), or beam energy $E_0$ (eV), or none |
| power coefficient | $P$ (W m$^3$) | $T_e$ (eV) | $n_e$ (m$^{-3}$) |
| cross section | $\sigma$ (m$^2$) | impact energy $E$ (eV) | none |
| sputtering yield | $Y$ (atoms/ion) | ion energy $E$ (eV) | none, or angle of incidence (deg) |
| particle, energy reflection | $R_N$, $R_E$ | impact energy $E$ (eV) | none, or angle of incidence (deg) |

Four representations carry the values. A table is interpolated as $\ln y$
by a cubic spline in $\ln x$, or a tensor cubic spline in $(\ln x,\ln s)$. A
logarithmic double polynomial is

$$\ln\frac{y}{y_0}=\sum_{i=0}^{8}\sum_{j=0}^{8}c_{ij}(\ln x)^i\left(\ln\frac{s}{s_0}\right)^j,$$

with unit factor $y_0$ and density scale $s_0$. The others are the
Yamamura–Tawara yield and the Shull–van Steenberg rate coefficients below. A query outside the declared validity range of
$x$ or $s$ returns `ATOMIC_OUT_OF_RANGE` and is never extrapolated; the
two threshold yield fits define $Y=0$ at and below $E_{\rm th}$ and return it
also below their range. Each
dataset carries a provenance record (dataset, version, SHA-256, source,
licence, process, isotope, fit definition, uncertainty, units, validity
range), and `atomic_provenance_text` returns it for the run record.

Angle-resolved tables (second unit `deg`) are interpolated in
$\ln(1/\cos\theta)$. Owned fits also cover the three-parameter
sputtering yield of Stangeby (2000), Eqs. 3.9–3.11 with Table 3.2
(`bohdansky`), and the reflection fit of Krasheninnikov et al. (2020),
Eq. 3.2 with Table 3.1 (`reflection_kra20`); see
[impurities](edge-impurities.md).

Readers (`src/edge/atomic_readers.f90`) map each format onto the interface
and convert to the units above.

| Reader | Format |
|---|---|
| `atomic_read_milca` | MILCA table, below |
| `atomic_read_collisiondb` | one IAEA CollisionDB record: JSON header line, dashed line, rows $E\ y$ |
| `atomic_read_pwidb` | one yield series of an IAEA pwiDB psi JSON export, selected by process, surface, projectile, angle and an optional DOI |
| `atomic_read_adf11` | one charge block $Z_1$ of an unresolved ADAS ADF11 file, $\log_{10}$ values on $\log_{10}n_e$ (cm$^{-3}$) and $\log_{10}T_e$ (eV) |
| `atomic_read_amjuel` | one single or double polynomial block, sections H.1 to H.4 and H.10, of the AMJUEL and HYDHEL data files, with $s_0=10^{14}$ m$^{-3}$ for H.4 and H.10 |

The MILCA table is plain text with `# key: value` header lines and one row
per $x$:

    # quantity: rate_coefficient     (cross_section, sputtering_yield, power_coefficient,
    #                                 particle_reflection, energy_reflection)
    # process: e + H(1s) -> H+ + 2e
    # x: eV                           (eV or keV)
    # y: cm3/s                        (m3/s, cm3/s, m2, cm2, W m3, W cm3, 1)
    # second: m-3                     (optional, m-3 or cm-3)
    # second_values: 1e18 1e19 1e20 1e21
    # source: ..., licence: ..., version: ..., isotope: ..., fit: ..., uncertainty: ...
    2.0  y(2.0, 1e18)  y(2.0, 1e19)  y(2.0, 1e20)  y(2.0, 1e21)

Owned fits of published formulas (`src/edge/atomic_fits.f90`) are datasets
of the same type:

- `janev_h_ionization`: $\ln\langle\sigma v\rangle=\sum_{n=0}^{8}b_n(\ln T_e)^n$
  for e + H(1s) → H⁺ + 2e, $\langle\sigma v\rangle$ in cm³/s and $T_e$ in eV,
  valid for 2 eV ≤ $T_e$ ≤ 20 keV ([Janev et al. 1987][janev1987], Sect. 8.2,
  p. 256, coefficients p. 258).
- `yamamura_tawara`: the normal-incidence sputtering yield
  ([Yamamura and Tawara 1996][yt1996], Eq. 15)

  $$Y(E)=0.042\,\frac{Q\,\alpha^*(M_2/M_1)}{U_s}\,\frac{S_n(E)}{1+\Gamma k_e\epsilon^{0.3}}\left[1-\sqrt{E_{th}/E}\right]^{s},$$

  for $E>E_{th}$ and $Y=0$ otherwise. $M_1$ and $M_2$ are the projectile
  and target masses, $U_s$ the surface binding energy, $Q$, $W$ and $s$ the
  target parameters of Table I, $\epsilon$ the reduced energy (Eq. 22),
  $S_n$ the nuclear stopping cross section (Eq. 21), $k_e$ the Lindhard
  electronic stopping coefficient (Eq. 20), $\Gamma=W/(1+(M_1/7)^3)$
  (Eq. 16), $\alpha^*$ from Eq. 17 and $E_{th}$ from Eqs. 18–19. The
  coefficient 8.478 of Eq. 21 gives $S_n$ in $10^{-15}$ eV cm² = 10 eV Å².
  With the eV Å² printed under Eq. 21, $Y$ falls a factor 10 below the
  paper's curves (Figs. 256 and 264), so MILCA uses 10 eV Å².

- `shull_van_steenberg`: ionization of C$^{z+}$ and recombination of
  C$^{(z+1)+}$ to C$^{z+}$ ([Shull and van Steenberg 1982][sv1982], Eqs. 1,
  4 and 5, coefficients of row C$(z+1)$ of Table 2, p. 97), in cm³/s with
  $T = (e/k_B)T_e$ in K,

  $$S_z = A_{\rm col}T^{1/2}\Big(1+0.1\frac{T}{T_{\rm col}}\Big)^{-1}e^{-T_{\rm col}/T},$$

  $$\alpha_z = A_{\rm rad}\Big(\frac{T}{10^4\,{\rm K}}\Big)^{-X_{\rm rad}}
  + A_{\rm di}T^{-3/2}e^{-T_0/T}\big(1+B_{\rm di}e^{-T_1/T}\big).$$

  Eq. 1 has $a_i \approx 0.1$ "in most instances" (p. 95). Table 2 lists
  no other value, so every state uses 0.1. The declared range is that of
  their Table 3, $10^4$ K to $10^7$ K (0.86 eV to 862 eV); queries outside
  it are rejected.

`gen/gen_edge_atomic.f90` generates the polynomial evaluation, $\alpha^*$,
$E_{th}/U_s$, $Y$ with $\partial_E Y$, and $S_z$, $\alpha_z$ with their
$T$ derivatives through fortsym into
`src/generated/milca_edge_atomic_leaves.f90`.

### Data tiers and fetch

The open default data are fetched by

    tools/fetch_atomic_data.sh

or at configure time with `-DMILCA_FETCH_ATOMIC_DATA=ON` (about 0.5 GB). The
script downloads the CollisionDB 2024.1 release and the pwiDB psi export from
their public URLs, checks pinned SHA-256 sums, extracts the CollisionDB
records in use and writes `PROVENANCE.tsv` (file, SHA-256, dataset, version,
URL, licence) beside the files. The target is `MILCA_ATOMIC_DATA_DIR`,
by default `$HOME/.cache/milca/atomic-data`.

| Test | Data | Check |
|---|---|---|
| `edge_atomic_fits` | none | Janev fit against p. 258, Yamamura–Tawara against Eq. 15 and Figs. 256 and 264 |
| `edge_atomic_readers` | synthetic files written by the test | reader round trips, units, provenance |
| `edge_atomic_default` | fetched default, skipped when absent | CollisionDB D110652 against the Janev fit, pwiDB D⁺ → W against Yamamura–Tawara |
| `edge_atomic_user` | `MILCA_ATOMIC_DATA_USER`, skipped when unset | `hydhel.tex`, `amjuel.tex` and `scd12_h.dat`, where present, against the Janev fit |
| `edge_charge_state_default` | fetched default, skipped when absent | carbon balance with the CollisionDB ionization D110737–D110742 (Phaneuf, Janev and Pindzola 1987) |

Sources read for this interface: [Janev et al. 1987][janev1987],
[Yamamura and Tawara 1996][yt1996], the AMJUEL data file section "Numerical
Fits to σ and ⟨σv⟩" for the polynomial layout, and the ADF11 reader of
[Aurora](https://github.com/fsciortino/Aurora) (MIT, commit 4c53ee2f) for the
ADF11 layout. CollisionDB and pwiDB data are CC BY 4.0 and cited per record.

[janev1987]: https://doi.org/10.1007/978-3-642-71935-6
[sv1982]: https://ui.adsabs.harvard.edu/abs/1982ApJS...48...95S
[yt1996]: https://doi.org/10.1006/adnd.1996.0005

### Charge-state balance

A trace impurity X with states $X^0,\dots,X^Z$ sits in electrons of
temperature $T_e$ and density $n_e$. Its fractions are $f_k = n_k/N$ with
$N = \sum_k n_k$. $S_k$ is the ionization rate coefficient of $X^{k+}$ and
$\alpha_k$ the recombination rate coefficient of $X^{(k+1)+}$ to $X^{k+}$,
$k = 0,\dots,Z-1$, both evaluated through the data interface
(`milca_edge_charge_state`). With $S_{-1} = \alpha_{-1} = S_Z = \alpha_Z = 0$:

$$\frac{df_k}{d(n_et)} = (Af)_k = S_{k-1}f_{k-1} - (S_k+\alpha_{k-1})f_k + \alpha_k f_{k+1}. \tag{1}$$

The columns of $A$ sum to zero, so (1) conserves $\sum_k f_k$.

Coronal equilibrium, $Af = 0$, has no net flux between neighbouring states:

$$S_kf_k = \alpha_kf_{k+1},\qquad f_k \propto \prod_{j<k}\frac{S_j}{\alpha_j}. \tag{2}$$

Residence time: neutral atoms flow steadily into a plasma of fixed $n_e$,
$T_e$ and stay there for a time $\tau$ (Stangeby, *The Plasma Boundary of Magnetic
Fusion Devices*, IOP 2000, Sect. 3.5.1, p. 136, with $n_e\tau$ as the parameter). Atoms enter at the
rate $N/\tau$ and every state leaves at the rate $1/\tau$:

$$0 = n_eAf - \frac{f}{\tau} + \frac{e_0}{\tau}
\quad\Rightarrow\quad (I - n_e\tau A)f = e_0, \tag{3}$$

with $e_0$ the unit vector of the neutral state. $I - n_e\tau A$ is
tridiagonal with off-diagonal entries $-n_e\tau S_k$, $-n_e\tau\alpha_k
\le 0$, and each diagonal entry, $1 + n_e\tau(S_k + \alpha_{k-1})$, exceeds
the magnitudes in its column by 1. Elimination therefore needs no pivoting.
Summing (3) over $k$ gives $\sum_k f_k = 1$, because the columns of $A$ sum
to zero. As $n_e\tau\to\infty$, $f = f_{\rm cor} +
O(1/(n_e\tau))$ with $f_{\rm cor}$ from (2). For one transition ($Z = 1$):

$$f_1 = \frac{S}{S+\alpha}\ \text{(coronal)},\qquad
f_1 = \frac{n_e\tau S}{1 + n_e\tau(S+\alpha)}\ \text{(residence)}. \tag{4}$$

The derivatives $\delta = \partial/\partial T_e$ use the rate derivatives
of the interface, with $\delta A$ the matrix $A$ of the rates $\delta S_k$,
$\delta\alpha_k$. From (2), $\delta f_k = f_k(g_k - \sum_m f_mg_m)$ with
$g_k = \sum_{j<k}(\delta S_j/S_j - \delta\alpha_j/\alpha_j)$. From (3),
$(I - n_e\tau A)\delta f = n_e\tau\,\delta A\,f$. A state above a
vanishing $S_j$ has $f_k = \delta f_k = 0$.

Trace charge states do not collide with each other, so the drift-kinetic
flux of an element is the sum of the fluxes of its states at densities
$n_k = f_kN$. `dk_surface_impurity` prints this sum for impurities of equal
mass.

Results are the largest absolute difference in $f$ unless stated.

| check | reference | result |
|---|---|---|
| `edge_charge_state_two_level` | (4) | $2\times10^{-14}$ |
| `edge_charge_state_three_level` | elimination of (3) for $Z = 2$ | $6\times10^{-14}$ |
| `edge_charge_state_coronal_limit` | (2), carbon at 30 eV | $\max_k\lvert f_k - f_{{\rm cor},k}\rvert$ falls by 100.3 from $n_e\tau = 10^{20}$ to $10^{22}$ s m⁻³ |
| `edge_charge_state_tangent` | central differences in $T_e$ | $2\times10^{-10}$ relative |
| `edge_charge_state_carbon` | Table 3A of [Shull and van Steenberg 1982][sv1982], p. 99 | 107 of 113 entries within the bound (5) |
| `dk_surface_prescribed_charge_states` | separate prescribed solves of C4+, C5+, C6+ | flux $3\times10^{-8}$ relative |

The paper states no accuracy of its fits, so the bound of each Table 3A
entry follows from the printed precision of both tables: half the last
digit of $-\log_{10}f$ plus the change of the computed $-\log_{10}f_k$ when
each Table 2 coefficient $c$, printed with three significant digits, moves
by half its last digit $\delta c$,

$$b_k = 0.005 + \sum_c \max_\pm\big\lvert\log_{10}f_k(c\pm\delta c) - \log_{10}f_k(c)\big\rvert. \tag{5}$$

$b_k$ lies between 0.005 and 0.027. The six C I and C II entries at
$\log_{10}(T/{\rm K}) \le 4.2$ are checked separately: there carbon is
almost all C I and C II, and both entries measure the ratio $S_0/\alpha_0$.
Table 3A puts this ratio 6–11 % above the Table 2 fits, and four of the
entries exceed (5) by up to 0.016. The C I ionization of Table 2 is a fit of
Eq. 1 to the Lotz (1967) rates (p. 95), given without accuracy. The test
requires the deviations to have the sign of a larger tabulated ratio and the
C III entries at these temperatures to meet (5). With the
CollisionDB ionization (D110737–D110742) instead, C4+ holds 18 % at 100 eV
against 9 % with the Shull and van Steenberg rates. The two ionization data
sets differ by up to a factor 2 between 5 eV and 1 keV.

Open: charge-exchange recombination with neutral hydrogen, density-dependent
(collisional-radiative) rates, and a published non-coronal distribution as
reference.

Sources: [Shull and van Steenberg 1982][sv1982] (rates and Table 3A),
Stangeby (2000), Sect. 3.5.1 (residence-time picture).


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
does not assert identical equations or existing certified solutions. The
[code directory](model-confidence.md#codes) states which of them are open
source and may be run, the others enter through publications.
[GENE-X](https://genex.ipp.mpg.de/about) and
[XGC](https://xgc.pppl.gov/html/general_info.html) already provide important
kinetic edge precedents. TCV-X21 is a planned experimental comparison whose
measurement uncertainty remains distinct from numerical certification.
