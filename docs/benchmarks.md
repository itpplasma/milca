# Analytical Benchmark Atlas

The atlas collects the analytic and semi-analytic reductions against which the general model is
checked. Its case inventory is the [catalogue](../benchmarks/atlas.json). Executable references
with their own pages: [general damped transport](general-transport.md),
[non-nested equilibria](equilibrium-nonnested.md),
[nested 3D equilibria](nested-oracles.md) and
[trace impurities on an edge background](edge-impurity-benchmarks.md).

## Reference classes

| Class | Reference | Required interpretation |
|---|---|---|
| E0 | Exact closed form | Formula and data solve the named problem. Evaluate rigorously |
| E1 | Exact representation needing roots, quadrature, or special functions | Include evaluation, contour, infinite-series, and truncation bounds |
| A0 | Asymptotic reference | State ordering and remainder status. A leading term alone is not an enclosure |
| M | Manufactured exact solution | Generate complete consistent forcing and boundary/initial data |
| I | Exact identity or invariant | Prove assumptions and check applicable discrete balances separately |
| X | Cross-code numerical case | Pin the external implementation and model intersection. Not analytic truth |

Reference E0 is a class label, distinct from roadmap milestone E0. An A0 without a proved
remainder supports a diagnostic scaling check but cannot pass a guaranteed error gate. Agreement
with another code alone does not establish a continuous-solution enclosure. Two implementations
sharing source equations or generated expressions are not independent verification, and a
manufactured forcing differentiated from the same symbolic DAG as the solver is checked by a
separately derived identity, invariant or closed-form restriction.

An X comparison states the model intersection (equation, assumptions, measures, boundaries,
conventions), the observable, pinned inputs and revisions, an analytic or structural oracle, and
separate budgets for discretisation error, stochastic uncertainty and physical-model mismatch.

Closed forms are evaluated by FortSym-generated interval or ball kernels with exact parameter
definitions. Handwritten reference formulas belong to the derivation, and executable numerical
formulas are generated. Special functions, dispersion roots, quadrature, series and
Fourier–Laplace inversion carry certified error budgets, and the reference is enclosed over
entire plotted cells or time slabs where needed. A reference evaluation proves root existence and
isolation for the selected branch, not merely a small residual, and states its frequency, Fourier,
charge, harmonic and collision-rate conventions.

## Exact fields in simple geometry

The geometry ladder is slab, cylinder, circular torus, shaped analytic tokamak, simple helical
field, then real-device equilibrium. A cylindrical domain containing the axis needs regularity and an axis treatment. The toroidal
domain with R>0 does not supply it.

On a circular toroidal domain the field `B_phi=B0 R0/R`, with `B_R=B_Z=0`, is an exact
divergence-free, curl-free vacuum field on R>0. It tests geometry and full-orbit frame terms but
has no poloidal rotational transform. Poloidal fields are added through a stated flux or vector
potential, and their currents are verified. A hand-composed field is not a self-consistent
kinetic equilibrium.

A straight periodic helical vacuum field uses the cylindrical scalar potential

$$
\Psi=B_0 z+b I_m(k r)\cos(m\theta-kz),\qquad B=\nabla\Psi.
$$

Here m is a nonnegative integer, k>0, and I_m is the modified Bessel function. The Bessel
equation gives Laplacian Psi=0, hence div B=0 and curl B=0 on the stated regular domain. The
background potential is not periodic but its field is. This is an exact straight-helical
reference, not a toroidal stellarator equilibrium. Bent or embedded helical fields need a
specified divergence-free potential construction, with induced currents and transformation
bounds. Field-period and broken-symmetry variants are retained.

Solov'ev and other exact Grad–Shafranov families add circular, shaped, limiter, and
single/double-null geometry tests. They solve a reduced magnetic equilibrium problem, not
stationary Vlasov–Maxwell–collisions.
[Guazzotto and Freidberg](https://doi.org/10.1017/S002237782100009X) provide exact shaped
equilibria and flux derivatives.

[Landreman's analytic families (arXiv:2609.26742)](https://arxiv.org/abs/2609.26742) are exact 3D
ideal-MHD equilibria with nested toroidal surfaces, not perturbative in aspect ratio or symmetry
breaking:

- Family 1 (uniform ι=2) is a constant linear stretch of a Solov'ev-type axisymmetric field,
  with ψ and p = p_a − 2ψ in closed form.
- Family 2 (sheared ι) is written in complex variables and avoids its branch cut by the choice
  of domain.

Both give closed-form B, J, p and nested surface maps. Family 1 also gives closed-form ι and
volume averages. Family 2 uses an ODE rotation number and quadratures for these integrated
observables. They test 3D force balance, div B and the surface geometry for the nested and
physical-space 3D solvers, and give the same oracle to VMEC++, DESC and GVEC. They do not test
islands or stochastic regions.

## Three-dimensional equilibrium cases

[Issan et al. (arXiv:2610.07304)](https://arxiv.org/abs/2610.07304) add a symmetry-breaking
parameter to both Landreman families, giving exact nested benchmarks without stellarator
symmetry. The equations are in FortSym ([oracle contract](nested-oracles.md)).

Coordinate conventions. For the integer family (ι=2) the material poloidal angle winds twice with
toroidal angle, so the boundary adapter uses the material angle 2 phi − theta, while ι=2 refers
to the conventional untwisted angle. GVEC needs both theta and zeta reversed for these clockwise
boundaries, with ι and flux transformed consistently. VMEC's internal theta reversal changes the
sign of its stored ι, so it is compared after the declared coordinate conversion, not by
magnitude.

The exact references are stationary points, not necessarily energy minima. On the integer family
(ι=2=nfp) and on the sheared family (eps=1.2, delta=0.14) the discrete Hessian near the exact
state becomes indefinite under refinement. The sheared case is a Mercier-unstable exact
equilibrium ([stability.md](stability-benchmarks.md#landremans-sheared-exact-equilibrium)). An energy minimiser need not recover an unstable
stationary point, while a force-residual root finder may, so their pressure and label errors are
not a convergence oracle for an energy minimiser beyond b=12
([comparison notes](../benchmarks/nested/README.md)).

Non-nested cases are cross-code (X) and named after the physics problem:

| Case | Class | Model lane | Producers |
|---|---|---|---|
| landreman_3d_nested | E0 | ideal nested | MILCA, MRX, VMEC++, DESC, GVEC |
| issan_3d_nonsymmetric | E0 | ideal nested | MILCA, MRX, VMEC++, DESC, GVEC |
| rotating_ellipse_3d | X | ideal non-nested/weak or vacuum | MILCA, SPECTRE |
| ncsx_relax_seed_relax | X | ideal non-nested/weak (incompressible relaxation) | MILCA, MRX |
| finite_pressure_island | X | ideal non-nested/weak, resistive relaxed | MILCA, MRX. NTEC and HINT published results where equations match |
| stochastic_finite_pressure | X | resistive relaxed | MILCA. NTEC, HINT and PIES published results |
| mrxmhd_island_chaos | X | MRxMHD | MILCA-MRxMHD, SPEC/SPECTRE |
| free_boundary_3d_nonnested | X | MRxMHD, ideal non-nested/weak | SPECTRE, MILCA |
| [stellarator_ideal_stability](../benchmarks/stellarator-stability/README.md) | X | linear ideal and resistive, on nested VMEC++ states | MILCA, TERPSICHORE, M3D-C1, JOREK. CASTOR3D and NIMSTELL published results |

Model match of the resistive comparators. The Zhang–Zhu–Hegna code (NTEC) damps p by a
parallel-only hyperbolic equation with artificial resistivity and flow and has no chi_par/chi_perp
closure. HINT computes p by field-line tracing with a connection-length cutoff. The closest
published match to the NN2 model (anisotropic p transport, momentum, resistive induction) is
[Hudson and Nakajima 2010](https://doi.org/10.1063/1.3431090), which proposes it for HINT without
published results. The transport operator alone is tested against Hudson and Breslau
([PRL 100, 095001](https://doi.org/10.1103/PhysRevLett.100.095001)) in
`test_nonnested_hudson_breslau`, with the exact integrable limit as reference.

Codes are compared only within one model lane (ideal nested, ideal non-nested/weak, resistive
relaxed, MRxMHD). A result from another lane is context, not a reference. The pressure closure is part of the lane: adiabatic transport with the map
(MILCA map lane, SIESTA), a Lagrange multiplier for divergence-free flow (MRX), parallel diffusion
towards B·∇p = 0 (NTEC, HINT) and stepped pressure (SPEC, SPECTRE) give different equilibria in
islands. Sources are analytic and limiting cases, open-source codes at a pinned revision, and
published literature. Closed-source codes (NTEC, HINT, PIES) enter only through their published
tables and figures.

Observables by class:

- E0: errors in B, J and p, div B, force residual, ι, V, ⟨B²⟩, β, all on an independent
  Cartesian mesh, convergence order and cost to reach accuracy.
- Islands: O- and X-point positions, island width, helical phase, ι on surviving surfaces, p
  profile across the island, energies and B·∇p. Poincaré plots are diagnostic only.
- Stochastic: surviving tori, island widths, field-line excursion and diffusion, connection
  lengths, classified volume fractions, p variation along lines, and pressure flattening.

Each island or stochastic case fixes its topology analysis (integration length, initial points
and thresholds) before it runs.

For large aspect ratio epsilon=a/R0 tending to zero, the limit fixes the q profile,
collisionality normalisation, gyroradius ratios, beta, profiles, and source/boundary data.
Torus-to-cylinder geometry, trapped fraction, bounce/transit motion, and neoclassical
coefficients are compared under their own orderings. Deep-trapped bounce formulas depend on
speed/pitch definitions and q conventions, so no universal coefficient is stored as truth.

## Reference families

Each named member needs its own instantiated data and validity range.

| Family | Permanent targets | Scope of reference |
|---|---|---|
| Characteristics | Free streaming, constant E, uniform B, crossed E/B, harmonic potential, relativistic constant fields | Exact flow pullback with model-specific kinematics |
| Fields | Coulomb, periodic/slab Poisson, Bessel cylinder, Fourier torus, screened Poisson, current loop, wire, cylinder, solenoid, vector potential | Matching sources, gauges, domains, and singularity treatment |
| Unmagnetized linear Vlasov | Langmuir, Landau damping/growth, Case–van Kampen, two-stream, bump-on-tail, ion acoustic | Dispersion and complete initial-value response are distinct tests |
| Nonlinear phase mixing | Plasma echo | Controlled perturbative response or separately bounded nonlinear solution |
| Magnetized waves | Ion/electron Bernstein, cyclotron harmonics, upper/lower hybrid, oblique hot-plasma Harris relation, O/X/R/L and Stix cold branches | Exact linear/cold equations or ordered limits, not arbitrary nonlinear trajectories |
| Nonlinear steady Vlasov | BGK modes, Harris and force-free sheets, Bennett/cylindrical pinches, invariant distributions | Full distributions and field consistency, admissibility, boundaries |
| Simple collisions | Krook, conservative homogeneous BGK, Lorentz harmonics, Ornstein–Uhlenbeck, diffusion, slowing down | Correct fixed coefficients, reservoirs, and reduced collision assumptions |
| Landau | Maxwellian pair equilibria, invariants/entropy, Maxwellian potentials, exchange/isotropization rates, linear derivative, Lorentz/test limits | Same coefficient prescription and finite/whole momentum domain |
| Relativistic collisions | Maxwell–Jüttner equilibrium, relativistic invariants, BB potentials, c-to-infinity and low-temperature limits | Nonrelativistic correspondence at fixed physical momentum/velocity conventions |
| Classical transport | Spitzer, Spitzer–Härm, Braginskii conductivity/viscosity, Lorentz gas, weak/strong magnetization, relativistic transport | Ordered near-equilibrium transport with coefficient conventions |
| Guiding-center limits | E-cross-B, grad-B/curvature drift, mirror, trapped/passing, bounce/transit and action-angle spectra | Reduced orbit accuracy includes ordering/remainder, not exact FK equality |
| Tokamak neoclassical | Pfirsch–Schlüter, plateau, banana, heat/particle flux, bootstrap, flows, Ware pinch, trapped fraction | Geometry, collisions, electric field, and scale assumptions matched |
| Stellarator neoclassical | 1/nu, sqrt(nu), nu, superbanana plateau, Shaing–Callen, HGM, omnigenous/QA/QI and near-omnigenous formulas | Case-specific E_r, magnetic drift, resonance and boundary-layer orderings |
| Gyrokinetic | Slab/toroidal ITG, drift/kinetic-Alfvén waves, GAM, zonal residual, adiabatic/DK limit, Bessel FLR | Ordered reduced equation, initial data and time limit explicitly selected |
| Cylindrical transport | Radial classical transport, z/theta/screw pinch | Fluid, reduced kinetic, and exact VM instances identified separately |
| Manufactured | Arbitrary supported 3D fields, species mixtures, collision and field blocks, boundaries | Include every source and compatibility condition |
| Bulk MHD/hybrids | Ideal force balance, Alfvén/sound/magnetosonic waves, resistive induction, Hall limits and manufactured kinetic feedback/layers | Bulk ownership, closure, spectral or interface bounds |

Analytic eigenfrequencies alone do not enclose the initial-value solution. Phase mixing may
involve continuous spectra, transient terms, residues and branch contributions. The
[linear time-domain Landau reference](https://arxiv.org/abs/2503.22501) and the
[Bernstein time-domain construction](https://arxiv.org/abs/2608.12994) are E1 sources whose
numerical inversions need rigorous evaluation. A plasma echo is a controlled perturbative test,
not an exact nonlinear closed form at arbitrary amplitude.

For invariants I_j of the stated collisionless flow, f=F(I_1,...) solves its transport equation.
H and canonical toroidal momentum are useful in static axisymmetric fields. The invariants, gauge
conventions, regularity, normalisability and boundary traces need verification. Poisson/Maxwell
self-consistency and collision equilibrium are additional obligations. A kinetic BGK equilibrium
is distinct from the BGK relaxation collision model.

Harris-sheet families and the [force-free kinetic construction](https://arxiv.org/abs/0812.1240)
are nonlinear field/distribution benchmarks. The
[cylindrical confinement constructions](https://arxiv.org/abs/2608.06780) offer semi-explicit
pinch references, whose ODEs and parameter restrictions must be enclosed before use. Existence of
a steady benchmark does not imply its stability or a unique nearby solution.

The [Rosenbluth–MacDonald–Judd formulation](https://doi.org/10.1103/PhysRev.107.1) and
[Braams–Karney potential formulas](https://arxiv.org/abs/plasm-ph/9502001) anchor
nonrelativistic and relativistic collision references. Homogeneous BGK has a fixed Maxwellian
target only when its conserved moments and constant relaxation frequency make that target fixed.
Lorentz rates must state whether the angular Laplacian includes a factor of one half.
Slowing-down profiles are exact for a stated reduced drag/source problem, not for full Landau
with diffusion and all species response.

The [near-omnigenous bootstrap code rabe](https://github.com/itpplasma/rabe) applies only within
its Lorentz, monoenergetic and near-omnigenous assumptions. It is a cross-code comparison at a
pinned revision, not a certified oracle or a universal superbanana solver. An A0 reference
evaluates the underlying formulas independently.

The [BSL6D slab-ITG example](https://bsl6d.pages.mpcdf.de/bsl6d/examples/slab_itg.html) provides
full-kinetic/reduced dispersion comparisons under its background and Boussinesq assumptions.
Cyclone Base Case is a numerical X case, not an analytic E0 case.

A full linearised multispecies Landau operator and a test-particle stochastic SDE are not
equivalent by default. Comparisons with a Monte Carlo collision solver start from an analytic
Ornstein–Uhlenbeck/Lorentz case where both models coincide.

## Limiting-case lattice

Each limit is a directed edge between named problems, with parameter path, unchanged data,
scaling of the observable, admissible norm, and remainder or diagnostic status. Complete interval
bands are compared at finite parameters. Limits need not commute, and singular limits can change
norms, domains, constraints, or solution branches.

| Limit | Intended comparison | Required qualification |
|---|---|---|
| E or B amplitude to zero | Magnetic-only or unmagnetized FK | DK/GK coordinates become singular at B=0 |
| nu to zero/infinity | Collisionless or local-equilibrium/fluid regime | Time/source scaling and boundary/initial layers |
| T to zero | Cold response | Distributional limit, generally not strong convergence in a thermal L2 norm |
| Ion mass to infinity | Immobile response or Lorentz scattering | Fixed ion response and collision-reservoir limit are separate claims |
| c to infinity | BB to Landau, consistent kinematics | Parameter/energy normalization held consistently |
| k_perp rho or omega/Omega small | DK/GK ordered response | Neither single ratio alone specifies every reduction |
| lambda_D/L to zero | Quasineutral limit | Well-prepared data and possible unresolved layers/fast fields |
| Perturbation amplitude to zero | Linear response | Fixed reference, forcing, norm, and field/collision derivative |
| Nonzero toroidal amplitudes to zero | Axisymmetry | Integer mode labels do not tend continuously to zero. N=0 is an exact configuration restriction |
| beta to zero | Vacuum-dominated response | External currents, drive, and self-field scaling remain specified |
| a/R0 to zero | Large-aspect-ratio cylindrical/tokamak asymptotes | Profile, pitch, q, and collisionality path |

These are metamorphic tests only after the target relationship is proved or analytically
justified. A resolution sweep is not a remainder proof. Zero toroidal modes, cold fluid response,
a simple helical field or an invariant identity do not prove the final nonlinear machine case.
