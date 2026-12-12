# References and validation scope

These sources motivate individual components and candidate comparisons. They
establish neither novelty of the complete project nor a certification theorem
for its nonlinear kinetic model.

## Numerical and proof tools

- [PETSc Landau collision operator](https://petsc.org/release/manualpages/LANDAU/)
  documents its velocity-space discretization and residual/Jacobian support.
  The [multispecies tutorial](https://petsc.org/release/src/ts/utils/dmplexlandau/tutorials/ex1.c.html)
  includes species/grid configuration and a relativistic-correction option.
  A different discretization strengthens numerical comparison but supplies no
  continuous enclosure.
- [PETSc SNES](https://petsc.org/release/manual/snes/) and
  [KSP](https://petsc.org/release/manual/ksp/) stopping criteria are
  candidate-solve diagnostics, not proof of a continuous solution.
- [RadiiPolynomial.jl](https://olivierhnt.github.io/RadiiPolynomial.jl/stable/)
  illustrates validated numerics for computer-assisted proofs. An
  infinite-dimensional application still needs model-specific space, inverse,
  complement and derivative estimates.
- [LeanCert](https://github.com/alerad/leancert) provides checked interval,
  integration and root-bound tools in Lean. No general
  Vlasov–Maxwell–collision theorem follows from them.

## Kinetic representations and collision physics

- [OSHUN documentation](https://oshun.readthedocs.io/en/latest/) describes
  spherical-harmonic momentum expansion, relativistic Vlasov treatment and a
  nonrelativistic linearized Fokker–Planck treatment. It is a representation
  and limiting-case reference.
- [VlaPy](https://github.com/joglekara/VlaPy) implements 1X1V
  Vlasov–Poisson–Fokker–Planck evolution with analytical regression cases.
  Its periodic transport and collision model must overlap a MILCA case before
  comparison. It is not a certified steady-state oracle.
- Braams and Karney,
  [Conductivity of a Relativistic Plasma](https://arxiv.org/abs/plasm-ph/9502001),
  reformulate relativistic collisions in spherical harmonics with five scalar
  potentials and one-dimensional integral formulas, the basis for the
  Beliaev–Budker work. The conductivity application does not establish an
  arbitrary multispecies implementation.
- Daniel, Taitano and Chacón,
  [A fully implicit, scalable, conservative nonlinear relativistic Fokker–Planck 0D-2P solver](https://arxiv.org/abs/1902.10241),
  demonstrate nonlinear relativistic potential solvers and
  conservation/positivity methods. Their electron–ion treatment uses a Lorentz
  operator, not an arbitrary nonlinear multispecies BB operator.
- Duerinckx and Winter,
  [Well-posedness of the Lenard–Balescu equation with smooth interactions](https://arxiv.org/abs/2111.13320),
  analyze collective screening for smooth interactions. The theory does not
  transfer to singular Coulomb, relativistic, magnetized, bounded tokamak
  problems without new analysis.
- Gould and DeWitt,
  [Convergent Kinetic Equation for a Classical Plasma](https://doi.org/10.1103/PhysRev.155.68),
  give a weak-coupling construction combining complementary contributions. A
  matched operator must derive its screening and overlap terms. The shorthand
  `Boltzmann + LB - overlap` is not that derivation.
- Baalrud and Daligault,
  [Mean Force Kinetic Theory](https://arxiv.org/abs/1904.09208),
  give a correlation-based closure spanning coupling regimes. Its equilibrium
  pair information and nonequilibrium validity are assumptions of any
  benchmark built on it.

## Structure-preserving methods

- Kraus, Kormann, Morrison and Sonnendrücker,
  [GEMPIC](https://arxiv.org/abs/1609.03053),
  develop geometric Vlasov–Maxwell particle-in-cell discretization with a
  compatible field complex. Its particle representation differs from
  deterministic distribution coefficients.
- Kraus and Hirvijoki,
  [Metriplectic Integrators for the Landau Collision Operator](https://arxiv.org/abs/1707.01801),
  derive discrete conservation and entropy properties. These are distinct from
  a quantitative perturbation-stability or long-time trajectory enclosure.

## Collision benchmarks

GENE-X's [collision module](https://phoenix-public.pages.mpcdf.de/genex/module/op_coll_m.html)
documents collision-base and BGK/LBD/Lorentz/FPL types. Ulbl, Michels and
Jenko's [LBD paper](https://onlinelibrary.wiley.com/doi/full/10.1002/ctpp.202100180)
supports discrete mixing-quantity conservation. The
[improved Sugama model](https://arxiv.org/abs/1906.07427) is a reduced
linearized comparison reference. [Collision specification](collisions.md) uses
these within their assumptions.

NEO-2, CQL3D, COGENT and KAMEL are limiting-case references. Each comparison
needs a written mapping of geometry, collision model, normalization, boundary
data, asymptotic ordering and observables. Disagreement outside that
intersection is not a solver defect.

## Species reductions and devices

[Brizard and Tronci's guiding-center Vlasov–Maxwell formulation](https://arxiv.org/abs/1602.05030)
derives polarization/magnetization and conservation variationally, which
motivates consistent reduced field coupling. Mixed FK/GK/DK collision and
field combinations go beyond it.
[ORB5's model description](https://arxiv.org/abs/1905.01906) is a
gyrokinetic/kinetic-electron precedent.

[The AP semi-Lagrangian Vlasov–Maxwell paper](https://www.sciencedirect.com/science/article/pii/S0021999125001238)
is a numerical precedent for the quasineutral limit. Its stability and
conservation results do not give continuous-error bounds or resolve fast
solutions on coarse time/space representations.

[Device envelope](devices.md#device-envelope) links experimental descriptions
and reactor studies next to their parameter claims. SPARC uses DOI
10.1017/S0022377820001257, ARC arXiv:1409.3540v2, Helios arXiv:2512.08027v3.
The 2025 Stellaris study specifies four periods and a 12.7 m major radius.
These are design points, not measured reactor operation.

## Analytical and bulk-model references

- [Landreman 2026, arXiv:2609.26742](https://arxiv.org/abs/2609.26742) gives
  analytic, non-axisymmetric toroidal MHD equilibria (steady Euler flows) with
  exact nested surfaces. They are counterexamples to Grad's conjecture and
  exact 3D benchmarks. Its ε = 0 equations (7)–(8) are re-derived in
  `gen/gen_landreman.f90`. The full 3D families are not. See the
  [free-boundary benchmark](ideal-free-boundary.md#landreman-axisymmetric-benchmark).
- [Gómez-Serrano, Liehr and Taylor 2026, arXiv:2609.24739](https://arxiv.org/abs/2609.24739)
  give a Lean-certified family of smooth counterexamples to Grad's conjecture
  with cyclic symmetry (abstract only).
- [Issan, Citrin, Landreman and Tracey 2026, arXiv:2610.07304](https://arxiv.org/abs/2610.07304)
  generalise both Landreman families with a symmetry-breaking parameter, without
  stellarator symmetry (abstract only).

The [Analytical Benchmark Atlas](benchmarks.md) lists closed forms,
semi-analytic evaluations, asymptotes, identities and numerical comparisons.
Guazzotto–Freidberg exact Grad–Shafranov geometry uses
[DOI 10.1017/S002237782100009X](https://doi.org/10.1017/S002237782100009X).
The [Landau time-domain construction](https://arxiv.org/abs/2503.22501),
[Bernstein time-domain construction](https://arxiv.org/abs/2608.12994) and
[cylindrical pinch constructions](https://arxiv.org/abs/2608.06780) are
semi-analytic candidates that need rigorous evaluation before certification.

The [VMEC++ documentation](https://proximafusion.github.io/vmecpp/) describes an
external ideal-MHD equilibrium candidate source, not a continuous equilibrium
enclosure.

## Three-dimensional equilibrium comparators

- [Blickhan, Stratton and Kaptanoglu, arXiv:2510.26986](https://arxiv.org/abs/2510.26986),
  "MRX: A differentiable 3D MHD equilibrium solver without nested flux
  surfaces" (v3, full text). Code: [github.com/ToBlick/mrx](https://github.com/ToBlick/mrx)
  (MIT, JAX). Fixed boundary only. B-spline FEEC on a fixed map from VMEC/GVEC
  with C¹ polar splines, div B = 0 to machine precision, harmonic forms
  deflated from every solve. Ideal relaxation δB = curl(v × B) with
  divergence-free v. Pressure is a Lagrange multiplier (Leray projection or the
  potential-velocity form curl (curl curl)⁻¹ curl(J × B)), so the final
  profile depends on the initial condition. Inexact Newton-MR with MINRES on
  the second variation, a Levenberg–Marquardt term on the parallel velocity
  only (κ = 3), matrix-free sum-factorized operators, and preconditioners from
  metric lumping (Kronecker products/sums of 1-D matrices plus a dense axis
  block) and geometric multigrid on the div-div stiffness (in the code, not the
  paper). Islands are seeded at rational surfaces with amplitudes from a
  quadratic energy criterion. A resistive phase guided by a prescribed current
  carries states of different topology to one equilibrium. For NCSX li383
  (β ≈ 4.25%) the normalized squared force residual reaches 1e-8 in 5.4 min
  at 1.8e5 degrees of freedom on one H100 and floors at 4e-11 to
  1.5e-10 and does not decrease under h or p refinement, which the authors
  attribute to current sheets at rational surfaces. No rotating-ellipse case.
  VMEC, GVEC and DESC are stated to assume nested flux surfaces.
- [Zhang, Zhu and Hegna, Comput. Phys. Commun. 320, 109961 (2026)](https://doi.org/10.1016/j.cpc.2025.109961),
  [arXiv:2412.18922](https://arxiv.org/abs/2412.18922) (full text). Code NTEC
  (C++, Eigen, Intel MKL PARDISO), no code or data availability stated.
  Quintic Bell (C¹) triangles in the poloidal plane times toroidal Fourier
  modes on a pseudo-flux map from VMEC, div B kept by a cleaning term.
  Pressure relaxes towards B·∇p = 0 by a hyperbolic (damped) parallel
  diffusion equation, B by resistive induction with a viscous flow. Linear
  terms are implicit, nonlinear explicit. Reports islands and stochastic
  regions: fixed-boundary classical stellarator against SIESTA (boundary
  given analytically, eq. 3-1), free-boundary CFQS against HINT at
  ⟨β⟩ ≈ 1.4–1.6%, helical-core tokamak and RFP quasi-single-helicity states.
- [Balkovic et al., Plasma Phys. Control. Fusion 68, 115021 (2026)](https://doi.org/10.1088/1361-6587/aebef8),
  "SPECTRE: a robust solver for 3D equilibria with arbitrary topology",
  [arXiv:2607.27135](https://arxiv.org/abs/2607.27135) (abstract and section
  list): MRxMHD, fixed and free boundary, QA vacuum, free-boundary stellarator
  vacuum, classical-stellarator finite-β free boundary, rotating-ellipse free
  boundary, finite-β QI with a core island compared with HINT.
- [Hudson et al., Phys. Plasmas 19, 112502 (2012)](https://doi.org/10.1063/1.4765691),
  "Computation of multi-region relaxed magnetohydrodynamic equilibria"
  (stepped-pressure SPEC, abstract).
- [Cooper et al., Comput. Phys. Commun. 180, 1524 (2009)](https://doi.org/10.1016/j.cpc.2009.04.006),
  "Three-dimensional anisotropic pressure free boundary equilibria" (ANIMEC,
  metadata only).
- HINT/HINT2 and PIES: Hayashi et al., Contrib. Plasma Phys. 42, 309 (2002),
  "Island formation for finite pressure equilibria in non-axisymmetric tori
  obtained by the HINT code" (title); Suzuki et al., Nucl. Fusion 46, L19
  (2006), HINT2 (abstract); "Pressure-induced breaking of equilibrium flux
  surfaces in the W7AS stellarator", Nucl. Fusion (2007), chaotic regions
  (abstract, code not named); Salas et al. 2004, TJ-II with PIES (title).
  Island and stochastic capability is taken from these records only.

## Cartesian maps and edge data

[Plunk et al., Figure-8](https://arxiv.org/abs/2411.16411),
[Hindenlang–Plunk–Maj, flexible frame](https://arxiv.org/abs/2410.17595) and
[Babin et al., invertible mappings](https://arxiv.org/abs/2411.04683) motivate
the selectable Cartesian embedding. They supply candidate constructions
without map and transformed-operator bounds.

[OPEN-ADAS ADF11](https://open.adas.ac.uk/adf11) documents derived coefficient
classes, [ADF04](https://open.adas.ac.uk/adf04) resolved level/rate data whose
coverage varies per file. Neither provides arbitrary differential product
cross sections. Published Monte Carlo neutral-transport results
([Reiter et al. 2005](https://doi.org/10.13182/FST47-172)) carry statistical
sampling uncertainty.
[GENE-X](https://genex.ipp.mpg.de/about) and
[XGC](https://xgc.pppl.gov/html/general_info.html) are kinetic edge precedents,
not certificates for unrestricted FK plasma–neutral–wall equations.
