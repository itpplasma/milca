# Scope and design principles

The page states intent, not implemented capability. The architecture is
[DESIGN.md](../DESIGN.md) and the staged plan is
[ROADMAP.md](../ROADMAP.md).

## Aim

milca aims to be one plasma code in which equilibrium, stability, fluid, kinetic and
microscopic models are configurations of shared operators. Given a question
and a required accuracy, the user, or later an adaptive controller, chooses the
cheapest model and discretization that answers it, with an explicit estimate of
the remaining error.

The deepest classical reference is the relativistic Maxwell–Lorentz
many-particle system. Relativistic Vlasov–Maxwell/Fokker–Planck kinetics is the
highest continuum reference. A quantum branch covers degeneracy, exchange and
quantum kinetic models for dense plasmas and extends to QED with radiation
collisions and pair plasmas. Nuclear reactions, gravity, general relativity and
dark matter are further branches. Fusion plasmas are the main application.
Space, low-temperature, beam and laser plasmas are in the envelope where a
classical or nonideal model applies. The full list is in the
[capability catalogue](capability-catalogue.md).

## Use

MILCA is a tool for science and for teaching. It covers the plasma physics and the limits that decide how a tokamak or stellarator is designed, built and operated, from a calculation by hand to
the most complete model. [TIAGO](https://github.com/itpplasma/tiago) uses the same models to infer the state of a plasma from measurements. A student and a researcher use the same
source and see the same errors. The work on this is list E of the [design roadmap](design-roadmap.md#e-design-operation-and-teaching).

## Principles

[DESIGN.md](../DESIGN.md#non-negotiable-scientific-principles) states these in
full.

- One mathematical definition per operator. Pointwise kernels are written once
  symbolically and generated as primal, JVP and VJP code with FortSym.
- Differentiability from the start. Linear, nonlinear and eigenvalue solves are
  differentiated implicitly at the equation level, not through iterations.
  FortAD and finite differences are independent derivative checks. See
  [differentiability](differentiability.md).
- Explicit error. A result reports numerical, model-reduction, input and (for
  Monte Carlo) statistical errors separately, or states that a bound is
  unavailable. The fast solver is untrusted, and where possible a separate
  interval-arithmetic checker encloses the answer. Lean is optional assurance
  for selected theorems. See [certification](certification.md).
- Structure preservation. Reversible dynamics is written in Hamiltonian or
  Poisson form and dissipation in metric or metriplectic form, with the
  corresponding discrete conservation and positivity properties.
- Stationary states first. Equilibria are solutions of a residual
  `R(U; θ) = 0` of a named model, and time evolution uses the same residual.
  Imported equilibria (EQDSK, VMEC and others) are candidates to be evaluated or
  re-solved. Nested flux surfaces are an optional structure, not an assumption.
  See [equilibria and inference](equilibria-inference.md).
- Independent verification and reproducibility. Each case is tested against
  analytic, manufactured or external references, and each result file records
  its configuration and provenance. See
  interface and reproducibility.
- Performance at matched accuracy. Speed is compared at the same model,
  observable, accuracy and claim strength. See [performance](performance.md).

## Model and representation axes

The model hierarchy for charged species runs from MHD through extended and
multi-fluid models, gyrofluid and gyromoment hierarchies, to drift, gyro and
full kinetics. Species may use different models in one calculation. The field
model is chosen independently (prescribed, electrostatic, quasineutral
electromagnetic, Darwin, full Maxwell). See [model family](model-family.md),
[species models](species-models.md) and [moment models](moment-models.md).

The numerical representation of a distribution is a separate choice: full-f or
delta-f, grid, semi-Lagrangian, particle or hybrid carrier, PIC, PIF or
particle-in-basis field coupling, and deterministic quadrature, quasi-Monte
Carlo or Monte Carlo sampling. See [representations](representations.md).

Analysis type (spectra, forced response, continuation, bifurcation) and
macroscopic transport are further axes. See [stability](stability.md) and
[transport and multiscale coupling](transport-multiscale.md). Adaptive
refinement in space, phase space, model and correlation order with a common
error budget is in [adaptive multiscale and uncertainty](adaptive-multiscale-uq.md).

## Progression

The kinetic line is steady state first: 1X1V steady problems, then 0X3V
collisions, 1X3V transport, drift kinetics for real devices, gyromoments and
gyrokinetics, and global full kinetics. Small transient and turbulence examples
(Hasegawa–Mima, Hasegawa–Wakatani, interchange) are built early on the same
operators as test cases. Equilibrium and linear stability form a parallel line.
Ordering is in [ROADMAP.md](../ROADMAP.md).

## Geometry and numerics

Physical vectors are Cartesian, and computational coordinates are general
smooth maps. No core model requires a global toroidal angle or nested flux
surfaces. FortFEM provides the generic spatial discretizations (FEEC,
B-splines, DG/HDG, boundary operators), and milca provides the plasma physics.
See [geometry](geometry.md), [numerics](numerics.md) and the
[numerical-method catalogue](numerical-methods.md).

The planned collision models range from Krook and Lorentz operators to nonlinear and
relativistic Landau operators, with the correct adjoint, nullspace and entropy
structure. See [collisions](collisions.md).

## Boundaries

Reactor neutronics, detailed material mechanics and line-by-line non-LTE
radiation transfer are outside the scope and left to external codes. QED,
nuclear reactions, gravity and general relativity are inside
([QED and radiation](qed-radiation.md), [nuclear reactions](nuclear-reactions.md),
[gravity](gravity.md)). Reconstruction and diagnostic inference belong to the
separate TIAGO project, which consumes milca models. Empirical models fitted to
many devices are inside ([scaling laws](scaling-laws.md)).

## Software stack

Scientific code and checkers are Fortran, and no Python is needed to build, run
or inspect results. The supporting libraries are FortSym, FortNum, FortFEM,
FortSparse, FortIO, FortPlot, FortAD and FortArray. External solver and
accelerator libraries sit behind replaceable interfaces. See
[tooling](tooling.md) and software engineering.
