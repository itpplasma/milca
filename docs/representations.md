# Distribution representations and particle methods

## Representation axes

The physical kinetic model is separate from the finite-dimensional
representation of its distribution. A full-kinetic, gyrokinetic or
drift-kinetic species is not tied to one carrier. The independent axes are

\[
\boxed{
\begin{array}{ll}
\text{distribution form} & \text{full-f, delta-f, control variate},\\
\text{carrier} & \text{Eulerian, semi-Lagrangian, particles, blobs},\\
\text{field coupling} & \text{grid/FE, PIC, PIF, particle-in-basis},\\
\text{sampling} & \text{deterministic, QMC, randomized QMC, MC},\\
\text{collision realization} & \text{deterministic operator, stochastic process}.
\end{array}}
\]

A configuration is admissible only if these choices implement the same named
continuous model with compatible measures, fields, boundaries and conservation
laws.

## Error semantics

Every reported state, field, observable and sensitivity carries an applicable
bound/status or states that its bound is unavailable. Representation,
quadrature, field, timestep, boundary and rounding errors are accounted
separately. A certified result requires deterministic containment.
Statistical and physical-model uncertainties remain separate.

An L2 state radius does not support pointwise bands. A sum of Dirac particles
has no ordinary pointwise distribution error and needs weak-observable bounds
or a named smooth reconstruction with its own error bound. A finite algebraic
inclusion does not enclose the continuous solution until truncation,
reconstruction and stability premises also close. Certified individual
field solves, conservation diagnostics and refinement agreement do not
certify a continuous Vlasov--Poisson trajectory.

## Quantum state representations

Quantum plasma uses its own state ontology:

- many-body wavefunction \(\Psi(x_1,\ldots,x_N)\) or density matrix \(\rho_N\)
  for tiny-\(N\) exact references;
- reduced density matrices/cumulants \(\rho_1,\rho_2,\ldots\);
- Hartree/Hartree--Fock/Kohn--Sham orbitals on 3D meshes/bases;
- QMC/PIMC walkers or imaginary-time paths for stochastic equilibrium
  references;
- Wigner quasidistributions \(f_W(x,p)\) on Eulerian/semi-Lagrangian
  phase-space representations;
- quantum-fluid/Fermi-EOS state variables on physical-space meshes.

These are not interchangeable by storage conversion. Each is a named
physical/statistical model with its own measures, symmetry/antisymmetry,
positivity or quasiprobability semantics and observable map. Model and carrier
are again distinct: a Wigner model may be spectral, DG or semi-Lagrangian, an
orbital model may use FEM, plane waves or finite differences. See
[quantum-plasma.md](quantum-plasma.md).

## Full-f, delta-f and control variates

The distribution is represented directly,

\[
f=f_h,
\]

or split,

\[
f=F_0+\delta f.
\]

The reference \(F_0\) may be an analytic Maxwellian, imported equilibrium,
previous stationary state, fluid/gyrofluid reconstruction, DK/GK solution or
another named approximation. Delta-f is not intrinsically a particle method:
both pieces may use continuum or particle carriers. The split records which
moments, fields, collisions and sources act on each piece and how conservation
is restored or shared.

A reduced model used as a control variate changes estimator variance or solver
conditioning, not the target equations. The residual of the target model
decides.

## Eulerian and semi-Lagrangian continuum

Eulerian representations store coefficients in a basis/grid and apply
transport, fields and collisions as weak/strong operator actions.
Semi-Lagrangian/characteristic methods follow the phase flow and reconstruct
the distribution. They give low-noise advection over large timesteps and
require explicit control of

- mass/charge conservation;
- phase-space measure;
- interpolation/projection defects;
- positivity where claimed;
- long-time Hamiltonian/free-energy structure.

Conservative DG, characteristic Galerkin, variational maps and exact subflows
are all semi-Lagrangian realizations. The stationary residual is a
differential/weak problem, not defined by a time-marching interpolation
algorithm.

## Particles

A particle carrier represents

\[
f_h(z)=\sum_{p=1}^{N_p} w_p\delta(z-Z_p)
\]

or a regularized approximation, with coordinates chosen deterministically, by
QMC or randomly. A particle method is neither automatically PIC nor
automatically Monte Carlo. Pure characteristic particles never deposit to a
field and serve orbit maps, loss observables, quadrature and validation
(SIMPLE/GORILLA-like workloads).

### Physical particles versus superparticles

In the microscopic Maxwell--Lorentz reference one represented particle is a
physical particle with its actual charge and mass. A macro-particle replacing
many real particles changes finite-\(N\) noise, close encounters and
correlations. FMM/tree, Ewald/spectral-Ewald and P3M compress the interaction
evaluation, not the particle state. A blob or PIF marker enters the microscopic
branch only when its shape/weight is part of an explicitly modified model.

## PIC

Particle-in-cell couples particle distributions to local field bases. In
variational/geometric PIC with compatible FEEC field spaces, charge continuity
and gauge structure follow from the same discrete complex used by continuum
Maxwell solvers. Components are finite particle shapes, charge/current
deposition, charge-conserving current update, field gather, a compatible
Maxwell/Poisson solve, the particle pusher, boundary/surface interaction and
sorting/binning with distributed migration. Sampling noise and grid/shape
error are reported separately.

## PIF and general particle-in-basis

For Fourier field modes,

\[
\rho_k=\sum_p q_p w_p\widehat S(k)e^{-ik\cdot X_p},
\]

and the spectral field is solved and evaluated directly (particle-in-Fourier,
PIF). In general,

\[
\rho_a=\sum_p q_pw_p\langle S_p,\psi_a\rangle
\]

for field basis functions \(\psi_a\). A Fourier basis gives PIF, local FE/grid
functions give PIC/particle-FE. Direct PIF coupling costs \(O(N_pN_k)\) for
\(N_k\) modes. NUFFT variants reduce it. The logical particle-mode matrix is never
materialized: tiled map/reduce kernels accumulate modes or particle forces.

## Blobs and moving local bases

A finite blob representation is

\[
f_h(z)=\sum_p w_p S_p(z-Z_p;C_p),
\]

where \(C_p\) encodes width, covariance or orientation. Fixed PIC shapes and
adaptive Gaussian/compact packets are special cases. Blobs interpolate between
delta particles and a smooth continuum. Their evolution, remapping and overlap
are derived, not arbitrary smoothing, and every compression/remapping step
carries an explicit defect or statistical status.

## Rarefied-particle and direct-correlation models

DSMC-like neutral/gas particles and direct classical N-body/MD particles
represent different models from Vlasov PIC:

- DSMC approximates a rarefied Boltzmann collision process.
- MCC/binary-collision particles approximate selected stochastic
  collision/reaction operators.
- Relativistic Maxwell--Lorentz finite-\(N\) resolves explicit physical
  particles and their electromagnetic interaction, both for weak-coupling
  closure validation and strongly coupled classical references.

Their convergence targets, invariants and statistical/correlation errors
differ, so none is equivalent to FK+Landau.

## Deterministic sampling, QMC and Monte Carlo

Deterministic quadrature is the reference where practical. QMC serves
high-dimensional integrals, particle initialization and loss observables.
Randomized QMC adds statistical error estimation at low discrepancy. Ordinary
Monte Carlo suits kinetic neutral histories, DSMC-like rarefied gas,
stochastic reaction/wall events, binary collisions, rare-event and
importance-sampling estimators and problems too high-dimensional for
continuum resolution.

A deterministic certificate is an inclusion statement. A stochastic
calculation provides a confidence statement

\[
\Pr(Q\in I)\ge 1-\delta.
\]

Hybrid results state both contributions separately.

## Stochastic collisions and reactions

Stochastic binary-collision or reaction algorithms realize a specified
collision/reaction model and are not automatically equivalent to the
deterministic Landau/Beliaev--Budker operator. Where they approximate a
Fokker--Planck limit, the checks are conservation in expectation and/or per
realization, the equilibrium distribution, relaxation rates, variance and
timestep effects and convergence to the named deterministic operator. The
deterministic operator remains the reference for low-noise transport
coefficients, Onsager checks and certification.

## Hybrid and adaptive representations

Representation may vary by species, region, phase-space subset and time when a
derived transfer exists, for example

- continuum thermal bulk with particle energetic alphas or tail;
- gyrofluid/DK control variate with delta-f particle correction;
- deterministic neutral continuum with MC/DSMC histories in dilute regions;
- continuum GK bulk with an FK particle tail;
- Eulerian kinetic state with a transient characteristic/particle patch;
- a microscopic physical-particle near region with a field/FMM far region;
- a classical state with a temporary quantum close-encounter microproblem.

A spatial switch requires a conservative transfer or overlap formulation.
Every transfer declares conserved moments, reconstruction assumptions,
statistical semantics, derivative behaviour and a transfer defect. Transfer,
sampling and model-reduction errors are distinct. A carrier switch leaves the
named physical model unchanged, but macro-particle weighting, smoothing/blobs
or reduced quantum/classical state maps change fluctuation/correlation content
and are classified as model changes. See
[adaptive-multiscale-uq.md](adaptive-multiscale-uq.md).

## Differentiability

Deterministic particle and blob equations are finite-dimensional variational
systems. PIF particle-mode factors are analytic and generated by FortSym.
Primal/JVP/VJP cover particle weights/positions, deposit/gather and implicit
field response. Shape regularity, cell boundaries and event surfaces bound the
domain on which derivatives hold. The physical/discrete pairing defines the
adjoint, and derivative values carry their own error status.

Random algorithms declare their derivative semantics:

- pathwise/reparameterized derivatives with fixed random variables;
- common-random-number finite differences;
- score/likelihood-ratio estimators;
- nondifferentiable event surfaces.

A noisy stochastic gradient is not interchangeable with the deterministic
implicit adjoint of the continuum model.

See [the numerical-method catalogue](numerical-methods.md) for shock/front,
AMR, DSMC, MD, radiation and low-rank methods.
