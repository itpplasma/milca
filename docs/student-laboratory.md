# Student laboratory and verification ladder

The laboratory uses the same engine as real-device DK/GK/FK. Each example lets
a student state the equation, derive the analytic prediction, run the code,
inspect the conserved/dissipated quantities and see what is certified. It has
two branches:

1. **kinetic/steady laboratory**: direct equilibria, phase mixing, fields and
   collisions.
2. **turbulence laboratory**: drift waves, zonal structures, interchange and
   gyrofluid dynamics.

The steady branch sets the research architecture. The turbulence branch reuses
its operators and supplies fast nonlinear structure/performance tests.

## Shared 1X1V problem

The electrostatic kinetic model is

\[
\partial_t f_s
+v\,\partial_x f_s
+\frac{q_s}{m_s}E\,\partial_v f_s
=
C_s[f]+S_s,
\]

with optional Poisson coupling

\[
-\partial_x^2\phi=\rho/\epsilon_0,\qquad
E=-\partial_x\phi.
\]

The stationary residual is primary:

\[
R_f=v\partial_x f+(q/m)E\partial_vf-C[f]-S,\qquad
R_\phi=-\partial_x^2\phi-\rho/\epsilon_0.
\]

The first case keeps \(E=0\) prescribed with a manufactured source-balanced
Krook state ([first-example.md](first-example.md)). The
[steady laboratory](steady-laboratory.md) adds a computed Poisson field in a
specified source family and a bounded FP equilibrium.
[Damped transport](general-transport.md) accepts arbitrary represented
sources.

The next steady exercises are forced FP with flux/reconstruction and stability
bounds, then general nonlinear certificates. Each states source regularity,
velocity boundaries, compatibility and normalization constraints, and carries
derivatives and certificate inputs from its first implementation.

## Microscopic many-particle gallery

Every case uses real point charges with the bare Coulomb interaction. The
[microscopic plan](microscopic-many-body.md#microscopic-teaching-and-verification-cases)
states each claim and [chapter-gallery.md](chapter-gallery.md) lists the
movies and figures.

| Step | Experiment | Document |
|---|---|---|
| 1 | Two repulsive Coulomb particles against a Rutherford oracle, beside a neutral contact | [interaction-laboratory.md](interaction-laboratory.md) |
| 2 | Classical two-electron quench in a periodic neutralized box | [classical-pair.md](classical-pair.md) |
| 3 | 32-electron cloud in a neutralizing sphere with an impurity | [microscopic-cloud.md](microscopic-cloud.md) |
| 4 | Many electrons produce a plasma oscillation without a Vlasov equation (periodic OCP) | [ocp-microscopic.md](ocp-microscopic.md) |
| 5 | A weak test charge produces emergent Debye shielding | [ocp-microscopic.md](ocp-microscopic.md) |
| 6 | g(r), S(k), three-body correlations and closure failure as Gamma grows | [correlation-hierarchy.md](correlation-hierarchy.md) |
| 7 | Lambda = 100..10000 scans, S(k, omega), relaxation rates | [microscopic-many-body.md](microscopic-many-body.md#remaining-classical-cases) |
| 8 | Magnetized few-particle and relativistic/retarded comparisons | [microscopic-many-body.md](microscopic-many-body.md#remaining-classical-cases) |

Kirkwood superposition, the textbook three-body closure, is good to 4% in
the energy at Gamma = 1 and fails above Gamma ~ 10, while HNC stays within
1%. The electron OCP with an explicit background prevents
attractive classical point-particle collapse in the collective cases. These
are reference and teaching cases, not a plan to simulate a tokamak with
individual particles.

## Quantum plasma fundamentals gallery

Each example shows where a classical plasma assumption succeeds or fails. The
claims are in [quantum-microscopic-validation.md](quantum-microscopic-validation.md).

| Experiment | Teaching message | Document |
|---|---|---|
| Fermi--Dirac versus Maxwell--Boltzmann occupation; exchange hole without interaction | Same-spin fermions avoid each other within k_F r < 3 even when free | [fermion-ensemble.md](fermion-ensemble.md) |
| Classical, degenerate and relativistic electron pressure | Pressure crosses from n k_B T to the Fermi law and softens to the ultrarelativistic law above x_F ~ 1 | [fermi-gas.md](fermi-gas.md) |
| Opposite-spin pair quench in a periodic box, quantum and classical | A Coulomb quench opens a correlation hole in both. The quantum pair also depletes k = 0 | [quantum-reference-gallery.md](quantum-reference-gallery.md) |
| Two-electron encounter: singlet, triplet, distinguishable, classical | Identical particles interfere. Distinguishable ones follow Rutherford even quantum mechanically | [coulomb-encounter.md](coulomb-encounter.md) |
| Rydberg packet | A packet breathes at the Kepler period, collapses and revives | [coulomb-encounter.md](coulomb-encounter.md) |
| Gaussian packet models against the exact encounter | One Gaussian cannot split. For eta >= 3 classical trajectories are more accurate than any Gaussian model | [packet-models.md](packet-models.md) |
| Interacting jellium cell and mean-field models | The Coulomb hole deepens with r_s. RPA overscreens. Open-shell HF breaks symmetry | [jellium-cell.md](jellium-cell.md), [mean-field-cell.md](mean-field-cell.md) |
| Debye -> Thomas--Fermi -> Lindhard screening | Degeneracy replaces the Debye length and adds Friedel oscillations | [screening-wigner.md](screening-wigner.md) |
| Wigner -> Vlasov | hbar stabilizes short wavelengths. f_W converges to Vlasov as hbar^2 and becomes negative where beams overlap | [screening-wigner.md](screening-wigner.md) |
| Quantum close encounters in a classical plasma | The quantum Coulomb logarithm is smaller by ln eta - Re psi(1 + i eta) | [hybrid-encounter.md](hybrid-encounter.md) |

A reduced stellar-structure example crossing from thermal to degeneracy
support is planned. It needs an EOS beyond pressure only.

## Kinetic teaching sequence

These examples form the permanent bottom of the verification ladder.

| # | Example | Main analytic/structural oracle |
|---|---|---|
| 01 | Free streaming | \(f(x,v,t)=f_0(x-vt,v)\) |
| 02 | Constant acceleration | exact characteristic map |
| 03 | Harmonic phase-space rotation | exact symplectic rotation |
| 04 | Poisson Fourier mode | \(\phi_k=\rho_k/(\epsilon_0k^2)\) |
| 05 | Plasma oscillation | linear dispersion/frequency |
| 06 | Landau damping | plasma-dispersion root plus finite-time caveats |
| 07 | Two-stream | linear growth before nonlinear trapping |
| 08 | BGK equilibrium | direct nonlinear steady residual |
| 09 | Krook balance/relaxation | exact steady and exponential limits |
| 10 | OU/Fokker--Planck | bounded zero-flux equilibrium. Gaussian formulas in the matching unbounded model |
| 11 | Lorentz scattering | spherical-harmonic decay rates |
| 12 | Landau collision box | invariants, entropy and independent rates |

Every example states domain, normalization, boundary conditions, scope of its
analytical formula, reconstruction error and certificate status. A velocity or
harmonic-oscillator domain is not periodized to reuse a periodic
implementation. Landau damping is an initial-value problem with phase mixing,
so a fitted complex root is not the full nonlinear finite-time solution. A BGK
example is a self-consistent solution. An arbitrary \(F(H)\) is not
automatically a plasma equilibrium.

## Representation laboratory

The first representation comparisons precede nonlinear BGK, Landau damping and
the full particle infrastructure:

| Case | Carriers/coupling | Independent oracle |
|---|---|---|
| Exact free streaming | continuum and deterministic characteristic particles | translated distribution, density mode and parameter derivatives |
| Neutral single-mode Poisson | continuum projection, direct PIF and simple local-basis PIC | field amplitude and electric energy |
| Short self-consistent Vlasov--Poisson | continuum, PIF and PIC with common initial data | earlier limiting cases, independent refinement and balance tests |

Free-streaming particles do not exercise PIC/PIF field coupling. The first
rung has an [animated comparison](streaming-comparison.md) of deterministic
weighted particles and a Fourier/P1 Eulerian solution. The Poisson case
exercises deposit/solve/gather without a self-consistent trajectory, with
quadrature, particle shape and field-space error accounted separately. The
third case supplies field feedback and reports the actual trajectory-bound
status: certified individual field solves, conservation diagnostics and
refinement agreement do not make a continuous trajectory certificate. All
three share physical laws, parameters, boundaries and observation times. The
first PIC is periodic 1X1V electrostatic deposit/Poisson/gather with declared
particle shape and pairing.

Deterministic sampling comes first. Randomized variants follow with separate
statistical assumptions. Conservative semi-Lagrangian methods,
geometric/current-conserving PIC, blobs/remapping, delta-f/control variates
enter when a concrete case needs them. Adaptive particles, NUFFT, stochastic
collisions and GPU/MPI come later. Maxwell current continuity, geometric
long-time structure, walls and distributed migration are later admission
gates.

The comparison covers field history and growth/damping, phase-space
reconstruction, energy/momentum/charge, noise, memory, runtime and derivative
behaviour, ranked by total time at matched model, observable accuracy and
bound status. Continuum is the low-noise reference where practical.
PIC/PIF/MC are first-class methods.

## Turbulence sequence

The first turbulence primitive is the two-dimensional Poisson bracket

\[
[a,b]=\partial_xa\,\partial_yb-\partial_ya\,\partial_xb,
\]

defined once in FortSym with generated primal/JVP/VJP and a declared discrete
pairing/projection.

### Hasegawa--Mima

The periodic normalized HM model is

\[
q=\nabla_\perp^2\phi-\phi,\qquad
\partial_tq+[\phi,q]-\kappa\partial_y\phi=0.
\]

Verification starts with the linear drift-wave frequency of one Fourier mode,
then the nonlinear bracket. The undriven ideal case conserves energy and
generalized enstrophy. Antisymmetry alone does not prove Jacobi or a full-time
conservation theorem.

### Hasegawa--Wakatani

Resistive parallel electron response is added. The zonal convention and the
large-response limit are stated explicitly, because not every HW normalization
tends to the same HM equation.

### Interchange/blob

Curvature/interchange drive with an analytic linear-growth limit and an
explicit particle/energy source and sink ledger. This is the first visually
direct edge-transport example.

### Minimal ITG gyrofluid

Temperature/FLR physics enters after the low-moment model and its free-energy
structure are written down. An unrelated isothermal gyrofluid code is not an
ITG oracle.

### Electromagnetic drift-Alfvén

\(A_\parallel\), parallel response and an Alfvénic linear benchmark precede
nonlinear turbulence.

These operators later become parts of the gyrofluid/gyromoment and reduced-MHD
branches.

## Common structure

Reversible transport shows characteristics and the Hamiltonian or Poisson
invariant. Dissipative terms show the entropy/free energy or open-reservoir
exchange. Driven/open systems show

\[
\frac{dE}{dt}=P_{\rm source}-P_{\rm diss}-P_{\rm boundary}
\]

with internal exchanges cancelling where the model says they should. The
conceptual progression is

\[
{\rm characteristics}
\rightarrow
{\rm Vlasov\ self-consistency}
\rightarrow
{\rm collisions}
\rightarrow
{\rm nonlinear\ turbulence}
\rightarrow
{\rm reduced/kinetic\ hierarchies}.
\]

## Differentiability

Simple cases carry exact parameter derivatives. FortSym-generated JVP/VJP are
compared with analytical derivatives and independent directional differences.
Particle derivatives include weights, positions, deposit/gather and field
response on the declared smooth domain. Randomized derivatives state whether
random variables are held fixed.

Self-consistent Poisson/BGK introduces the first implicit-state relation

\[
R_UU_\theta=-R_\theta
\]

and adjoint

\[
R_U^\dagger\lambda=Q_U^\dagger,
\]

the same formalism as in equilibrium and stellarator optimization.

## Certification requirements

Error semantics follow [representations.md](representations.md#error-semantics).
General transport and forced-FP certificates bound the candidate without
substituting a known exact solution. Nonlinear BGK needs a validated local
root/stability theorem and unresolved-complement control. Histories state
whether bounds cover observation times only or also the interpolation between
them. For turbulence, invariant ledgers and convergence are not continuous
trajectory certificates, and a turbulence case stays a candidate until its
temporal/spatial theorem holds. Monte Carlo examples report statistical confidence
separately from deterministic discretization bounds.

The accuracy target is about 1% for a named observable with a declared scale,
or an absolute scale when its value can vanish. A validated coarse rounding
budget suffices if the full bound meets that target.

## Performance arena

Every example has a tiny laptop case and, when relevant, a realistic
performance shape. The laboratory is the first benchmark arena for
allocation-free generated leaves, vectorization, matrix-free/tensor actions,
particle tiling, PIC/PIF crossover, direct-vs-FFT reductions and
forward/JVP/VJP overhead. Comparisons use fixed inputs, repeated measurements
with variability and memory, and separate setup, solve, certificate and
derivative costs at the same requested accuracy and claim strength.

## Progression to research cases

\[
0X3V\ {\rm collisions}
\rightarrow
1X3V\ {\rm steady\ transport}
\rightarrow
{\rm NEO\!-\!2/SFINCS\ level\ DK}
\rightarrow
{\rm gyrofluid/gyromoments/GK}
\rightarrow
{\rm global\ FK}.
\]

Earlier examples remain permanent regressions and limiting-case plots.
