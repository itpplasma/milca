# Transport and multiscale coupling

## Macro balance

Transport is a macro evolution problem whose closure ranges from an empirical
coefficient to the direct flux of a global nonlinear kinetic solve. For
transported macro variables \(u_a\),

\[
\partial_t u_a + \nabla\cdot\Gamma_a = S_a.
\]

The transport state may contain

\[
n_s,\ T_s,\ \text{rotation/momentum},\ j_\parallel,\ \psi,\
n_Z,\ \text{fast-particle moments},\ldots
\]

with 1D, 2D or 3D spatial dependence.

## Flux-shell toroidal momentum balance

The balance advances the mechanical toroidal angular momentum inside fixed
shells. Let \(\mathbf x\) be Cartesian position, \(\hat{\mathbf z}\) the
chosen rotation axis and \(\mathbf k=\hat{\mathbf z}\times\mathbf x\) the
generator of positive toroidal rotation. Let \(\mathbf p\) be mechanical
momentum per unit volume, \(\boldsymbol{\Pi}\) its symmetric momentum-flux
tensor and \(\mathbf f\) the force per unit volume on the modeled species.
The momentum moment gives

\[
\begin{aligned}
\partial_t\mathbf p+\nabla\cdot\boldsymbol{\Pi}&=\mathbf f, \tag{1}\\
\boldsymbol{\Pi}:\nabla\mathbf k&=0, \tag{2}\\
\partial_t(\mathbf k\cdot\mathbf p)
  +\nabla\cdot(\boldsymbol{\Pi}\mathbf k)&=\mathbf k\cdot\mathbf f. \tag{3}
\end{aligned}
\]

Equation (2) follows from symmetry of the tensor and antisymmetry of
\(\nabla\mathbf k\). The species momentum equation and stress convention are
given in [R. Fitzpatrick, *Plasma Fluid Theory*, equations (4.94) and (4.97)](https://farside.ph.utexas.edu/teaching/plasma/Plasma/node53.html).

For shell \(i\), let \(L_i\) be its volume integral of
\(\mathbf k\cdot\mathbf p\), in \(\mathrm{kg\,m^2\,s^{-1}}\), and \(T_i\)
its integral of \(\mathbf k\cdot\mathbf f\), in \(\mathrm{N\,m}\). At face
\(j\), let \(F_j\) be the integral of
\(\mathbf n\cdot\boldsymbol{\Pi}\mathbf k\), in \(\mathrm{N\,m}\), with the
normal \(\mathbf n\) pointing toward the exterior on every face. Faces
\(i\) and \(i+1\) are the inner and outer faces of shell \(i\).
For a time step \(\Delta t\) the overbar denotes a time average over the step.

\[
\begin{aligned}
L_i^{n+1}&=L_i^n+\Delta t\,(\overline F_i-\overline F_{i+1}
  +\overline T_i), \tag{4}\\
\sum_{i=1}^{N}(L_i^{n+1}-L_i^n)
  &=\Delta t\,\left(\overline F_1-\overline F_{N+1}
  +\sum_{i=1}^{N}\overline T_i\right). \tag{5}
\end{aligned}
\]

Here \(n\) is the step index and \(N\) the number of shells. One shared flux
per interior face gives cancellation in (5). A shell that starts on a regular
magnetic axis has zero inner face flux. A positive outer edge flux removes
positive toroidal angular momentum. Reversing the toroidal direction reverses
\(L_i\), \(F_j\) and \(T_i\). It leaves the face normals directed outward.

In a flux coordinate \(s\) increasing outward, integrate a flux-surface-averaged
torque density over each shell with the volume measure \((dV/ds)\,ds\), where
\(V(s)\) is the enclosed volume. For neoclassical toroidal viscosity with
finite orbit width, the input is the real-space deposited torque. When the
momentum tensor includes a stress that carries an exchange through the shell
faces, the associated torque enters the ledger through that flux.
For angular velocity constant on a shell, \(\Omega_i=L_i/I_i\), with
\(I_i=\int_i \rho R^2\,dV\), mass density \(\rho\) and cylindrical distance
\(R\) from the chosen axis. Changes in inertia alter \(\Omega_i\) even in a
shell with conserved \(L_i\).

The axisymmetric kinetic closure gives the local toroidal angular velocity
\(\Omega_\phi(R)=\omega+K/R^2\), where \(\omega\) is its rigid rotation term
and \(K\) its parallel-flow correction. If both coefficients are held constant
across shell \(i\), then \(L_i=I_i\omega+M_iK\) with shell mass
\(M_i=\int_i\rho\,dV\). The rotation \(L_i/I_i\) then equals
\(\Omega_\phi\) at \(R=\sqrt{I_i/M_i}\). [Axisymmetric profile](../app/ntv_axisymmetric_profile.f90)

For a species of charge \(q_a\), number density \(n_a\), pressure \(p_a\)
and mean velocity \(\mathbf v_a\), the radial projection of its momentum
equation gives

\[
E_r=\frac{\hat{\mathbf e}_r\cdot\nabla p_a}{q_a n_a}
    -\hat{\mathbf e}_r\cdot(\mathbf v_a\times\mathbf B), \tag{6}
\]

where \(\hat{\mathbf e}_r\) is the outward unit normal, \(\mathbf B\) the
magnetic field and \(E_r\) the electric field along the normal. This model
neglects radial inertia, viscous forces and collisional friction.
The momentum ledger and the rotation given to `ntv_omega_te_from_rotation`
use the same toroidal direction. It returns
\(\Omega_{tE}=d\Phi/d\psi_{\rm pol}\), with electrostatic potential \(\Phi\)
and poloidal flux per radian \(\psi_{\rm pol}\) in the native convention.
The outward field is \(E_r=-\Omega_{tE}\hat{\mathbf e}_r\cdot\nabla\psi_{\rm pol}\).
[Axisymmetric force balance](../src/apps/ntv_device.f90)

`toroidal_momentum_step` in `milca_toroidal_momentum` takes \(N\) shell
inventories, \(N+1\) face fluxes and \(N\) torques in inside-to-outside order.
The caller supplies the face flux and torque averages. Equation (4)
integrates exact averages without time discretization error. Start-of-step
inputs give a forward Euler step and require the stability limit of the
chosen flux closure. The FortSym definition supplies the value,
Jacobian-vector and transpose-Jacobian-vector products. The interval overload
encloses the discrete update for enclosed inputs. Errors from calculating the
averages, from the closure and from the geometry enter through the input
enclosures.

## Transport dimensionality

Transport dimensionality is independent of the microphysics model.

| Level | Meaning |
|---|---|
| 0D | global inventory/burn/circuit-like balance |
| 1D | flux-surface or other single-coordinate transport |
| 1.5D | 1D transport with repeatedly solved 2D equilibrium |
| 2D | transport retaining a second physical/angular coordinate |
| 3D | full configuration-space macro transport |
| 5D/6D | direct GK/FK evolution with no separate macro closure |

The 2D coordinates may be \((R,Z)\), \((\rho,\theta)\) or another mapped
pair. Three-dimensional transport does not assume flux surfaces, which
matters for stellarators, RMPs, islands, stochastic fields and
edge/divertor geometry.

## Closure-provider contract

A microphysics provider maps the macro state and geometry to the closure data
it can justify:

\[
\mathcal M[U]
\mapsto
\{
\Gamma,\ Q,\ \Pi,\ J,\
L_{ij},\
K(x,x'),\
C_{\alpha\beta}(x,k,\omega),\
D_U\Gamma,\
\epsilon
\}.
\]

A provider supplies only the supported subset. Examples are

- prescribed \(D,\chi,V\);
- neoclassical Onsager matrix;
- quasilinear mode spectrum and fluxes;
- nonlinear local flux-tube fluxes/Jacobians;
- nonlocal orbit/global transport kernel;
- direct global gyrofluid/GK/FK flux fields;
- electromagnetic cross-spectral statistics.

The transport solver consumes a mathematically declared closure, not a
code-specific file format.

## Closure-fidelity ladder

\[
\text{empirical/prescribed}
\rightarrow
\text{neoclassical/local}
\rightarrow
\text{linear/QL}
\rightarrow
\text{nonlinear local}
\rightarrow
\text{nonlocal orbit/global kernel}
\rightarrow
\text{global nonlinear microphysics}
\rightarrow
\text{fully coupled evolution}.
\]

A local Fick-like law

\[
\Gamma=-D\nabla n + Vn
\]

is the cheapest member. A nonlocal model uses

\[
\Gamma(x)=\int K(x,x';U)X(x')\,dx',
\]

where \(X\) denotes thermodynamic forces or profile perturbations.

## Equilibrium-transport alternation

"Equilibrium" means a selected stationary forward state, either a native
Grad--Shafranov/general-MHD solve or a validated imported candidate. Nested
flux surfaces are assumed only where the selected 1D/1.5D representation
requires them:

\[
\text{equilibrium}
\rightarrow
\text{transport step}
\rightarrow
\text{updated profiles/current}
\rightarrow
\text{new equilibrium}.
\]

Fidelity increases as

\[
\text{frozen equilibrium}
\rightarrow
\text{periodically re-solved equilibrium}
\rightarrow
\text{implicitly coupled quasi-static equilibrium+transport}
\rightarrow
\text{dynamic MHD/kinetic evolution}.
\]

ASTRA-like 1D/1.5D transport is one MILCA configuration. The resistive
tokamak-core background, rung L0 of
[the resistive model ladder](nonlinear-resistive-mhd.md#l0-surface-averaged-background),
is such a 1.5D instance: surface-averaged evolution of q, pressure and
density under the visco-resistive Ohm's law with a Grad-Shafranov constraint.
Its mean-field extension (rung LM there) is a closure provider under the
contract above and remains a hypothesis.

## KAMEL/QL-Balance pattern

KAMEL implements

\[
\text{profiles}
\rightarrow
\text{KiLCA/KIM linear kinetic response}
\rightarrow
\text{quasilinear transport tensor}
\rightarrow
\text{QL-Balance profile evolution},
\]

and serves as an independent regression oracle for the same pattern in MILCA.

## Stability-to-transport coupling

A linear microstability solve provides

\[
\{\gamma_k,\omega_k,\xi_k\}
\]

which, with a saturation rule and cross-phases, yields transport. The closure
retains complex mode structures and the cross-spectral quantities needed for
particle, heat, momentum and electromagnetic transport. The same linearized
operator thus serves [stability](stability.md) and transport.

## Electromagnetic spectrum/cross-spectrum closure

A turbulence provider may return

\[
C_{\alpha\beta}(x,k,\omega)
=
\left\langle
\delta A_\alpha(x,k,\omega)
\delta A_\beta^*(x,k,\omega)
\right\rangle,
\]

with \(A_\alpha\) drawn from the selected fluctuating field/distribution
variables. A scalar power spectrum is insufficient for fluxes such as
\(\langle\tilde n\tilde v_E\rangle\), which depend on cross-phases.
Providers include linear modes with a saturation model, nonlinear local flux
tubes, sparse samples from a global simulation and a global nonlinear
gyrofluid/GK/FK state. The closure declares its statistical/temporal
averaging and uncertainty.

## Global orbit transport

Guiding-center/full-orbit transport lies between local 1D coefficients and
global 5D/6D turbulence. An orbit engine accumulates transition probabilities,
response kernels or direct particle/energy/momentum transfer between macro
cells,

\[
K(x,x';E,\mu,\ldots),
\]

or an equivalent conservative transport operator. A radial local coefficient is
inadequate for 2D/3D stellarator, RMP, island, stochastic and
finite-orbit-width transport. The public GORILLA code is an
orbit/characteristic engine without global-transport/spectrum coupling.

## Turbulence spectrum along global orbits

\[
\text{local/global turbulence statistics}
\rightarrow
\text{orbit-resolved resonant interaction}
\rightarrow
\text{2D/3D macro transport}.
\]

For action variables \(J\),

\[
D^{ij}(J)
=
\sum_k\int d\omega\,
\mathcal R^{ij}(J;k,\omega)\,
C(k,\omega),
\]

where \(\mathcal R\) is computed on the actual global orbit/geometry. This
retains geometry and resonance information lost when microturbulence is
collapsed into a radial scalar diffusivity.

## Coupling-strength ladder

- **C0, offline/table closure.** Precomputed coefficients/tables feed transport.
- **C1, in-memory loose coupling.** At macro step \(n\),
  \(U_n\rightarrow \mathcal M[U_n]\rightarrow U_{n+1}\).
- **C2, iterated self-consistent closure.** Macro state and micro closure are
  iterated to convergence at each macro step or steady transport solve.
- **C3, separated-timescale multiscale.** Fast local/global microproblems are
  embedded in slow macro transport.
- **C4, sparse global-micro sampling.** Global nonlinear microphysics is
  sampled where the macro solver or an adjoint error indicator requires it.
  Interpolants/surrogates carry explicit validity and error status.
- **C5, fully coupled evolution.** When scale separation or locality fails,
  the global nonlinear model is evolved directly.

TRINITY and Tango are precedents for C3/C4, GENE-X full-f global evolution for
C5.

## Locality and timescale separation

Timescale separation and spatial locality are independent. A transport
calculation may exploit

\[
\tau_{\rm micro}\ll\tau_{\rm transport}
\]

with global gyrokinetic/orbit microphysics rather than local flux tubes. The
hierarchy is two-dimensional:

\[
\text{local}\leftrightarrow\text{nonlocal/global},
\qquad
\text{loose}\leftrightarrow\text{fully coupled}.
\]

## Space-time adaptive microphysics

Richer closure evaluations may be requested only on selected cells/patches,
phase-space regions and time intervals, triggered when

- an adjoint-weighted closure defect is large;
- a surrogate/interpolant leaves its validity domain;
- a local asymptotic ordering fails;
- an instability/resonance is entered;
- stochastic/UQ variance is dominated by a particular region.

The microproblem may be neoclassical DK, GK/FK turbulence, global orbits,
Maxwell--Lorentz particles, Wigner/HF/QMC, detailed radiation or
state-resolved chemistry. Local timestepping/subcycling/multirate integration
requires controlled exchange conservation and coupling error. Demotion of a
rich model uses a defined projection/reconstruction with explicit
information-loss error. Cache or surrogate reuse requires a validity key in
state/parameter/model space and an uncertainty envelope. If locality or
timescale separation fails, the microdomain grows or the coupling moves toward
C5. See [adaptive-multiscale-uq.md](adaptive-multiscale-uq.md).

## Differentiable coupled transport

A closure provider exposes, when available,

\[
D_U\Gamma\,v
\quad\text{and/or}\quad
D_U\Gamma^\dagger w,
\]

so that the macro balance is solved implicitly,

\[
R_{\rm tr}(U,\mathcal M[U])=0,
\]

instead of by explicit profile iteration. Symbolic closures generate these
derivatives directly. Expensive microphysics supplies them from
tangent/adjoint solves, validated secants or a surrogate with an explicit
error/validity envelope. Adjoints identify the closure evaluations that matter
most to a requested observable and hence where expensive microphysics is
recomputed.

## Conservation

Every transport model declares conservation of particles/nuclei, charge,
momentum, energy and, where relevant, current/flux. Internal micro-to-macro
transfers cancel in the total ledger. Sources, sinks, radiation and walls are
explicit ports. Reference problems are exact diffusion/advection/source
problems in 1D, separable 2D/3D manufactured cases and Onsager/neoclassical
limits.

## Error decomposition

Transport certificates separate

- macro discretization/time error;
- closure-provider numerical error;
- closure/model-reduction error;
- interpolation/surrogate error;
- statistical error for sampled microphysics;
- equilibrium/geometry uncertainty.

A quasilinear coefficient with a tiny numerical error is not a turbulence-model
error bound.
