# Time-dependent extension

A secondary branch using the same operators as the direct steady solver. It
extends the [shared evolution operator](../DESIGN.md#canonical-equation-interface).
Tiny kinetic and HM dynamics belong to the [student laboratory](student-laboratory.md).
Global kinetic/turbulent trajectory certification comes later.

## Equation and constraints

The same orbit, collision, moment and source implementations serve
`dot U=G(U,t)` and `G(U)=0`. In a Galerkin representation the transient driver
generally solves `W_h dot U_h=G_h(U_h,t)` with the relevant constraints.
Stationary potential elimination is a consumer-specific reduction of the
same field equations and does not require identical solver unknowns.

Full transient Maxwell uses

$$
\partial_t B=-\nabla\times E,\qquad
\epsilon_0\partial_t E=\mu_0^{-1}\nabla\times B-j.
$$

Gauss's laws hold initially and must propagate consistently. Charge
continuity, source charge balance, boundary fluxes, and compatible discrete
divergence/curl are required. Prescribed time-varying external fields must
satisfy their Maxwell relations, including induced electric fields.

Finite element exterior calculus and the
[GEMPIC construction](https://arxiv.org/abs/1609.03053) are references for
compatible field geometry. GEMPIC is a particle method, and borrowing its
geometric identities does not make the deterministic harmonic solver a GEMPIC
implementation. The smallest compatible field representation is chosen when
self-consistent Maxwell becomes the next capability.

Each species model uses the same physical action in steady and transient
consumers, while FK/GK/DK actions differ. Reduced species require their
consistent dynamic polarization/magnetization and field constraints. Removing
electron gyromotion does not remove fast Maxwell waves or parallel streaming,
so a temporal scale saving is claimed only with the selected field model.
Fixed reservoirs exchange momentum/energy with the evolved state and receive
no transient distribution block.

Timescales are computed from each frozen device case rather than from one
tokamak parameter set reused for TCV, SPARC, LHD or reactor stellarators.
Long-time evolution is a separate gate from steady existence.
[Species models](species-models.md) and [device envelope](devices.md) define
the physics scope.

## Physical timescales

Illustrative estimates for `n_e=10^20 m^-3`, `B=2–6 T`, singly charged
deuterium and nonrelativistic bulk frequencies:

$$
\omega_{pe}=\sqrt{n_e e^2/(\epsilon_0m_e)},\qquad
\Omega_s=|q_s|B/m_s.
$$

| Process | Illustrative scale | Definition or qualification |
|---|---|---|
| Electron plasma oscillation | `1.11e-11 s` | Period `2pi/omega_pe`, inverse angular frequency `1.77e-12 s` |
| Electron gyromotion | `5.95e-12–1.79e-11 s` | Period `2pi/Omega_e`, relativistic orbit period has an additional `gamma` factor |
| Deuterium gyromotion | `2.19e-8–6.56e-8 s` | Period `2pi/Omega_D` |
| Thermal electron transit over 10 m | `about 1e-7 s` | `length/sqrt(2 T_e/m_e)` for `T_e=10–30 keV` |
| Thermal deuterium transit over 10 m | `about 1e-5 s` | Same estimate at `T_i=10–30 keV` |
| Collision relaxation | Case-dependent | Depends on density, charge, energy, Coulomb logarithm, and the quantity relaxing |
| Heating and transport evolution | Milliseconds to seconds | Depends on discharge, sources, boundaries, and instability dynamics |

One second contains roughly `10^11` electron plasma periods at this density,
about eleven decades of scale separation. No collision time or ordering is
valid for every case.

A direct stationary solve avoids traversing those periods. A transient
calculation must bound the components present in its initial data and forcing.
An implicit integrator can be stable across fast periods while inaccurately
damping them. The temporal certificate, not stability, decides whether a
requested interval is resolved.

## Temporal representations

The first transient is a short homogeneous relaxation or prescribed-field
orbit problem with a known trajectory, using one temporal method and the
validated physics. Later alternatives must solve a demonstrated accuracy or
cost problem:

- Fully resolved short transients for waves, plasma oscillations, and rapid
  instability growth.
- Implicit collision treatment and exponential magnetic rotations for stiff
  kinetic relaxation.
- Multirate or temporal spectral elements when slow observables can be
  enclosed without storing each fast oscillation.
- Space–time residual solves, `partial_t U-G(U,t)=0`, on bounded slabs when
  high-order temporal reconstruction proves worthwhile.
- Periodic-orbit problems with their own periodic boundary and phase
  constraints, rather than assumed attraction to a steady state.

For constant magnetic field and fixed momentum magnitude, gyromotion is a
known harmonic rotation. In a magnetic-axis basis the angular coefficients
acquire phase factors. In the cylindrical basis equivalent rotation matrices
act within each degree. For varying fields, electric acceleration and moving
orbits, a frozen rotation is only a substep whose commutators, splitting error
and field variation need bounds. Exact treatment of this substep does not
remove the need to resolve coupled plasma waves.

Coarse slow evolution is allowed only if a proved trajectory or observable
bound controls unresolved fast motion. Gyrokinetic or quasineutral reductions
are separately named models with their own model-error obligations, not hidden
effects of a large timestep.

## Structure and stability

For a closed compatible system, the intended structure is

$$
\dot U=J(U)DH(U)+K(U)DS(U),\qquad
J^*=-J,\quad K^*=K\succeq0.
$$

Energy conservation and entropy production also require the degeneracy
conditions `K DH=0` and `J DS=0`, appropriate domains, and no unaccounted
boundary/source work. Antisymmetry and positive semidefiniteness alone do not
prove both laws. Sources, radiation, walls and imposed fields contribute
explicit balance terms. The
[metriplectic Landau discretization](https://arxiv.org/abs/1707.01801)
is a reference for discrete invariants and entropy.

Energy preservation does not make distances between nonlinear solutions
non-expansive. Entropy production gives no quantitative decay rate for
perturbations. Plasma instabilities can amplify errors. Long-time
certification needs a case-specific stability theorem, for example a coercive
relative energy, hypocoercivity, a logarithmic norm or observable-adjoint
estimates with verified assumptions.

## Trajectory certificate

For a continuous reconstruction `ubar(t)` on `[0,T]`, bound the defect
`d(t)=dot ubar-G(ubar,t)` and the initial uncertainty `r_0`. A stability
estimate can take the form

$$
\|U^*(t)-\bar U(t)\|_X\le
e^{\int_0^t a(\tau)d\tau}r_0+
\int_0^t e^{\int_s^t a(\tau)d\tau}\eta(s)\,ds,
$$

where `eta` rigorously bounds the defect and `a` is a justified local growth
bound on the entire enclosed tube. Existence and continuation inside that tube
need a proof, which the inequality alone does not supply. All spatial,
momentum, angular, field, temporal and roundoff complements are included.
Bounds at timestep endpoints alone do not enclose the trajectory between them.

Weak stability estimates can grow too fast for useful long-time bounds.
Refinement, shorter slabs, sharper stability estimates or a narrower observable
theorem may help. Physical instability can make a tight enclosure impossible
at acceptable cost, so the certified horizon and widths are reported rather
than second-long full-state enclosures for arbitrary reactor cases.

Temporal slab certificates propagate the previous endpoint uncertainty.
Checkpoint restart and time-series compression preserve the reconstruction
or include a rigorous compression defect. Selected observables, checkpoints,
temporal coefficients and certificate artifacts are stored, not every 6D state
at every step.
