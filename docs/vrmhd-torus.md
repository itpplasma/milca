# Circular-torus flux-pumping case and its toroidal limits

The case asks whether plasma pressure helps a saturated m = 1, n = 1 mode keep
the central safety factor `q0` near one (flux pumping) at Lundquist numbers
`S = 1e6` to `1e7`. It is the toroidal continuation of the straight cylinder
of [vrmhd-cylinder.md](vrmhd-cylinder.md) within
[the MHD design](nonlinear-resistive-mhd.md). The helically symmetric cylinder
cannot answer the question, because the pressure effects that matter near
`q0 = 1` are toroidal: Bussac stabilisation of the ideal internal kink and the
quasi-interchange come from the coupling of m = 1 to m = 2 through the
toroidal metric and the Shafranov shift. Published context: 3D JOREK
simulations of a tokamak with flux pumping (Zhang et al., Nucl. Fusion 65,
066001, 2025) and M3D-C1 single-fluid runs in which sawteeth give way to a
stationary 1/1 state above a threshold in beta (Krebs et al., Phys. Plasmas
24, 102511, 2017).

The analytic limits below are the references a toroidal evolution has to meet
before its pressure scans are trusted. The Bussac, Shafranov,
geodesic-acoustic and Suydam values are evaluated by the test-side references
of [linear-mhd-oracles.md](linear-mhd-oracles.md)
(`test/support/rm_mhd_oracles.f90`, leaves in `gen/gen_rm_oracles.f90`).

## Geometry, units and symmetry

Circular fixed boundary of minor radius `a = 1` about the major radius `R0`,
with `R0/a = 3`, 5 and 10. The vacuum toroidal field is `B0 = 1` at `R0`,
`mu0 = mi = 1`, and the mass density is uniform, so time is in Alfven times
`tau_A = a sqrt(mu0 rho)/B0`. The symmetry is the rotation about the major
axis of `gs_symmetry_t`, and the 3D state is the meridional section times the
toroidal harmonics `n = 0, 1` (optionally 2) of
[the section contract](vrmhd-section.md#fourier-harmonics-about-an-invariant-state).
The wall is an ideal no-slip conductor with fixed temperature. The loop
voltage drives the current through the rotation harmonic form
`h = grad(phi)/(2 pi)` of [the driven-state conventions](vrmhd-section.md#driven-state-conventions).

## Profiles

The profile recipe is that of the cylinder case (`vrmhd_cylinder_profiles`):
uniform perpendicular conductivity, heat source
`Q0 (1 - tanh((psi_N - 0.3)/0.1))/2` with `psi_N` the normalised poloidal flux and
`Q0` fixed by the recipe, Ohmic current `j ~ T^(3/2)`, edge
temperature `0.05` of the central-to-edge difference and `q0 = 0.9`. As a
function of the minor radius of that cylinder state, `q(a) = 3.352`, `q = 1` at
`r1 = 0.264` with shear `s1 = r1 q'(r1) = 0.216`, and `q = 2` at `r2 = 0.729`.
The pressure is `p = T` with `Te = Ti = T/2`, scaled to the global poloidal beta
`beta_p = 2 <p>/B_theta(a)^2` (`<.>` the area average). The poloidal beta inside
`q = 1`,

```text
beta_p1 = (2/B_theta(r1)^2) int_0^r1 (r/r1)^2 (-dp/dr) dr,
```

is `0.234 beta_p` for this profile. The central beta `beta_0 = 2 p(0)/B0^2` is

| beta_p | beta_p1 | beta_0, R0/a = 3 | 5 | 10 |
|---|---|---|---|---|
| 0.02 | 0.005 | 0.05 % | 0.02 % | 0.005 % |
| 0.3 | 0.070 | 0.80 % | 0.29 % | 0.07 % |
| 1 | 0.234 | 2.66 % | 0.96 % | 0.24 % |
| 3 | 0.702 | 7.97 % | 2.87 % | 0.72 % |

In the torus the profiles are flux functions of the axisymmetric state:
`p(psi_N)` and `FF'(psi_N)` of the cylinder state, with `F = R B_phi`, define a
fixed-boundary Grad-Shafranov problem whose solution is the initial `n = 0`
state (`vrmhd_torus_law` and `vrmhd_torus_equilibrium`). Its `q0` is reported,
not rescaled to 0.9. The pressure lowers `q0` at fixed `p(psi_N)` and
`FF'(psi_N)`.

The solve moves the axis flux away from the cylinder's, which scales
`p - p_edge` at fixed `dp/dpsi`. The edge pressure is scaled alike, so that
`p(psi_N)` stays proportional to the cylinder profile, and `eta(axis) = 1/S`
is taken at the temperature on the magnetic axis of the torus state
(`vrmhd_torus_parameters`). Then `eta/eta(axis)` is the cylinder's on every
surface, and at `p' -> 0` the loop voltage of the cylinder case drives
`R J_phi = FF'` on every surface. Without the scaling the state is not Ohmic.

## Closures and sources

As in [the cylinder case](vrmhd-cylinder.md#closures-and-sources), with

| quantity | value |
|---|---|
| resistivity | isotropic, `eta0 (Te/T0)^(-3/2)`, `T0 = Te(0)`, `eta0 = 1/S`, `S = 1e6`, `3e6`, `1e7` |
| viscosity | constant, `Pm/S`, `Pm = 10` |
| perpendicular conduction | `chi = 2.4e-5` in `d_t T = chi lap T` |
| parallel conduction | `chi_par = 24` (`chi_par/chi_perp = 1e6`), also 240 and 2400 (`1e7`, `1e8`) |

The heat source and the loop voltage are built on the flux surfaces of the
Grad-Shafranov state. A source built on the cylinder radius instead leaves a
temperature gradient along the shifted surfaces that `chi_par/chi_perp = 1e6`
removes in a transient, which moves `eta`.

## Shafranov shift

The flux surfaces of the large-aspect-ratio equilibrium are circles of radius
`r` about `R0 + Delta(r)`, `Delta(a) = 0` (Wesson, *Tokamaks*, Secs. 3.6 and
3.7, Eq. 3.6.7). One integration from the axis gives

```text
dDelta/dr = -(r/R0) [beta_p(r) + l_i(r)/2],
beta_p(r) = 2 [<p>_r - p(r)]/B_theta(r)^2,
l_i(r)    = 2 int_0^r B_theta^2 r' dr' / (r^2 B_theta(r)^2),
```

with `<p>_r` the area average inside `r`. Axis shift of the formula and of an
independent fixed-boundary Grad-Shafranov evaluation with the same `p(psi_N)`
and `FF'(psi_N)`:

| R0/a | beta_p | Delta(0)/a, formula | Grad-Shafranov | max abs dDelta/dr |
|---|---|---|---|---|
| 3 | 0.02 | 0.0744 | 0.0755 | 0.22 |
| 3 | 0.3 | 0.0984 | 0.0993 | 0.30 |
| 3 | 1 | 0.159 | 0.157 | 0.51 |
| 3 | 3 | (0.331) | 0.289 | 1.09 |
| 5 | 0.02 | 0.0446 | 0.0449 | 0.13 |
| 5 | 1 | 0.0952 | 0.0948 | 0.30 |
| 5 | 3 | 0.198 | 0.188 | 0.65 |
| 10 | 0.02 | 0.0223 | 0.0223 | 0.07 |
| 10 | 1 | 0.0476 | 0.0476 | 0.15 |
| 10 | 3 | 0.0992 | 0.0979 | 0.33 |

Where `|dDelta/dr| > 1` the shifted circles intersect and only the
Grad-Shafranov value applies (`R0/a = 3`, `beta_p = 3`). The formula is a
reference within 3 % where `max |dDelta/dr| <= 0.3`. Even at `beta_p = 0.02` the shift is not small,
because `l_i(a)/2` drives it.

## Steady Ohmic state

Target: the stationary axisymmetric state driven by the loop voltage alone
(`VRMHD_LOOP_VOLTAGE`, `Js = 0`), rung L2 of
[the model ladder](nonlinear-resistive-mhd.md#model-ladder-on-the-resistive-time-scale).

The flux-surface average of the parallel Ohm's law in steady state
(Wesson Eqs. 4.4.6-4.4.9; Jardin, *Computational Methods in Plasma Physics*,
2010, Eqs. 6.38, 6.44 and 6.64) is `eta <J.B> = V_psi F <R^-2>`, with
`V_psi = V/(2 pi)` the uniform rate of the poloidal flux, `V` the loop voltage
and `<.>` here the flux-surface average. Its cylinder limit `eta J_z = E_z` is
the condition of the cylinder case. The q profile is stationary exactly when
this holds on every surface with the same `V_psi` (Jardin Eq. 6.48). The
poloidal current is then not a free profile: `F'` follows from this condition
and `p'`.

- No static state for `eta` constant on flux surfaces (our calculation,
  `mu0 = 1`). With `v = 0` and `Js = 0`, Ohm's law reads
  `eta J = V_psi grad(phi) - grad(Phi_e)` with a single-valued electrostatic
  potential `Phi_e`. Its toroidal part gives `R J_phi = V_psi/eta`, a flux
  function, which at `p' != 0` contradicts the Grad-Shafranov current
  `R J_phi = R^2 p' + FF'`. At `p' = 0` its poloidal part,
  `eta F' B_pol = -grad(Phi_e)`, integrated once around a flux surface in the
  poloidal direction gives `eta F'` times the toroidal current inside the
  surface, which must vanish. Then `F' = 0` and `R J_phi = FF' = 0` against
  `V_psi/eta`. This agrees with Montgomery, Bates and Lewis (Phys. Plasmas 4,
  1080, 1997), who find static toroidal states only for conductivities that
  are not constant on a magnetic surface, and with Bates and Montgomery
  (Phys. Plasmas 5, 2649, 1998), whose stationary states contain poloidal
  flows. The same loop integral applies to the straight cylinder, which is
  why the cylinder case holds its poloidal current with a source.
- Flow. In the stationary state the toroidal part of Ohm's law gives the
  velocity across the surfaces pointwise, `|v.grad psi| = |eta R J_phi -
  V_psi|` (Jardin Eq. 6.34 for surfaces at rest; Ferraro and Jardin,
  J. Comput. Phys. 228, 7742, 2009, Eq. 39). Its surface average is the
  particle flux of Pfirsch-Schlueter and classical diffusion plus the inward
  pinch (Jardin Eqs. 6.68 and 6.69). With isotropic `eta` and at large aspect
  ratio the surface-averaged radial flow is
  `<v R>/R0 = -(1 + 2 q^2) eta p'/B0^2 - E_phi B_theta/B0^2` (Wesson Eq. 4.5.5,
  `E_phi` the toroidal electric field), of order `1e-7 a/tau_A` at
  `beta_p = 1`, `R0/a = 3`, `S = 1e6`.
- Particle closure. Without a particle source or density diffusion the flux
  vanishes only for the pressure profile at which diffusion balances the
  pinch (Jardin Eq. 6.69, the limiting profile of Grad and Hogan, Phys. Rev.
  Lett. 24, 1337, 1970). It is reached on the particle time, longer than
  the skin time by about `1/beta` (Jardin Eq. 6.70). The case therefore
  states its closure: `density_diffusion` as in the cylinder case, or a
  source `Srho`. The stationary state is found by the Newton solve, because
  an evolution over a resistive time does not reach it.
- Current source. A prescribed source `Js = F' B_pol` that carries the
  poloidal current, with `FF'(psi) = V_psi/eta(psi)`, keeps the
  Grad-Shafranov state static at `p = 0` (convention
  `VRMHD_LOOP_VOLTAGE_SOURCE` of [the section contract](vrmhd-section.md#driven-state-conventions)).
  With the heat source built on the surfaces that state stays static to
  roundoff. The source has no counterpart in the surface-averaged theory
  above, where the loop voltage alone drives the parallel current.

Lift and surface diagnostics. `vrmhd_torus_state` interpolates the
Grad-Shafranov state into the rotation section (`rho = 1`, `v = 0`,
`Te = Ti = p/2`). `vrmhd_torus_surfaces` measures a section state on its
flux surfaces: the flux `psi = R A_phi`, `R J_phi` and `Te` are carried into
the cubic space of the Grad-Shafranov mesh. The magnetic axis and `q` on it
come from the Hessian of that flux. On a surface, `q` and the loop voltage
`V_L = 2 pi <eta J.B>/<B.grad phi>` (Jardin Eq. 6.38) are contour integrals
over rays out of the axis, with `B_phi` and `J_pol` evaluated in the
section's own spaces. `V_L` is split into the part of `eta J_pol.B_pol` and
the toroidal remainder. Without a current source the poloidal current of the
lifted state raises `V_L` above the applied voltage, so that state is not
stationary.

Exact reference for the flow (Bates and Montgomery 1998): with uniform
resistivity, viscosity and density in a circular torus with no-slip wall, the
current is `J = E0 R0 grad(phi)/eta`, with `E0` the toroidal electric field at
`R0`. The poloidal flux obeys a Grad-Shafranov equation with constant
right-hand side (their Eqs. 7 to 10), and the flow follows from the Stokes
balance `nu lap v = grad p - J x B` (their Eq. 11). It holds for squares of
the Hartmann number `H` and of the viscous Lundquist number `M` (both defined
in the ladder) small, far from the `H` near `3e5` of the case. Their fluid is
incompressible, so the compressible residual reaches that limit only at high
uniform background pressure.

## Bussac limit of the ideal internal kink

Bussac, Pellat, Edery and Soule, Phys. Rev. Lett. 35, 1638 (1975), Eqs. (3)
and (4), give the energy of a rigid shift `xi0` inside `r1` in a circular
large-aspect-ratio torus as
`delta W = 2 pi^2 R0 B0^2 eps1^4 |xi0|^2 delta W_T` with `eps1 = r1/R0` and

```text
delta W_T = [8 s_B(1+b-c) + 9b(1-c) - 24bc(beta_p1+s_B) - 16c(1+b)(beta_p1+s_B)^2] / [16(1+b-c)],
s_B = int_0^r1 (dr/r1) (r/r1)^3 (q^-2 - 1),
b = (r/4) d/dr ln(u1 r^-2) at r1,   c = (r/4) d/dr ln(u2 r^2) at r1,
(1/r)(r u')' - 4u/r^2 + 2 [d/dr ln(1/q - 1/2)] (u' - u/r) = 0,
```

where `u1` is regular at the axis and `u2` regular at `q = 2` (`u' = u/r`
there) or zero at the wall when `q(a) < 2`. To this order the cylindrical
contribution vanishes for `n = 1`, so in a straight cylinder the ideal m = 1
mode is marginal at order `eps1^2` and grows resistively. The numerical
evaluation reproduces Bussac's small-`Delta q` formula
`3 nu Delta q [13/(48(nu+4)) - beta_p1^2 int_r1^r2 (dr/r1)(r/r1)^(nu-5)]`
for `q = 1 - Delta q (1 - (r/r1)^nu)` to `1e-4` at `nu = 2`,
`Delta q = 1e-4`, `r1 = 1e-3`.

Above the critical `beta_p1` the mode is ideally unstable. Minimising the
Lagrangian of the layer at `r1`, where `k_par = -q' x/R0`, against `delta W`
gives, as printed by Bussac et al.,

```text
gamma tau_A = -pi eps1^2 delta W_T / (R0 s1 sqrt(f_in)).
```

The inertia factor `f_in = 1 + 2 q^2 = 3` at `q = 1` (Bussac, p. 1641, writes
`1 + 2/n^2`) comes from the toroidal displacement `xi_phi = 2 i xi_r/n` that
makes the shift divergence-free. Because the shift is divergence-free, the
compressional energy `Gamma p (div xi)^2` (`Gamma = 5/3` the adiabatic index)
does not enter `delta W_T`, and compressible MHD with parallel flow has
`f_in = 3`. A layer derivation that omits `xi_phi` (`f_in = 1`) overstates the
rate by `sqrt(3)`.

Ohmic profile of this case (`s_B = 0.0188`, `b = 0.0378`, `c = 0.324`):
`beta_p1,crit = 0.206`, a global `beta_p` of 0.88.

| beta_p | beta_p1 | delta W_T | gamma tau_A, R0/a = 3 | 5 | 10 |
|---|---|---|---|---|---|
| 0.02 | 0.005 | +0.0287 | stable | stable | stable |
| 0.3 | 0.070 | +0.0235 | stable | stable | stable |
| 1 | 0.234 | -0.0071 | 1.5e-4 | 3.3e-5 | 4.1e-6 |
| 3 | 0.702 | -0.234 | 5.0e-3 | 1.1e-3 | 1.4e-4 |

Parabolic family `q = 0.9 + 0.1 (r/r1)^2` (`s1 = 0.200`, `s_B = 0.0180`,
`b = 0.0363`), conducting wall at `a`:

| r1 | q(a) | c | beta_p1,crit | delta W_T at beta_p1 = 0 / 0.3 / 0.6 | gamma tau_A at 0.6, R0/a = 3 / 10 |
|---|---|---|---|---|---|
| 0.30 | 2.01 | 0.276 | 0.232 | +0.0280 / -0.0158 / -0.127 | 3.8e-3 / 1.0e-4 |
| 0.35 | 1.72 | 0.234 | 0.264 | +0.0281 / -0.0072 / -0.097 | 4.0e-3 / 1.1e-4 |
| 0.40 | 1.53 | 0.202 | 0.294 | +0.0282 / -0.0010 / -0.076 | 4.1e-3 / 1.1e-4 |

The ideal rate exceeds the resistive m = 1 rate
`(s1/(r1 R0))^(2/3) eta(r1)^(1/3)` (Ara et al., Ann. Phys. 112, 443, 1978) in
the target range only at high `beta_p` and small `R0/a`. Elsewhere the sign of
`delta W_T` shows in the resistive growth: tearing-like scaling `S^(-3/5)` below
the threshold and resistive-kink scaling `S^(-1/3)` above it.

The ideal threshold, rate and scaling of this case belong to MILCA's global
ideal stability ([stability.md](stability.md)): the internal-kink spectrum on
the Grad-Shafranov states of this case and the marginal `beta_p` from a
pressure scan, compared with the large-aspect-ratio values above. Linear
resistive runs do not locate the threshold.

## Geodesic acoustic mode

An `m = 0`, `n = 0` poloidal flow compresses the plasma through the geodesic
curvature into an `m = 1` pressure perturbation that drives it back.
With the parallel sound flow included, the frequency at minor radius `r0` is

```text
omega_GAM^2 = (2 Gamma p / (rho R0^2)) (1 + 1/(2 q^2))
```

at `p`, `rho` and `q` of `r0` (Winsor, Johnson and Dawson, Phys. Fluids 11,
2448, 1968). It holds for `r0/R0 << 1`, and finite aspect ratio and phase
mixing correct it.

## Suydam limit in the straight cylinder

The pressure terms that carry the toroidal limits above can be checked
without toroidal geometry. In a straight cylinder, localized interchange modes
at a resonant surface are stable only if `D_S = -2 p' q^2/(r B_z^2 q'^2) < 1/4`
(Suydam 1958, in the form of Freidberg, Rev. Mod. Phys. 54, 801, 1982,
Eq. 5.99). The criterion is necessary, not sufficient, and modes near the
threshold grow very weakly (Gupta et al., Phys. Plasmas 9, 3395, 2002), so a
check brackets it, with Newcomb's criterion deciding stability below
`D_S = 1/4`. With weak shear `r q'/q = 0.1` at a single
resonant surface `q_s = 1.5`, `r_s = 0.5`, the pressure gradient is
`|p'| = 0.01 D_S` at `r_s`, a beta near 1 %.

## Explicit step limit

On a polar grid about the geometric centre the Shafranov shift puts the
magnetic axis about `0.15 a` off the grid origin at `R0/a = 3`, `beta_p = 1`.
There the poloidal field is about 0.05 and the poloidal spacing of that grid
about a third of its radial spacing, so the poloidal Alfven rate there, about
22 per `tau_A`, limits an explicit step for the ideal terms.

## Program

`toroidal_evolution` ([input](../doc/user/mhd/nonlinear.md#mode-of-a-circular-torus)) goes through four steps:

1. Grad-Shafranov equilibrium for `FF'(psi_N)` and `p(psi_N)` of a VMEC file or of the cylinder with the prescribed q. The current source of the
   cylinder keeps `J x B = grad p` and `eta (J - J_s) = E` for a prescribed q as well.
2. The stationary axisymmetric state next to it. At `beta_p = 4.87e-3` and `R0 = 10` the flux moves by less than 1e-6.
3. Eigenvalues of the toroidal harmonic n next to a given rate. In the Weyl gauge every `A = grad(chi)` with `chi = 0` on the
   wall is a static solution. Multipliers `lambda` with `int A.grad(chi) = 0` for all `chi` remove them. These
   eigenvalues zero otherwise keep the Arnoldi iteration from converging.
4. BDF2 evolution of the harmonics 0, n, ... from the fastest mode. FGMRES solves the Newton steps with the exact
   linearisation, preconditioned by the factor of the harmonics without their coupling. This
   factor is exact for small amplitude. Once a solve needs more than 12 products, the coupled matrix is factored instead.

[Comparison with the flux-coordinate solver and the cylinder](stability-benchmarks.md#tearing-mode-of-a-torus-in-full-mhd).

## Mapped torus

A stellarator is the image $X$ of a torus with circular section at the same toroidal angle. With the label $\rho$ and the angle $\theta$ of the flux
surfaces as polar coordinates of the circle, the finite elements and toroidal harmonics of the torus serve both. $F$ is the Jacobian of $X$ in the
frames $(R, \varphi, Z)$. Scalars and velocities keep their components, $A$ and $J$ are covariant (`vrmhd_map`):

$$\nabla g = F^{-T}\hat\nabla\hat g,\qquad \nabla v = (\hat\nabla\hat v)F^{-1},\qquad A = F^{-T}\hat A,\qquad
\nabla\times A = \frac{F\,\hat\nabla\times\hat A}{\det F}. \tag{M1}$$

The weak form at each point is that of the [torus](vrmhd-weak-form.md). $\hat A$ tangential to the wall keeps its meaning, and
$\nabla\cdot B = 0$ holds exactly.

**Start** (`vrmhd_nested`). With the fluxes $2\pi\psi(\rho)$ and $2\pi\chi(\rho)$, $\theta + \lambda$ the angle of straight field lines,

$$\hat A = \psi\,\hat\nabla(\theta + \lambda) - \chi\,\hat\nabla\varphi \tag{M2}$$

contains nothing of the shape. $\hat A$ and $\hat J = F^T J$ are projected on the elements. The residual of this state is a constant load, the loop
voltage and heating that hold the equilibrium.

**Solves.** A shape with $N$ periods couples the harmonics $n$ and $n'$ where $n - n'$ or $n + n'$ is a multiple of $N$. The factor contains
these blocks and leaves out the coupling by the amplitude of the mode, which FGMRES corrects. Without the coupling by the shape, a flow that is
nearly incompressible on the torus is not so for the factor, and a solve needs hundreds of iterations. Growth rates are eigenvalues next to a
rate $\sigma > 0$ from

$$(\mathcal J + \sigma\mathcal M)\,y = \mathcal M x. \tag{M3}$$

FGMRES solves it with the coupled linearisation. The gradients in $A$ have the rate 0, far from $\sigma$, and need no multipliers.

## Open questions

- The geodesic-acoustic frequency is taken in the form in which Winsor et al.
  are commonly quoted, not from the paper itself.
