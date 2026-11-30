# Wall-slab island benchmark

Setup for nonlinear island calculations toward the Rutherford and plasmoid
gate RM-B5 in [the MHD design](nonlinear-resistive-mhd.md).

## Equilibrium and walls

All quantities are nondimensional. The Cartesian domain is
`-1 <= x <= 1`, `0 <= y <= 2 pi`, with translation symmetry in `z` and
periodicity in `y`. The permeability and ion mass are one. The equilibrium is

```text
v = 0,             A = (0, 2 x, -x^2/2),
B = (0, x, 2),     J = (0, 0, 1),
Te = Ti = 1,       rho = 1-x^2/4,       p = 2-x^2/2.
```

Here `v` is velocity, `A` the vector potential, `B=curl A` the magnetic field,
`J=curl B` the current, `rho` mass density, and `Te,Ti` electron and ion
thermal energies. Pressure satisfies `p=rho(Te+Ti)`, so `grad p=J cross B`.
The prescribed current source is `Js=J`, so the resistive electric field and
the source-accounted Ohmic heat vanish at equilibrium. Momentum, density and
thermal sources are zero. FortSym checks the force balance and generates the
equilibrium and seed evaluations.

The walls at `x=+/-1` have zero velocity and fixed tangential perturbations of
both `A` and `J`. The latter is consistent with Ohm's law at a stationary
conducting wall with fixed tangential `A`. Density and temperatures keep their
natural equations.

The thermodynamic polynomial degree is two. The equal family uses velocity
and second-kind Nedelec magnetic degree two, the mixed family velocity and
magnetic degree three. Both represent this equilibrium exactly. The vector
potential uses [FortFEM](https://github.com/lazy-fortran/fortfem)'s defining
edge/interior moments and nodal orbit coefficients, so the exactly represented
field needs no mass solve.

Prescribed radial breakpoints allow concentration near the resonant layer.
Periodic nodal and edge labels use the logical cell lattice, so physical
spacing does not identify degrees of freedom. The graded mesh has six
asymmetric radial cells with breakpoints `0, 0.125, 0.875, 1, 1.0625, 1.5, 2`
in the mesh coordinate `x+1`. The optional `MESH` namelist of the `probe`
executable gives `NX+1` strictly increasing breakpoints from zero to two:

```fortran
&radial_mesh
 radial_grid = 0, 0.125, 0.875, 1, 1.0625, 1.5, 2
/
```

## Seed, induction and width

For seed amplitude `epsilon`, add

```text
delta A_z = epsilon (1-x^2)^3 cos(y).
```

The perturbation and its first two radial derivatives vanish at the walls.
Initially `v=0` and both temperatures are one, so Ohm's law gives

```text
d/dt [A_z(0,0)-A_z(0,pi)] = -14 eta epsilon,
```

where `eta` is electrical resistivity, with unit permeability also the
magnetic diffusivity. This strong-form value is the reference for the
consistent initial derivative of the assembled differential-algebraic system.

For a reflection-symmetric single island, the separatrix value is
`A_z(0,pi)`. The full cut width `W` is the distance between its two crossings
on `y=0`, found by bisection of the finite-element potential. A quadratic flux
has exactly `W=4 sqrt(epsilon)`, and adding a constant to the flux leaves `W`
unchanged. The diagnostic assumes the reflection symmetry and the locations of
the elliptic and hyperbolic critical points. An evolved field that loses these
properties needs critical-point tracking before the cut is an island width.

For the unperturbed constant-shear slab, the ideal outer equation is
`psi''-psi=0`, with conducting-wall perturbation `psi(+/-1)=0`. Its normalized
logarithmic derivative jump is `Delta'=-2 coth(1)`. The reference Rutherford
slope is `1.22 eta Delta'`, using the full-width convention of
[the independent island references](linear-mhd-oracles.md#rutherford-growth-and-saturation).
Comparison requires a resolved resistive layer much narrower than the island,
an island much narrower than the equilibrium scale, and `abs(Delta' W)<<1`.
Initial resistive relaxation does not establish that regime. A rate
comparison also needs spatial and temporal refinement, critical-point checks
and the physical balances below.

## Time stepping

The `probe` executable sets the viscosity coefficient equal to `eta`. Because
density varies, the kinematic viscosity and magnetic Prandtl number vary across
the slab. The `supernodal` and `scalar`
[native direct factors](vrmhd-section.md#time-evolution) are lagged right
preconditioners only. Newton and Krylov iterations use the full nonlinear
residual and tangent. A nonlinear retry or internal subdivision fails the
constant-step run instead of producing a trajectory on a different time grid.

## Physical balances

The mass diagnostic integrates density. The energy diagnostic integrates
kinetic energy `rho |v|^2/2`, magnetic energy `|B|^2/(2 mu0)` and the two
species' internal energy `3 rho (Te+Ti)/(2 mi)`. Their instantaneous rates
come from differentiating these expressions, independently of the residual
leaves. An electron thermal energy `1+0.1 cos(y)` gives a nonzero wall power
for both field families.

A fixed nonzero tangential current has an affine constraint power, `P_wall`,
as defined in [the current-wall contract](
vrmhd-weak-form.md#conducting-wall-current-and-its-power). Its lift has the
prescribed boundary coefficients and zero interior coefficients. `P_wall` is
evaluated from its separate rate, ideal and resistive pairings and equals the
constrained induction reaction. It is not an energy difference and not the
continuum Poynting flux. The instantaneous balances are

```text
dM/dt = 0,
dE_total/dt = P_wall,
d(E_kinetic+E_magnetic)/dt = C - Q_ohmic - D_viscous + P_wall.
```

Here `C` is the integral of pressure times velocity divergence, `Q_ohmic`
is the signed, source-accounted heating `eta J.(J-Js)`, and `D_viscous`
is the integral of `2 nu S:S`, with `S` the symmetric traceless velocity
strain. The current source stays the equilibrium current. No density,
heat, voltage or transport port is added.

The integrated defects, energy change minus the trapezoidal power integral for
total and mechanical energy, contain both time-integration and quadrature
error, so they converge only under time-step refinement. A nonzero wall power
must be kept when assessing conservation, and its spatial limit must be checked
before a continuum claim.
