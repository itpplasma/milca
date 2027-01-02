# Drift kinetics: local neoclassical transport and NTV (DK)

The DK0 derivation of the local ansatz with shear is in
[drift-kinetics-dk0.md](../theory/derivations/drift-kinetics-dk0.md). The
programme is gated on a numerics claim (DK1, below). If DK1 fails, the
programme stops before the full operator.

## Principles

1. NEO-RT, POTATO, MARS-K, PENTRC and the Shaing formulas stay external
   oracles and are not reimplemented. NEO-2's physics is kept, its numerics
   are replaced.
2. Same physics models, better numerics. The claim to be shown is accuracy
   per cost and robustness where existing codes fail (superbanana plateau,
   omega_E -> 0), not new physics.
3. One local DK operator L[geometry, n, omega, collision model]. Reductions
   (Krook, |B|-only, quasilinear, no shear, Lorentz) are switches with
   measured model defects, not named-code modes ([AGENTS.md](../AGENTS.md)).
   Collision operators come from the [collisions.md](collisions.md) ladder
   through one interface.
4. Geometry through D7 readback, not flux coordinates. The operator reads B,
   |B|, grad B, the metric and a field-line label from one kinetic geometry
   view of [equilibrium-core.md](equilibrium-core.md) D7. Boozer data are an
   export for oracle codes only.
5. Verification through a stage-1 NTV harness (frozen field, full-spectrum
   bounce reference) plus Onsager and entropy-production checks
   ([adjoints-structure.md](adjoints-structure.md)). Derivations follow
   [theory-map.md](theory-map.md).

## Problem

Steady, linearised drift-kinetic equation for each species a,
f_a = F_M,a + f_a1, with F_M a local Maxwellian on psi and Phi_0(psi):

    v_par b.grad f1 + (v_E + v_d).grad f1 - sum_b C_ab^lin(f1)
        = -(v_d.grad psi)(A1 + x^2 A2) F_M + (Z e v_par B / T) A3 F_M,            (1)

A1 = dln p/dpsi + Z e Phi_0'/T - (3/2) dln T/dpsi, A2 = dln T/dpsi,
A3 = <E_par B>/<B^2> (NEO-2 drive convention), x = v/v_th. Ordering: slow
rotation, v_E ~ v_d ~ rho* v_th.

In scope: multispecies local transport (D_ij, bootstrap, Spitzer/Ware,
parallel flows) as the n = 0 problem. NTV (D_ij^NA, torque density per
species and n, offset rotation, ambipolar E_r) across 1/nu, nu-sqrt(nu),
superbanana plateau and bounce/transit resonances, including omega_E -> 0.
Tangents and adjoints of the outputs.

Finite orbit width beyond the first-order shear term enters only in K2
below. The local ansatz keeps its ordering and refusal conditions. POTATO
remains an external finite-orbit-width (FOW) oracle. Out of scope: islands
and resonant layers of the perturbative NTV problem at q = m/n (detected and
refused), non-nested or stochastic regions (refused), sonic rotation (Mach
defect reported), kinetic-MHD feedback into the L-lane (kept compatible, not
built), turbulence and time dependence.

## Formulation

(b) Default: full linear DK response of a 2D (axisymmetric) equilibrium to
the vector perturbation (delta B, xi, delta Phi) of the L-lane. The drive is
the perturbed guiding-centre Hamiltonian pulled back along unperturbed
motion in the ideal gauge delta A = xi x B0:

    delta H_n = mu delta B_L,n + m v_par^2 kappa.xi_n + Z e delta Phi_L,n,
    delta B_L = b.delta B + xi.grad B0,                                           (2)

and the torque density is the bilinear functional
T_phi,n = -(n/2) Im < int d^3v delta H_n^* f_n > (sign per COCOS 3), the
kinetic delta W_k form of [Park 2011](https://doi.org/10.1063/1.3662039).
Equation (2) and the torque form are unverified. DK1 fixes signs against the
stage-1 harness. The NEO-2 two-stage structure is kept: f_10 (n = 0) first,
then each n.

(a) NEO-2-style quasilinear: an explicit switch set on (b), not a second
code ([Kernbichler et al. 2016](https://doi.org/10.1088/0741-3335/58/10/104001),
[Martitsch et al. 2016](https://doi.org/10.1088/0741-3335/58/7/074007)). The
four reduction assumptions:

1. |B|-only drive: kappa.xi -> delta B_L/B, so delta H_n =
   (m v^2/2)(2 - lambda B) delta B_L,n/B (the NEO-RT H_n weight). This is a
   model change, not an identity (it needs b.delta B = 0 and no pressure
   term in kappa). Its defect is measured.
2. delta Phi = 0.
3. Static perturbation, omega = 0.
4. Unperturbed surfaces and metric: delta B enters only through |B| on the
   unperturbed surface (Boozer, covariant B_s dropped).

Common to (a) and (b): amplitude small enough that unperturbed orbits are
the basis, and collisional broadening wider than nonlinear trapping. Their
violation is the superbanana/delta-B-trapping regime.

(c) 3D DK on 3D equilibria (DKES/SFINCS/MONKES class, map-lane states, finite
amplitude): same kernels on (theta, alpha, lambda, x), same collision
interface, same D7 view. This is K1 below. The axisymmetric harmonic operator
(4) alone does not cover this two-angle problem.

Extensions (adaptive velocity mesh, finite orbit width, nonlinear
resonances), their switches and benchmarks:
[drift-kinetics-extensions.md](drift-kinetics-extensions.md).

## Ambipolar transport on 3D equilibria (K1, K2)

The steady operator is extended in two stages for the ambipolar radial
electric field E_r of a stellarator. K1 is local three-dimensional transport.
K2 retains radial orbit coupling and determines the potential jointly with
the species distributions. Both use the collision ladder, the D7 kinetic
geometry view and equation-level derivatives. "Full orbits" means complete
guiding-centre orbits within the drift-kinetic ordering, not resolution of
the gyromotion.

### K1: local transport and the ambipolar root

Option (c) is the equilibrium neoclassical response (n = 0 in the
perturbation labelling). The distribution depends on both surface angles:
the local transport residual contains dot(theta) partial_theta f1 and
dot(alpha) partial_alpha f1, with streaming, E x B and tangential magnetic
drift, plus the velocity-space terms of the selected trajectory model and
collisions. Radial magnetic drift acts on the Maxwellian drive. Its radial
derivative on the unknown is dropped. Setting n = 0 in (4) removes that
equation's drift term and does not implement K1.

Before implementation, derive this local projection, its phase-space measure,
velocity-coordinate transport, null spaces and force/flux pairing.
Distinguish the incompressible monoenergetic ICNTS model from the full
E x B/tangential-drift model used for SFINCS comparisons. Every reduction has
a measured model defect.

Extend the DG pitch/surface and nodal GLL energy discretisation, using FGMRES
with sparse direct blocks per energy as the starting preconditioner. A
three-dimensional field enlarges the surface block. Its cost and robustness
are not established. The DK1 simpler-discretisation comparison and stop rule
apply. Generic missing numerics belong in the owning library.

First gate D11, D31 and D33 against the International Collaboration on
Neoclassical Transport in Stellarators (ICNTS,
[Beidler et al. 2011](https://doi.org/10.1088/0029-5515/51/7/076001)) and
matched SFINCS/MONKES/DKES coefficients on published fields. Check the 1/nu
and sqrt(nu) limits, where nu is the deflection collision frequency. Intrinsic
ambipolarity in an axisymmetric limit requires momentum-conserving
collisions. Lorentz-only rows do not establish that gate. ICNTS publishes its
coefficients only as figures for device fields exchanged within the
collaboration, so that comparison needs those field files and digitised
curves.

Then compute the particle flux Gamma_a of each species with charge q_a and
solve sum_a q_a Gamma_a(E_r) = 0 by Newton with implicit tangents. Bracket and
continue roots. Report folds and multiple solutions rather than infer
uniqueness from convergence. Check the root solver on an independently solved
reduced flux model and compare all bracketed kinetic roots with matched
SFINCS flux curves, with declared numerical and reference errors.
The root search, stability, selection rule and the W7-X benchmarks are in
[ambipolar-electric-field.md](ambipolar-electric-field.md).

#### Incompressible electric drift

The monoenergetic surface solver accepts the incompressible electric drift,
with an implicit derivative with respect to its signed electric parameter
([derivation](../theory/derivations/monoenergetic-electric-drift.md)).

The energy-coupled `surface_transport` accepts `electric_rate`, the common
coefficient \(\Phi'G/(G+\iota I)\) in inverse seconds. It keeps the conserving
ion-electron collision matrix and returns the transport derivative with
respect to that coefficient
([row scaling and implicit derivative](../theory/derivations/multispecies-electric-drift.md)),
within the same incompressible approximation. Electric velocity-space
transport and tangential magnetic drift are absent.

`surface_fluxes` converts that matrix and species gradients to SI particle
flux, kinetic-energy flux, parallel flow, total radial current and species
toroidal field torque. Gradients use toroidal flux divided by \(2\pi\)
([moment and torque derivation](../theory/derivations/surface-flux-normalization.md)).
The conversion keeps the surface model's trajectory approximations. Its SI
reference (`test/data/surface_fluxes_sfincs.md` in `MILCA_DATA_DIR`) is SFINCS
with Lorentz and with full self-collisions.

The synthetic coefficient reference is
[SFINCS](https://github.com/landreman/sfincs) (BSD 2-Clause) with the
incompressible trajectory model of
[Landreman et al. (2014)](https://arxiv.org/html/1312.6058v2): `RHSMode=3`,
`collisionOperator=1`, `nuPrime=0.1`, `EStar=+/-0.05`, `Ntheta=31`,
`Nzeta=17`, `Nxi=64`, spectral angular derivatives, `solverTolerance=1e-10`,
both electric velocity-space switches, `includePhi1` and
`magneticDriftScheme` off, on the field
\(b=1-0.12\cos\theta-0.04\cos(\theta-3\zeta)+0.02\sin(2\theta-3\zeta)\),
\(B_0=1\,\mathrm T\), \(G=6\,\mathrm{T\,m}\), \(I=0.3\,\mathrm{T\,m}\),
\(\iota=1.25\). The
[normalization](../theory/derivations/monoenergetic-electric-drift.md#independent-coefficient-reference)
keeps this reduced-model comparison separate from physical torque validation.

#### Full linearised operator on a 3D surface at E_r = 0

`ntv_surface_coefficients` gives the transport matrix of one 3D surface with
the full linearised operator at E_r = 0, without tangential drift. This is
the operator NEO-2-PAR solves and the zero-E_r column of ICNTS. In Boozer
angles (theta, zeta), with b = B/B0 and covariant components G, I, the
equation per species is that of `ntv_axisymmetric_coefficients` with two
replacements:

- parallel derivative b.grad = kappa b (d_theta + q d_zeta), kappa =
  iota B0/(G + iota I);
- radial drift v_d.grad psi proportional to (1 + xi^2)(d_theta b - (I/G)
  d_zeta b)/b, from (B x grad B).grad psi ~ I d_zeta B - G d_theta B. The
  radial covariant component B_s is dropped, as in DKES and NEO-2.

Phase-space measure: the Boozer Jacobian ~ 1/B^2 times 2 pi v^2 dv dxi, in
which sqrt(g) B.grad = const (iota d_theta + d_zeta) is divergence free. So
streaming with the mirror force is skew and the collision operator
self-adjoint, hence d13 = -d31 and d23 = -d32 (Onsager) for the pairing of
the forces (A1, A2, A3) with particle flux, energy flux and <u_par B>, in
the units of the axisymmetric matrix. Null
space: the density (and, with the full operator, energy) of each species.
Every speed node's surface-averaged l = 0 component is constrained to zero,
which the drives allow because their weighted surface average vanishes.

Discretisation: Fourier collocation on theta x zeta over one field period,
Legendre in xi, nodal GLL in x (the simpler reference discretisation of
DK1). DG in pitch and surface is needed only if this one loses the DK1
comparison.

Complex solver: the default factorises every pair block with full speed and
species coupling, memory ~ (2 n_theta n_zeta n_x n_s)^2 per block. With
`pairs = 0`, GMRES is right-preconditioned by one direct block factorisation
per collision eigenmode. After row scaling the operator is S x R - I x C_l
(S streaming per unit speed, R the lumped-to-Galerkin speed-mass ratio, C_l
the speed-species collision rows of degree l). In the eigenvectors of
R^-1 C_1 the l = 1 rows, which carry momentum conservation, are diagonal.
Memory per mode is that of the monoenergetic surface problem. With
`pairs = 1` the lowest pair block (l <= 1, carrying density, momentum and
energy conservation) is factorised exactly with full speed and species
coupling, and the mode chain enters through its Schur complement
(I x R V) U_m Y_m (I x V^-1). The neglected off-diagonal collision part is
of order one at every l >= 2 in the modal basis and falls like 1/l^2 in the
speed-node basis, where it is large at l = 0, 1. The exact l <= 1 block
removes those two entries, but the energy scattering left at l = 2 to 6
makes the node chain the weaker preconditioner. Test `ntv_surface_exact`
requires every chain to be exact with pitch-angle scattering.

Real solver (`surface_transport`): the same operator, drives and units in
real arithmetic (the n = 0 problem has no complex part). Unknowns
h(point, degree, speed-species mode). Streaming acts on all speed nodes at
once through two dense surface matrices per degree. FGMRES is
right-preconditioned by one `dk_mono` block factorisation of real n x n
blocks per degree for each eigenmode of R^-1 C_4, with the diagonal of
V^-1 R^-1 C_l V as the rate of degree l. The density null space of each speed
node is bordered as in `dk_mono`. No block couples surface points with speed
nodes, so memory grows like 2 n^2 per mode instead of (2 n n_x n_s)^2. The
eigenmode degree 4 was chosen by iteration count. Iteration counts do not
grow with the surface grid. The electric drift is diagonal in the speed nodes
and not in these modes. A second factorisation per speed node, with the
diagonal of V^-1 R^-1 C_l V replaced by that of C_l, therefore solves for the
residual that the first one leaves, z = P_1 r, then z + P_2 (r - A z). On a W7-X
surface at 3 keV with electric field this takes 64 iterations, the modes alone
stagnate and the nodes alone take 950. The cost per iteration is the memory
traffic of the preconditioner (about 6 n^2 values per degree and mode per
application). The same system on a GPU: [below](#a-surface-on-the-gpu).

Reference checks of the 3D surface operator:

| check | oracle |
|---|---|
| axisymmetric b | `ntv_axisymmetric_coefficients` |
| quasi-helical b(theta - zeta) | isomorphic tokamak, streaming kappa (1 - q N), radial rows times 1 + N I/G |
| pitch-angle scattering, non-symmetric field | energy sum of `mono_coefficients_3d` at nu_D(x_k)/(v x_k) |
| intrinsic ambipolarity, quasi-helical, full operator | d11 = d12 = 0 |
| Onsager, non-symmetric field | d13 = -d31 |
| real solver | direct solve `ntv_surface_coefficients` |

Single-species d11 with the full operator needs about 6 speed elements of
order 6 before momentum conservation suppresses it.

#### Monoenergetic coefficients against MONKES

`mono_coefficients_3d` against MONKES
([Escoto et al. 2024](https://doi.org/10.1088/1741-4326/ad3fc9)). MONKES
drives with (I d_zeta B - G d_theta B)/(sqrt(g) B^3), sqrt(g) =
(G + iota I)/B^2, which is G/(iota B0) times the drive of `dk_mono`. It
divides D31 by psi' and D11 by psi'^2 (psi' = d psi/dr, r = a sqrt(s)) and
carries a factor 2. With a = G/(iota B0 psi'):

    D11_M = 2 a^2 D11,   D31_M = -2 a D31,   D33_M = 2 D33.

MONKES keeps a Boozer mode only if |bmnc| > 1e-5 B00. For a field without
stellarator symmetry this also drops all sine modes, which changes D11.
Comparisons apply the same truncation to MILCA's input. A rational iota is a
poor benchmark: D11 then converges only once the resonant harmonic is
resolved.

Published-field benchmarks (recipes in
[benchmarks/mono3d](../benchmarks/mono3d/README.md)) compare the bootstrap
coefficient with rabe (Grassler et al. 2026,
[doi:10.1063/5.0332431](https://doi.org/10.1063/5.0332431)) on the
quasi-helically symmetric Landreman-Paul (2022) reactor equilibrium.
rabe's asymptotic coefficient is

    lambda_bB = lambda_LC + Lambda_S sqrt(nu*) + Lambda_A/sqrt(nu*) + Lambda_B/nu*,
    nu* = pi R nu,

with the Landreman-Catto limit lambda_LC proportional to the trapped fraction
f_t. MILCA's D31 is normalised by f_t iota/(3 (iota + 4)) for this
B(theta + 4 zeta) surface. rabe's non-omnigenous remainder proxy is not borne
out at s = 0.5: MILCA extrapolates to the Landreman-Catto limit. Resolution
in theta and zeta, not in the Legendre index, limits the low nu* end, as on
the axisymmetric surface.

#### Thermal coefficients from monoenergetic responses

`moment_transport` gives the transport matrix of any number of species, with the
Pfirsch-Schlueter flux and the bootstrap current, from tabulated monoenergetic
responses and the full collision operator of the parallel flow. Equations, errors
and limits: [impurity-transport.md](impurity-transport.md).

#### Derivatives on a surface

**Question.** How do the neoclassical fluxes, the bootstrap current and the ambipolar field \(E_r\) of a surface without symmetry
change with the field on it?

**Model.** The adjoint method for neoclassical fluxes of
[Paul et al. 2019](https://doi.org/10.1017/S0022377819000527), here for the discrete equations. A scalar of the fluxes of all
species \(a\)

\[ W=\sum_a\big(w^\Gamma_a\langle\Gamma_a\cdot\nabla\psi\rangle+w^Q_a\langle Q_a\cdot\nabla\psi\rangle+w^u_a\langle b\,u_a\rangle\big),
\qquad p=\{b(\theta_i,\zeta_j),\,q,\,I/G,\,\kappa,\,\psi_r,\,d\ln n_a/dr,\,d\ln T_a/dr\}, \tag{D1} \]

\(b=B/B_0\), \(q=1/\iota\), \(\kappa=\iota B_0/(G+\iota I)\), \(\psi_r=d\psi/dr\). \(w^u_a=Z_aen_a\) gives the bootstrap current
\(\langle j\,b\rangle\).

1. The discrete kinetic equation is \(Ah+\mu=s\), \(\langle h_0\rangle=0\) at every speed. \(s\) is the radial drift times the
   gradients, \(h_0\) the isotropic part of \(h\) and \(\mu\) the source that keeps the density.
2. \(W=m\cdot h\) with the weights \(m\) of the moments. The transposed equation \(A^T\lambda+w\,\zeta=m\), \(\sum\lambda_0=0\) with
   the weight \(w\propto b^{-2}\) of the surface average gives

\[ dW=dm\cdot h+\lambda\cdot(ds-dA\,h)-\zeta\,dw\cdot h_0. \tag{D2} \]

3. \(dA\), \(ds\), \(dm\), \(dw\) contain \(b\), \(\partial_\theta b\), \(\partial_\zeta b\), \(q\), \(I/G\), \(\kappa\). The transposed
   Fourier derivatives return them to \(b(\theta_i,\zeta_j)\).
4. At the ambipolar field \(J(E_r,p)=0\), without derivative of the iteration,

\[ \frac{dE_r}{dp}=-\frac{J_p}{J_E},\qquad \frac{dW}{dp}=W_p-\frac{W_E}{J_E}J_p. \tag{D3} \]

Two solvers use (D2):

| | Equation | Solutions |
|---|---|---|
| `surface_gradients` | `surface_transport`, full linearised collisions | one transposed solution per \(W\) and one for \(J\), with the matrices of the forward solution |
| `moment_ambipolar_gradient` | moment form (1), (2) of [impurity-transport.md](impurity-transport.md) | one transposed solution per node of the table, after the transposed interpolation and flow system |

`neoclassical_gradient INPUT` returns the derivatives in the harmonics of \(|B|\), \(\iota\), \(G\), \(I\) and the gradients for a VMEC
equilibrium ([input and results](../benchmarks/neoclassical-surfaces/README.md#derivatives)).

**Checks** in \(b=1-0.1\cos\theta-0.05\cos(\theta-5\varphi)+0.03\cos5\varphi\), hydrogen at 2 and 2.5 keV, \(8\cdot10^{19}\) m⁻³
(`dk_moment_gradient_*`). Differences are of fourth order between solved surfaces.

| Check | Largest relative deviation |
|---|---|
| full operator, sum of all fluxes at fixed \(E_r\) | 8e-8 |
| full operator, bootstrap current and \(E_r\) at the ambipolar field | 8e-9, 3e-7 |
| moment form, the same three | 1e-8 |
| full operator, quasi-axisymmetric equilibrium, 15 × 9 points, central differences of steps 1e-3 and 2.5e-4, extrapolated | 5e-5 |
| moment form against the full solver with the collisions of the moment form (`COLLOP_MOMENTUM`): \(E_r\), current | 1.8e-3, 9e-4, with half the steps of the table 2e-4, 7e-5 |
| the same for all derivatives | 4e-3 |

**The moment form is not accurate enough without symmetry.** Its error against the full operator on published equilibria, with the
derivatives in six harmonics of \(|B|\) as root mean square:

| | \(\langle j\cdot B\rangle\) | \(\Gamma_e\) | \(\Gamma_i\) | \(Q_e\) | \(Q_i\) |
|---|---|---|---|---|---|
| quasi-axisymmetric, value | -7 % | -6 % | +12 % | -7 % | -8 % |
| derivatives | 10 % | 9 % | 36 % | 9 % | 22 % |
| quasi-helical, value | -10 % | -9 % | +39 % | -5 % | +13 % |
| derivatives | 7 % | 22 % | 44 % | 29 % | 62 % |
| W7-X at 3 kV · s, value | -4 % | +12 % | -6 % | +16 % | -8 % |
| derivatives | 3 % | 16 % | 12 % | 21 % | 18 % |

The cause is the operator, pitch-angle scattering alone in all Legendre degrees but the first: with this operator in both solvers the
values in W7-X agree within 1.2 %. `surface_gradients` is therefore the one to use.

**Limits.**

- The ion particle flux of the quasi-axisymmetric case is 1.8 % above SFINCS, 1.3 % of it without a known cause. The other values
  agree within 1 % ([table](../benchmarks/neoclassical-surfaces/README.md#derivatives)).
- The derivatives belong to the discrete equations. A surface whose fluxes are not resolved has derivatives that are not resolved.
  In W7-X at the ambipolar field those of \(E_r\) and \(Q_i\) still change by 4.5 % from 35 × 35 to
  43 × 43 points, those of the other outputs by 0.3 % (root mean square over the harmonics).
- At \(E_r=0\) exactly the derivative in \(E_r\) can be singular next to a rational surface
  ([ambipolar field](ambipolar-electric-field.md)).
- \(\iota\) is independent here. In an equilibrium it also moves the Boozer angles, which the map to \(b(\theta,\zeta)\) contains.
- Derivatives in densities and temperatures at fixed gradients are missing, as they change the collisions.

#### A surface on the GPU

`surface_transport(..., gpu=surface_device_t(bits=32))` solves the same discrete equation to the same residual on one GPU, for values,
tangents and transposed solutions. In the programs: `options%gpu%bits = 32`. It needs a build with `MILCA_ENABLE_CUDA`. The card gets
the arrays of the discrete operator from the host, no formula of the plasma is written a second time.

**Where the time goes.** On the CPU more than two thirds of a run are the triangular solves of the preconditioner. They read every
stored matrix once per iteration and right-hand side, so the bandwidth of the memory sets their time and more threads help little. On
the card

1. the preconditioner keeps the inverse of each Schur complement in the degree \(l\),

\[ S_l=D_l-U_lS_{l+1}^{-1}L_{l+1}, \tag{G1} \]

   \(D_l\) collisions, electric drift and the constraint of the density, \(U_l\), \(L_l\) streaming and mirror force between
   neighbouring degrees. That is \(n^2\) numbers for \(n\) surface points, in single precision a quarter of the memory of the
   factors on the CPU. \(U_l\), \(L_l\) act as derivatives along \(\theta\) and \(\zeta\) and are not stored;
2. all drives, and then all transposed right-hand sides, iterate together, so that one pass through the memory serves all. Fluxes at
   given gradients need one solution with the sum of the drives (`combined`, factors from `surface_drive`);
3. matrices that do not fit stay in the memory of the host and are copied ahead while the card multiplies.

| Number | Value |
|---|---|
| memory of the matrices, \(n_l\) Legendre polynomials, \(n_m\) speed nodes of all species, two preconditioners | \(8\,n^2n_ln_m\) bytes |
| operations of the elimination | \(\approx 4\,n^3n_ln_m\) |

**Precision.** The Krylov vectors, the operator and the residual that decides are in double precision, and only the preconditioner is
rounded. At low collisionality the numbers in (G1) span a range of (streaming/collision rate)², which single precision does not hold.
The preconditioner therefore gets larger collision rates at \(l>0\), by 3e-3 of the largest streaming factor. The solution does not
depend on it, only the number of iterations. If the iteration stalls, the elimination is repeated in double precision with 1e-3.
`bits = 64` keeps everything in double precision without this term.

**Error.** The solver error is the residual of 1e-10. The error of the discretisation is larger. `neoclassical_surfaces` estimates it
from coarser solutions, on the GPU as well, and `neoclassical_gradient` does so for the values and all derivatives
([rule](bootstrap-current.md#numerical-errors)).

**Checks** (`dk_surface_gpu_*`, field without symmetry, with and without electric field): transport matrix, its derivative
in the electric field and transposed solutions agree with the CPU within 6e-9 in single and 3e-9 in double precision, at a residual
of 1e-10, also with most matrices in the memory of the host. Three stellarators with time, memory and other codes:
[benchmark](../benchmarks/neoclassical-surfaces/README.md#gpu).

**Limits.** One card. Where the matrices exceed its memory, their copies take most of the time. Not with `full_local_electric`. The moment form, `dk_mono` and the axisymmetric solvers stay on the CPU.

#### Effective ripple

**Question.** How does the effective ripple \(\epsilon_\text{eff}\) of [Nemov et al. 1999](https://doi.org/10.1063/1.873749), which measures the
transport at low collisionality, change with the field on a surface?

**Model** (`ripple_limit`, `ripple_factor`). The monoenergetic radial coefficient \(e(\nu)=\langle s\,h\rangle\) without electric drift
has the limit

\[ \nu\,e(\nu)=L-c_1\nu^{1/2}-c_2\nu-\dots,\qquad
\epsilon_\text{eff}^{3/2}=\frac{9\pi}{2^{3/2}}\Big(\frac{R_0G}{\iota\,\langle|\nabla\psi|\rangle}\Big)^2L. \tag{D4} \]

\(\nu\) is the collision frequency over the speed in 1/m. \(L=\sum_kw_k\nu_ke(\nu_k)\) is the polynomial in \(\nu^{1/2}\) through the chosen
\(\nu_k\) at \(\nu=0\). One solution of the transposed equation per \(\nu_k\) gives the derivatives (D2) of \(L\) in \(b\), \(q\), \(I/G\) and
\(\kappa\). \(\langle|\nabla\psi|\rangle\) is not differentiated.

**Checks** in \(b=1-0.08\cos\theta-0.06\cos(\theta-4\varphi)+0.03\cos4\varphi\), \(\iota=0.8723\), \(G=6\), \(I=0.1\) T m, \(B_0=2\) T:

- Derivatives against fourth-order differences of \(L\): 2e-10 (`dk_ripple_differences`).
- \(\epsilon_\text{eff}^{3/2}\) and its derivatives in the harmonics \(b_{m,n}\) against the integral along the field line (12f) of
  [alfven.md](alfven.md), which agrees with NEO within 1 % (`dk_ripple_field_line POINTS LEGENDRE FACTOR LINES LEVELS`):

| Points per angle, Legendre polynomials, \(\nu/\kappa\) | value | \(b_{1,0}\) | \(b_{1,1}\) | \(b_{0,1}\) |
|---|---|---|---|---|
| field-line integral, 32 lines | 2.427e-3 | -4.64e-2 | -1.008e-1 | -3.00e-2 |
| 27, 200, \((30,10,3)\cdot10^{-4}\) | +5.0 % | +7.6 % | +0.5 % | -1.8 % |
| 43, 400, \((30,10,3)\cdot10^{-4}\) | +2.5 % | +0.5 % | -1.0 % | -4.5 % |
| 43, 400, \((10,3.3,1)\cdot10^{-4}\) | +3.0 % | +8.5 % | +3.0 % | +10.3 % |
| 51, 400, \((10,3.3,1)\cdot10^{-4}\) | +1.8 % | +6.0 % | -1.1 % | -9.3 % |
| 35, 300, \((10,3.3,1)\cdot10^{-4}\), grid too coarse | +5.5 % | +24 % | -8.5 % | -36 % |

The field-line derivatives are central differences of 10 % and change by 1 to 3 % with 5 %, 20 % or twice the levels.

**Limits.**

- The error is the extrapolation in \(\nu\) and the grid, not the adjoint. The layer at the trapped-passing boundary has the width \(\nu^{1/2}\), so that lower
  \(\nu\) needs finer grids. At the lower \(\nu\) of the table the derivative in \(b_{0,1}\) still changes from +10 to -9 % between 43 and
  51 points per angle. At \(\nu/\kappa=10^{-5}\) the value changes by 2 % from 35 to 43 points.
- As a cost of an optimisation the derivatives are good to about 10 %. The values are better taken along the field line.

### Prescribed in-surface potential and local parallel flow

`surface_transport` accepts a prescribed potential \(\Phi_1(\theta,\zeta)\) in
volts on the grid of \(b\) and returns the response of every species
(`d_phi`), the local parallel flow \(U(\theta,\zeta)\) of each standard drive
(`flow_local`) and of the potential drive (`flow_local_phi`). The unknown is
\(g = f - F\) with \(F = f_M(\psi, H)\) and total energy
\(H = mv^2/2 + Ze\Phi_1\), as in SFINCS. With \(\varepsilon = Ze\Phi_1/T\) the
response linear in \(\Phi_1\) has three sources, all of order
\(\Phi_1\nabla\ln p\):

1. the radial \(E\times B\) drift on \(f_M\),
   \(\mathbf v_E\cdot\nabla\psi/\mathbf v_d\cdot\nabla\psi =
   ZeB\,d_\perp\Phi_1/(T x^2(1+\xi^2)\,d_\perp B)\) with
   \(d_\perp = \partial_\theta - (I/G)\partial_\zeta\), a pure \(P_0\) source of
   speed weight \(x^0\);
2. the magnetic drift on the \(\Phi_1\) part of \(\partial_\psi F|_H\),
   \(\varepsilon f_M[-f_1 + (1-x^2) f_2]\);
3. the parallel electric field accelerating the gradient response
   \(g_\nabla\): \(\dot x = -(v_t/2)\xi E\),
   \(\dot\xi = -(v_t/2x)(1-\xi^2)E\), \(E = \mathbf b\cdot\nabla\varepsilon\),
   in the conservative weak form of the electric speed and pitch advection.

The inductive drive is proportional to \(F\), so its response has term 3,
acting on the inductive response, and

4. the Boltzmann factor of \(F\), \(-\varepsilon\) times the inductive source.

Only the mean of \(\varepsilon\) drives a current through term 4. The varying
part of \(\varepsilon B\) has \(\langle\varepsilon B^2\rangle = 0\) in the Boozer
measure \(\propto 1/B^2\), so it is a parallel gradient whose response is a
Boltzmann density without flow.

The \(E\times B\) source alone can be wrong by orders of magnitude: terms 2
and 3 are of the same order as term 1. A constant \(\Phi_1\) is not a gauge:
it rescales \(F\) by \(e^{-\varepsilon}\) and shifts \(\ln n'\) by
\(\varepsilon T'/T\). The flow is normalised so that \(\langle bU\rangle\)
(weight \(1/b^2\)) equals the parallel-flow entry of the same drive, and
\(u_\parallel = 2 s U f\) in SI with \(s = q/(1+(I/G)/q)\), as in
`surface_fluxes`.

References and invariants (`test_surface_phi1`):

- `sfincs`: local \(u_\parallel(\theta,\zeta)\) and \(\langle Bu_\parallel\rangle\)
  of the \(\Phi_1\) response against SFINCS, also term by term against SFINCS
  builds with the parallel-field term or both added terms removed.
- `continuity`: particle conservation fixes the local flow up to a constant,
  \(B^2(\iota\partial_\theta+\partial_\zeta)(u_\parallel/B) + G S = \mathrm{const}\),
  with \(S = (T/ZeB)\,d_\perp B\,(2f_1+5f_2)\) for the magnetic drift and
  \(S = d_\perp\Phi_1(f_1+\tfrac32 f_2) - \Phi_1(d_\perp B/B)(2f_1+3f_2)\) for
  the \(\Phi_1\) sources. The inductive drive and its \(\Phi_1\) response have
  no density source, so \(u_\parallel \propto B\).
- `axisymmetric`: on \(b(\theta)\) the local flow of every drive has the
  incompressible form \(V_\parallel = \omega I/B + uB\), that is
  \(bU = c_1 + c_2 b^2\).
- `closure`: \(\langle bU\rangle\) reproduces the flow moments, and a constant
  \(\Phi_1\) equals the density rescaling of all three drives.

SFINCS omits the Boltzmann factor of the inductive drive. The reference
(`test_dk_surface_device sfincs_phi1`) supplies it through
`EParallelHatSpec_bcdatFile`.

Open: the \(\Phi_1\) correction of the collision operator
(`includePhi1InCollisionOperator` in SFINCS) and quasineutral \(\Phi_1\).

Sources: [SFINCS](https://github.com/landreman/sfincs) (BSD 2-Clause),
`evaluateResidual.F90` and `populateMatrix.F90` (external \(\Phi_1\) source and
parallel-field term), `geometry.F90` (`load_bcdat_file`, the \(E_\parallel\)
profile). NEO-2-QL has the corresponding misaligned-potential drive.

### Prescribed partner perturbation and impurity transport

`surface_transport(..., prescribed=h, d_prescribed=m)` takes a given
perturbation \(h_b(i,l,k)\) of species \(b\), \(f_b = F_b(1+\sum_l h_{b,l}
P_l(\xi))\) at the speed nodes, and applies it to every other species \(a\)
through the field-particle part of the full operator,
\(C_{ab}[F_a, F_b h_b]\), as a source. The species couple otherwise only
through `model`, which must not be `COLLOP_FULL`. `m` holds the moments of the
response in the units of \(h\); `surface_prescribed_fluxes` converts them as
`surface_fluxes` does (\(\Gamma = -2 n s m_1\), \(\langle bu_\parallel\rangle =
2 m_3\)). `solution` returns the responses \(h\) of the standard drives.

The Pfirsch–Schlüter background of Homma et al. (2016), Eqs. 16, 17 and 27,
is such a perturbation. With \(\langle Bu_\parallel\rangle = \langle
Bq_\parallel\rangle = 0\), \(I\,d/d\psi_{\rm pol} = Gq\,d/d\psi\) and
\(P = 1 - b^2/\langle b^2\rangle\):

\[
u_\parallel = -\frac{GqT}{ZeB}P\Big(f_1+\frac52 f_2\Big),\qquad
q_\parallel = -\frac52 nT\frac{GqT}{ZeB}Pf_2,\qquad
h_1 = -\frac{2x}{v_t}\frac{GqT}{ZeB}P\,(f_1 + x^2 f_2),
\]

with \(f_1, f_2\) the forces of `dk_surface_force_point` and \(x = v/v_t\)
(`dk_surface_ps_point`; the generator checks that the flow and heat-flux
moments of \(h_1\) return \(u_\parallel\) and \(q_\parallel\)).
`dk_surface_impurity INPUT` (input of `dk_surface_profile`, species 1 the
background) prints per surface the impurity flux \(\langle\Gamma\cdot\nabla
s\rangle/n\) and \(\langle Bu_\parallel\rangle\) for the coupled full operator
and for the prescribed Homma background with test-particle rows. Two more
columns split the prescribed flux into the part of the background flow
\(u_\parallel\) (the shifted Maxwellian, \(h_1\) with \(f_1 + \tfrac52 f_2\) and
no \(f_2\)) and the part of its heat flux \(q_\parallel\). On the B13 surface at
\(r = 0.8\) m they are −2.113 and +3.135 m/s, 12.91 times the classical
friction (−0.1636) and thermal-force (+0.2428) velocities. The
classical flux of the perpendicular friction and thermal force is not part
of either.

Checks (`test_dk_surface_prescribed`):

- `consistency`: the deuterium solution of a coupled full-operator run with
  trace W4+, applied as prescribed perturbation with test-particle rows,
  reproduces the W response of the coupled run to \(4\times10^{-8}\).
- `ps_flow`: continuity fixes the Pfirsch–Schlüter part
  \(u - b\langle bu\rangle/\langle b^2\rangle\) of the deuterium flow for any
  collisionality; it equals \(u_\parallel\) above to \(4\times10^{-9}\) on 8
  speed elements of order 6 (\(2\times10^{-3}\) on 4 elements of order 4,
  the lumped-moment error of the coarse grid).

The coupled run of deuterium with trace W4+ fails on finer speed grids in
the inductive drive of the deuterium, whose FGMRES solve stalls at a relative
residual of about 2e-10. `surface_transport(..., drives=...)` skips drives,
and `dk_surface_impurity`, which has no parallel electric field, solves only
the density and temperature drives. The W response then converges with the
speed grid (surface of `test_dk_surface_prescribed`, $d(W, D, 1, j)$):

| speed grid, $x_{\max}$ | density drive | temperature drive |
|---|---|---|
| 4 × 4, 5 | −5.930e-2 | −7.713e-2 |
| 6 × 4, 5 | −5.899e-2 | −7.414e-2 |
| 8 × 4, 5 | −5.894e-2 | −7.431e-2 |
| 8 × 4, 6 | −5.896e-2 | −7.427e-2 |
| 4 × 6, 5 | −5.892e-2 | −7.432e-2 |

On the B13 surface the coupled screening velocity is 0.437, 0.516, 0.507 and
0.506 m/s on 4 × 4, 6 × 4, 8 × 4 ($x_{\max} = 5$) and 8 × 6 ($x_{\max} = 6$):
the 10 % spread reported before is the coarse 4 × 4 grid.

On 6 × 6 and 8 × 6 elements ($x_{\max} = 6$) the preconditioned system
needs a Krylov space of a few hundred vectors (one cycle of 400 converges in
407 iterations). FGMRES(100) restarts before that, the true residual of a
cycle stays near 0.98, and FGMRES reports stagnation. The solver then doubles the cycle length from the iterate
reached, up to 800; 8 × 6 converges with cycles of 200 in about 600
iterations per drive (`dk_surface_prescribed_coupled_fine`,
`dk_surface_prescribed_consistency_fine`).

Open: the inductive drive of the deuterium with trace W reaches a true
residual of 2e-10 and no further, at every cycle length up to 800.

#### Thermal-force benchmark B13 (steps of the impurity as wide as its cloud)

Case: trace W4+ in the circular tokamak of Homma et al. (2016), major radius
\(R_0 = 3\) m, \(B_0 = 3\) T, poloidal field of a line current \(I_2 = 1.2\)
MA, D+ at \(3\times10^{19}\) m⁻³ and 100 eV, \(\ln\Lambda = 15\), with the
prescribed background above. Observable: the radial velocity \(V =
\langle\Gamma\cdot\nabla r\rangle/n\) of the impurity at minor radius \(r =
0.8\) m, for \(d\ln n/dr = -5\) m⁻¹ (pinch) and \(d\ln T/dr = -7.5\) m⁻¹
(screening) of the background. \(V = V_{\rm nc} + V_{\rm cl}\), where the
classical part \(V_{\rm cl} \propto \langle 1/B^2\rangle\) comes from the
perpendicular friction and thermal force and is not part of the solve.

The impurity \(a\) is heavy and trace, so its drag on the background \(b\) is
linear in its velocity, and its parallel friction is \(R_\parallel =
\alpha_u(u_{\parallel b} - u_{\parallel a}) + \alpha_q q_{\parallel b}\) with
the friction and thermal-force coefficients \(\alpha_u, \alpha_q\) that also
give \(V_{\rm cl}\). With a surface-constant impurity density \(u_{\parallel
a} = KB\), and this term drops out of the flux–friction relation
\(\langle\Gamma\cdot\nabla r\rangle \propto \langle R_\parallel(B/\langle
B^2\rangle - 1/B)\rangle\). For any impurity collisionality

\[
\frac{V_{\rm nc}}{V_{\rm cl}} = \Big(\frac{R_0 q_c}{r}\Big)^2
\frac{\langle P^2/B^2\rangle}{\langle 1/B^2\rangle} = 12.91,
\qquad q_c = \frac{2\pi B_0 r^2}{\mu_0 I_2 R_0},
\]

at \(r = 0.8\) m. Both factors of the ratio grow as \(r^2\), so \(V_{\rm
nc}\) grows about as \(r^4\).

| m/s | pinch | screening |
|---|---|---|
| \(V_{\rm nc}\), MILCA | −1.40854 | +1.02224 |
| \(V_{\rm nc}\), ratio above | −1.40851 | +1.02205 |
| \(V_{\rm cl}\) | −0.10910 | +0.07916 |
| \(V\), MILCA at \(r = 0.8\) m | −1.5176 | +1.1014 |
| cloud slope, density \(n(r,\theta,t)\) below, full gradient | −1.494 | +1.102 |
| same, a third of the gradient | −1.541 | +1.120 |
| cloud slope, guiding centres below, full gradient | −1.489 ± 0.002 | +1.096 ± 0.002 |
| same, a third of the gradient | −1.539 ± 0.004 | +1.119 ± 0.003 |
| cloud slope, Monte Carlo | −1.517 ± 0.032 | +1.093 ± 0.036 |

- \(V_{\rm nc}\) changes by less than \(10^{-5}\) relative between 33 × 24 ×
  (6 × 4, \(x_{\max} = 5\)) and 65 × 48 × (12 × 4) in θ × Legendre × speed
  elements.
- The impurity self-diffusion is \(D = 0.0775\) m²/s at \(r = 0.8\) m,
  2 % above its Pfirsch–Schlüter limit \(\big(1 + (R_0q_c/r)^2\langle
  P^2/B^2\rangle/\langle 1/B^2\rangle\big)D_{\rm cl}\). It also grows about
  as \(r^4\).
- Two Monte Carlo codes, guiding-centre
  ([GORILLA_APPLETS](https://github.com/itpplasma/GORILLA_APPLETS)) and full
  orbit, agree with each other. They start the impurities on \(r = 0.8\) m
  and fit the mean radius minus that of a control run without gradients over
  10–40 ms, at the full and at a third of the gradient. The last row is the
  part linear in the gradient.
- The cloud violates the ordering of the local solve. Its density evens out
  over the surface in about 5 ms, in which an ion moves about 2.7 cm in
  \(r\). This step is comparable to the width σ = 3.1–7.5 cm of the cloud, so
  that the flux depends on the density across the step and no local \(V(r)\),
  \(D(r)\) describe the cloud.

The comparison therefore solves the cloud itself. With friction strong against
the inertia along **B**, the density \(n(r,\theta,t)\) obeys

\[
\partial_t n + \nabla\cdot\Big[n\mathbf v_d + n u_{\parallel}\mathbf b +
\mathbf\Gamma_{\rm cl} - \frac{T}{m_a\nu_a}\mathbf b\,\mathbf b\cdot\nabla n\Big] = 0,
\]

with the magnetic drift \(\mathbf v_d\), the background flow
\(u_\parallel\) reduced by its heat flux, and the classical flux
\(\mathbf\Gamma_{\rm cl}\). For a cloud much wider than the step it gives
\(D = 0.0759\) m²/s, \(V = -1.518\) and \(+1.101\) m/s, the local values of
MILCA within 2 % in \(D\) and 0.02 % in \(V\). For the start of the Monte Carlo it gives
the fourth and fifth row, within 0.8 standard errors of the last one. Its
numerical error is below \(10^{-3}\).

A separate Monte Carlo of guiding centres keeps both velocities and the
velocity dependence of friction and thermal force, without the reduction to
\(n(r,\theta,t)\). It confirms the equation within 1.7 % in the velocities and
2.4 % in the spreading, for this start and for the Gaussian start below.

Full-orbit runs with a Gaussian start of width 0.10 m, a tenth of the
gradients and 120 ms, split into the parts driven by the background flow and
by its heat flux (m/s at a tenth of the gradient):

| window (ms) | 10–20 | 20–30 | 30–40 | 40–60 | 60–90 | 90–120 |
|---|---|---|---|---|---|---|
| flow part, \(n(r,\theta,t)\) | −0.223 | −0.245 | −0.257 | −0.274 | −0.306 | −0.349 |
| flow part, Monte Carlo | −0.242 | −0.291 | −0.247 | −0.264 | −0.307 | −0.326 |
| heat-flux part, \(n(r,\theta,t)\) | 0.331 | 0.362 | 0.381 | 0.406 | 0.453 | 0.516 |
| heat-flux part, Monte Carlo | 0.298 | 0.342 | 0.375 | 0.413 | 0.460 | 0.568 |
| spreading 0.5 dσ²/dt (m²/s), \(n(r,\theta,t)\) | 0.080 | 0.093 | 0.100 | 0.109 | 0.125 | 0.146 |
| spreading, Monte Carlo | 0.079 | 0.093 | 0.101 | 0.109 | 0.130 | 0.150 |
| spreading, diffusion with MILCA's local \(D(r)\) | 0.113 | 0.122 | 0.129 | 0.137 | 0.141 | 0.135 |

- Both parts follow from one equation with a fixed force, so the thermal
  force has no transient of its own.
- For the start on \(r = 0.8\) m the equation and the guiding centres both give
  σ = 3.1 cm at 10 ms and 7.5 cm at 40 ms, a spreading of 0.078 and 0.079 m²/s. The
  σ = 3.5–6.6 cm stated for the first Monte Carlo runs would be 0.052 m²/s,
  and their evaluation gave 0.067 m²/s (0.86 of MILCA's \(D\)). These values
  contradict each other and are not confirmed.
- A radial model with the local \(V(r)\), \(D(r)\) gives −1.67 to −1.72 and
  +1.22 to +1.25 m/s for the first start, 10–15 % above the Monte Carlo. It is
  not valid for this cloud.

Equation with coefficients, both programs and reference values:
[torus-cloud](https://github.com/itpplasma/plasma-edge/tree/main/cases/particles/torus-cloud).

Sources: Y. Homma et al., Nucl. Fusion 56, 036009 (2016), Eqs. 12–17, 27.

### Gauss points in speed

`collop_gauss_grid(points, ...)`: one polynomial per species through the Gauss points \(x_k\) of the weight \(x^2e^{-x^2}\) on \([0,\infty)\)
in place of elements on \([0,x_{\max}]\). `neoclassical_surfaces` and `neoclassical_gradient` use 8 of them by default (`options%speeds`),
24 nodes of 6 elements with `options%elements = 6`.

- Streaming and mirror force carry one power of \(x\), the electric drift none. Their matrices are diagonal in the nodes and exact, since
  \(N\) points integrate the degree \(2N-1\).
- Pitch-angle scattering is the full matrix \(\int\phi_i\phi_j\,\nu_D(x)\,x^2e^{-x^2}dx\). On elements \(\nu_D\) stands at the nodes instead. At
  the Gauss points this loses the exponential convergence, because \(\nu_D\) grows like \(x^{-2}\) to \(x^{-3}\) at small speed.
- The value at \(x=0\) is free and needs no condensation (next section).

Largest deviation of current, particle and energy fluxes from 40 nodes in elements, in the field of the test `neoclassical_chart_speeds`
(helical ripple, electric field, both species):

| Points per species | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 24 in 6 elements |
|---|---|---|---|---|---|---|---|---|
| full scattering matrix | 4.8e-3 | 2.1e-3 | 3.6e-3 | 7e-4 | 2.6e-4 | 4e-4 | 1.4e-4 | 2.1e-4 |
| scattering at the nodes | 1.2e-2 | 2.9e-3 | 1.1e-3 | 3.0e-3 | 9e-4 | 7e-4 | 7e-4 | |

In the quasi-axisymmetric field of the [benchmark](../benchmarks/neoclassical-surfaces/README.md) scattering at the nodes gives an ion
particle flux 63 % too small with 7 points and 10 % with 12, and the full matrix is within 0.1 % with 7.

Related points: [Landreman and Ernst 2013](https://doi.org/10.1016/j.jcp.2013.02.041). From 12 points on the blocks are so badly conditioned
that the iteration fails in W7-X. Not for the moment form, whose coefficients hold one speed each, a potential on the surface,
`full_local_electric` and prescribed partners.

### Isotropic part at zero speed

The speed basis sets the solution to zero at \(x = 0\), exact for \(l\ge1\) by
regularity. The isotropic part \(l = 0\) is finite there. With the speed
masses lumped at the GLL nodes, its \(x=0\) test row carries collisions only,
so the collision rows condense that node exactly,
\(A_{KK} - A_{KZ}A_{ZZ}^{-1}A_{ZK}\) (`condensed_isotropic` in
`dk_ntv_energy.inc`). The Galerkin electric terms (full electric advection,
parallel field of \(\Phi_1\)) add their \(x=0\) test row to node 2. Every
term then conserves density in the discrete equations. Setting
\(h_0(0) = 0\) instead loses density to first order in the speed-element
width.

The NTV energy solvers keep \(h_0(0) = 0\): their drives and fluxes have zero
weight at \(x = 0\), and with the condensation the pitch-element solver
(`dk_hp_energy`) stops converging at moderate collisionality, presumably
because the conserved density mode is then damped only by parallel
streaming. `surface_transport(..., condense_isotropic=.false.)` reproduces
their discretisation.

### Helical-core surfaces from Boozer files

`dk_surface_profile INPUT [LOCAL_PREFIX]` (module `milca_dk_surface_device`)
runs `surface_transport` on the surfaces of a `.bc` file, six- or ten-column
(up-down asymmetric, sine harmonics), with any number of field periods,
including one period with a helical axis. Per surface it samples \(|B|\) on
\(n_\theta\times n_\zeta\) Boozer points of one period, sets \(q=1/\iota\),
\(I/G\) and \(\kappa=\iota B_0/(G+\iota I)\) with \(B_0\) the grid mean of \(|B|\),
converts \(d/ds\) to \(d/d\psi\) with the signed \(\psi'\) of the reader
([equilibrium-core.md](equilibrium-core.md)), and returns the transport
matrix, \(\langle Bu_\parallel\rangle\) per species, the bootstrap current
\(\langle j_\parallel B\rangle\), the local bootstrap current on the grid, and
for prescribed harmonics of \(\Phi_1\) its averaged and local current.
\(\Omega_{tE}=d\Phi_0/d\psi_\mathrm{pol}\) enters as
\(d\Phi_0/d\psi=\iota\Omega_{tE}\) in the forces and as the incompressible
\(E\times B\) rate.

Reference (`test_dk_surface_device`, synthetic one-period file with
\(\iota=1.2\) and an up-down asymmetric \((1,1)\) harmonic of amplitude
\(\delta\)): the sampled geometry equals the closed form. The coefficients are
even in \(\delta\) (\(\delta\to-\delta\) is the shift
\(\varphi_B\to\varphi_B+\pi\)), so their change from the axisymmetric surface
goes like \(\delta^2\) and the ratio of the changes at \(\delta\) and
\(\delta/2\) tends to 4. SFINCS (`geometryScheme=12`) on the same file is the
coefficient reference (`dk_surface_device_sfincs`).

Open: a helical-core equilibrium from VMEC++ or MILCA's own solver, and
refusal of surfaces whose orbit width exceeds the distance to the helical
axis.

### K1 at low collisionality: pitch fitted to every local maximum

The Legendre-Fourier solvers resolve the trapped-passing layers of width
~sqrt(nu) by brute force and converge slowly in the Legendre index at
nu ~ 1e-5 on a helical core. The orbit-class elements of `dk_hp` resolve the
layer of an axisymmetric or exactly quasi-symmetric surface cheaply. On a
nearly quasi-symmetric surface, below nu* ~ 1e-5 rabe's non-omnigenous terms
(Lambda_A/sqrt(nu*), Lambda_B/nu*) dominate. They come from the symmetry
breaking, so a symmetric reduction fails there.

A mesh fitted to the zeta-averaged field and coupled across zeta collocation
slices fails at nu <= 1e-4: b_max of the slices spreads by more than the
layer width. The layers lie at lambda = 1/b_max of the local maxima along
each field line, so the pitch grid has to follow every local maximum.

Without a radial electric field the monoenergetic equation has no derivative
across field lines: lines couple only through their continuation after a
field period. Two discretisations follow NEO-2's principle (pitch levels
eta = 1/b at every local maximum, refined towards them) with continuous
orbit-class elements between the levels and one sparse factorisation instead
of NEO-2's ripple joining and fixed-point iteration of the integral collision
part. Both are to be built and compared:

- A, long field line: one line traced over many turns, its maxima as row
  levels and turning points, closed periodically. Cost grows with the line
  length needed to cover the surface.
- B, one period with a twist-shift: field-line coordinates (alpha, phi) over
  one period, each line segment cut at its own maximum (trapped orbits do
  not cross the cut) with its own fitted rows. At the period end alpha maps
  to alpha - 2 pi iota/N, and the passing distribution is carried across by
  spectral interpolation in alpha. Cost is set by the alpha resolution, not
  by a line length, which matters near rational iota.

Variant B. Each line alpha_j carries the orbit-class mesh of one field period
of its own b(s), cut at its highest maximum, so that only passing orbits
reach the segment ends. The end node at pitch xi on line alpha_j is the point
(alpha_j + 2 pi iota/N, xi) of the start edge of the following line, which
lies between grid lines. Its value is interpolated spectrally in alpha over
the grid lines and through the element basis along the start edges. With P
the map from the remaining unknowns to all nodes, the system is P^T A P. P
reproduces constants, so the density null space and particle conservation are
kept, and P^T S P is skew when S is, so Onsager symmetry is exact as on one
closed line. Since each line is cut at its own maximum, segments of different
lines start at different s. The interpolation evaluates neighbouring lines at
the start points they share with the incoming line, a point location on
those lines' meshes. Open point: one period after line alpha's maximum the
line continues as line alpha + 2 pi iota/N at the same zeta, which is in
general not that line's maximum. Segments from cut to cut then end at
different maximum values, or a higher maximum lies inside, and the trapped
region does not close at the seam. Where the maxima form a smooth ridge
across lines (helical cores, quasi-helical fields) the cut can follow the
ridge and only passing and barely trapped orbits cross. In general the well
tree needs open wells at the seam.

Both share an element mesh on a line segment with several maxima: nested
trapped regions with one turning-point closure per maximum, the
generalisation of the single X point of `dk_hp`. Decision gates, accuracy and
core-minutes for A, B and NEO-2-PAR on each:

- full Landreman-Paul QH field, nu* = 1e-4 to 1e-6, against rabe including
  its 1/nu* regime;
- DIII-D helical core (Cianciosa et al. 2017), nu <= 1e-4, against the
  converged Legendre solver where it converges and NEO-2-PAR.

### K2: global steady distributions and quasineutrality

Retain v_d.grad(psi) partial_psi f on the unknown over a radial domain, where
v_d is the magnetic drift and psi labels nested flux surfaces. Use full-f or
a Maxwellian-subtracted representation of the same steady guiding-centre
transport/collision equation. Specify the particle and energy sources,
absorbing outer boundary (no incoming particles), axis regularity or inner
inflow data, and potential gauge before solving. Reservoir exchanges and
boundary losses enter the particle, charge and energy ledgers.

Determine Phi(psi) jointly with the distributions from quasineutrality by
Newton-Krylov iteration, E_r = -dPhi/dr for the declared radius r. The first
K2 derivation gate supplies the quasineutrality residual from the chosen
field action, any retained polarisation term, its charge/source compatibility
and null-space constraints. Existence and uniqueness of a steady branch are
not assumed. Time-dependent E_r is outside this programme.

The local operator is a switch of the global one: remove radial advection of
the unknown while retaining the Maxwellian drive. Geometry, collision and
discretisation interfaces are shared. Per-energy local solves are the
starting preconditioner. Differentiate the coupled equations for JVP/VJP,
never the Newton iterations. Use a consistent D7 psi across nested surfaces
and refuse islands and non-nested regions. Resolve numerical diffusion below
the radial transport signal and report separate numerical, model and input
error. No certificate is promised without the required stability and
reconstruction bounds.

K2 promotion requires independent checks:

- a small-orbit-width scan recovering K1 and matched SFINCS/MONKES
  coefficients, with radial and velocity refinement;
- the closed momentum-conserving axisymmetric limit and analytic regime/root
  limits in their orderings, with source or boundary currents as separate
  terms;
- particle and energy balance with all source, boundary and field-work terms;
- comparison with DK1's simpler finite-volume or Legendre reference on
  problems both representations solve;
- ion transport at fixed potential against public GORILLA. Its public
  monoenergetic applet checks D11 at fixed normalised E x B velocity only. A
  Maxwellian flux comparison at arbitrary fixed potential is required once
  that reference exists.

Agreement between deterministic and particle methods alone does not replace
the analytic and independent reference-code gates.

## Local ansatz with finite shear

f_n lives on one surface. d/dpsi of f is dropped at fixed (theta, alpha) with
the geometry-agnostic label

    alpha = phi - nu(psi, theta),  nu = int_0^theta (B.grad phi)/(B.grad theta) dtheta',   (3)

so v_d.grad alpha contains the secular finite-shear term -(d_psi nu)
v_d.grad psi, d_psi nu = q' theta + periodic. For trapped particles its
bounce average equals q' <(I v_par/Omega) v_par b.grad theta>_b: the two legs
of a banana sit at different radii (psi* = psi - I v_par/Omega is conserved)
and see different q. "Local with finite shear" therefore means local in psi*
to first order in the orbit width, valid while n q' Delta_psi_b << 1. NEO-2's
`isw_mag_shear` is this iota' term in the tangential drift and NEO-RT's
`noshear` removes the same term from Om_tB
([Albert et al. 2016](https://doi.org/10.1063/1.4961084), Sec. VI).

DK0 gate (trapped particles): the bounce-averaged precession built from the
curl form of v_d with the secular term reproduces NEO-RT's `orbit.f90` Om_tB
on a circular large-aspect Boozer field, shear on and off
(`test/check_dk0_precession.py`). The passing branch (cut convention of the
gauge phase) is open and gates the passing part of DK1.

### Passing resonance of the NEO-RT golden record

Test case: the golden record of NEO-RT (`test/golden_record/input`).
- Surface s = 0.5, with s the normalised toroidal flux, toroidal mode n = -2.
- Deuterium at T_i = 1.6 keV, E x B rotation Omega_tE = 8270 rad/s.
- kappa_c [1/m] is the NEO-2 collisionality 2/(v_th tau).
- T is the torque and dT/ds its density per unit s.

NEO-RT lists every resonance it finds (its resonance ledger). From that list,
98 % of the collisionless dT/ds (-0.2113 of -0.2149 N m) comes from
co-passing ions in the transit resonance m omega_theta + n omega_phi = 0 with
m = 5. The resonance starts at u = v/v_th = 1.47, where it reaches
lambda = 0, and 93 % of its torque lies below u = 2.5. With q(0.5) = 2.128
it needs

    (omega_phi - q omega_theta)/omega_theta = -m/n - q = 0.372.         (G1)

At the threshold (u = 1.47, lambda = 0) the curl form of v_d gives (G2)
and (G3). G and I are the covariant components of B, ' = d/dpsi with psi the
toroidal flux per radian, and <.> is the transit average.

    omega_theta = 2 pi/oint dtheta/theta_dot,  theta_dot = v iota B/(G + iota I),   (G2)
    omega_phi - q omega_theta - Omega_tE
      = (m_i v^2/e)/(G + iota I) <(I' + (q G)') - (I + q G) d_psi ln B>.  (G3)

| at u = 1.47, lambda = 0 | (G2), (G3) [rad/s] | NEO-RT [rad/s] |
|---|---|---|
| omega_theta | 170 911 | 170 893 |
| right side of (G3) | 55 333 | 55 315 |
| term q' G of (G3) | 61 449 | |
| rest of (G3) | -6 116 | |

Together with Omega_tE, the right side of (G3) gives
(55 333 + 8 270)/170 911 = 0.372, which is (G1).

The shear term q' G v_par^2 comes from evaluating q on the orbit instead of
on the label surface. A passing orbit of canonical label psi* sits off its
label surface, as in the secular term of (3). Dividing the term by
omega_theta dq/ds gives the shift of the orbit in s, Delta s = 0.11 at
u = 1.47. NEO-RT with `noshear`, which drops this term, gives 2.6 times the
torque, 95 % of it from trapped ions.

The perturbation varies on a shorter scale than Delta s. At s = 0.5,
d ln|delta B_m|/ds is 7.8 for m = 4, -25 for m = 5 and 44 for m = 3, so
Delta s d ln|delta B_m|/ds is 0.9 to 4.8. Also n Delta q = n q' Delta s = 0.72,
so the condition n q' Delta_psi << 1 of the local ansatz does not hold for
these ions. The models compared here take q on the shifted orbit through the
shear term, but delta B and the gradients of F_M on the label surface:
- NEO-RT,
- `orbit_spectrum`, MILCA's action-angle counterpart,
- `dk_ntv`, the local drift-kinetic kernel, with and without the two
  Kasilov sources `source_dpar` and `source_dlf10` (see the NTV harmonic
  sections below).

Their differences:
- **Field at a shifted surface.** `orbit_spectrum` agrees with NEO-RT to
  2e-4 on the full torque. Moving its field to s = 0.49, 0.495, 0.50,
  0.505 and 0.51 with fixed profiles gives -0.248, -0.233, -0.215, -0.203
  and -0.198 N m, a central d ln T/ds = -14 at s = 0.5.
- **`dk_ntv` against NEO-RT.** As kappa_c -> 0, `dk_ntv` without the sources
  reaches 0.87 of NEO-RT and with them 1.085. With 2 Omega_tE the ratios are
  0.87 and 1.086.
- **`dk_ntv` against NEO-2-QL.** At kappa_c = 1e-3 and energy resolution
  lag 12, NEO-2-QL lies within 4 % of `dk_ntv` at the same kappa_c, both with
  and without the sources.
- **The sources.** Together they are the parallel streaming of
  g = -f_10^b delta B/B plus a remainder -i n Omega g/v that the local
  ordering drops, with Omega the local toroidal drift frequency of the
  kernel's precession term.
  - f_10^b = -2 xi/(b kappa v q) is the banana part of f_10, with xi the
    pitch, b = B/B0 and kappa the streaming constant of the Boozer line.
  - The remainder is first order in Delta s, like the shear term.
  - Adding +i n Omega g/v to the sources in a build kept off main, with g
    from the banana part alone, removes 84 % of their effect at
    kappa_c = 1e-3, 1e-4 and 1e-5.
  - With g also carrying the passing part h of f_10,
    g_h = (1 - xi^2)/(2 xi b) (delta B/B0) d_xi h for passing xi, the torque
    with both sources at kappa_c = 1e-4 is -0.1884 N m, the value without
    them. The sources therefore add nothing but the dropped term.

The finite-orbit-width kernel (`orbit_width`: canonical Maxwellian, exact
orbits, delta B on the orbit, no sources) gives about half of the thin-orbit
torque. The error estimate is relative.

| kappa_c [1/m] | 1e-3 | 3e-4 | 1e-4 | 1e-5 |
|---|---|---|---|---|
| dT/ds [N m], `orbit_width` | -0.117 | -0.109 | -0.104 | -0.100 |
| largest relative mesh error estimate | 2e-4 | 3e-4 | 8e-4 | 5e-3 |
| dT/ds [N m], `dk_ntv` without sources | -0.198 | | -0.188 | -0.186 |

## Variables and operator

- Space: surface psi_0, theta any poloidal angle provided by D7, alpha from
  (3). Per n: f_n(theta, lambda, x, sigma) exp(i n alpha) with twisted
  periodicity f_n(theta + 2 pi) = exp(2 pi i n q) f_n(theta).
- Velocity: x = v/v_th, lambda = v_perp^2/(v^2 B) (NEO-2's eta),
  sigma = sign v_par. lambda is conserved along the line, so every layer to
  be resolved (trapped-passing boundary lambda_c = 1/B_max, precession
  reversal lambda_r(x), bounce resonances) is a fixed lambda-line. The price
  is the curved accessible domain {lambda B(theta) <= 1}.

Operator per harmonic, with the mode frequency carried from the start:

    L_n f = sigma v |xi| b.grad theta d_theta f + i (n omega_alpha - omega) f - C(f),
    omega_alpha = omega_E + v_d.grad alpha,   |xi| = sqrt(1 - lambda B).        (4)

omega_E = v_E.grad alpha is rigid in psi. For n = 0 the second term vanishes
and (4) is the standard neoclassical problem. The Lorentz operator in lambda,
with the measure B dlambda/|xi| per sigma, is

    C_L f = (2 nu_D |xi|/B) d_lambda (lambda |xi| d_lambda f),
    int g C_L f (B/|xi|) dlambda = -2 nu_D int lambda |xi| d_lambda g d_lambda f dlambda,   (5)

symmetric and negative semi-definite, degenerate at lambda = 0 and at the
reflection curve. The weak form (5) is discretised, so null space and
dissipation hold by construction (bracket form, [collisions.md](collisions.md)).
At one point of the field line (`src/continuum/dk_pitch.f90`) elements bounded
by lambda levels carry continuous bases polynomial in t = sqrt(1/B - lambda)
for each sigma, joined at the reflection node. Both parities of P_l(xi) with
l <= p are then exact and the null space is the constants. The first mode
outside the space converges like h^(2p) (test `dk_pitch_lorentz_operator`). A
basis polynomial in lambda reaches only first order for odd l, because
sqrt(1 - lambda B) is odd in t.

Drifts: v_d.grad psi only in the drive. v_d.grad alpha (grad-B, finite-beta
curvature, shear term) is local in the operator, not bounce-averaged (as
NEO-2-QL `isw_calc_magdrift`). All drift leaves come from FortSym in `gen/`,
shared by operator, frequency placer and tracing.

## Discretisation

Pitch and theta: discontinuous Galerkin of order p = 2-4 on the curved domain
{lambda B(theta) <= 1}, upwind flux in theta per sigma, SIPG for the lambda
diffusion of (5). Anisotropic layers (thin in lambda, long in theta) are
placed a priori at lambda_c (width ~ sqrt(nu)), at lambda_r(x) and at
bounce-resonance lines predicted by bounce integrals of the same drift leaves,
and refined a posteriori by dual-weighted residuals for the torque and D_ij
functionals. NEO-2 refines only at collisional boundaries, never at the
reversal layer. That is the cause of its superbanana-plateau failure (DK1
below).

Energy: nodal GLL elements in x on [0, x_max] (pattern
`src/pairs/radial_dvr.f90`), shared with the collision laboratory speed grid.
The drift term is then diagonal in x. Sonine/Laguerre stays as the field-part
projection basis.

DG/SIPG and GLL are adopted only if DK1 shows they beat a simpler scheme at
equal accuracy. DK1 therefore also runs one simpler reference discretisation
on the same problem, either conservative finite volumes on lambda levels
(NEO-2-like) or Legendre in xi = v_par/v (SFINCS/MONKES-like,
[Landreman et al. 2014](https://doi.org/10.1063/1.4870077),
[Escoto et al. 2024](https://doi.org/10.1088/1741-4326/ad3fc9)). If the
simpler scheme reaches the gate at comparable cost, it is kept and DG is
dropped.

### Legendre reference (`dk_mono`)

`src/continuum/dk_mono.f90` solves the axisymmetric n = 0 Lorentz problem:
Legendre polynomials in xi, Fourier collocation in theta, block elimination
in l, and the density null space bordered by a source multiplier. References
derived independently by averaging the same equation (tests `dk_mono_*`):
collisionless D33 and D31 give the passing and trapped fractions, banana
D11/nu, Pfirsch-Schlueter D11/nu and the plateau value. D31 = -D13 and the
border multiplier vanishes. The finite-collisionality correction of the
banana limits scales like sqrt(nu*). The cost of the low-collisionality end is
in theta, not in xi: theta resolution grows as nu* falls because the
trapped-passing layer moves in theta. That is the case DG on lambda levels
has to beat.

NEO-2-PAR in Lorentz mode on libneo's tok02 file is the external reference
(test `dk_mono_neo2_tok02`), with nu* = nu R/(iota v), NEO-2's collpar per cm
equal to 2 nu_D/v, NEO-2's conductivity ratio gamma_E = (pi/4) 3 nu D33/<b^2>
and the normalisation-free ratio D13 D31/(D11 D33).

The solver is factorised once (`mono_factor`: LU of each Schur block S_l and
Y_l = S_l^-1 Lo_l, and the bordered l = 0 block). Every further right-hand
side reuses it (`mono_solve`). Derivatives of D_ij with respect to nu, kappa
and the field shape b(theta) follow the implicit rule A dg = ds - dA g
through the same factors, with leaf tangents from the FortSym JVP of
`gen_dk_mono` (test `dk_mono_jvp`). Each coefficient has two indicators in
the sense of [certification.md](certification.md), not bounds: the
discretisation indicator compares with doubled theta and Legendre resolution
(b resampled by its trigonometric interpolant), and the algebraic indicator
is the functional of one solve with the true residual (test
`dk_mono_estimate`).

Data layout for batched or GPU execution: the blocks are dense, contiguous
n_theta x n_theta arrays indexed by l, and the factorisation is a sequence of
small dense LU and triangular solves per l. Energy nodes, species and toroidal
harmonics give independent block systems of the same shape, solved as one
batch. The full operator uses this on a [GPU](#a-surface-on-the-gpu).

### Orbit-class spectral elements (`dk_hp`)

`src/continuum/dk_hp.f90` solves the same axisymmetric n = 0 equation on a
mesh of the (theta, xi) cylinder whose rows follow the conserved pitch
lambda = (1 - xi^2)/b. Passing rows are levels of lambda, trapped rows are
scaled separatrices zeta xi_c(theta), and the separatrix lambda_c = 1/b_max is
a mesh line. Columns start and end at the X point theta_x of b_max, where the
trapped elements collapse and their nodes form one unknown. Rows are graded
geometrically towards the separatrix, columns towards theta_x. Elements carry
tensor Lagrange polynomials of degree p on Gauss-Lobatto nodes, continuous
across elements. Reflection points need no treatment in (theta, xi). In the
measure dtheta dxi/(b b.grad theta) streaming is the bracket with the stream
function -lambda/2. With its nodal interpolant the bracket form is polynomial
and integrated exactly, so it is skew and constants are exact left and right
null vectors. The system is factorised by FortSparse's supernodal LU. The
density null space is removed by pinning one unknown and projecting, since a
dense border row defeats the fill-reducing ordering. A dual-weighted-residual
indicator weights the residual of the solution in degree p + 1 with the
adjoint of that degree (an indicator, not a bound) and drives bisection of
rows and columns.

References (tests `dk_hp_*`): `dk_mono` where both converge, with
exponential convergence in p. D31 + D13 = 0. Richardson extrapolation from
nu ~ 1e-6 to the collisionless fractions f_c and 1 - f_c and the banana
D11/nu. Pfirsch-Schlueter D11/nu at large nu, where rounding amplified by the
conditioning of the collision-dominated system limits accuracy. After
refinement the DWR effectivity drops well below one: enrichment by one degree
misses error in layers that neither degree resolves. The adaptive loop, which
repeats the degree p + 1 solve at every step, is slower than an a priori
graded mesh of the same accuracy. From nu ~ 1e-5 the elements reach a given
D31 accuracy faster and with far less memory than the Legendre reference.

### NTV harmonic with the Legendre reference (`dk_ntv`)

`src/continuum/dk_ntv.f90` solves one toroidal harmonic n of the local
Lorentz equation with the streaming shift -i n q, the grad-B precession
Omega = omega_E + pre lambda (cos theta - offset) and the drive lambda S,
whose bounce average is the stage-1 bounce reference. (1 - xi^2) couples l to
l +- 2, so pairs (2j, 2j + 1) form blocks of size 2 n_theta, eliminated as
for n = 0. The nu, omega_E and amplitude sensitivities share one
coefficient-space torque adjoint through the same factors, so their cost does
not grow with the number of amplitudes. The dense Schur products use BLAS.
Kernel timing inputs are in [benchmarks/ntv](../benchmarks/ntv). Derivatives in nu,
omega_E, every perturbation amplitude c_m and along (eps, k, offset, c_J) use
operator and drive tangents from the FortSym JVP of the pointwise leaves
(tests `dk_ntv_jvp`, `dk_ntv_tangents`).

The stage-1 frozen circular field (n = 3, full |B| spectrum) is scored
against the full-phase reference (all trapped bounce harmonics plus passing).
The scored ratios lie about 4 to 5 % below one at nu_eff/omega_gradB = 0.006,
with a deficit that falls with collisionality. The `dk_hp` scan below shows
the same slow approach in the bounce-averaged equation itself. In the 1/nu
regime with the drift off, the torque stays finite down to omega_E = 0.

Model differences to NEO-2-QL, each a switch of `dk_ntv`. The defaults are
NEO-2-QL's weight and streaming, so the stage-1 bounce reference sets
`weight = NTV_WEIGHT_MU` and `boozer_stream = .false.` explicitly:

- drift and drive weight (1 + xi^2)/b instead of lambda;
- curvature drift c_J xi^2 of the toroidal current,
  c_J = 2 B0 I'/(G q eps');
- b.grad theta = k b with the flux measure of Boozer angles.

NEO-2-QL also solves two source terms of Kasilov et al. (2014), Eq. (61):
the rest of the perturbed radial drift beyond the toroidal-derivative drive
(`source_dpar`), and the perturbed mirror and collision operators acting on
the axisymmetric solution f_10 (`source_dlf10`, f_10 from `ntv_f10`). The two
partly cancel. Torques are energy sums with node weights
wx (F1 + (x - 5/2) F2). NEO-2's pitch grid cannot be refined past
eta_part_trapped = 140 at eps = 0.01, where its iteration diverges, so that
row has no converged NEO-2 value. On some eps the switch defects exceed the code-to-code
difference, so the stage-1 model and NEO-2's differ by more than the codes do.

### NTV harmonic with orbit-class elements

`hp_ntv_kernel` solves the same stage-1 harmonic with `dk_hp`. In the measure
dtheta dxi/(b b.grad theta) the streaming bracket is unchanged, and the shift
-i n q xi k, the precession and the drive lambda S/v enter as local terms of a
complex system. References (tests `dk_hp_ntv_*`): `dk_ntv`, the rapid-rotation
limit, the 1/nu bounce limit of R nu, and the superbanana-plateau limit
pi lambda_r^2 |S_b|^2/|n Omega_b'| of the bounce-averaged equation.

Collisionality scans against the bounce-averaged equation, solved
numerically for every nu (g = 0 at the separatrix):

- With precession and omega_E = 0 the approach to the plateau is slow and
  non-monotonic in the bounce-averaged equation itself, overshooting near
  nu ~ 3e-8 before converging. The full kernels differ from the bounce
  average by its O(n Omega/omega_b) defect.
- Below nu ~ 1e-8 scaled-separatrix trapped rows do not resolve the resonant
  layer at the reversal level lambda_r, which they cross. Trapped rows on
  levels of lambda are needed there.
- With E x B rotation and no precession the response leaves the 1/nu branch
  near nu/eps ~ n omega_E and then decreases with nu with a local slope
  between 0.6 and 0.8. A pure sqrt(nu) asymptote is not reached, so the
  bounce-averaged equation, not a closed nu-sqrt(nu) formula, is the
  amplitude reference.
- At small omega_E and very low nu the elements rise above the bounce
  average, consistent with bounce-resonant particles near the separatrix,
  which the bounce average omits. A check against NEO-RT is open.

Factorisation: the supernodal LU rejects factors with pivot growth above 1e6
and refactors with the scalar LU. Row and column equilibration of the complex
system reduces that fallback. The gate is a FortSparse setting.

### Energy grid and collision operator (`dk_collop`)

`src/continuum/dk_collop.f90`: each species has the speed x = v/v_ta on
continuous GLL elements of degree at least 2 on [0, x_max], and the
perturbation is f_a = F_a h_a P_l(xi) with h_a in that space, so 1, x and x^2
are represented exactly. The operator is stored per Legendre degree as the
Galerkin matrix of int phi_i P_l C[f] d^3v (rows: species and node, columns:
partner species and node). Pitch-angle scattering, energy scattering and, for
unequal temperatures, the thermal exchange term come from FortSym leaves
(`gen/gen_dk_collop.f90`, with a series for the Chandrasekhar function below
argument 1), integrated by composite Gauss-Legendre rules converged to
rounding. Streaming stays diagonal in the nodes through the lumped GLL mass.
Krook (-nu_K f) is a parity switch.

Field-particle part of self-collisions (model `COLLOP_FULL`): since
(grad grad G).v = grad(v G' - G), the flux of C(F_a, f_b) is F_a times the
gradient of a potential Psi P_l built from the Rosenbluth potentials of f_b,
and the operator is assembled in that weak form,

    (g', Psi') + l(l+1) g Psi/v^2,

with the potentials from the Legendre expansions of 1/|v - v'| and |v - v'|
(kernels from `gen_dk_collop`) by quadrature split at the kink and graded
towards it and towards the origin. Every basis function is integrated over
[0, oo) with the last element continued polynomially, so that the invariants
hold independently of x_max. Density is conserved identically. The
temperature tangent of the field-particle part includes the boundary term of
the moving split point y = v/v_tb, where the derivative of the kernel jumps.

The primal field-particle assembly evaluates two scaled moment sweeps, below
and above each target speed, from the two separable powers of the same
Rosenbluth kernel, instead of repeating the source integral at every target.
FortSym derives their coefficients and the value, JVP and VJP leaves.
Quadrature and basis tables are shared between Legendre degrees, which run in
parallel with OpenMP. The stored Galerkin matrices are quadratic in the
energy nodes. Derivative directions that leave the thermal-speed ratio
unchanged reuse the moment sweeps. Directions that change it use the direct
kernel integration and its moving-boundary term. Test-particle quadrature
sums accumulate in `real128` before conversion to `real64`, because large
self-collision contributions cancel in the much smaller electron-ion heat
exchange.

Invariants and references (tests `dk_collop_*`):

- equal temperatures: Maxwellian null vector, density conservation, symmetric
  and dissipative matrix;
- deflection, parallel-diffusion and flux rates against Rosenbluth potentials
  of the Maxwellian by quadrature (`rosenbluth_reference`);
- momentum and heat from a reservoir against the closed Maxwellian friction
  and temperature-exchange rates, including T_i/T_e != 1;
- self-collisions: density, momentum and energy are left null vectors, null
  spaces of l = 0 and l = 1 of dimensions 2 and 1, symmetric and dissipative
  for every l (`dk_collop_self_adjoint`);
- two species: density of each species, total momentum and total energy are
  left null vectors, null spaces of l = 0 and l = 1 of dimensions 3 and 1,
  friction and linearised heat exchange between drifting or heated
  Maxwellians against the closed rates (`dk_collop_exchange_pair`);
- NEO-2 matrix elements of a device run (`dk_collop_neo2_matrix`, data in
  `MILCA_DATA_DIR`);
- temperature and density tangents against centred differences.

These remain diagnostic oracles. The assembly supplies no rigorous continuous
error bound.

Collision ladder (one `apply`/`jvp`/`diag_block` interface per spatial point,
field parts as low-rank updates inside the Krylov matvec, never by Richardson
iteration):

| Increment | Operator | Role |
|---|---|---|
| DK1-DK2 | Lorentz (pitch-angle scattering) | numerics gate, regime ladder |
| DK3 | full linearised Landau, several species | NEO-2 parity target and production default, invariants by construction |
| DK3 | Sugama model operator ([Sugama, Watanabe, Nunami 2009](https://doi.org/10.1063/1.3257907), metadata unverified) | cheaper reduction with measured defect |
| parity | linearised relativistic operator (Braams–Karney and Beliaev–Budker levels, as NEO-2 `isw_relativistic`) | ECCD and hot electrons, nonrelativistic Landau is its limit |
| parity runs only | Krook (incl. PENTRC's harmonic rate) | MARS-K/PENTRC matching, never a default |

The energy space must contain $1$ and $x^2$ (GLL degree at least 2). NEO-2's
order-2 B-spline (hat) basis does not, so its discrete operator conserves
energy only to the discretisation error, and constraints imposed on such a
basis hide the error instead of removing it. Every operator is cross-checked
against the richer model above it. Conservation defects are measured with
the solver's moment functionals. Lorentz rows are reservoirs and are not
corrected.

## Solver

The DK problem is linear. Complex FGMRES with right preconditioning:

- Level 1: streaming, drift and Lorentz are block diagonal in nodal x. One
  sparse direct factorisation of the 2D (theta, lambda, sigma) system per
  energy node, batched and reused across right-hand sides (3 drives x
  species x n), instead of one 3D LU. Krylov carries energy scattering and
  the field part.
- Level 2: bounce-averaged coarse level. In the 1/nu limit the trapped
  solution is bounce-constant at leading order. The coarse space is the
  bounce-averaged equation per well (1D in lambda, Lorentz plus
  i n Omega_alpha). Target: iteration counts uniform in nu and in omega_E
  down to 0. Bounce-averaged models (Shaing, PENTRC-type) appear only here,
  as a preconditioner, not as a solver path.
- Null spaces by explicit constraints: the n = 0 density and energy null
  directions by bordering (<int f> = 0, <int x^2 f> = 0 with source
  multipliers), not by regularisation. For n != 0 at omega_E -> 0 the trapped
  near-null space (bounce-constant functions) is controlled by the coarse
  level with the passing-boundary condition. Invertibility of the
  bounce-averaged Lorentz problem with that condition is to be demonstrated
  in DK1.

Newton enters only for the ambipolar E_r root and torque-balance coupling,
with exact tangents through the same factorisations. Adjoints for torque,
D_ij and bootstrap reuse them (A^dagger = -T + D).

## Energy-coupled NTV kernel

`ntv_energy_coefficients` solves the NTV kernel with the linearised collision
operator of `dk_collop` instead of monoenergetic pitch-angle scattering. The
speed direction uses the element basis of `dk_collop` without its x = 0 node
(h = 0 there, exact for l >= 1 and of zero weight for l = 0). Streaming,
rotation, precession and pitch-angle scattering are lumped at the nodes, as
the mass of a spectral-element method. Energy scattering and the
field-particle part keep their Galerkin matrices, which couple the nodes and,
through the field-particle part, the species. f_10 comes from the same
operator at n = 0, with the theta average of each node's degree-0 part
constrained to zero, and enters through the mirror and collision sources of
the kernel. GMRES is right-preconditioned with one dense factorisation of all
nodes and species for the two lowest Legendre pair blocks and pair-block
factorisations per node and species above them. `ntv_profile` selects it
with a collision model on its fourth input line.

`milca_dk_hp_energy` (`hp_energy_setup`, `hp_energy_coefficients`) solves the
same equation with the angular discretisation of `dk_hp`, with the Lorentz,
test-particle and full models. Each speed node has its own mesh and
geometry, so that at finite orbit width (`milca_ntv_orbit_geometry`) every
energy has its own orbit classes. All velocity-space couplings act at the
same physical point (theta, xi at the orbit point of psi*). The phase-space
measure m(x, theta, xi) of the orbits enters the speed integral expanded in
the speed basis, sum_p phi_p(x) m_p, which gives the symmetric weak form

    sum_p sum_k' E^(p)(k, k') V_{p,k}^T W_p V_{p,k'} h_k',

E^(p) the energy rows with phi_p inside the speed integral, W_p the weights of
the mass quadrature on the mesh of node p and V_{p,k} the interpolant of node
k at those points (`hp_locate`). The field-particle part uses the pitch
moments of every node on theta lines common to all meshes and loads that
integrate the measure of node p over its own rows, with P_l(xi) of l >= 1
less its mean in that measure along the line. The orbit measure depends on
xi, and without the shift the l >= 1 field terms change the density in
proportion to the orbit width (`test_ntv_orbit_geometry energy_conservation`).
On one mesh and geometry V^T W V is the mass M, and the energy part is the
Legendre kernel's energy rows times M. Density is conserved on any set of
meshes and geometries up to the dropped x = 0 node,
-sum_k' a_0(1, k') <h_k'>_p, because the interpolant reproduces constants at
every point and the field loads of l >= 1 have zero mean. Energy and momentum
are conserved by the full operator in the thin limit, momentum to the
discretisation accuracy of xi on curved rows. At finite width the speed
dependence of the measure leaves defects that fall with the orbit width.
GMRES minimises the residual weighted by the speed mass v_a d3_k. It is
right-preconditioned by a coarse Galerkin correction (per node the low
pitch-theta harmonics, those near the perturbation harmonics and functions of
the stream function) followed by three symmetric block Gauss-Seidel passes
over the speed nodes with sparse factors of the node blocks. The field part
enters only the coarse matrix.

## Axisymmetric Boozer oracle adapter

`milca_ntv_geometry` adapts an axisymmetric Boozer surface to the local
Lorentz kernel through `ntv_line_t`. The circular provider reproduces the
original kernel, including collision-frequency, electric-precession and
perturbation-amplitude tangents and resolution indicators. An imported line
supplies parallel streaming, mirror force, the two magnetic-drift weights,
drive and flux measure from the FortSym definition in
`gen/gen_ntv_boozer.f90`. The adapter keeps the low-beta curvature and
omitted radial covariant-component assumptions of the quasilinear model.

The adapter serves comparisons with external codes. It does not replace the
D7 geometry interface or implement three-dimensional transport. Nonzero
toroidal geometry harmonics, absent coefficients and singular reference flux,
rotational transform or Jacobian are refused. Geometry-direction tangents of
an imported line return `NTV_BAD_INPUT`. The generated pointwise JVP and VJP
remain available. Its resolution differences are indicators, not certified
error bounds.

## Interfaces

- Geometry: one batched D7 kinetic geometry view (DK-pre-1). The DK code
  holds no private geometry. No label (non-nested state) or a surface that is
  not closed means no local DK solve.
- Perturbation: in memory from the L-lane per n, evaluated at the DK
  quadrature points (DK-pre-2): Eulerian delta B_n, xi_n, delta B_L,n,
  kappa.xi_n, optional delta Phi_n and the mode frequency omega. Surfaces
  within the estimated layer width of a rational q = m/n are refused. The
  `.bc` Boozer export exists only to feed oracle codes (NEO-2, NEO-RT).
- Rotation: subsonic only, omega in (4) and in the drive from the start.
- Outputs per surface, species, n: fluxes, <u_par B>, j_bs, L_ij, D_ij^NA,
  T_phi(psi), offset rotation, ambipolar E_r, torque per bounce harmonic for
  oracle comparison, adjoint sensitivities (torque response to delta B_n).
  Self-consistent kinetic feedback into the L-lane uses the same Hermitian
  torque form but is not part of this programme.

## Prerequisites (DK-pre)

These serve other lanes as well and come first.

| Item | Content | Library |
|---|---|---|
| DK-pre-1 | D7 kinetic geometry view: batched B, \|B\|, grad\|B\|, kappa, metric, grad psi, field-line label nu and d_psi nu, q, q', flux-surface averages (coarea, with JVP/VJP) | MILCA (D7), using FortFEM `flux_surface_average` |
| DK-pre-2 | L7 export: xi_n, Lagrangian delta B_L,n, kappa.xi_n in memory, distance to rationals, `.bc` for oracles | MILCA (L-lane) |
| DK-pre-3 | Preconditioned complex (F)GMRES with right preconditioner and many right-hand sides | FortNum |
| DK-pre-4 | DG advection plus SIPG assembly on curved 2D domains | FortFEM |

FortSparse batched factorisations are used as they exist. Gaps found in DK1
are repaired there.

## NEO-2 parity

MILCA covers NEO-2's complete feature set with one operator instead of the
QL/PAR pair: monoenergetic and multispecies transport, bootstrap current,
conductivity and Ware pinch, the generalized Spitzer function for current
drive with the relativistic operator, a fast-ion source (NEO-2's own is an
unfinished stub), quasilinear NTV as a switch set, the radial electric field,
local 3D transport, surface scans and the exports downstream codes read, and
a time-to-accuracy comparison. Implementation starts after the generators
move to the reworked FortSym API. The DK1 stop rule applies.

## Programme and gates

- DK0 theory: local ansatz with shear, reproduction
  of NEO-RT Om_tB with shear on and off, (2) -> (a) drive algebra under
  switch 1. Open: passing branch.
- DK1 numerics gate. Lorentz collisions only.
  1. Axisymmetric neoclassical (n = 0, monoenergetic then Maxwellian
     weighted): bordered null space, D_11, D_31, D_33 against NEO-2 and the
     analytic limits, V0 operator checks.
  2. Stage-1 frozen-field NTV on the circular torus: 1/nu and superbanana
     plateau against the full-spectrum bounce reference
     (|ratio - 1| <= max(0.10, 3 eps), trend intercept
     |a - 1| <= max(0.05, 2 sigma_a), >= 4 gated rows with eps < 0.05).
  3. The claim: beat NEO-2 where it fails. NEO-2's superbanana-plateau error
     grows like eps^-3 at fixed eta levels because the drift-reversal layer
     is not resolved. At omega_E -> 0 with the drift off its flux grows like
     omega_E^-0.8 instead of reaching the 1/nu plateau, and its
     test-particle variant is singular. DK1 passes only if the adaptive pitch
     FEM plus preconditioner (i) pass the SBP gate on the eps ladder where
     NEO-2 fails, (ii) give a finite torque that plateaus as omega_E -> 0
     with nu-uniform and omega_E-uniform iteration counts, and (iii) do so at
     lower unknowns and wall time than NEO-2 eta200 for the same accuracy,
     with the simpler reference discretisation reported alongside.
  4. Stop rule: without a clear advantage in (i)-(iii), the programme stops
     here, before energy scattering, field parts and the vector drive. The
     result is reported as a negative finding.
- DK2 energy grid and test-particle operator, Krook parity switch,
  frequency-based layer placement, DWR estimators. Gates: full stage-1 regime
  ladder, PENTRC Krook parity, NEO-RT collisionless limit.
- DK3 Sugama operator, multispecies, n = 0 standard neoclassics. Gates:
  NEO-2 D_ij/bootstrap/Spitzer, Onsager-Casimir L_ij(B) = eps_i eps_j L_ji(-B)
  from independent solves, L_sym >= 0 and entropy production, NTV with
  momentum conservation against NEO-2-QL. Full linearised Landau only if
  these comparisons require it.
- DK4 vector drive from the L-lane (needs DK-pre-2, L4/L5). Gates: Eulerian
  vs Lagrangian and compressive vs E x B fields from stage 1 (MARS KNTVEUL),
  the (a) switch set against NEO-2-QL fed by the same `.bc`, measured defects
  of the four (a) switches, rational-layer refusal.
- K1 activates option (c) after its derivation and local coefficient/root
  gates above. K2 adds global steady radial transport only after K1 passes,
  with its own derivation, source/boundary and independent comparison gates.
  Islands and kinetic feedback remain outside this programme.

## Verification

- V0 operator: manufactured solutions for DG streaming on the curved domain
  with twisted periodicity (order p + 1), Lorentz eigenfunctions P_l(xi)
  with eigenvalue -nu_D l(l+1)/2, null-space dimension at n = 0,
  conservation defects, FortSym JVP/VJP pairing of the drift leaves.
- V1 stage-1 harness: a MILCA DK run is one more root next to NEO-RT,
  PENTRC, NEO-2 and ARES.
- V2 collisionless limits: NEO-RT superbanana plateau per bounce harmonic,
  shear on/off. POTATO bounds the finite-orbit-width defect of the local
  ansatz.
- V3 structure: Onsager-Casimir symmetry and nonnegative entropy production
  ([adjoints-structure.md](adjoints-structure.md)), momentum conservation
  on/off effect on 1/nu transport and flows.
- Result states follow [certification.md](certification.md): candidate
  through DK3, no certified claim is promised.

## Oracles and comparability

| Code | Model (as read) | Use |
|---|---|---|
| NEO-2 / NEO-2-QL ([Kernbichler et al. 2008](https://doi.org/10.1585/pfr.3.S1061), [Kasilov et al. 2014](https://doi.org/10.1063/1.4894479)) | full linearised collisions, field-line integration, quasilinear in delta\|B\| | n = 0 transport, (a) switch set where its eta ladder converges |
| NEO-RT ([Albert et al. 2016](https://doi.org/10.1063/1.4961084)) | collisionless resonant transport in action-angle form, Om_tB with shear | precession (DK0), SBP and resonance limits |
| POTATO | finite-orbit-width orbits | bound on the local defect |
| PENTRC ([Logan et al. 2013](https://doi.org/10.1063/1.4849395)) | bounce-averaged, Krook | Krook parity |
| MARS-K ([Liu et al. 2008](https://doi.org/10.1063/1.3008045)) | bounce-averaged kinetic delta W, Krook | Lagrangian/Eulerian drive, parity |
| Shaing ([Shaing 2003](https://doi.org/10.1063/1.1567285), [Shaing et al. 2009](https://doi.org/10.1088/0741-3335/51/3/035009)) | asymptotic regime formulas | leading-order limits only |

## Risks and limits

- The ITER benchmark needs DK-pre-2 and the L-lane (L5, L7) first. Until
  then DK runs only on prescribed and frozen fields.
- The local ansatz refuses large n q' Delta_psi_b and perturbative resonant
  layers. K2 admits finite radial orbit width through the global equation,
  not by using a local answer outside its ordering. Islands and non-nested
  regions remain outside this programme.
- The numerics claim may fail: if DG layers plus the coarse level do not beat
  NEO-2 on the SBP and omega_E -> 0 gates, the stop rule applies.
- NEO-RT's residual O(eps) SBP slope (about 2 eps on the stage-1 ladder)
  limits it as a gate tighter than 10 % until explained.
- DG conditioning at the degenerate reflection boundary for p >= 3 is
  untested (NN2's anisotropy floor is the precedent).

## Open questions

- needs review: passing-particle shear term and cut convention (DK0).
- needs review: sign and omega term of the drive (2) and the torque form.
- needs review: invertibility of the bounce-averaged Lorentz problem with
  the passing-boundary condition, and whether the coarse level stays
  nu-uniform once the field part is on.
- needs review: Sugama 2009 operator metadata and equations from the paper
  body before DK3.
