# Gyrokinetics: Vlasov and particle representations (P1j, P1k)

Roadmap items P1j (Eulerian and semi-Lagrangian Vlasov) and P1k (particle in
cell) compute turbulent and Alfvénic fluxes from one gyrokinetic field theory
on MILCA's own equilibria, with and without nested surfaces. The two
representations share the model, the geometry, the field solver, the
gyroaverage, the collisions and the outputs, so each checks the other's
treatment of f.

## Target observables

| Symbol | Observable |
|---|---|
| gamma(k), omega(k) | linear growth rate and frequency, flux tube or global eigenmode |
| Q_s, Gamma_s, Pi | time-averaged heat, particle and momentum flux of species s, with statistical error |
| phi_ZF(t) | zonal-flow residual and geodesic acoustic mode (GAM) frequency |
| d(observable)/d(p) | sensitivities to equilibrium shape, profiles and coil parameters p |

Every number carries its discretisation error, and every time average its
statistical error from the autocorrelation time.

## Model

Gyrocentre phase space Z = (X, p_par, mu, theta) for species s with charge
q_s, mass m_s and gyroradius vector rho. Fields: electrostatic potential phi
and parallel vector potential A_par. Background field B_0 = curl A_0 from the
MILCA equilibrium, b = B_0/B_0, with B*_par = B_0 + (p_par/q_s) b.curl b, phase-space
measure dZ = dX dW and dW = B*_par dp_par dmu dtheta/m_s. The low-frequency electromagnetic field
theory in the long-wavelength ordering of Sugama [1] and Bottino and
Sonnendrücker [3] has the action

```
S = sum_s int dt dZ f_s [ (q_s A_0 + p_par b).dX/dt + (m_s mu/q_s) dtheta/dt - H_s ]
    + int dt dV [ eps_perp |grad_perp phi|^2/2 - |grad_perp A_par|^2/(2 mu_0) ],              (1)
H_s = (p_par - q_s <A_par>)^2/(2 m_s) + mu B_0 + q_s <phi>,                                   (2)
eps_perp = sum_s m_s n_s0/B_0^2,                                                               (3)
```

with `<.>` the gyroaverage at fixed gyrocentre. Variation of (1) gives the
gyrocentre equations of motion and the field equations

```
-div(eps_perp grad_perp phi) = sum_s q_s int dW <delta(X + rho - x)> f_s,                      (4)
-div(grad_perp A_par)/mu_0 + sum_s (q_s^2/m_s) n_s0 A_par
    = sum_s q_s int dW (p_par/m_s) <delta(X + rho - x)> f_s,                                   (5)
```

(4) is quasineutrality with linearised polarisation, (5) parallel Ampère in
the p_par (Hamiltonian) formulation, whose second term on the left is the skin
term, with n_s0 the background density. The action has the Noether energy

```
E = sum_s int dZ f_s ((p_par - q_s <A_par>)^2/(2 m_s) + mu B_0)
    + int dV [eps_perp |grad_perp phi|^2/2 + |grad_perp A_par|^2/(2 mu_0)].                   (6)
```

With p_par = m_s v_par + q_s <A_par>, (1) becomes the same action in the
v_par (symplectic) variables: q_s A_0 + p_par b is replaced by
q_s (A_0 + <A_par> b) + m_s v_par b, H_s by m_s v_par^2/2 + mu B_0 + q_s <phi>,
and the first term of (6) by m_s v_par^2/2. Every discretisation below starts
from a discrete version of (1) in one of the two variable sets. With a
variational time integrator (6) is conserved to the integrator's order, and
the ledger is a test. IMEX steps, Padé gyroaverages and filters break the
variational structure, and their energy defect is reported per run.

**Representation of f.** The equations are full-f. Global delta-f is the same
model with a control variate f_s = f_s0 + delta f_s, with f_s0 fixed in time
and approximately stationary in the unperturbed problem:

- in axisymmetry, a canonical Maxwellian f_s0(P_phi, E, mu) [5];
- in 3D, where P_phi is not conserved, the neoclassical solution of the
  drift-kinetic equation from P1a and P1d on the same equilibrium, stationary
  to first order in the normalised gyroradius rho* and with collisions.

The control variate changes the estimator's noise, not the model. The flux
tube is the local limit rho* -> 0 with gradient-driven delta-f, a different
model, and its results are labelled so.

**Electromagnetic cancellation.** In the p_par formulation both sides of (5)
contain the large term sum_s (q_s^2/m_s) n_s A_par, which a particle
estimate of the right-hand side does not cancel exactly. Particles use mixed
variables with the pullback, A_par = A_par^s + A_par^h. Its symplectic part
A_par^s evolves by the ideal Ohm's law and is moved into the coordinates at
every step [4, 14]. The Vlasov representation uses the v_par variables
with the induction term dA_par/dt solved implicitly with streaming. Both report the same physical f and fields.

## Approaches and choices

Each row lists the historical options with their published origin, their
weakness that the MILCA choice addresses, and that choice. Abbreviations:
FCI flux-coordinate independent (field-aligned interpolation between
cylindrical planes), FEEC finite-element exterior calculus (discrete de Rham
spaces), IMEX implicit-explicit time stepping, SOL scrape-off layer. A choice marked "measured" is decided by cost at matched
accuracy on the named gate, not in advance.

| Decision | Options in published codes | Weakness addressed | MILCA |
|---|---|---|---|
| Field theory | equations of motion and field equations derived separately; variational field theory [1, 2] | equations derived separately need not conserve an energy | discrete action (1), energy (6) conserved by the variational integrator |
| Geometry | flux tube (GENE [6], GX [9], stella [8]); global flux coordinates (ORB5 [3], GYSELA [11], GENE-3D); field-aligned FCI on cylindrical planes (GENE-X [7]) | flux tube misses profile and global effects, flux coordinates fail at the axis and separatrix | one field-aligned discretisation on the MILCA mesh: flux-coordinate tensor grid with polar regularity at the axis where surfaces exist, FCI where they do not (P1i regions); flux tube as its local limit |
| Perpendicular fields | Fourier (GENE, GX); B-splines (ORB5); finite differences (GENE-X) | Fourier needs periodicity, finite differences lose the discrete de Rham structure | FortFEM B-spline FEEC space for phi and A_par, Fourier in the binormal angle where periodic; flux tube pure Fourier |
| Velocity space | (v_par, mu) grid (GENE, GYSELA); Hermite-Laguerre moments (GX) | grids resolve fine structure at high cost, moments lose it | measured on GK1: Hermite-Laguerre (shares its basis with the gyromoment ladder of [moment models](moment-models.md)) against a (v_par, mu) spectral-element grid for resonant fine structure |
| Time integration | explicit Runge-Kutta (GENE); implicit parallel streaming, explicit nonlinearity (stella [8]); semi-Lagrangian splitting (GYSELA) | explicit steps are limited by electron transit and the shear-Alfvén wave | IMEX: streaming, induction and electron inertia implicit, E x B nonlinearity explicit; Hamiltonian splitting where it keeps (6) exact; semi-Lagrangian streaming as a measured option for global full-f |
| Gyroaverage | J_0(k_perp rho) in Fourier space; Padé; N-point ring quadrature | Padé is wrong at k_perp rho > 1, fixed ring points alias | exact J_0 in the flux tube; ring quadrature with N(mu) adaptive to k_perp rho in global runs; Padé only as a measured, declared model change |
| PIC noise | Fourier filter, Krook damping, coarse graining, control variates [3, 13] | filters and Krook damping change the physics | control variate f_s0 as above, quasi-Monte Carlo (Sobol) loading, field-aligned Fourier filter as a declared part of the model; signal-to-noise and entropy budget reported per run |
| Deposition | B-spline shapes (ORB5); charge-conserving FEEC (GEMPIC [15, 16]) | shape functions without the gather transpose lose charge and energy consistency | FEEC deposition as the transpose of the gather, so deposition and gather are adjoint |
| Collisions | linearised Landau, Sugama, Lenard-Bernstein/Dougherty | model operators break conservation or the H-theorem | the operators of [collisions](collisions.md), shared with drift kinetics |
| Drive | gradient-driven delta-f; flux-driven full-f with sources (GYSELA, GENE-X) | gradient-driven delta-f cannot evolve profiles | both: gradient-driven local delta-f for flux tube and linear gates, flux-driven full-f for global transport |
| Edge | sheath boundary and full-f in the SOL (GENE-X, Gkeyll) | core codes stop at the separatrix | after the core gates, through the P1i region interfaces |

## Dimensions without penalty

The operators are written once over (x_1, x_2, x_3, v_par, mu). A reduction
is a compile-time specialisation of the same generated kernels, never a
runtime branch in a kernel:

| Variant | Reduction |
|---|---|
| 1D, 2D slab | no curvature, constant B, one or two periodic directions |
| flux tube | local limit: Fourier in the radial and binormal directions, twist-and-shift parallel boundary |
| full surface | one surface, all field lines of a 3D equilibrium |
| axisymmetric global | one toroidal mode or a mode set per run |
| 3D global | one field period or the whole device |

Gate D0: each reduced variant runs at most 1.05 times the time per step of a
kernel generated only for that reduction, at the same precision, with the
same results to rounding.

## GPU and precision

Kernels whose measured speedup potential justifies it keep their state on the
device. Markers are tiles of structures of arrays (AoSoA)
sorted by cell. The Vlasov
state is 5D blocks with the velocity index innermost, as in
[numerics](numerics.md). Kernels are FortSym leaves emitted by FortGen for
CUDA and Metal and launched through a thin C layer, with one device-array,
stream and launch layer in FortNum and `fortad.op.v2` (device pointers and
stream) as the operation interface. The two test GPUs fix the precision design:

- the sCluster RTX PRO 6000 (Blackwell) runs FP64 at a small fraction of its
  FP32 rate;
- the Apple M3 Ultra GPU has no FP64.

Kernels therefore run in FP32 with FP64 or compensated accumulation where the
error budget needs it, and solvers use mixed-precision iterative refinement.
Each precision choice is measured against the FP64 CPU reference on the gate
that uses it.

## Derivatives

Every run is an operation with value, Jacobian-vector (JVP) and
vector-Jacobian (VJP) entry points of the
`fortad.op` contract ([differentiability](differentiability.md)), device
pointers and stream, exposed as `milca.jax`, `milca.torch` and `milca.warp`
packages (Warp is NVIDIA's Python GPU kernel framework) and as ISO_C. The well-posedness of a derivative depends on the
observable:

- **linear gamma and omega:** adjoint of the eigenproblem;
- **quasilinear fluxes:** adjoint of the linear solve plus the saturation rule;
- **time-averaged nonlinear fluxes:** chaotic, so the plain adjoint grows
  exponentially with the averaging time. Ensemble-averaged shadowing or
  linear-response estimators are the candidates. This is open research, and
  gate GK7 decides by agreement with finite differences of long ensemble
  averages.

PIC derivatives are pathwise in the marker trajectories. Their variance
with and without the control variate is open and measured in GK7.

## Ladder

Each rung runs first in its smallest variant, on the group's Apple M3 Ultra (CPU FP64
reference and Metal), then on one sCluster GPU, and moves to the next rung only when
every gate of the current one has passed. V and P are the Vlasov and PIC
representations, and both pass each rung.

| Rung | Case | Passed when |
|---|---|---|
| GK0 | slab: ion-acoustic Landau damping, slab ion-temperature-gradient (ITG) mode, kinetic Alfvén wave | gamma and omega equal the root of the local dispersion relation, built on the plasma dispersion function Z of [vlasov response](../src/continuum/vlasov_response.f90), to relative 1e-6 (V) and within the statistical error (P); energy (6) conserved at the observed order of the integrator |
| GK1 | flux tube, linear: Cyclone base case [12], Rosenbluth-Hinton zonal residual, GAM; electromagnetic beta scan to the kinetic ballooning mode (KBM) | gamma and omega within relative 1e-3 of GX on the same geometry; residual and GAM frequency within 1e-3 of their analytic forms; D0 |
| GK2 | flux tube, nonlinear: Cyclone base case and its Dimits shift [12] | Q_i within the statistical error of GX; time to that error below GX |
| GK3 | stellarator flux tube on MILCA's W7-X equilibrium | gamma, omega and Q_i within relative 1e-3 of GX on the same flux tube and within the spread of the published stella and GENE results [17] |
| GK4 | global, linear: the toroidal Alfvén eigenmode (TAE) benchmark of the ITPA energetic-particle group [18], global ITG | frequency and growth rate in the published bands; the same mode as P1h A1 and A2; this rung is the linear part of the P1h A4 gate |
| GK5 | global, nonlinear tokamak, flux-driven | Q_i profile within the statistical error of GENE-X run by us on the same case; time below GENE-X |
| GK6 | global stellarator and equilibria with islands and an edge (P1i regions) | as GK5 on the same field |
| GK7 | derivatives | gradients of GK1 gamma within relative 1e-6 and of GK2 Q_i within their statistical error of central finite differences |

**GK0 status.** The electrostatic slab with adiabatic electrons in the
Vlasov representation ([gk_slab.f90](../src/continuum/gk_slab.f90), CTest
`gk_slab_itg`): the gyrocentre distribution on Gauss-Hermite nodes in
`v_par` and Gauss-Laguerre nodes in `v_perp^2/2`, with `J0` at the nodes.

| case | parameters | result |
|---|---|---|
| slab ITG | `k_par = 0.01`, `b = 0.1`, `omega_star = 0.1`, `eta = 5`, `tau = 1` (`rho_i`, `v_t/rho_i`) | most unstable eigenvalue against the dispersion root: 2.2e-7, 4.2e-11, 9.6e-15 for 32, 64, 128 Hermite nodes |
| ion-acoustic Landau damping | `k_par = 1`, `b = 0`, `tau = 10` | the damped root from the initial-value response by linear prediction on four samples, before the Hermite recurrence: 3.1e-7 at `t = 6`, 2.6e-14 at `t = 14` |

| kinetic Alfvén wave, kinetic ions and electrons, `A_par` from Ampère's law ([gk_slab_em.f90](../src/continuum/gk_slab_em.f90), CTest `gk_slab_kaw`, slow) | `k_par = 0.1`, `k_perp = 0.5`, `beta_i = 0.1`, `m_e/m_i = 0.01` | the damped root of the 2 x 2 dispersion relation in (`phi`, `A`) from linear prediction with four exponentials on the exact response: 8.5e-8 at `t = 40`, 5.0e-9 at `t = 52` |

The mass ratio keeps the electron Hermite recurrence `2 pi/(k_par dv_e)`
beyond the samples; `beta_i >> m_e/m_i` keeps the kinetic regime.

The particle representation ([gk_slab_pic.f90](../src/continuum/gk_slab_pic.f90),
CTest `gk_slab_pic_itg`) draws delta-f markers from the Maxwellian; each
carries the complex amplitude of the mode along its unperturbed
characteristic. For the slab ITG above, the mean over eight seeds of 2e5
markers is 7.917e-3 + 1.8300e-2 i against the root 7.985e-3 + 1.8369e-2 i,
0.7 and 1.1 standard errors away, with a standard error of 0.4 % of gamma.

Without drive (`omega_star = 0`) the markers conserve the discrete energy
(6), `W = sum_p |a_p|^2/N + (1 + 1/tau - Gamma0) |phi|^2`, exactly in time.
The RK4 defect `|dW|/W` after `t = 20` at `k_par = 1`, `b = 0.1` (CTest
`gk_slab_pic_energy`):

| dt | 0.2 | 0.1 | 0.05 | 0.025 |
|---|---|---|---|---|
| `|dW|/W` | 3.4e-3 | 1.1e-4 | 3.6e-6 | 1.1e-7 |

The observed order is 5.00, that of the RK4 amplitude factor
`1 - (lambda dt)^6/144` per step.

The same run on the M3 Ultra GPU in float32
([gk_slab_pic_metal.f90](../src/continuum/gk_slab_pic_metal.f90), FortNum
built with `FORTNUM_METAL=ON`, CTest `gk_slab_pic_metal`) records each block of
RK4 steps between two `phi` readings before one wait:

| | CPU float64, 8 OpenMP threads | Metal float32 |
|---|---|---|
| mean of eight seeds | 7.91685325e-3 + 1.82996287e-2 i | 7.91685337e-3 + 1.82996296e-2 i |
| largest per-seed difference to the CPU (r, i) | | 5.4e-10, 2.2e-9 |
| wall clock, eight seeds of 2e5 markers to `t = 600` | 17.0 s | 5.5 s |

The per-seed differences lie 3e4 times below the first-order float32 bound
7.2e-5 (rounding of the 1200 steps of the fit window added linearly) and 3e4
times below the standard error.

**GK1 status.** The linear electrostatic flux tube with Boltzmann electrons
([gk_flux_tube.f90](../src/continuum/gk_flux_tube.f90)) evolves
`Q = h/sqrt(F_M)` on Gauss-Hermite nodes in `v_par`, Gauss-Laguerre nodes in
`mu B_min` and a uniform field-line grid, with the `v_par` derivative of the
mirror force taken in the span of the Hermite functions, which is skew in the
quadrature norm. Its periodic slab limit reproduces the GK0 ITG root to 2.7e-4
(CTest `gk_tube_slab`). [gk_tube_eik.f90](../app/gk_tube_eik.f90) reads a
GS2/GX `eik.out` geometry with GX's conventions. On GX's linear Cyclone case
with Boltzmann electrons (circular Miller, `q = 1.4`, `s_hat = 0.8`,
`R/L_T = 6.92`, `R/L_n = 2.22`) and the geometry of GX's own Miller module at
`k_y rho = 0.3`:

| resolution change | gamma | omega |
|---|---|---|
| `n_mu` 48 to 64 (`n_v = 24`) | 0.124917 to 0.124921 | 0.216367 to 0.216359 |
| `n_v` 48, 64, 96 (`n_mu = 48`) | 0.125249, 0.125245, 0.125235 | 0.216570, 0.216536, 0.216532 |
| 193 to 385 points in `theta` in `[-3 pi, 3 pi]` | 0.1249172 to 0.1249176 | |
| `t = 100` to `150` | 0.1249172 to 0.1249167 | |

GX's shipped reference (`n_hermite = 48`, `n_laguerre = 16`, 32 points per
`2 pi`) gives 0.125875 and 0.215471 there. The difference comes from GX's
field-line resolution. GX at raised resolution, run by us (GX 3865a53 with a
one-line fix of its shared-memory request for GPUs with 64 KiB, sent to its
authors, one T4 GPU on aCluster, no hypercollisions, `n_hermite = 96`,
`n_laguerre = 32`, collisionless at 32 points `n_hermite = 128`, `n_laguerre
= 48`), against MILCA at `n_v = 96`, `n_mu = 48`:

| GX points per `2 pi` | `nu` | GX `gamma`, range of the last outputs | MILCA `gamma` | relative difference |
|---|---|---|---|---|
| 32 | 0 | 0.125666 | 0.125235 | 3.4e-3 |
| 64 | 0 | 0.125255 to 0.125322 | 0.125235 | 1.6e-4 to 7.0e-4 |
| 32 | 0.01 | 0.125937 | 0.125499 | 3.5e-3 |
| 64 | 0.01 | 0.125526 to 0.125662 | 0.125499 | 2.2e-4 to 1.3e-3 |

MILCA's collisional value is at `n_v = n_mu = 48`, and changes by 2e-6 at
64. GX with 128 points did not settle within its time limit.

Above `k_y rho = 0.5` the collisionless growth rate converges slowly in
velocity space. At `k_y rho = 0.75`, `gamma` is 0.0642, 0.0529, 0.0568 and
0.0411 for (`n_v`, `n_mu`) = (24, 24), (24, 48), (48, 24) and (48, 48), and
stays within 3e-4 from `n_v` 48 to 64. Without FLR it is 0.5128 and
0.5127, and without drifts 0.0476 and 0.0466 at (24, 24) and (48, 48), so the
slow convergence comes from the drift resonance `omega = omega_d(v_par, mu)`,
a curve in velocity space that a collisionless grid resolves only slowly.
Converged comparisons there need collisions in both codes.

The flux tube carries GX's Dougherty operator (Mandell et al., eq. 2.5;
[gk_dougherty.f90](../src/continuum/gk_dougherty.f90)), set by `nu`. It acts
on `Q` as `d_v^2 - v^2/4 + 1/2` in `v_par`, modally, and as
`2 (y Q'' + Q' + Q/2 - y Q/4)` in `y = mu B`, with the `y` derivatives in the
span of the Laguerre functions of the fixed nodes. CTest `gk_dougherty`:
Hermite and Laguerre functions are eigenfunctions to 1e-14, and density,
momentum and energy are conserved to rounding at `B_min` and to 1.2e-10 at
`1.3 B_min`.

The eigenvalues `lambda = -i omega` of the same discrete right-hand side `A`
come without time integration from `gk_tube_eigen` (application:
`gk_tube_eik ... eig NEV STRIDE OFF NU OMEGA GAMMA ...`). With `phi = P g`
from quasineutrality and `h = g + S phi`, `S = J0 sqrt(F_M)`,

```
A g = L h + D phi = L g + U P g,    U phi = L S phi + D phi,
```

where `L` holds streaming, mirror force and drift and `D` the drive. `L`
couples no `mu` nodes, so `L - sigma` is a band matrix in (`v_par`, `z`) of
half-width `2 n_v` for each `mu` node, and `U P` has rank `n_z`. FortNum's
Krylov-Schur iterates on `(A - sigma)^-1`, applied exactly by the band LU of
`L - sigma` and the Woodbury identity with the `n_z x n_z` capacitance matrix
`C = 1 + P (L - sigma)^-1 U`. It returns the eigenvalues nearest the shift
`sigma = -i (OMEGA + i GAMMA)` with residuals `|A x - lambda x|` of the true
operator below 1e-10 of its norm. The band entries are probed from `L`
itself, and a solve check refuses a factor that misses one. Collisions
couple the `mu` nodes, and their eigenvalues come from the Laguerre moments
below. CTest `gk_tube_eigen`:

| case | eigenvalue against | relative difference |
|---|---|---|
| slab of GK0 (`n_z = 16`, `n_v = 32`, `n_mu = 8`) | GK0 dispersion root | 2.3e-3 (upwind `z` error, 2.7e-4 at `n_z = 32`) |
| same | initial value, `t = 1600` | 1.6e-9 |
| Cyclone `cbc32`, `k_y rho = 0.3`, `n_v = 12`, `n_mu = 6` | initial value, `t = 200`; its final `phi` | 1.6e-11; 3.8e-12 |
| same, second mode `omega = 0.1778 + 0.0189 i` | the nearest eigenvalue to a second shift | 9.3e-12 |

On the 193-point Cyclone tube above at `n_v = 96`, `n_mu = 48` the leading
eigenvalue is `0.216532 + 0.125235 i`, equal to the initial-value result in
all six digits, in 3 min on 28 cores of an M3 Ultra.

**Local tokamak equilibrium.** [gk_miller.f90](../src/continuum/gk_miller.f90) gives the field line of a flux surface with elongation, triangularity and
shift, `R = R0(r) + r cos(theta + asin(delta) sin theta)`, `Z = kappa r sin theta`, and a pressure gradient. The shear of the field line
follows from the Grad-Shafranov equation on the surface. Test `gk_miller`: all fields of the circular Cyclone case agree with GX to 5e-5. At an aspect ratio of 1000
`grad x.grad y` is `s theta - alpha sin theta`, `alpha = -2 mu_0 q^2 R p'/B^2`, to 4e-4.
[itg_lines.f90](../src/mhd/itg_lines.f90) gives the same fields for any nested equilibrium.

<a id="field-line-integral"></a>**Integral equation on the line.** [gk_line.f90](../src/continuum/gk_line.f90) gives growth rates, mode structures and quasilinear fluxes of any
number of kinetic species, electrons and trace impurities included. Species `s` has the charge `Z`, density `n` over `n_e`, temperature `T` and mass `m` over the reference.
Its nonadiabatic response `H` at energy `E`, over `T_s`, and pitch `lambda = v_perp^2/(v^2 B)` obeys

```
v_par dH/dl + i (omega_d - omega) H = -i (omega Z/T + omega_T) J0 (phi - v_par A) + C <H>,   (I1)
omega_d = k_y (T/Z) E [2 c xi^2 + g (1 - xi^2)],   xi^2 = 1 - lambda B,               (I2)
omega_T = -k_y [f + t (E - 3/2) + (m v_par/T) (B_ref/B) g_p],                          (I3)
          f = -a dln n/dx,   t = -a dln T/dx,   g_p = -a R dOmega/dx,
sum_s Z n (Z/T phi - int J0 H F_M d^3v) = 0,
(2/beta) k_perp^2 A - sum_s Z n int v_par J0 H F_M d^3v = 0,   beta = 2 mu_0 n_e T_ref/B_ref^2.   (I4)
```

With `compression` the fluctuation of the field strength `S = dB_par/B` takes part as a third field. It adds
`(T/Z) E (1 - xi^2) L S` to `J0 (phi - v_par A)` in (I1), with `L = 2 J1(x)/x` for `J0 = J0(x)`, and obeys the balance of the perpendicular pressure,

```
-(2/beta) B^2 S - sum_s n T int E (1 - xi^2) L H F_M d^3v = 0.                          (I4b)
```

`c` and `g` are the curvature and grad-B drifts per `k_y`, `C` scatters averages `<H>` in pitch. The line is cut into parts of about one turn. An average
covers one pitch cell on one part, for trapped particles in both directions, for passing ones in one. `Omega` is the angular velocity of a toroidal rotation, and
`v_par` and `g_p` are in units of the reference speed. `A = e v_ref A_par/T_ref` is the fluctuation of the field direction, without `beta` it is zero. Dropped:
energy scattering, momentum conservation of collisions, Coriolis and centrifugal force of the rotation. Without `compression`, the default, the
grad-B drift is replaced by the curvature drift, which contains the pressure gradient that the fluctuation of the field strength would cancel.
Test `gk_line` compares the matrix of the three fields with the direct integral over both velocities for a wave along which nothing varies, `gk_line_gradient` its derivatives with differences.

- `E` and `lambda` are constant along an orbit, so (I1) has no mirror force and is solved by an integrating factor. With `u = |v_par|` and
  `a = i (omega_d - omega) dl/u` over a step, `J0 phi` linear in time,

```
H_(k+1) = exp(-a) H_k + (dl/u) [S_k int_0^1 (1 - s) e^(-a (1 - s)) ds + S_(k+1) int_0^1 s e^(-a (1 - s)) ds].   (I5)
```

- A passing particle enters the line with `H = 0`. A trapped one returns after a round with `H = R + P H`, so `H = R/(1 - P)`. This holds in every well of
  `B`, with wells that merge as `lambda` falls.
- A step along the orbit covers `dl` in the time of the step, so its source of `A` is `-v_par A` with `v_par = dl/time`. With the speed of the cell at the point
  instead, points near the ends of a well give entries of (I4) that are too large by up to 1e5.
- The source of the flow contains the exact mean of `v_par^2` over the pitch cell, with the speed at a point as weight. With `v_par = dl/time` instead, the current
  of the electrons left a remainder and modes grew at up to 60 times the sound rate.
- A cell of `lambda` holds the exact share of the Maxwellian, the difference of `xi` between its edges, also at the turning points.
- (I4) becomes `M(omega) phi = 0`, a matrix of the size of the line. Two-sided inverse iteration with the exact `M'` finds a root in 4 to 7 steps.
  A contour integral gives start values for all roots in a region. They need no accuracy and come from fewer pitch cells and energies, in stellarators also from every second point.
  They are refined by falling growth rate. The search ends when the modes asked for grow 1.3 times faster than every start value left.
- An electron that leaves the trapped region keeps its `H` over several turns, since a transit is short against `1/omega`, and returns to a well.
  With `H = 0` for passing particles in `C` the growth rate at `nu = 0.1` was 12 % too low.
- The flux of each species splits into the parts of `omega Z/T`, `f` and `t`: convection, diffusion and thermodiffusion.

- The response of a point to sources behind it is a product of a factor of the point and one of the source, summed over the orbits. Blocks of 16 points take all
  sources outside the block by one matrix product over pitch cells and energies, and follow (I5) step by step inside it.
- Collisions couple the averages of a well to those of the next deeper and the next shallower cell alone. The wells form a tree, which the elimination of
  `1 - <unit> nu C` climbs from the deepest cells to the passing ones at a cost linear in the number of averages. The matrix for two species, collisions and electrostatic
  modes takes 0.03 s with 188 points (W7-X, two turns) and 0.3 s with 834 (LHD at 3.60 m) on one core, 3 and 8 times less than orbit by orbit with a dense closure.

| Test `gk_line` | Reference | Deviation |
|---|---|---|
| uniform `phi`, trapped particles, no drift | `H = (omega Z/T + omega_T) phi/omega` | 2e-15 |
| infinitely frequent collisions | `H = 0` | 1e-10 |
| `M'` with collisions | differences | 3e-7 |
| Cyclone case, Boltzmann electrons, `k_y rho = 0.3` | `gk_tube_eigen` in (`v_par`, `mu`) | 0.3 % (gamma), 0.2 % (omega) |
| kinetic electrons, `k_y rho` = 0.3, 0.4, 0.5 | GX | 2.0, 0.7, 0.6 % (gamma) |
| `M'` with sheared flow `g_p` | differences | as without |
| straight field line, `g_p` alone | integral over the Maxwellian | 1.9e-3 |
| `g_p` with `beta` = 0.002, `k_y rho` = 0.1 | 14 against 28 trapped pitch cells | 0.6 % |
| W7-X at `r/a` = 0.7, `a/L_T` = 4, `a/L_n` = 1, Boltzmann electrons, `k_y rho` = 0.65 to 1.05 | GX on the same 192 points | 0.07 to 0.18 % (complex `omega`) |
| the same line, the two fastest modes with contour integrals on every second point | on all points | 1e-16 |
| particle flux of ions and electrons | equal by (I4) | 3e-16, with `A` 3e-15 |
| kinetic ballooning mode, `beta` = 0.015, `k_y rho` = 0.3, 0.4, 0.5 | GX | 1.1, 0.8, 0.9 % (complex `omega`) |
| maxima of `B` apart by rounding | equal maxima | 2e-8 |
| collisions with 9 wells and `A`: moments of a given field | matrix times this field | 1e-15 |
| the same: current at `z` per `phi` at `z'` | minus density at `z'` per `A` at `z`, both times the volume `1/B` | 0.069, with half and a quarter of the step 0.049 and 0.033 |

- W7-X with kinetic electrons, 384 points, `k_y rho` = 0.4, 0.8, 1.2: 1.3, 1.1 and 1.3 % from GX at `beta` = 1e-4, with 42 trapped and 18 passing cells and 24 energies. The grid of the flux rule (14, 6, 10)
  adds up to 2 %. GX moves by 1 to 2 % from 32 to 64 Hermite moments, and MILCA by up to 1.7 % on a line twice as long.
- Modes as long as the line depend on its ends, where (I5) lets no `H` enter and GX damps an eighth of a periodic line on each side. Without this damping the growth rate of GX at `k_y rho` = 0.35 in
  W7-X rises from 0.080 to 0.101 on one turn, with twice its width it is 0.085. MILCA has 0.082. From `k_y rho` = 0.65 the ends do not matter with Boltzmann electrons.

<a id="derivatives-on-the-line"></a>**Derivatives on the line.** [gk_line_gradient.f90](../src/continuum/gk_line_gradient.f90) gives the derivatives of a root `omega` and of any sum
`W = sum_s (a_s Gamma_s + b_s Q_s)` of the quasilinear fluxes in all inputs `p`: `B`, `|grad y|^2/B^2`, curvature and grad-B drift at every point, step of the
line, `beta`, and density, temperature, `f`, `t`, `nu`, `Z_eff` and `g_p` of every species. With the left vector `psi^T M = 0`,

```
d omega/dp = -psi^T (dM/dp) phi/(psi^T (dM/domega) phi),                                                      (I6)
dW/dp = (dW/dp)_(phi, omega) - mu^T (dM/dp) phi,   mu^T M + nu e^T = dW/dphi,   mu^T (dM/domega) phi = dW/domega.   (I7)
```

`e` picks the point where `phi` is held at 1. `psi^T M phi` is a sum over orbits with the recurrence (I5). Its adjoint `L_j = G_j + exp(-a_(j+1)) L_(j+1)`, with
`G_j` the weight of `H_j` in the sum, runs backwards along the orbit and closes like `H` for trapped particles. Each step then adds
`L_j d(step) (H_(j-1), S_k, S_(k+1))`. The averages `<H>` have adjoints of their own from the transposed closure. The pitch grid is differentiated too.

- Test `gk_line_gradient`: differences of solved roots and fluxes agree within 2e-8 for all inputs but `B` and within 2e-6 for `B`, with trapped particles alone,
  collisions, flow and magnetic fluctuations.
- Cost on 97 points with two species: root 0.046 s, its derivatives in 404 inputs 0.025 s, those of a flux 0.041 s. With collisions 0.12, 0.055 and 0.10 s.
- The share of a pitch cell falls as the root of the distance from its turning point, so single points near one have large derivatives in `B`. Against the
  trend of the growth rate over changes of `B` by 2 %, the derivative deviates by 2 to 4 % for the mirror ratio. For a change `cos 2 theta` it is 30 % too
  high on 32 points per turn, 13 % on 64 and 4 % on 128 (8 pitch cells), while the growth rate itself changes by 0.1 %. Turning points between the grid points are open.

Cyclone case of GX with `m_i/m_e = 3704`, 3 turns, 16 + 8 pitch cells, 12 energies:

| `k_y rho` | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 |
|---|---|---|---|---|---|
| gamma GX | 0.151 | 0.231 | 0.264 | 0.254 | 0.214 |
| gamma MILCA | 0.158 | 0.236 | 0.266 | 0.256 | 0.216 |
| omega GX | 0.135 | 0.236 | 0.352 | 0.468 | 0.574 |
| omega MILCA | 0.118 | 0.223 | 0.343 | 0.461 | 0.569 |

Against [CGYRO](https://zenodo.org/records/14505760) (43 cases, `k_y rho` = 0.03 to 1, growth rates above 0.05, Sugama collisions), with
[gk_miller.f90](../src/continuum/gk_miller.f90), 3 turns, 14 + 6 pitch cells, 10 energies:

| Cases | mean ratio of growth rates | `(omega - omega_CGYRO)/k_y` |
|---|---|---|
| 33 cases, `nu = 0.1`: gradients, shear, `T_i/T_e`, `q`, elongation, shift, radius, isotopes | 0.97 to 1.13 | 0.00 to 0.05 |
| 8 cases, `nu = 0.01` and `0.05` | 1.06 to 1.11 | -0.01 to 0.04 |
| `nu = 1`, `a/L_n = 1` | 1.05 | 0.07 |
| `nu = 1`, `a/L_n = 3` | 1.22 | 0.01 |

- With a density gradient of 3 three turns are up to 3 % above the converged growth rate. The test `gk_miller` therefore uses 7.
- The last case is trapped-electron driven and collisional. The dropped parts of the collision operator act there most.
- Twice the trapped or the passing cells change the ratios by less than 0.02 in 10 of 11 cases, by 0.04 in one.
- Trapped orbits end at every maximum of `B` that equals the largest up to 1e-10. Without this margin rounding decides which wells of a tokamak merge. The growth
  rates of one state then took two values, up to 15 % apart, and their fluxes 35 %.
- The number of points should be the same on each turn. Otherwise the maxima are sampled unequally and wells merge.
- The frequency differs from GX by 1 to 6 %, by 13 % at 0.2. The cause is open.
- 7 turns, twice the points, twice the pitch cells or 20 energies change gamma by up to 1.5 % for `k_y rho` up to 0.6.
- A root takes 0.04 s with Boltzmann and 0.1 s with kinetic electrons on one thread. An upwind grid along the line for the same orbits took 5 to 10 s,
  and its growth rate at 3 turns was 11 % too high.
- Kinetic electrons raise gamma from 0.126 to 0.230 at `k_y rho = 0.3`.

<a id="fast-ions"></a>**Fast ions.** Fast ions are kinetic species of (I1) to (I4) like the others. They act in five ways, all contained: they replace thermal ions, respond in
resonance with their drift, carry pressure into `A` and into the shape of the line (`alpha`), and change the gradient that neutrality leaves to the thermal ions. Besides a
Maxwellian, `gk_slowing_down` takes the distribution of ions born at `E_b` and slowed by electrons and ions,

```
F = 3/(4 pi ln(1 + v_b^3/v_c^3)) 1/(v^3 + v_c^3),   v < v_b,   E_c = m v_c^2/2.                          (I10)
```

Energies are in units of `T_s`, two thirds of the mean energy. In (I1) the Maxwellian enters through two derivatives, which become

```
omega Z/T F_M          ->  -(omega Z/T) dF/dE,   int over v_b: shell at E_b with the weight 3/(2 E_b (1 + y) ln(1 + 1/y)),      (I11)
f + t (E - 3/2)        ->  f + t/2 [3/((1 + y) ln(1 + 1/y)) - 3 y/(x^3 + y)],   x = v/v_b,   y = (v_c/v_b)^3,                (I12)
```

with `t = -a dln E_c/dx` at fixed `E_b`. The shell is the jump of `F` at birth.

Ions with `T_f >> T_e` meet the frequency of the mode at energies `E T_s = omega Z/k_y/(drift) << T_s`. Gauss points of the Maxwellian are too far apart there: with 12 and 24
of them the growth rate below is off by up to 16 and 5 %. With `fast` in `gk_species_t` the nodes have equal steps `h` in `ln E`, for (I10) they are Gauss points of
`ln E` between 1e-4 `E_b` and `E_b`. The pole lies at the distance `arg E_res` from the real axis of `ln E` whatever `T_f`, so that the error of equal steps falls as

```
exp(-2 pi arg(E_res)/h),   h = 8.9/(nodes - 1).                                                          (I13)
```

Without magnetic fluctuations 24 nodes agree with 48 within 0.3 % at `T_f` = 5, 12, 20 and 35 `T_e` (set `nodes` of the [cases](../benchmarks/fast-ions/README.md)). The time of a root grows with the number of nodes and of species. The
[derivatives on the line](#derivatives-on-the-line) hold for all inputs of (I10), `E_b` and `E_c` included.

| Test `gk_line`, `gk_line_gradient` | Reference | Deviation |
|---|---|---|
| (I10) to (I12), straight orbits without drift | integral over `v_par` of a field of given shape | 2.3e-4 |
| fast Maxwellian, `T_f = 20 T_e`, in resonance with the drift, uniform field | integral over `v_par` and `v_perp` | 7.5e-4 |
| `T_f` = 1e3 and 1e4 `T_e`, both distributions | thermal ions alone | 1e-4, 1e-5, as `n_f T_e/T_f` |
| derivatives in `E_b`, `E_c` and the others | differences | 1e-6 |

**GS2** with the same input ([cases, versions](../benchmarks/fast-ions/README.md)): Cyclone case with kinetic electrons and up to 15 % alpha particles of 350 `T_e`, `k_y rho_s = 0.3`.

| `n_alpha/n_e` | 0 | 0.05 | 0.1 | 0.15 |
|---|---|---|---|---|
| gamma GS2, (I10) | 0.1880 | 0.1702 | 0.1505 | 0.1288 |
| gamma MILCA, (I10) | 0.1882 | 0.1702 | 0.1503 | 0.1284 |
| gamma GS2, Maxwellian of the same pressure | 0.1880 | 0.1712 | 0.1524 | 0.1315 |
| gamma MILCA, same | 0.1882 | 0.1712 | 0.1523 | 0.1313 |

- Growth rates agree within 0.3 %, in the median 0.1 %, frequencies within 0.3 %. The growth rate of GS2 changes by up to 0.3 % with step, energies, pitch angles, length and points of the line, its
  frequency by 0.5 % from 64 to 128 points per turn. Both codes share the surface, its length of 5 turns, the electrostatic limit and the absence of collisions.
- In the JET cases below the growth rate of MILCA falls by 0.6 to 3 % from 5 to 9 turns of the line, with magnetic fluctuations by up to 6 %. It changes by at most 0.5 % with the other steps, with
  magnetic fluctuations by 1.5 % (`results/steps.csv`).
- GS2 leaves out the shell of (I11). Without it MILCA gives 0.1505 and 0.1287 in place of 0.1503 and 0.1284, closer to GS2. The difference is within the error of both.
- Published growth rates of GS2 with alpha particles ([Wilkie et al. 2015](https://arxiv.org/abs/1408.4967), figure 1), divided by those with the ions they leave alone, are 0.998, 0.975 and 0.938 at 5, 10 and 15 %.
  MILCA gives 0.987, 0.967 and 0.924 on the line of that paper and 0.990, 0.976 and 0.954 on a circle. Alpha particles at reactor densities of 1 % change an ion mode through dilution alone.

**GENE in JET 73224** ([Di Siena et al. 2018](https://doi.org/10.1088/1741-4326/aaaf26), figure 1, `rho = 0.33`, `k_y rho_s = 0.5`, electrostatic). The paper does not give the shape of the
surface nor the length `a` of its unit, so that only the ratio to the growth rate without fast ions is compared. MILCA takes a circle with `R/a = 3.1`: the paper gives `R` = 3.1 m, and `a` = 1 m is assumed.

| `T_f/T_e` | 4 | 6.5 | 9 | 11.5 | 14 | 19 | 24 | 29 | 39 | dilution alone |
|---|---|---|---|---|---|---|---|---|---|---|
| helium 3, GENE | 1.04 | 0.81 | 0.68 | 0.64 | 0.64 | 0.66 | 0.70 | 0.73 | 0.77 | 0.91 |
| helium 3, MILCA | 1.05 | 0.73 | 0.59 | 0.56 | 0.58 | 0.63 | 0.67 | 0.71 | 0.76 | 0.90 |
| deuterium, GENE | 0.97 | 0.95 | 0.93 | 0.92 | 0.91 | 0.90 | 0.90 | 0.89 | 0.89 | 0.89 |
| deuterium, MILCA | 0.98 | 0.95 | 0.94 | 0.92 | 0.92 | 0.91 | 0.90 | 0.90 | 0.90 | 0.89 |

- Deuterium (steep density) agrees within 1.1 %, helium (steep temperature) within 14 %, at the same temperature of strongest stabilisation. Elongation 1.3, `R/a = 2.65` or the
  collisions of the paper change the largest difference to 20, 12 and 17 %. The comparison with helium is limited by the unknown shape.
- The absolute growth rate without fast ions is 0.35 c_s/a in GENE and 0.30, 0.26 and 0.36 in MILCA for the circle, the elongated surface and `R/a = 2.65`.
- The dependence on the gradient of the helium temperature (figure 4a) has the same signs: destabilising at 5.5 `T_e`, stabilising at 12 and 26 `T_e`, with a minimum at 6 `T_e`.
- At `beta = 0.33 %` (figure 4b) both fall with `T_f` to a minimum near 9 to 11.5 `T_e` and rise again. MILCA stabilises more: at 4, 9, 11.5 and 39 `T_e` the ratio is
  0.56, 0.29, 0.31 and 0.44 on the circle and 0.68, 0.33, 0.35 and 0.46 with elongation 1.3, GENE gives 0.78, 0.48, 0.46 and 0.64. **Undecided**: shape and unit of length
  of the paper are unknown. An error of the equations is unlikely, because GS2 confirms them for the same input (next table).

**GS2 with magnetic fluctuations**, same input: circle and ions of JET 73224, helium 3, `k_y rho_s = 0.5`, `beta = 0.33 %`, 5 turns of the line (sets `fields`, `fields-long`, `fields-steps`). The line has no pressure
here, because curvature and grad-B drift are then equal and both codes solve the same equations without the fluctuation of `|B|`.

| `T_f/T_e` | no fast ions | 4 | 9 | 11.5 | 39 |
|---|---|---|---|---|---|
| gamma GS2, electrostatic | 0.2946 | 0.3100 | 0.1724 | 0.1652 | 0.2220 |
| gamma MILCA, electrostatic | 0.2952 | 0.3111 | 0.1736 | 0.1662 | 0.2227 |
| gamma GS2, magnetic fluctuations | 0.2016 | 0.1500 | 0.0763 | 0.0835 | 0.1452 |
| gamma MILCA, magnetic fluctuations | 0.2029 | 0.1522 | 0.0781 | 0.0837 | 0.1467 |

- Growth rates agree within 0.7 % without and 2.4 % with magnetic fluctuations, frequencies within 0.2 %. At 11.5 `T_e` GS2 changes by 0.5 % with points per turn and 0.4 % from 32 to 48 energies, MILCA
  by 1.8 % with points per turn.
- Growth rates fall by 3 to 9 % from 5 to 9 turns of the line, by the same amount in both codes: 0.0769 to 0.0697 in MILCA and 0.0774 to 0.0702 in GS2 at 9 `T_e` and 24 energies.
- A mode that grows slowly needs more energies by (I13), because `arg E_res` is then close to `gamma/omega`. At 11.5 `T_e` with magnetic fluctuations 24 energies give 0.0893 in place of 0.0837, 7 % too much,
  which (I13) estimates as 9 %. Numbers with magnetic fluctuations outside this table use 24 energies and 5 turns. They carry errors of this size, less than the difference to GENE on either surface.
- With 13 turns the search at 11.5 `T_e` found only an electron mode of growth rate 0.038 and missed the ion mode. Lines longer than 9 turns are therefore not used.

**CGYRO**, same input as the table for JET 73224: circle, `k_y rho_s = 0.5`, collisionless, 72 pitch angles, 16 energies, a line of 12 turns (`results/cgyro.csv`). Growth rates:

| `T_f/T_e` | none | 4 | 6.5 | 9 | 11.5 | 14 | 19 | 24 | 29 | 39 |
|---|---|---|---|---|---|---|---|---|---|---|
| helium 3, CGYRO | 0.2920 | 0.3070 | 0.2097 | 0.1685 | 0.1581 | 0.1672 | 0.1783 | 0.1957 | 0.2049 | 0.2171 |
| helium 3, MILCA, 5 turns | 0.2951 | 0.3110 | 0.2161 | 0.1737 | 0.1653 | 0.1703 | 0.1858 | 0.1988 | 0.2089 | 0.2227 |
| helium 3, MILCA, 9 turns | 0.2932 | 0.3076 | 0.2113 | 0.1691 | 0.1612 | 0.1667 | 0.1827 | 0.1960 | 0.2062 | 0.2203 |
| deuterium, CGYRO | 0.2920 | 0.2853 | 0.2771 | 0.2720 | 0.2687 | 0.2663 | 0.2640 | 0.2622 | 0.2610 | 0.2601 |
| deuterium, MILCA, 5 turns | 0.2951 | 0.2889 | 0.2809 | 0.2758 | 0.2726 | 0.2705 | 0.2678 | 0.2663 | 0.2653 | 0.2641 |
| deuterium, MILCA, 9 turns | 0.2932 | 0.2864 | 0.2782 | 0.2730 | 0.2698 | 0.2676 | 0.2649 | 0.2633 | 0.2623 | 0.2611 |

- With 9 turns (sets `helium-long`, `deuterium-long`) the growth rates of MILCA are 0.4 to 0.5 % higher for deuterium and -0.3 to +2.5 % for helium, in the median 0.4 and 0.7 %. With 5 turns they are 1.5 and 2.6 %
  higher in the median and 4.5 % at most. Frequencies agree within 1 %.
- Error of CGYRO: at 9 `T_e` its growth rate is 0.1540, 0.1664 and 0.1685 with 24, 48 and 72 pitch angles, so that about 1 % is left. Its energies were not varied.
- The deviations of 2.0 and 2.5 % at 11.5 and 19 `T_e` stand out. There the values of CGYRO scatter about a smooth curve in `T_f`, those of MILCA do not, and GS2 gives 0.1652 at 11.5 `T_e` on 5 turns. This points to
  the 16 energies of CGYRO, too few for the narrow resonance as 24 Gauss points are in MILCA, but no run has shown it.
- With magnetic fluctuations and fast helium 3 at 6.9 `T_e` (`beta = 0.33 %`, both with the fluctuation of `|B|`), omega, gamma. The spread of CGYRO is that of its last 40 outputs:

  | `k_y rho_s` | 0.3 | 0.4 | 0.5 | 0.6 |
  |---|---|---|---|---|
  | CGYRO, 12 turns | 0.3798, 0.0925 ± 0.0007 | 0.4891, 0.1012 | 0.5884, 0.0878 ± 0.0001 | 0.677, 0.060 ± 0.003 |
  | MILCA, 9 turns | 0.3759, 0.0980 | 0.4838, 0.1048 | 0.5828, 0.0885 | 0.6682, 0.0599 |
  | MILCA, 13 turns | 0.3764, 0.0962 | 0.4844, 0.1026 | 0.5836, 0.0859 | |
  | MILCA, 9 turns, 64 points per turn | 0.3757, 0.0967 | 0.4837, 0.1033 | 0.5821, 0.0871 | |

  Over `|omega|` the codes differ by 1.3, 1.0 and 0.9 % with 13 turns. Length and points each lower the growth rate of MILCA by 1 to 3 %, which takes it to 3 % above, 0 % and 4 % below CGYRO. CGYRO gains 3 % in growth
  rate at 0.5 from 48 to 72 pitch angles.
- With magnetic fluctuations and no fast ions (`beta = 0.33 %`, `k_y rho_s` 0.2 to 0.6) the growth rate of MILCA on 5 turns is 2.2 to 3.6 % higher, the frequency agrees within 0.7 %. CGYRO contains the fluctuation of
  `|B|` here, MILCA the curvature drift in its place.
- The curvature drift is a good replacement at this `beta` (set `strength`, 9 turns). Equation (I4b) raises the growth rate by 0.6 to 0.9 % without fast ions at `k_y rho_s` 0.2 to 0.6 and by 2 to 2.5 % with fast
  helium 3 at 0.2 to 0.5, and lowers the frequency by 1 %.
- Points along the line limit the comparison of frequencies. From 32 to 64 points per turn CGYRO changes at `k_y rho_s = 0.5` without fast ions by 0.2 %. At 64 points its electrostatic frequency is 0.540 and its growth rate 0.292,
  MILCA has 0.539 and 0.295 at 96. With magnetic fluctuations CGYRO has 0.521 and 0.202, MILCA 0.517 and 0.209 with (I4b), 0.522 and 0.208 with the curvature drift. The growth rates of MILCA stay 1 and 3 % higher.
- The fluctuation of `|B|` matters for the kinetic ballooning mode. At `beta = 1 %`, `k_y rho_s = 0.3` and no fast ions, CGYRO has the frequency 1.006 and the growth rate 0.205 without it, 0.934 and 0.296 with it.
  MILCA gives 0.932 and 0.302 with (I4b), 0.939 and 0.311 with the curvature drift (13 turns, 32 points per turn). Close to the smallest growth rate, at `beta = 0.66 %`, MILCA has 0.096 with (I4b) and CGYRO 0.075
  with 12 energies and 32 pitch angles. **Undecided**: neither number is converged there.
- GS2 and CGYRO both give the electrostatic growth rates of MILCA for this input. Relative to no fast ions CGYRO has 0.58, 0.54 and 0.57 at 9, 11.5 and 14 `T_e`, MILCA 0.59, 0.56 and 0.58 on 5 turns, GENE
  0.68, 0.64 and 0.64. The electrostatic difference to GENE therefore comes from the input that the paper does not state, or from GENE, and not from the equations or the numerics of MILCA.

**Parts of the stabilisation** in JET 73224 with both fast species (fast deuterium and helium 3), `k_y rho_s = 0.4`, each row one change on top of the row before:

| | gamma, c_s/a |
|---|---|
| no fast ions, electrostatic | 0.294 |
| thermal ions replaced (dilution) | 0.233 |
| response of the fast ions, pressure and temperature gradient included | 0.217 |
| magnetic fluctuations, `beta = 0.33 %` | 0.063 |
| pressure of all species in the shape of the line (`alpha`) | 0.072 |
| no fast ions, magnetic fluctuations and `alpha` | 0.215 |

Magnetic fluctuations lower the growth rate by a quarter without fast ions and by two thirds with them. The pressure gradient of the fast ions acts through `A`, its
effect on the line is small and of opposite sign.

**What the quasilinear rule holds.** Ion heat flux by (I8) with fast helium 3 over the flux at `T_f = 6.9 T_e`, against the nonlinear runs of GENE (figure 5, electrostatic), each over its own flux at 6.9 `T_e`:

| `T_f/T_e` | 12 | 18 | 24 |
|---|---|---|---|
| GENE, nonlinear | 0.73 | 0.67 | 0.61 |
| MILCA, (I8) | 0.59 | 0.54 | 0.56 |

- Without magnetic fluctuations the flux of the rule lies 8 to 19 % below that of GENE. Measured by the reduction itself this is more: 41 % against 27 % at 12 `T_e`, 44 % against 39 % at 24 `T_e`.
  The nonlinear values carry error bars of 0.04.
- With magnetic fluctuations the rule fails. GENE falls to about 0.73 from 6.9 to 12 `T_e`, as without them, and to about 0.52 with `q` = 1 and `R/L_Tf` = 33
  (read from figure 5 by eye). The rule rises by a factor of 12 on the circle, falls to 0.43 with elongation 1.3 and to 0.23 in the case of `q` = 1.
  Over `n_e T_e c_s (rho_s/a)^2` the flux of the rule on the circle is 27.9 without fast ions, 3.3 at 6.9 `T_e` and 143 at 24 `T_e`, where the fast ions drive a mode of their own.
  With elongation the minimum lies at 9 `T_e`. The fluctuation of `|B|` is not the cause: with (I4b) the rule gives 28.5 and 3.3 (set `transport-strength`). Nonlinear runs of JET discharges find that magnetic fluctuations reduce the flux by significantly more than the growth rate, and
  that fast ions add to it ([Citrin et al.](https://arxiv.org/abs/1303.2217), section 3.6.1). The rule has no mechanism for this part. Fluxes at finite `beta` with fast ions need nonlinear runs.

**Nonlinear runs of GX** for the same circle ([nonlinear.py](../benchmarks/fast-ions/nonlinear.py), `results/gx_nonlinear.csv`), all species kinetic, no collisions,
120 x 80 x 24 points, 16 x 8 moments, `beta` = 1e-4 for the electrostatic cases. Heat fluxes over `n_e T_e c_s (rho_s/a)^2`, mean of the second half of the run with its statistical error, GX / (I8):

| | end, a/c_s | ions | electrons | fast helium 3 |
|---|---|---|---|---|
| electrostatic, no fast ions | 300 | 28.9 ± 1.4 / 37.3 | 5.9 ± 0.3 / 4.2 | |
| 6.9 `T_e` | 300 | 19.9 ± 1.0 / 32.2 | 3.9 ± 0.2 / 3.2 | 2.4 ± 0.2 / 5.2 |
| 12 `T_e` (*) | 300 | 16.1 ± 0.7 / 18.9 | 2.8 ± 0.1 / 1.4 | -3.2 ± 0.2 / -4.1 |
| 12 `T_e`, finer grid | 250 | 14.9 ± 1.0 / 18.9 | 2.5 ± 0.2 / 1.4 | -2.9 ± 0.2 / -4.1 |
| 18 `T_e` | 300 | 14.0 ± 0.9 / 17.3 | 2.5 ± 0.2 / 1.4 | -2.9 ± 0.2 / -5.4 |
| 24 `T_e` | 300 | 15.3 ± 0.8 / 17.9 | 2.4 ± 0.1 / 1.5 | -4.6 ± 0.3 / -5.5 |
| `beta = 0.33 %`, no fast ions (*) | 300 | 12.1 ± 0.9 / 27.9 | 4.0 ± 0.3 / 5.2 | |
| `beta = 0.33 %`, 6.9 `T_e` (*) | 300 | 0.78 ± 0.03 / 3.3 | 3.5 ± 0.4 / 2.2 | 9.8 ± 1.2 / 6.7 |
| `beta = 0.33 %`, 9 `T_e` | 211 | 7.8 ± 0.6 / 12 | 42 ± 2 / 12 | 145 ± 5 / 49 |

(*) The ion flux still drifts by 13 to 29 % within the second half of the run, more than three times its error. The statistical error is then too small.

- **Held by the rule**: the electrostatic fall of the ion flux from no fast ions to 12, 18 and 24 `T_e`, to 0.56, 0.48 and 0.53 in GX and 0.51, 0.46 and 0.48 by (I8), and the sign of the heat flux
  of the fast ions. At these three temperatures the ion fluxes of the rule are 17 to 24 % high, without fast ions 29 %. Its electron fluxes are 29 to 49 % low. At 6.9 `T_e`, where the fast ions begin to stabilise,
  GX falls to 0.69 and the rule only to 0.86, which makes its ion flux 62 % too high.
- **Not held**: the reduction by magnetic fluctuations. It is a factor of 2.4 in GX and 1.3 by the rule without fast ions, and 25 against 10 with them at 6.9 `T_e`. The ion flux of the rule is therefore 2.3
  and 4.2 times too high.
- Without the fluctuation of `|B|` GX keeps the grad-B drift, which is 4 and 6 % weaker than the curvature drift of MILCA on the outboard side of the two magnetic cases. With the drift of GX the rule gives ion
  fluxes of 28.1 and 3.1, so that this does not explain the difference. The fluxes of electrons and fast ions at 6.9 `T_e` are sensitive to it: 1.4 and 3.8 in place of 2.2 and 6.7.
- At 9 `T_e` and `beta = 0.33 %` the fast ions carry most of the heat in both, and the rule gives a third of it.
- GX gives 0.81 ± 0.05, 0.70 ± 0.06 and 0.77 ± 0.05 for the table against GENE above, GENE 0.73, 0.67 and 0.61 ± 0.04. At 24 `T_e` the two codes differ by more than their errors. The shape of the surface in GENE is unknown.
- Limits: the finer grid, 160 x 96 in the same box, gives an ion flux 7 % lower at 12 `T_e`, within the statistical error. Points along the line, moments and the size of the box were not varied.

**Not contained**: anisotropic distributions of beams and of ion cyclotron heating, and collisions of fast ions in energy.

Cost: 6 minutes on 24 cores for the 88 growth rates of set `helium`, 12 minutes for the 36 flux spectra of set `transport`.

<a id="turbulent-fluxes"></a>**Turbulent fluxes.** [gk_turbulent_flux.f90](../src/continuum/gk_turbulent_flux.f90) gives the particle and heat flux of every species from
the unstable modes of (I1) to (I4), over `n_e T c_s (rho_s/a)^2`. `W_s` is the quasilinear flux per `k_y rho_s <|phi|^2>`,
so that mode `j` has `k_y rho_s <|phi|^2> = C p_j (gamma_j/k_y)^2 l_j` per unit `ln k_y`:

```
Q_s = C int d ln k_y  max_(k_x) sum_j p_j W_sj (gamma_j/k_y)^2 l_j,
l = turns <|phi|^2>/max |phi|^2,    p_j = gamma_j^2/sum_i gamma_i^2.                                             (I8)
```

- `max |e phi/T| = gamma a/(c_s k_y rho_s) rho_s/a` up to a constant is the amplitude at which the E x B drift turns over an eddy in the time `1/gamma`.
  The mean of `|phi|^2` in (I8) goes as the square of it over `k_y rho_s`.
  `l` is the length of the mode in poloidal turns.
- The sum takes the three fastest modes `j` of a wave number, which share the intensity by `p_j`. An ion and an electron mode often grow alike and carry different
  heat. With the fastest mode alone the flux jumps where they cross.
- `C = 24` is the only fitted number in a tokamak: the median of 43 nonlinear CGYRO runs with kinetic electrons.
- `x = a sqrt(s)` with the toroidal flux `pi x^2 B_ref` in every device. With the half width as radius the flux of elongated plasmas is low by the elongation.
- 11 values of `k_y rho_i` from 0.05 to 1.4 and 5 of `k_x/k_y` from 0 to 2, with a sheared flow also from 0 to -2. Zonal flows are left out.
- A contour integral misses modes that grow slowly. A search therefore takes a second region of height `k_y`, starts at gradients 1.5 times as large and
  follows the modes down in three steps, also between neighbouring wave numbers. The contour integral at the full gradients counts the modes
  found so as known and refines only start values that could outgrow them. Without the second region a weakly driven tokamak case (`a/L_T = 1.66`)
  gave 0.6 of the heat flux, with jumps of 30 % for 1 % of the gradient. With it searched and followed modes agree within 5 %.
- Against a search with twice the nodes and the full velocity grid, the fastest, second and third mode of a wave number grow more than 1 % too slowly in 1, 10 and 19 %
  of the cases on 27 lines of W7-X. This scatters the fluxes of ions and electrons by 2 %, and lowers them by 6 % on one line close to the threshold. The 43 tokamak cases change by 0.2 %.
- Three times the nodes and the full velocity grid change the heat fluxes of the base case of the CGYRO runs by less than 0.2 % for `a/L_Ti = a/L_Te` = 1.1 to 2.3 at `a/L_n` = 1. Closer to the threshold, in
  the state of test `profile_turbulence` (`a/L_Ti` = 1.9, `a/L_Te` = 1.6, `a/L_n` = 0.3, ion heat flux 0.25), they change the ion flux by 0.8 %, the electron flux by 1.5 % and the flux at `k_y rho_i` = 0.27 by 35 %,
  because slow modes are found incompletely. Other settings of the search gave 0.23 to 0.26 there, so that such a flux is uncertain by 5 to 10 %.
- A repeated search also follows the modes down from the stronger drives. Started from the known modes alone it missed the second mode of `k_y = 0.05`,
  which takes 18 % of the intensity.
- All wave numbers of a line take 170 processor seconds in W7-X and 300 to 600 in LHD with two kinetic species and collisions.
  Following the modes of a near state costs a small part of it.
- The solver stays on the CPU. Products of complex matrices take 27 % of it (`test_profile_turbulence`, 8 threads), so an infinitely fast card for them
  would save a factor of 1.4. The rest are exponentials along the orbits and small factorisations, in double precision like the products.
  At products of 128 x 16 to 128 x 64 over 512 velocities an RTX PRO 6000 reaches 1.0 to 1.4 TFlop/s in double precision, as 16 cores of an EPYC 9455
  (1.0 to 1.1). In single precision it reaches 12 to 35 TFlop/s, which would serve start values of the search only and is not built.

| Nonlinear runs | | Runs | Median ratio, ions / electrons | rms factor, ions / electrons |
|---|---|---|---|---|
| CGYRO, tokamak [data](../benchmarks/turbulent-flux/README.md) | fitted | 43 | 1.06 / 0.87 | 1.40 / 1.51 |
| stella, Cyclone case, `a/L_n < 1` | not fitted | 4 | 0.54 / 0.34 | 1.9 / 3.1 |
| stella, Cyclone case, `a/L_n >= 1` | not fitted | 21 | 0.89 / 0.83 | 1.26 / 1.45 |

- Close to the threshold (`a/L_T = 1.5` at `a/L_n = 1`) the flux is 1.8 to 3.3 times too low, at `a/L_T >= 3` within 1.8.
- Runs with Boltzmann electrons saturate 5 to 6 times lower for the same `W gamma/k`. They cannot calibrate (I8).

<a id="stellarator-flux-rule"></a>**Stellarators.** (I8) misses nonlinear runs by a factor of 2.95 there, also with its own constant. With `omega > 0` in the direction of the
ion drifts the mean intensity is instead

```
k_y <|phi|^2> = C r^2 gamma/(gamma + c r) <|grad x|>/k_y,    r^2 = gamma^2 + max(omega, 0)^2,    C = 13.6,    c = 0.3,           (I9)
```

in place of `C (gamma/k_y)^2 l`, `<>` the average over the line with weight `1/B`.

- Picture behind the form: an eddy decorrelates by growth or by drifting out of its drive, at the rate `gamma` or `omega`. Ion modes of stellarators often have `omega > gamma`, and `gamma` alone
  gives too little flux. The form is chosen from the runs, not derived.
- `gamma/(gamma + c r)` lets the flux start from zero where a mode appears. Without it the error on large fluxes is the same, but the flux jumps at the threshold, and at GX fluxes of 0.1 to
  0.5 it is 1.6 times too high.
- The length of the mode drops out: with free exponents the fit gives 0.2 for `l`, 2.0 for `gamma` and 1.8 for `1 + max(omega, 0)/gamma`.
- (I9) has a continuous derivative in `gamma > 0` and `omega`. With those of [the line](#derivatives-on-the-line) it gives that of the flux. Test `gk_line_gradient`: within 1e-5 of differences
  for 13 inputs.

Root mean square factor between rule and nonlinear runs at heat fluxes above 0.3 `n T (2T/m)^(1/2) (rho/a)^2`, or 0.5 with `(T/m)^(1/2)` for GX. Every set is compared with the
constant of the sets of all other devices and classes, which is refitted without it
([script and data](../benchmarks/turbulent-flux/README.md)):

| Nonlinear runs | Runs | (I8), ions / electrons | (I9), ions / electrons | Median ratio of (I9) |
|---|---|---|---|---|
| GX, random plasma shapes | 624 | 3.75 | 1.75 | 0.99 |
| GX, heliotrons with planar axis | 632 | 3.27 | 1.91 | 0.61 |
| GX, heliotrons with torsion | 628 | 2.52 | 1.62 | 0.92 |
| GX, quasisymmetric, vacuum | 661 | 2.79 | 1.69 | 1.28 |
| GX, quasisymmetric, with pressure | 629 | 3.70 | 1.79 | 1.01 |
| stella, NCSX, Boltzmann electrons | 6 | 2.74 | 1.41 | 0.99 |
| stella, NCSX, kinetic electrons | 21 | 3.49 / 3.92 | 2.16 / 2.27 | 0.93 / 1.16 |
| stella, TJ-II, Boltzmann electrons | 5 | 3.21 | 2.66 | 2.58 |
| stella, TJ-II, kinetic electrons | 23 | 3.37 / 3.65 | 1.60 / 1.83 | 1.31 / 1.21 |
| stella, LHD, Boltzmann electrons | 5 | 1.65 | 1.61 | 0.64 |
| stella, LHD, kinetic electrons | 24 | 1.64 / 2.16 | 1.76 / 1.76 | 0.61 / 0.61 |
| stella, W7-X, Boltzmann electrons | 5 | 2.17 | 1.47 | 0.84 |
| stella, W7-X, kinetic electrons | 22 | 2.76 / 3.25 | 2.02 / 1.97 | 1.10 / 1.50 |
| mean over the sets | | 2.95 | 1.85 | |

| Heat flux of GX | below 0.01 | 0.01 to 0.1 | 0.1 to 0.5 | 0.5 to 2 | 2 to 10 | above 10 |
|---|---|---|---|---|---|---|
| runs | 611 | 44 | 170 | 362 | 1505 | 1308 |
| median, GX | 0 | 0.051 | 0.28 | 1.1 | 6.2 | 17 |
| median, (I9) | 0 | 0.092 | 0.29 | 1.2 | 6.1 | 14 |
| median, (I8) with its constant refitted | 0 | 0.023 | 0.082 | 0.53 | 5 | 11 |

- The goal of a factor of 1.5 is not reached. TJ-II with Boltzmann electrons deviates most.
- Exponents of `gamma`, `omega`, `k_y`, `<|grad x|^2>` and `l` fitted to the other sets give an error of 1.8, no better than (I9).
- Three quarters of the GX runs and those of LHD with kinetic electrons came after the choice of (I9) and left `C` unchanged.
- A regression with growth rate, frequency, flux, length and wave numbers of the fastest mode at every `k_y` as input reaches 1.41 on equilibria and 1.50 on classes
  left out of the GX runs, where (I9) has 1.6 to 1.9. This is no lower bound: with a tenth, a quarter and half of the runs for the fit the first number is 1.53, 1.47 and 1.44, so it
  still falls. Averages of the line as further input reduce it to 1.36. Networks trained on the geometry of all runs explain 98.9 % of the variance of `ln Q`
  ([Landreman et al. 2025](https://arxiv.org/abs/2502.11657)).
- In W7-X (I9) misses the trend with the density gradient. At `a/L_Ti = 3`, `a/L_Te = 0` the ion heat is 0.56, 1.4 and 3.4 times that of stella at `a/L_n` = 0, 1.5 and 2.5. Nonlinear
  runs fall by a factor of 9 there, (I9) by 1.5. Gains in confinement by peaked density are therefore underestimated.
- Five configurations that had no part in the choice of (I9) or `C`, at `r/a = 0.7` with Boltzmann electrons, `a/L_Ti = 3` and GX runs of 300 `a/c_s` ([data](../benchmarks/turbulent-flux/gx_kinetic.csv)). Ion heat flux, (I9) over GX:

  | `a/L_n` | ARIES-CS | CFQS | HSX | QA | QH |
  |---|---|---|---|---|---|
  | 0 | 6.3 / 4.5 | 9.7 / 6.0 | 6.0 / 4.6 | 7.8 / 5.0 | 7.1 / 3.5 |
  | 1.5 | 1.8 / 1.2 | 2.6 / 1.7 | 1.6 / 1.1 | 2.3 / 1.5 | 1.9 / 1.2 |

  The factor is 1.3 to 2.1, its rms 1.57. Almost all of it is common: the scatter about the mean of 1.55 is a factor of 1.13. The fall with the density gradient is right, unlike in W7-X. There GX gives 1.18 at 1.5, as stella
  (1.14), and 6.4 at 0 against 9.1 of stella. **Open**: this difference of the two codes, which use different boxes.
- Open: the same with kinetic electrons. GX needs half the usual time step in ARIES-CS (`cfl = 0.4`), where an unphysical wave grows otherwise, in linear runs as well, and about 18 GPU hours per case.
- (I9) does not hold in tokamaks. In the Cyclone case with kinetic electrons the flux is too low by a factor of 2 to 9, in the median 4.6.
- Kinetic electrons raise the published ion heat at `a/L_Ti = 3`, `a/L_Te = 0` and `a/L_n` up to 1.5 by a factor of 5 to 10 in the Cyclone case, 8 to 10 in TJ-II, 1.6 to 3.2 in NCSX and 2.5 to 2.6
  in W7-X, where they change nothing at `a/L_n = 0`. (I9) does not reproduce the difference between the devices. Zonal flows and passing electrons at rational surfaces are candidates, and nonlinear runs that separate them are missing.
- The stella runs state no definition of their flux. If it is over `<|grad x|>`, `C` is 15.3 and the mean error 1.8.
- In the earlier comparison NCSX and W7-X had other equilibria than the runs: shear -0.54 in place of -0.70 in NCSX, -0.149 in place of -0.127 in W7-X. The right ones change the error of
  (I8) little.
- The [confinement time of silicon in W7-X](impurity-transport.md), not part of the fit, is 65 ms against 70 to 80 ms measured.

**Electron scale.** At wave lengths of the electron gyroradius the ions do not respond. `gk_electron_scale` solves the same equations in the units of the
electrons, over `n_e T_e^2.5 m_e^0.5/(e B a)^2`, with (I8) and `C = 156`, the median of 18 published results:

| Nonlinear results | Number | Median ratio | rms factor |
|---|---|---|---|
| GYRO with kinetic ions, Cyclone case, magnetic shear 0.1 to 0.8 | 8 | 0.92 | 1.25 |
| GYRO, `m_i/m_e = 900`, standard case, `k_y rho_s > 1` | 1 | 2.8 | |
| GENE in W7-X, published fit, `a/L_Te` 2 to 5, `eta_e` 1.5 to 6 | 9 | 1.01 | 1.32 |
| all | 18 | 0.99 | 1.42 |

- `C` is 6.5 times that of the ion scale. [Dimits et al. 2007](https://www.osti.gov/servlets/purl/936987) trace the difference between the scales to zonal flows.
- The thermal speed of the Cyclone runs is taken as `(T/m)^(1/2)`. The source does not define it.
- The two scales add. Interaction between them, found weak by GYRO at strong drive of both, is left out.

Test `gk_turbulent_flux`: base case of CGYRO and a stellarator run of GX within a factor of 2, equal particle fluxes of ions and electrons to 1e-14, a followed mode equal to a searched one to
1e-13, trace species additive to 1e-15.

**Laguerre moments with collisions.** `gk_tube_moment_eigen`
([gk_tube_moments.f90](../src/continuum/gk_tube_moments.f90); application
mode `meig`) expands `mu` as GX does, in Laguerre functions
`phi_l(y) = L_l(y) exp(-y/2)` of the local `y = mu B(z)`, and keeps `v_par`
on the `n_v` Gauss-Hermite nodes, the span of the Hermite functions
`psi_m`, `m < n_v`:

```
Q(v, mu, z) = sum_(l < n_l) q_l(v, z) phi_l(mu B(z)).                                  (7)
```

The local basis makes the Maxwellian `phi_0` at every `z`, the Dougherty
operator diagonal and its conservation exact at every `B`. The fixed basis
of the nodes in `mu B_min` would keep `d/dz` free of basis terms but couple
neighbouring `l` in the collisions through `B/B_min`. With (7):

```
d/dz phi_l(mu B)|_mu = (B'/B) y phi_l'(y),                                              (8)
y phi_l' = ((l + 1) phi_(l+1) - phi_l - l phi_(l-1))/2              = (Y q)_l,         (9)
y phi_l  = -(l + 1) phi_(l+1) + (2 l + 1) phi_l - l phi_(l-1)       = (J q)_l,         (10)
mu B' dQ/dv_par = (B'/B) J dq/dv_par,                                                   (11)
J0(sqrt(2 b y)) exp(-y/2) = sum_l J_l phi_l,  J_l = exp(-b/2) (b/2)^l/l!,               (12)
sqrt(2 y) J1(sqrt(2 b y)) exp(-y/2) = sum_l K_l phi_l,  K_l = sqrt(b) (J_l - J_(l-1)),  (13)
```

with `b = k_perp^2 rho^2`, (12) from the generating function DLMF 18.12.14
and (13) from `d/db` of it. The gyrokinetic equation of GK1 becomes, for
`h = g + J0 sqrt(F_M) phi`, `q_h = q_g + e^(-v^2/4) J_l phi`,

```
dq_g/dt = -v gradpar (dq_h/dz + (B'/B) Y q_h) + gradpar (B'/B) J dq_h/dv_par
          - i (cv v^2 q_h + gb J q_h) - i e^(-v^2/4) [(omega_n + omega_t (v^2/2 - 3/2)) J_l
          + omega_t (J J)_l] phi + C(q_h),                                              (14)
(1 + tau_ie - sum_(l < n_l) J_l^2) phi = sum_a wq_a sum_l J_l q_g(v_a, l),              (15)
C(q) = nu [-(m + 2 l + b) q + e^(-v^2/4) (T E_l + u_par v J_l + u_perp K_l)],           (16)
E_l = (v^2 - 1) J_l + 2 (-l J_(l-1) + 2 l J_l - (l + 1) J_(l+1)),                       (17)
```

with `m` the Hermite index (`-m` is the nodal matrix of the `v_par` part),
`wq_a = w_a e^(x_a^2/2)/sqrt(pi)` from the Gauss-Hermite weights `w_a` at
`x_a = v_a/sqrt 2`, and `u_par`, `u_perp`, `T = <E|q>/3` the sums
`sum_a wq_a sum_l (v J_l, K_l, E_l) q(v_a, l)`. Streaming, mirror force and
drift couple neighbouring `l`, the upwind `d/dz` points two apart, and the
`n_v` nodes of one `(l, z)` are coupled by `dq/dv_par` and `-m`. With the
index `a + n_v (l + n_l (c - 1))`, `L - sigma` is one band matrix of
half-width `2 n_v n_l` with the conserving rank-3 terms inside the band, and
the field is the rank-`n_z` Woodbury correction of `gk_tube_eigen`.
FortNum's blocked band LU factors it with one GEMM per panel of 128 columns.

CTest `gk_tube_moments`: density, momentum and energy of (16) without FLR
vanish to 5e-16; the slab of `gk_tube_eigen` gives the GK0 root to 2.3e-3
(upwind `z`) and the `mu`-node eigenvalue to 1.1e-10; on `cbc32` with
`nu = 0.01` the eigenvalue at `n_l = 24` is 2.2e-5 from the nodal initial
value. A sign flip of the `Y` term, a dropped `omega_t J` drive term, the
`u_perp` term dropped, half the `y` part of `E_l` or `-l` for `-2 l` move
`gamma` by 3.5e-3 to 1.7.

The nodal form differentiates in `z` at fixed `mu`, the moments at fixed
`mu B`, with the same third-order upwind stencil. Cyclone, `k_y rho = 0.3`,
`nu = 0.01`, `n_v = 12`, `n_l = n_mu = 32`, every 8th, 4th and 2nd point of
the 512-per-`2 pi` GX geometry:

| points in `[-3 pi, 3 pi]` | moments `gamma` | nodal initial value `gamma` | relative difference |
|---|---|---|---|
| 97 | 0.126484931 | 0.126479104 | 4.6e-5 |
| 193 | 0.126493936 | 0.126493194 | 5.9e-6 |
| 385 | 0.126494963 | 0.126494871 | 7.3e-7 |

The difference falls with order 2.97 and 3.01. At GX's comparison
resolution (193 points, `n_v = 48`) the moments give `gamma` 0.125488320
and 0.125499448 at `n_l` = 16 and 24, against 0.125498843 of the nodal
initial value at `n_mu = 48`, 4.8e-6 apart as at `n_v = 12`. With
collisions `n_l` converges geometrically (`n_v = 12`, 97 points: `gamma`
changes by 8.0e-5, 9.7e-6 and 1.0e-7 from `n_l` = 12 to 16, 16 to 24 and
24 to 32).
Without collisions both `mu` forms converge slowly, because the drift
resonance is not smoothed (`n_v = 12`, 193 points):

| `n_l` or `n_mu` | 16 | 24 | 32 | 48 | 64 | 128 |
|---|---|---|---|---|---|---|
| moments `gamma` | 0.1277794 | 0.1277153 | 0.1275748 | 0.1275884 | 0.1275860 | |
| `mu` nodes `gamma` | 0.1283497 | 0.1277370 | 0.1275366 | 0.1275841 | 0.1275849 | 0.1275849 |

At `n_l = 64` the moments are 9e-6 from the converged nodal value, the size
of the `z` difference at 193 points. Wall time of one shift on 16 threads of
an M3 Ultra (factor, capacitance and Krylov-Schur), 193 points: 16 s at
`n_v = 12`, `n_l = 32`; 99 s and 225 s at `n_v = 48`, `n_l` = 16 and 24.

**Finite volumes in velocity.** With `finite_volume` the flux tube carries
`h` itself on the centres of `n_v` uniform cells in `v_par`, `|v_par| <
v_max`, and `n_mu` uniform cells in `s = sqrt(mu)`, `v_perp < v_max` at
`B_min` (`v_max = 6`); `mu` stays fixed along `z`, and at each point
`v_perp = sqrt(2 B) s` is uniform with width `w = sqrt(2 B) ds`. `d/dv_par`
of the mirror force is the central difference, every velocity integral the
midpoint sum over cell volumes `2 pi v_perp w dv`. The collision operator is
the linearised form of GENE-X's conservative Lenard-Bernstein/Dougherty
finite volumes (GENE-X 7e00e13, `op_coll_lbd_cpu_s.f90`), written from its
equations ([gk_dougherty.f90](../src/continuum/gk_dougherty.f90),
`dougherty_fv_apply`):

```
C(h) = nu [D h - b h + J0 (u A_u + T A_T) + u_perp v_perp J1 F_M],                     (18)
D h = (P_(i+1/2) - P_(i-1/2))/dv + (R_(j+1/2) - R_(j-1/2))/(v_perp,j w),                (19)
P_(i+1/2) = v_par,(i+1/2) (h_i + h_(i+1))/2 + (h_(i+1) - h_i)/dv,                        (20)
R_(j+1/2) = v_perp,(j+1/2) [v_perp,(j+1/2) (h_j + h_(j+1))/2 + (h_(j+1) - h_j)/w],       (21)
```

with zero flux through the outer faces. `A_u` and `A_T` are the divergences
(19) of the `u` and `T` derivatives of the flux at `F_M`, `-F_M` on the
`v_par` faces and `dF_M/dv` on all faces. The coefficients

```
u = -<v_par D(J0 h)>/<v_par A_u>,   T = -<e D(J0 h)>/<e A_T>,   e = v_par^2 + v_perp^2, (22)
```

with `<.>` the midpoint sum, tend to GX's `u_par = <J0 v_par h>` and
`T = <J0 E h>/3` of (16), because `<v_par D g> = -<v_par g>` and
`<e D g> = -2 <E g>` for the continuous `D`. They are the linearised analogue
of GENE-X's corrected moments: without FLR (`J0 = 1`) the flux form conserves
density, and (22) with the parity of `A_u` (odd in `v_par`) and `A_T` (even)
conserves momentum and energy to rounding.

CTest `gk_dougherty_fv`:

| check | result |
|---|---|
| density, momentum and energy of `C(h)` for a random `h`, `B = 1.3`, no FLR | 5e-17 relative |
| bi-Maxwellian `h = (a (v_par^2 - 1) + c (v_perp^2 - 2)) F_M`, closed form `a - c ~ exp(-2 nu t)` with `a + 2 c` fixed, at `nu t = 0.5` | error 8.6e-5, 5.0e-6, 4.0e-7 at 24, 48, 96 cells in `v_par` (orders 4.1, 3.6); `a + 2 c` to 1e-12 |
| GK0 slab, `nu = 0`, against the nodal eigenvalue | 9.2e-1, 1.5e-1, 3.4e-2 at 4, 8, 16 cells in `s` (orders 2.6, 2.2) |
| GK0 slab, `nu = 0.05`, against the nodal initial value | 3.9e-1, 7.6e-2, 1.8e-2 at (32, 8), (64, 16), (128, 32) cells (orders 2.4, 2.1) |

The midpoint sum in `s` of `s f(s^2)` makes the slab error second order
(Euler-Maclaurin term `ds^2 f(0)/24`). Cyclone, `k_y rho = 0.3`,
`nu = 0.01`, 193 points (the nodal and the finite-volume forms both take
`d/dz` at fixed `mu`), against the nodal initial value 0.125498843
(`n_v = n_mu = 48`):

| cells `n_v x n_mu` | `gamma` | relative error | order | `omega` | wall time, 16 cores of sCluster |
|---|---|---|---|---|---|
| 32 x 16 | 0.127378787 | 1.50e-2 | | 0.223746489 | 35 s |
| 64 x 32 | 0.125958604 | 3.66e-3 | 2.03 | 0.221826707 | 100 s |
| 128 x 64 | 0.125613084 | 9.10e-4 | 2.01 | 0.221361144 | 311 s |
The Richardson value of the last two rows, 0.125497907, is 7.5e-6 from the
nodal initial value and 1.2e-5 from the Laguerre moments at `n_l = 24`
(0.125499448), whose `z` differences differ.

**Strong collisions.** With `rkc_stages = s >= 2` (GK1 `gk_tube_t`, GK2
`gk_nl_t` and its namelist, application `gk_tube_eik ... VMAX STAGES`) every
step `dt` is Strang-split as in GENE-X (`strang_splitting_s.f90`, 7e00e13):

```
g(t + dt) = R_C(dt/2) RK4_L(dt) R_C(dt/2) g(t),                                         (23)
```

with `L` all terms but the collisions `C`, both acting on `h(g)` through the
field, and `R_C` one step of FortNum's second-order Runge-Kutta-Chebyshev
scheme (`fortnum_ode_rkc`, the formulas of Sommeijer, Shampine and Verwer's
RKC, damping `2/13` as RKC and GENE-X take it). The RKC step of `s` stages is
stable for `C`, whose rates lie near the negative real axis, while

```
(dt/2) nu rho(C) <= beta(s) = (1 + w0)/w1 = 0.6534 (s^2 - 1),  w0 = 1 + eps/s^2,        (24)
```

and the RK4 step on `L` no longer contains `nu rho(C)`. GK1 refuses `dt`
beyond either bound, GK2's adaptive `dt` respects both.

CTest `gk_tube_split` (`cbc32`, 96 points, `k_y rho = 0.3`, `n_v = 12`,
`n_mu = 6`), relative difference of `omega + i gamma` to the unsplit RK4 run:

| `nu` | unsplit `dt` | split `dt` | stages | difference | order |
|---|---|---|---|---|---|
| 0.2 | 0.005 | 0.04, 0.02, 0.01 | 2 | 1.28e-5, 3.19e-6, 7.96e-7 | 2.00, 2.00 |
| 25 | 0.0019 (RK4 limit) | 0.04, 0.02 | 8 | 5.7e-5, 1.4e-5 | 2.02 |

At `nu = 25` four stages are refused at `dt = 0.04` by (24) and eight are
taken. CTest `gk_tube_linked_rkc`: GK2 on the twist-and-shift chain with
`nu = 0.05` and three stages agrees with split GK1 to 3e-15. FortNum's test
of the RKC scheme measures the real stability interval of one step against
(24) for `s` = 2 to 64 (`beta/(s^2 - 1)` from 0.6543 to 0.6534).

Wall time to `t = 50` on 8 threads of an M3 Ultra, Cyclone on 193 points,
`n_v = n_mu = 24`:

| `nu` | unsplit RK4 at its limit | split | difference |
|---|---|---|---|
| 1 | `dt = 0.005`, 58 s | `dt = 0.01`, 2 stages, 40 s | 2.7e-6 |
| 10 | `dt = 0.0008`, 353 s | `dt = 0.01`, 5 stages, 75 s | 5.9e-6 |

`dt = 0.01` is the collisionless RK4 limit at this resolution. GK2 on the
`cbc24` segment (48 x 16 grid points, `n_v = 16`, `n_mu = 8`, `nu = 2`, to
`t = 10`): adaptive `dt` 0.0106 unsplit and 0.0291 with four stages (the
collisionless limit), 46 s and 28 s on 8 threads, `Q_i` at `t = 10` 1.74722e-6 and 1.74713e-6.

**GK2 status.** The nonlinear electrostatic flux tube with Boltzmann
electrons ([gk_tube_nonlinear.f90](../src/continuum/gk_tube_nonlinear.f90),
application [gk_tube_turb.f90](../app/gk_tube_turb.f90)) adds to GK1 the
Fourier modes `k_y rho = j/y0` and `k_x rho = i/x0` that survive the 2/3
rule, GX's twist-and-shift chains (`x0 = y0 jtwist/(2 s_hat gds21/gds22)` at
`theta = -pi`), the E x B bracket `kxfac {G, J0 phi}` on FortNum FFTs, the
zonal Boltzmann response to `phi - <phi>`, the hyperviscosity
`-D (k_perp/k_perp,max)^4` and a filter `-nu_v (m/M)^p` on Hermite-function
modes `m > 2`, GK1's Dougherty operator (`nu`, GX's `vnewk`) and GX's
gyro-Bohm ion heat flux. On one `2 pi` segment of
GX's Miller Cyclone geometry (32 points):

| check | result |
|---|---|
| bracket off, `k_y rho = 0.3`, chain `k_x x0 = (5, 0, -5)`, against GK1 on `theta` in `[-3 pi, 3 pi)` (CTest `gk_tube_linked`) | relative 3.9e-16 with the extended domain built from the segment, 9.2e-10 with the one read from the eik file, 5.9e-3 with the link direction reversed |
| the same with Dougherty collisions `nu = 0.05` (CTest `gk_tube_linked_collisional`), `gamma` 0.12129 against 0.12499 at `nu = 0` | relative 5.2e-17 and 1.4e-13, 1.5e-3 with the operator applied to `G` instead of `h` |
| rates of `W_g = <sum |G|^2 F_M>/2` and `W_phi = <phi* D phi>/2` from the bracket on a random state (CTest `gk_tube_exb`) | 3e-18 relative |
| RK4 change of `W_g` with the bracket alone at `dt`, `dt/2` | 2.7e-6, 8.4e-8, order 5.0 |

GX's nonlinear Cyclone input (192 x 64 grid points, `y0 = 28.2`, 24 points
in `theta`, `n_v = 8`, `n_mu = 4`) runs at 0.06 s per step on 16 threads of
the M3 Ultra, with adaptive steps of 0.023 to 0.05. GX reports
`Q_i = 7.2 +- 0.8` at (`N_l`, `N_m`) = (4, 8) and `7.3 +- 0.9` at (8, 16)
[9, Table 1]. MILCA with the three options below in GX's setting
(`par_fourier`, `damp_ends = 0.1`, `nu_v_kpar` with `nu_v = 1`, `p_v = 4`),
`D = 0.05`, averaged over `t` from 300 to 1000, from three random initial
states:

| seed | `Q_i` | statistical error |
|---|---|---|
| 1 | 7.22 | 0.11 |
| 2 | 7.79 | 0.25 |
| 3 | 7.87 | 0.14 |
| mean | 7.62 | 0.21, from the spread of the three |

The mean lies 0.4 above GX, within GX's error of 0.8. The spread between the
seeds exceeds the error of a single run, so one run to `t = 1000` does not
resolve 5 %. The 8 x 4 velocities are too few for MILCA, more of them bring the mean
down to 6.7 ([below](#nonlinear-flux-tube-card)). One run takes 39500 steps and 81 minutes on 24 cores of sCluster,
0.124 s per step. Runs of both codes on one card are
[below](#nonlinear-flux-tube-card).
Differences of the default to GX's numerics: upwind differences
along the chain with `h = 0` beyond its ends instead of a Fourier transform
along the periodic chain, and the Hermite filter without GX's factor
`|k_par|`. Three `&gk2` options, off by default, take GX's numerics instead:

| option | term |
|---|---|
| `par_fourier` | `d/dz` by the discrete Fourier transform of the chain of `n` links extended periodically over `n nz` points, the Nyquist mode at `+k` |
| `damp_ends` | `-(damp_ends/dt) w h` on `k_y > 0`, `w = 1 - 2 x^2/(1 + x^4)` within `1/8` of the chain length `L` from either end, `x` the distance from that end in units of `L/8` |
| `nu_v_kpar` | Hermite filter rate `nu_v 2.3 (p_v + 1/2) m^p_v/M^(p_v + 1/2) |gradpar d/dz|` on `m > 2`, `M = n_v - 1`, `|d/dz|` on the periodic chain |

GX's defaults correspond to `damp_ends = 0.1`, `nu_v = 1`, `p_v = n_v/2`.

`ends_step > 0` (off by default) is an addition to GX's numerics for `&gk2` and `&plasma`:

- The damping at the ends gets the fixed rate `damp_ends/ends_step`. With `damp_ends/dt` the physics follows the time step: from one initial state of the small case with
  kinetic electrons [below](#flux-tube-electrons) the heat flux over `t` from 10 to 15 falls from 86.0 to 75.7 when the step grows by a factor of 2.4. At the fixed rate it is 86.3293, 86.3293 and 86.3300 for steps
  that differ by a factor of 2.7. Comparisons with GX take its step for `ends_step`, so that both codes damp equally.
- The steps follow from the spectral radius of the linear terms, which 30 applications measure at the start, in place of the sum of the largest values of all terms. The sum is 1.5 times
  the radius in the Cyclone box with collisions, 1.7 times in the small case and 2.2 times in that with kinetic electrons. RK4 is stable in the half disc of radius 2.6 left of the imaginary axis, and the E x B flow enters as before.
- CTest `gk_tube_rate`: steps of 2.5 over the measured rate lose energy and steps of 3.6 over the radius gain it without limit, for ions alone and with electrons, and the state at a given
  time changes by 2e-7 and 7e-6 with half the step, without `ends_step` by 6 and 9 %. Tangent and adjoint of a step use the same rate (CTest `gk_tube_gradient`).
On every chain of the Cyclone segment `exp(i m theta/n)` is an
eigenfunction of both chain operators to 1.8e-14 (CTest `gk_tube_chain`).

<a id="nonlinear-flux-tube-card"></a>**Flux tube on one card, with derivatives.** `device = 'gpu'` in `&gk2` takes the same equations to
one GPU ([gk_tube_gpu.cu](../src/continuum/gk_tube_gpu.cu), option `MILCA_ENABLE_CUDA`). The pointwise formulas of both paths come from
[gen_gk_tube.f90](../gen/gen_gk_tube.f90), loops and transforms are written twice, so that each checks the other. With `q = G exp(-v^2/4 - mu B/2)`,
`f = exp(-v^2/4 - mu B/2)`, `h = q + J0 f phi` and the product

```
(a, b) = sum_(k, z, v) c_k w_z (w/f) Re(conj(a) b),   c_k = 1 for k_y = 0, else 2,                              (T1)
```

the free energy is `W = (q, h)/2`. Streaming by the transform along the chain, mirror force and drift are skew in (T1), filter and collisions
symmetric, and the bracket conserves `W`, also on the grid. Therefore

```
dW/dt = (h, dq/dt) = <|grad x|> (a/L_T) Q_i + (h, filter) + (h, viscosity) + (h, damping at the ends),          (T2)
adj l = y - E l - {l, J0 phi} + J0 f P n(y + i omega_* l + {l, q}/f),   y = L^T l,                               (T3)
```

with `P n` the solution of quasineutrality for the density `n`, `E` the hyperviscosity and `L` the linear terms in `h`. (T2) is a check of every run, (T3) gives products with the
adjoint of the right-hand side for the price of two right-hand sides. Value, tangent and adjoint run on the card (`gk_gpu_rhs`, `_jvp`, `_vjp`), those of a
time step on the CPU ([gk_tube_gradient.f90](../src/continuum/gk_tube_gradient.f90)).

[gk_tube_modes.f90](../src/continuum/gk_tube_modes.f90) gives the dominant linear mode `A q = -i omega q` and the quasilinear weight of its heat flux per `k_y <|phi|^2>`, with the
derivatives of both. With `D = dA/d(a/L_T)` and `N = sum w_z |phi|^2` the weight is `(q, D q)/(2 k_y N)`, because `(q, D q)` is the work of the temperature gradient, and

```
d omega = i <l, dA q>,   <l, q> = 1,        dW = -(u, dA q),   (A + i omega)^+ u = dW/dq,   <u, q> = 0.          (T2a)
```

`l` and `u` are steady states of time steps with the shifted adjoint operator, which decay at the distance in growth to the next mode. One adjoint run gives `dW` in every parameter.

| Check | Result |
|---|---|
| right-hand side, tangent, adjoint and ten adaptive steps of the card against the CPU, random state (CTest `gk_tube_gpu`) | 6e-15 in double, 6e-7 in single precision |
| (T2) on a random state, card | 1e-15 in double, 1e-7 in single precision |
| tangent against central differences, adjoint against the pairing, right-hand side and time step (CTest `gk_tube_gradient`) | 3e-10, 8e-15 |
| complex frequency of the ion mode against the [line](#field-line-integral), `k_y rho` = 0.2, 0.3, 0.4, 0.5 (CTest `gk_tube_growth`) | 0.4, 0.2, 0.2, 0.3 % with 32 x 24 velocities, 0.6, 0.3, 0.5, 0.8 % with 32 x 16 |
| its derivatives in both gradients at `k_y rho = 0.3`, from the left and right eigenvectors of the time step, against the adjoint of the line | 1.6 %, and the tube changes by 3.3 % from 32 x 16 to 32 x 24 velocities |
| frequency and quasilinear weight of the ion mode, derivatives in gradients, filter and hyperviscosity by adjoint equations against central differences (CTest `gk_tube_gradient`) | 5e-5 of the largest, the noise of the differences |
| weight of the heat flux at `k_y rho = 0.3` against the line, its derivatives in both gradients (CTest `gk_tube_growth`) | 0.1 %, 1.2 % of the largest. With 16 x 8 velocities 2 % and 7 % |
| zonal residual against the orbit average in quadratures, `k_x rho` = 0.05, 0.2, steady state of the discrete equations at 3072 velocities and 64 points (CTest `gk_tube_residual`) | 0.4, 0.1 % |
| zonal residual of the runs in time against that steady state at their own 24 and 48 velocities | within 0.07 % |

`h` jumps at the boundary between trapped and passing particles, where `n_v` nodes resolve only a width of `n_v^(-1/2)`. The steady state of the discrete equations follows without steps in time.
With `dG/dt = L h` and a skew `L` it is the projection on the kernel of `L`,

```
h = lim_(s -> 0) s (s - L)^(-1) (G_0 + J0 phi F),                                                                          (T3b)
```

and `L` couples a Hermite function to two neighbours on each side, so that elimination gives the residual at thousands of velocities. It repeats the runs to `t = 800`, which take hours at 96 velocities,
within 0.01 %, and shows that the whole deviation of a run is the error of its velocity grid. 12 perpendicular velocities:

| `n_v`, points along the line | `k_x rho = 0.05` | `k_x rho = 0.2` |
|---|---|---|
| 24, 32 | 0.1198 | 0.1232 |
| 48, 32 | 0.1157 | 0.1200 |
| 96, 32 | 0.1134 | 0.1183 |
| 384, 32 | 0.1112 | 0.1170 |
| 3072, 32 | 0.1105 | 0.1172 |
| 3072, 64 | 0.1102 | 0.1166 |
| 3072, 96 | 0.1102 | 0.1164 |
| 12288, 96 | 0.1100 | 0.1166 |
| orbit average | 0.1098 | 0.1164 |

The number of parallel velocities has to be even. With an odd number one node lies at `v_par = 0` and never streams, and the residual at `k_x rho = 0.05` is 30 % too low at 27 velocities.
With 16 parallel velocities and no filter the residual is 13 % too high at `k_x rho = 0.05`.

Cyclone case to `t = 1000`, 192 x 64 x 24 points, on one RTX PRO 6000, single precision, setup, transfers and diagnostics included. `Q_i` is the mean over `t` from
300 to 1000 and over three random initial states, its error comes from their spread
([heat_flux.csv](../benchmarks/gk2-cbc-gx/heat_flux.csv)):

| Code, velocities | steps | s per step | total | `Q_i` |
|---|---|---|---|---|
| MILCA (RK4, 4 stages), 8 x 4 | 39500 | 0.0022 | 1.4 min | 7.53 +- 0.11 |
| MILCA, 8 x 8 | 49000 | 0.0041 | 3.3 min | 7.38 +- 0.08 |
| MILCA, 16 x 8 | 67100 | 0.0088 | 9.8 min | 6.71 +- 0.23 |
| GX 3865a53 (RK3, 3 stages), 8 x 4 | 38800 | 0.0094 | 6.1 min | 6.74 +- 0.05 |
| GX, 8 x 8 | 44000 | 0.018 | 13.2 min | 7.85 +- 0.12 |
| GX, 16 x 8 | 71200 | 0.029 | 34.5 min | 6.80 +- 0.17 |

- MILCA takes a quarter of the time of GX at 8 x 4 and 8 x 8 velocities and 28 % of it at 16 x 8. These times of MILCA precede the kernels [below](#flux-tube-card-time).
- At 16 x 8 velocities the heat fluxes are 1.5 % apart with a statistical error of 4 %. At 8 x 8 that of MILCA is 6 % lower with an error of 2 %, at 8 x 4 it is 12 % higher.
  The cause of the differences is open.
- The values of MILCA were computed before the change of the alternating mode on `k_y = 0` [below](#flux-tube-electrons). Its effect with Boltzmann electrons is not yet measured.
- At 8 x 4 the cause is the grid of 4 perpendicular velocities. GX rises by 17 % from 4 to 8 perpendicular moments, MILCA stays within its error. GX at 8 x 4 is close to 16 x 8 only
  because the errors of both directions cancel. The codes share the Hermite functions in `v_par`, but MILCA takes nodes in `mu B_min` and GX Laguerre moments in `mu B(z)`.
  Without bracket, in a smaller box, the growth rates differ in the same way. At 24 x 24 velocities they agree within 0.5 % for `k_y rho` from 0.2 to 0.5
  ([growth.csv](../benchmarks/gk2-cbc-gx/growth.csv)):

| `gamma a/v_t` at 8 x 4, 8 x 8, 16 x 8, 24 x 12, 24 x 24 velocities | MILCA | GX |
|---|---|---|
| `k_y rho = 0.3` | 0.134, 0.136, 0.131, 0.124, 0.126 | 0.125, 0.134, 0.128, 0.126, 0.126 |
| `k_y rho = 0.5` | 0.161, 0.161, 0.146, 0.133, 0.138 | 0.147, 0.158, 0.139, 0.141, 0.137 |

- Collisions remove the dependence on the grid. With `nu = 0.05 v_t/a` the growth rates change by less than 0.1 % from 16 x 8 to 16 x 16 velocities for `k_y rho` from 0.1 to 0.5, and both
  codes agree within 0.1 % on either grid ([growth_nu005.csv](../benchmarks/gk2-cbc-gx/growth_nu005.csv)). The heat fluxes
  agree as well, see the small case below.
- Without collisions, at 16 x 8 velocities from `t = 300` to 3900 or 5000, three runs of MILCA give 6.58 +- 0.07 and two runs of GX to 3750 give 6.84 +- 0.09
  ([data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/gyrokinetic-tube)), 3.9 % apart with a statistical error of 1.7 %. The equations agree, see [below](#flux-tube-same-state), but this grid does not resolve
  the velocities: in the [small case without collisions](#flux-tube-velocities) the heat flux falls by 11 % from 16 x 8 to 24 x 16 velocities, and the growth rates of the two codes differ by up to 5 % at `k_y rho = 0.5`.
  The codes represent the perpendicular velocity by different functions, so that their errors on a coarse grid differ. That both reach one value on a finer grid is not yet shown for the heat flux of GX.
  The damping at the ends is not the cause: its rate was 8 % lower in MILCA, and in the small case with collisions the heat flux is 6.12 +- 0.11, 6.25 +- 0.12 and 6.40 +- 0.08
  at `ends_step` = 0.0161, 0.0322 and 0.0644 with 24 initial states each, which makes 0.3 % for 8 %. These runs of MILCA predate the change of the alternating mode.

<a id="flux-tube-card-time"></a>**Time on the card.** A profile of a stage of RK4 at 16 x 8 velocities with collisions gave 36 % to the bracket, 33 % to mirror force, collisions and the sum of the terms, 20 % to
the streaming, 7 % to the update of the state. Wall time on one RTX PRO 6000:

| Case, with collisions unless stated | before | kernels | and `ends_step` |
|---|---|---|---|
| 64 x 32 x 24 points, 8 x 8 velocities, `t = 100` | 3.5 s | 2.4 s | 1.7 s |
| 192 x 64 x 24 points, 16 x 8 velocities, `t = 30` | 22.2 s | 15.6 s | 12.1 s |
| 192 x 64 x 24 points, 16 x 8 velocities, no collisions, `t = 1000` | 9.8 min | | 6.3 min |
| ions and electrons, `m_e/m_i = 0.01`, 48 x 16 x 24 points, 16 x 8 velocities, `t = 15` | 9.8 s | 5.4 s | 2.6 s |

- All terms that couple the velocities of a point are one kernel. Its block loads the column of `h` once into shared memory, where every node read `2 n_v + n_mu` strided values from the memory of the card before.
- The points of all chains lie in the order (point, velocity, chain), so that neighbouring modes stay neighbours in the transforms along the line. A stage writes `h` and the streaming
  in one order alone.
- A tile of the bracket holds 512 slabs of 192 x 64 points or as many more of a smaller grid.
- A repeat in alternation on one card, with start and setup, gave 9.6, 5.4 and 3.0 s with kinetic electrons, 18.8, 13.8 and 11.4 s in the large case with collisions, and 31.0, 25.6 and 21.0 s in that without collisions to `t = 60`.
- `checkpoint = n` in `&gk2` writes the state to `OUT.restart` after every `n` outputs. The same command then continues an interrupted run with the numbers of an uninterrupted one (CTests `gk_tube_restart`, `gk_tube_gpu_restart`).
- The Maxwellian `f` of the largest velocities is zero in single precision from about 32 perpendicular velocities on. The card keeps it at the smallest normal number, because free energy and adjoint divide by it.
  Tube 54976 at 8 x 32 velocities then gives the heat flux of 8 x 16 within 2e-5 at `t = 1.5` (CTest `gk_tube_gpu` checks energy and adjoint at 96 x 34).
- A fixed step (`dt_max` with a large `cfl`) has to stay below about 2.6 over the spectral radius. The sum of the rates in the head of `OUT.q.dat` is an upper bound of the radius and grows with the largest `mu`: 280 and 527 at
  16 and 32 perpendicular velocities of this tube, where steps of 0.005 are stable and 0.01 is not at 32.
- What is left is bound by the memory of the card: a stage of the large case moves its state, 69 MB, about 50 times. Several runs at once on one card take as long as one after the other.

<a id="flux-tube-same-state"></a>**From one initial state.** Both codes start from the same random density, large enough that the bracket changes `phi` by its own size
before `t = 1`, and take the same fixed steps of RK4, without the damping at the ends of the chains. 48 x 16 x 24 points, 16 x 8 velocities, `t = 2` with Boltzmann and `t = 0.3` with kinetic
electrons of `m_e/m_i = 2.7e-4` at `beta = 0.001`
([same_state.sh](../benchmarks/gk2-cbc-gx/same_state.sh)):

| | Boltzmann electrons, `nu = 0.05` | kinetic electrons, `A` |
|---|---|---|
| heat flux of the ions, MILCA and GX | 1.34523, 1.34523 | 1.28772, 1.28859 |
| the same with 16 x 16 velocities | | 1.28836, 1.28859 |
| heat flux of the electrons | | 1.73268, 1.73295 |
| difference of `phi` over all modes of `k_y > 0` | 8e-4 | 6e-3 |
| the same smoothed from point to point along the line | 3e-4 | 7e-4 |
| without the bracket in MILCA | 1.2 | |

- Most of the difference in `phi` is the mode that alternates from point to point along the line, for which a derivative on the grid has no defined sign. Smoothing with the weights 1/4, 1/2, 1/4 removes
  it. Half the time step and other velocities leave the difference unchanged.
- Without collisions (`NU=0.0 bash same_state.sh ...`) the heat flux at `t = 2` is 1.40998 in MILCA and 1.40995 in GX with 16 x 8 velocities, 1.41013 and 1.41014 with 24 x 12, and `phi` of `k_y > 0` differs by
  1.3e-3 and 1.0e-3. The equations of both codes therefore agree there, too, and the 3.9 % between the long runs can come from statistics, from structures in velocity that this grid does not resolve, or from the older MILCA.
- The codes stay together through the first saturation, and the heat flux can be compared there without the error of its statistics. Equal damping at the ends, `nu = 0.05` for
  Boltzmann electrons, `m_e/m_i = 0.01`, `nu_i = 0.01`, `nu_e = 0.05` for kinetic ones, 16 x 16 velocities, three initial states ([data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/gyrokinetic-tube)):

  | Mean heat flux, MILCA and GX | first state | second state | third state |
  |---|---|---|---|
  | Boltzmann electrons, `t` from 18 to 60 | 4.214, 4.206 | 5.638, 5.643 | 3.880, 3.882 |
  | kinetic electrons, `Q_i`, `t` from 6 to 20, the first burst | 70.72, 70.62 | 50.80, 50.77 | 40.18, 39.79 |
  | kinetic electrons, `Q_e` | 42.47, 42.45 | 28.91, 28.91 | 23.32, 23.10 |

  The largest difference is 0.2 % with Boltzmann and 1.0 % with kinetic electrons. The latter arises after `t = 17`, when the two runs part: `phi` differs by 2 % at `t = 16.5` and by 10 % at 19.5.
  Up to `t = 17` the heat fluxes of this state are 0.1 % apart. With Boltzmann electrons `phi` of `k_y > 0` differs by 2 to 5 % at `t = 56`. With 8 perpendicular velocities the differences are 0.8 and 0.3 %.
- Without collisions the codes part earlier. `phi` differs by 3.4 % at `t = 8` with 16 x 8 velocities and by 1.8 % with 24 x 16, with collisions by 0.4 %. The mean heat flux over `t` from 6 to 18
  differs by 0.1 to 0.4 % in three states with 16 x 8 velocities and by 0.06 % with 24 x 16. From `t = 20` on they follow different
  paths, and the mean to `t = 60` tells nothing about the codes.
- CTest `gk_tube_gx` repeats the comparison with kinetic electrons in a box of 16 x 10 x 24 points against stored numbers of GX, without the bracket to `t = 4` and with it to `t = 2`. `phi` of each `k_y`, averaged over the line,
  agrees within 1.7e-3 and the heat fluxes within 9e-4. The test allows 5e-3 and 2e-3. Twice the `beta`, twice the hyperviscosity, a reversed radial drift, a reversed bracket and a bracket without `A` all fail it.
- With 4 perpendicular velocities the electron heat flux differs by 0.9 % and `phi` by 1.4 %: the two perpendicular discretisations differ there.
- GX 3865a53 includes the change of `|B|` by the fluctuations unless `fbpar = 0` is set. It raises the ion heat flux by 0.7 % here. The published input with kinetic electrons does not set it.

**Small case.** 64 x 32 x 24 points, `y0 = 14.1`, 8 x 8 velocities, `nu = 0.05`, to `t = 600`, mean over `t >= 150` and over many random initial states, error from their spread
([seeds.sh](../benchmarks/gk2-cbc-gx/seeds.sh), [data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/gyrokinetic-tube)):

| | `Q_i` | initial states | time per run on one RTX PRO 6000 |
|---|---|---|---|
| MILCA | 6.35 +- 0.06 | 72 | 20 s |
| GX | 6.40 +- 0.09 | 27 | 131 s |

The means are 0.8 % apart, with a statistical error of the difference of 1.7 %.

<a id="flux-tube-velocities"></a>The same box without collisions, `ends_step = 0.0203`, the step of GX (`NU=0.0 ENDS=0.0203 GRID="16 8" bash seeds.sh ...`):

| velocities | `Q_i` of MILCA | initial states | time per run | GX |
|---|---|---|---|---|
| 16 x 8 | 6.34 +- 0.05 | 80 | 25 s | 6.39 +- 0.06, 48 states, 206 s |
| 24 x 8 | 6.08 +- 0.05 | 32 | 48 s | |
| 16 x 16 | 5.89 +- 0.06 | 32 | 60 s | |
| 24 x 16 | 5.66 +- 0.07 | 31 | 115 s | |
| 32 x 24 | 5.63 +- 0.11 | 5 | 332 s | |

- At 16 x 8 velocities the codes are 0.7 % apart, with a statistical error of 1.2 %. MILCA takes an eighth of the time of GX on the same card.
- 16 x 8 velocities do not resolve the case without collisions. Either direction alone lowers the heat flux by 4 and 7 %, both by 11 %,
  and 32 x 24 change it by less than 1 % from there, with a statistical error of 2 %.
- All rows damp the ends of the chains at the rate `0.1/0.0203`. GX damps at 0.1 over its own step, which is 0.0137 at 24 x 16 velocities. With this rate (`ENDS=0.0137`) MILCA gives
  5.73 +- 0.10 from 7 initial states, the value for a comparison on that grid. GX there is open.

- On a Tesla T4 the 8 x 4 case takes 15.5 min, with GX 52.0 min. MILCA uses 249 MB of the card.
- On the processor a step of the 8 x 4 case takes 0.033 s with 32 threads of an EPYC 9455 (sCluster) and one of the 16 x 8 case 0.11 s, which makes 22 min and 2.0 h for the runs.
  The transforms take 16 velocities or 16 points at a time with split real and imaginary parts
  ([fourier_batch.f90](../src/core/fourier_batch.f90)), the terms at a point are generated loops over `v_par`, and every linked chain and every pair of `mu` and `z` is the work
  of one thread in arrays that stay in its cache. 80 steps of 64 x 32 x 24 points and 16 x 8 velocities with collisions take 23 s on one thread and 2.3 s on 16 threads.
- `precision = 'single'` in `&gk2` takes the steps on the processor in single precision, as on the card. The build writes the modules of the right-hand side a second time with `real32`
  ([milca_gk_single.cmake](../cmake/milca_gk_single.cmake)), so that each formula keeps one source. Set-up, time and diagnostics stay in double precision, and so do tangent and adjoint,
  which take the state of a run in either precision. Right-hand side and ten steps agree with double precision within 8e-7 (CTest `gk_tube_single`).
  260 steps of the case above on a Core i7-13700K, transforms with odd factors in pairs and the last pass in place included:

  | threads | before | double | single |
  |---|---|---|---|
  | 1 | 85 s | 66 s | 44 s |
  | 4 | 28.9 s | 20.7 s | 12.5 s |
  | 8 | 16.2 s | 11.7 s | 6.5 s |

- The rate `damp_ends/dt` of the damping at the ends uses the step that the stability limit allows, also where the step is cut to end at an output. `ends_step` fixes it.
- The adjoint over a long run grows exponentially. Derivatives of time averages come from [independent runs](#derivatives-of-time-averages).
- The card takes no upwind streaming, no split collisions and no filter in the magnetic moment. `gk_gpu_init` refuses them.

Inputs, job and the script of the heat fluxes: [benchmarks/gk2-cbc-gx](../benchmarks/gk2-cbc-gx/README.md).

<a id="derivatives-of-time-averages"></a>**Derivatives of time averages.** [mean_derivative.f90](../src/core/mean_derivative.f90) fits a cubic in the parameter to the means
`y_i` of independent runs at four or more values around `p_0` and takes its slope,

```
dy/dp = sum_i c_i y_i,   error = S (sum_i c_i^2)^(1/2),   S^2 = variance of the means of runs with the same p,             (T3a)
```

with `c_i` the weights of the least-squares fit. `S` comes from runs that differ only in their initial state, so that it needs no correlation time and contains slow changes within a run.
The change of the slope against the quadratic fit is reported as truncation. It estimates the error of the lower order and is no bound. The cost is that of the runs, for every parameter anew.

| Check (CTest `mean_derivative`) | Result |
|---|---|
| `<x^2> = 1/(1 - a^2)` of the process `x' = a x + noise`, 400 ensembles of 20 runs: error of the slope over its stated error | mean 0.06, variance 1.08, expected 0 and 1.15 (Student's t with 15 degrees of freedom) |
| Lorenz equations at `r = 28`, `d<z>/dr`, against the regression of [arXiv:1202.5229](https://arxiv.org/abs/1202.5229) with three standard errors | 1.000 +- 0.007 (one standard error), 1.01 +- 0.04 |

In turbulence: 108 runs of the small Cyclone case above, 9 each at `a/L_T` = 2.09, 2.29, 2.69 and 2.89 and 72 at 2.49, 36 min on one card, give `dQ_i/d(a/L_T) = 9.0 +- 0.8` with a truncation of 0.6,
so `d ln Q_i/d ln(a/L_T) = 3.5 +- 0.3`. The spread of `Q_i` between the runs grows from 0.1 to 0.6 over this range, while (T3a) takes one value for all.

`mean_derivative FILE P0` reads a table of parameter and mean and prints value, slope and both errors.

<a id="flux-tube-stellarators"></a>**Stellarator tubes.** `line = 'FILE'` in `&gk2` reads the fields of a tube in place of an eik file. Every mode is then periodic along the
tube and `k_x = i/x0`, as in the runs of GX for [random and optimised stellarators](https://arxiv.org/abs/2502.11657). The card takes the
Dougherty operator of GK1. It acts on `h` and is symmetric in (T1), so that (T2) gains the term `(h, C h) <= 0` and the adjoint uses the same operator.
Card and CPU agree with collisions and periodic modes to 6e-15 in double and 5e-7 in single precision (CTest `gk_tube_gpu`).
Seven tubes of the data set, `<|grad x|> Q_i` over `t` from 150 to 800 with its statistical error ([data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/gyrokinetic-tube)):

| tube | MILCA, 8 x 8 velocities | own run of GX, 8 x 4 | published, 8 x 4 |
|---|---|---|---|
| 23720 | 3.41 +- 0.21 | 4.00 +- 0.33 | 4.26 |
| 25674 | 5.20 +- 0.06 | 5.16 +- 0.11 | 5.48 |
| 38436 | 26.6 +- 0.4 | 27.7 +- 0.7 | 28.7 |
| 48497 | 3.21 +- 0.08 | 3.43 +- 0.09 | 3.25 |
| 54181 | 2.15 +- 0.37 | 2.08 +- 0.44 | 2.73 |
| 54976 | 37.5 +- 0.6 | 39.0 +- 0.6 | 40.0 |
| 62182 | 79.1 +- 5.7 | | 70.8 |

Four perpendicular velocities do not resolve these tubes. From one initial state both codes differ by 20 to 27 % in `phi` of `k_y > 0` and by up to 4 % in the heat flux of tube 54976 at 8 x 4 velocities,
and by 7 to 13 % and 0.4 % at 16 x 8. In tube 23720 the heat flux differs by 2.5 % and 0.05 % ([same_state.sh](../benchmarks/gk3-stellarator-gx/same_state.sh)). The equations therefore agree. The difference
is that of the two representations of `J0`, at the nodes in MILCA and by its Laguerre series in GX. Right after the start, tube 54976, 8 parallel velocities, over `phi` of the modes `k_y > 0` with `k = |(k_x, k_y)| rho`:

| perpendicular velocities | `k < 0.5` | 0.5 to 1 | 1 to 1.5 | 1.5 to 2 | 2 to 3 | heat flux at `t = 1.5`, MILCA and GX |
|---|---|---|---|---|---|---|
| 4 | 3e-3 | 7e-2 | 0.20 | 0.36 | 0.71 | 1.0669, 1.0959 |
| 8 | 6e-5 | 7e-3 | 0.09 | 0.20 | 0.40 | 1.1231, 1.1239 |
| 16 | 2e-5 | 6e-5 | 7e-3 | 0.09 | 0.21 | 1.1241, 1.1243 |

While the
turbulence of tube 54976 still grows, the mean heat flux over `t` from 9 to 17 is 15.77 and 15.67 at 16 x 8 velocities, 0.6 % apart, and 16.04 and 15.78 at 8 x 8. Later the codes part. Both numbers are from before
`v2_hermite` [below](#flux-tube-square). Equal velocities do not give the published values either: five of the six own runs of GX lie 2 to 24 % below them with the same 8 x 4 velocities, 0.8 to 2.9 of their standard errors,
one lies 6 % above. Erratum of the published data set: its standard deviations `Q_stds`
are a copy of the means `Q_avgs`, so that the statistical error of a published value does not follow from it. The [true values](../benchmarks/gk3-stellarator-gx/README.md) are in the archive of the same record. Input and scripts: [benchmarks/gk3-stellarator-gx](../benchmarks/gk3-stellarator-gx/README.md).

<a id="flux-tube-square"></a>**The square of the parallel velocity.** The curvature drift contains `v_par^2`. MILCA squares `v_par` at the Gauss-Hermite nodes, GX takes the matrix of `v_par^2` among its Hermite functions.
Both share the functions, but not the last entry of the matrix: `<v_par^2>` of the last of `n_v` functions is `n_v - 1` at the nodes and `2 n_v - 1` in GX. At 8 parallel velocities this is
visible in the tube below. `v2_hermite = .true.` takes the matrix of GX, for comparisons at equal velocities. It is off by default, and both forms have the same limit. CTest `gk_tube_square`
checks it against the ladder of the Hermite functions. Tube 54976 with 32 x 32 x 96 points, from one initial state, over three states
([same_state.sh](../benchmarks/gk3-stellarator-gx/same_state.sh), `N=32 END=20`, the first column with `V2=.false.`):

| MILCA against GX | velocities | square at the nodes | matrix of GX |
|---|---|---|---|
| heat flux at `t = 9` | 8 x 8 | +2.4, +2.4, +2.5 % | +0.2, +0.3, +0.3 % |
| | 8 x 16 | +2.3, +2.3, +2.3 % | +0.1, +0.1, +0.1 % |
| `phi` of `k_y > 0` at `t = 9` | 8 x 8 | 7.8, 7.5, 7.2 % | 2.5, 2.3, 2.4 % |
| | 8 x 16 | 7.5, 7.3, 7.0 % | 0.6, 0.6, 0.6 % |
| mean heat flux over `t` from 6 to 20, through the saturation | 8 x 8 | -0.6, +0.1, +1.0 % | +0.1, -0.3, +0.0 % |
| | 8 x 16 | -0.4, +0.3, +0.6 % | +0.1, +0.1, -0.0 % |

What remains of `phi` at 8 perpendicular velocities falls fourfold with 16 and belongs to the two representations of the perpendicular velocity.
In the Cyclone case the square is not the cause of the different growth rates without collisions: with `v2_hermite` they change by at most 1 % at 16 x 8 velocities and stay up to 5.9 % apart (`V2=.true.` of `growth.sbatch`).

The small tube to `t = 400`, mean over `t >= 150` and over random initial states ([seeds.sh](../benchmarks/gk3-stellarator-gx/seeds.sh), [data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/gyrokinetic-tube)):

| code, velocities | `Q_i` | initial states | time per run on one RTX PRO 6000 |
|---|---|---|---|
| MILCA, matrix of GX, 8 x 8 | 34.74 +- 0.21 | 12 | 35 s |
| MILCA, matrix of GX, 8 x 16 | 33.97 +- 0.18 | 12 | 145 s on an RTX 4090 |
| MILCA, square at the nodes, 8 x 8 | 34.88 +- 0.31 | 12 | 31 s |
| MILCA, square at the nodes, 8 x 16 | 34.53 +- 0.54 | 5 | 97 s |
| GX, 8 x 8 | 33.88 +- 0.24 | 16 | 215 to 251 s |

- At 8 x 8 velocities MILCA is 2.6 % above GX, with a statistical error of 0.9 %, and the square changes the mean by less than its error. The turbulence after the first saturation therefore
  sees another difference than the square.
- With 16 perpendicular velocities the heat flux of MILCA falls by 2.2 +- 0.8 % and is 0.3 % above that of GX at 8 x 8, with an error of 0.9 %. The likely cause is the perpendicular grid, on which the codes differ.
  GX at 8 x 16 would confirm it with the same value as at 8 x 8 and refute it with another one. That run is open.
- MILCA takes a sixth of the time of GX at equal velocities.

<a id="flux-tube-electrons"></a>**Kinetic electrons and magnetic fluctuations.** [gk_tube_species.f90](../src/continuum/gk_tube_species.f90) couples any number of
flux tubes of one species by common fields. With `n`, `T`, `m`, `Z` over the reference, `v_par` over `(T_ref/m_ref)^(1/2)` and `beta = 2 mu_0 n_ref T_ref/B_ref^2`

```
q_s = h_s - (Z/T) J0 f (phi - v_par A),
sum_s n Z^2/T (1 - int J0^2 F) phi = sum_s n Z int J0 G F,                                                     (T4)
((2/beta) k_perp^2 + sum_s n Z^2/T int v_par^2 J0^2 F) A = sum_s n Z int v_par J0 G F,                          (T5)
```

and the bracket takes `J0 (phi - v_par A)`. The integrals on the left of (T4) and (T5) use the nodes of the right side, so that the large skin term cancels
without error at small `k_perp`. In the product `sum_s n T (,)_s` the two field equations are symmetric. Free-energy balance and adjoint (T3) therefore keep their
form, and the gradients of every species enter the derivatives. The change of `|B|` is left out, as on the
[line](#field-line-integral). The steps are explicit and resolve the electron transit.

| Check | Result |
|---|---|
| tangent of the nonlinear right-hand side against central differences, adjoint against the pairing | 1.8e-10, 9e-16 |
| free energy made by streaming, mirror force, drifts and bracket, over `|h| |dq/dt|` | 5e-18 |
| complex frequency against the line, `k_y rho = 0.3`, `m_e/m_i = 0.04`, `beta` = 0, 0.002, 0.015, 16 x 8 velocities, 7 turns | 0.56, 0.70, 0.35 % |
| the same with 24 x 8 and 16 x 12 velocities | 0.98, 0.97, 0.41 % and 0.51, 0.66, 0.36 % |
| with fast helium 3 as third species, 3 % of the density, `T_f = 9 T_e`, `beta = 0.002`, 9 turns and 7 turns | 0.32 and 1.20 % |
| zonal potential of an ion density `cos(8 theta)` after the electron transit, over its start, where 16 points make it alternate and where 32 resolve it | 0.0003, 0.004 |
| card against CPU, right-hand side, tangent, adjoint and ten steps, double and single precision | 5e-15, 6e-7 |
| particle fluxes of ions and electrons on the card in single precision, full Cyclone box | equal to 1.1e-7 of the largest flux, the rounding of single precision |

- The end of a chain matters with kinetic electrons: their response reaches beyond the ions. Against the line of the same length, three turns leave 10 % in the frequency, 1.5 % for the kinetic ballooning mode at `beta = 0.015`,
  five turns 2 %, seven and nine turns less than 1 %. The change with the
  velocities and with the length puts the error of the tube at 1 %, and the agreement is no better than that.
- The damping at the ends acts on `h`, which amplifies it in `phi` by `sum_s n Z^2/T` over the left side of (T4). In boxes whose chains end at small `k_perp` this exceeds
  the limit of RK4, and `gk_plasma_init` returns status 2. The Cyclone box with 192 x 64 points stays a factor of 7 below it.

- On `k_y = 0` the mode that alternates from point to point takes the derivative `i k` for `k_x > 0` and `-i k` for `k_x < 0`. Without a derivative electrons cannot stream along
  it, and 0.44 of the potential above stays.

Without the bracket, `gk_tube_plasma` against GX from one initial state, 48 x 16 x 24 points, `y0 = 10`, `beta = 0.001`, largest difference over `k_y rho` from 0.1 to 0.5 and over the 15 zonal modes
([linear.sh](../benchmarks/gk4-electrons-gx/linear.sh), [data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/gyrokinetic-tube)):

| `m_e/m_i`, `nu_i`, `nu_e` | velocities | `t` | growth rate | frequency | zonal `phi(t)` over its largest value | long-time zonal `phi`, mean over the line, over the start |
|---|---|---|---|---|---|---|
| 0.01, 0.01, 0.05 | 16 x 8 | 60 | 0.7 % | 0.4 % | 0.026 | 0.002 |
| | 16 x 16 | 60 | 0.2 % | 0.2 % | 0.020 | 0.002 |
| 2.7e-4, 1.65e-4, 0.01 | 16 x 8 | 40 | 1.5 % | 1.0 % | 0.08 | 0.007 |
| | 24 x 16 | 20 | 0.2 % | 0.2 % | 0.017 | 0.022 |

- The zonal potential settles at the same value in both codes. The traces differ most at the largest `k_x` for the heavy electrons, 1e-3 at the smallest.
- Real electrons at low collisionality need more than 16 x 8 velocities: both codes change, and come together at 24 x 16. The zonal mean of the last row covers 10 time units alone, in which the modes of the smallest `k_x` still oscillate.

The nonlinear Cyclone case with 192 x 64 x 24 points and 16 x 4 velocities gives `Q_i = 23.6 +- 0.9` and `Q_e = 7.6 +- 0.3` over `t` from 100 to 290. The published run of GX gives 23.6 +- 3.2
and 7.3 +- 0.9. Without the derivative of the alternating mode the run stays at 6.5 and 1.6. The error of the published run
allows a difference of 14 %. The comparison [from one initial state](#flux-tube-same-state) tests the equations more sharply.
A small box of 48 x 16 x 24 points and 16 x 8 velocities with `m_e/m_i = 0.01`, `nu_i = 0.01` and `nu_e = 0.05` over `t` from 50 to 150
([seeds.sh](../benchmarks/gk4-electrons-gx/seeds.sh)) gives `Q_i = 59 +- 4` and `Q_e = 35 +- 2` from 12 initial states, GX 57 +- 6 and 33 +- 4 from four. A run takes 102 s and 290 s on one RTX PRO 6000.
Input: [benchmarks/gk4-electrons-gx](../benchmarks/gk4-electrons-gx/README.md).

<a id="nonlinear-flux-tube-gpu"></a>**Flux tube with kinetic electrons and magnetic fluctuations on one GPU, implicit design.** Two kernels are
[timed](../benchmarks/gk-gpu/README.md), the explicit code of the [section above](#flux-tube-electrons) exists, the implicit one does not. Explicit codes resolve the electron transit: GX takes steps of 0.0012 `a/v_i` with kinetic and 0.041 with
Boltzmann electrons in the Cyclone case (192 x 64 x 24 points) and needs 159 min on four A100 cards against 5.5 min on one
([tables of arXiv:2209.06731](https://arxiv.org/abs/2209.06731)). With `h` the nonadiabatic part, `chi = J0 (phi - v_par A)` and `{,}` the E x B bracket

```
dh/dt + v_par dh/dl = (Z F/T) dchi/dt + N,    N = -i omega_d h + i (Z F/T) omega_* chi - {chi, h} + C[h],         (N1)
h' + dt v_par dh'/dl = h + (Z F/T)(chi' - chi) + dt N,                                                          (N2)
(phi', A')^T = (1 - R)^(-1) sum_s int d^3v (...) S h_old,    S = (1 + dt v_par d/dl)^(-1).                       (N3)
```

| Decision | Choice | Reason |
|---|---|---|
| velocity of the electrons | energy, pitch `lambda`, direction | both are constant along an orbit, so that (N2) has no mirror term. Its implicit solve is the largest cost of the Hermite-Laguerre scheme of [arXiv:2611.00675](https://arxiv.org/abs/2611.00675) |
| velocity of the ions | Hermite and Laguerre functions as in GK1, explicit | ion transit does not limit the step |
| streaming of the electrons | (N2) along the orbit, exact for a source linear in time between two points | two passes per orbit and no iteration. Trapped orbits close at their turning points, passing ones at the ends of the chain |
| fields | (N3) with the matrix `R` of every chain, computed once per step size | `phi` and `A` stay implicit together, which removes the limit of the shear-Alfven wave. About 0.2 GB in the Cyclone case (127 x 22 modes, chains shifted by 5 `k_y`) |
| `N` | explicit, several stages | its largest frequencies are the drifts and the E x B flow, as with Boltzmann electrons |
| bracket | tiles of 128 to 512 slabs, transforms in `x` for the kept `k_y` alone, then in `y` | 2.7 times faster than one batched transform in two dimensions |
| precision | single, sums of the field equations in double | error of the bracket 3.5e-7 |
| code | pointwise formulas from FortGen, loops and launches in CUDA C++, transforms by [cuFFT](https://docs.nvidia.com/cuda/cufft/) | callbacks of cuFFT are avoided: versions up to 12.5 [skip them without an error](https://github.com/JuliaGPU/CUDA.jl/issues/3623) in large batches of complex 2D transforms, and complex to real ones are untested |

Measured on an RTX PRO 6000 Blackwell Max-Q for 192 x 64 x 24 points:

| Part of one stage | Size | Time |
|---|---|---|
| bracket | 2 species, 16 Hermite functions, 8 magnetic moments | 1.57 ms |
| implicit streaming | 256 orbits in both directions | 0.46 ms |

Estimate from these times: electrons on 256 orbits in both directions and ions on 16 x 8 functions are 15360 slabs, 3.9 ms of bracket. Two solves of (N2) add 0.9 ms. With as much again for
drifts, collisions and field sums a stage takes 10 ms and a step of three stages 30 ms. At `dt = 0.04 a/v_i` the length of the GX run with kinetic electrons, 600 `a/v_i`, takes 8 min on one card. In the
published implicit scheme the drifts of fast electrons and the bracket allowed only 4 times the explicit step. Here that is 0.005 and would take 60 min.

Order of work, each with its gate:

1. linear chain with (N2), (N3) in double precision on the CPU: growth rates of the integral equation (I1) within 1e-3 at every step size used later;
2. largest stable step with the bracket, which decides the estimate above;
3. the same on the GPU: CPU result within the error of single precision;
4. Cyclone case with kinetic electrons: `Q_i = 23.6 +- 3.2`, `Q_e = 7.3 +- 0.9` of GX, then finite `beta` and a stellarator line.

**Time.** Every timing row is setup-inclusive wall time to the stated
accuracy, on the same node, against each open-source comparator of its
class.

**Comparators.**
- Open source, run by us: GX (MIT), GENE-X (MPL-2.0) and Gkeyll (MIT).
  stella joins once its licence is confirmed and enters through published
  results until then.
- Not open source, published results only: GENE, GENE-3D, ORB5, EUTERPE, XGC
  and COGENT.

## Library work

The GPU path of every library moves to FortSym and FortGen kernels for CUDA
and Metal behind a thin C launch layer. FortGen is the kernel-IR emitter of
lazy-fortran shared by FortSym and FortAD. Existing OpenACC and OpenMP-offload
leaves in FortNum stay until their CUDA and Metal replacements pass the same
gates. Each item is owned upstream, with its own reproducer and test, then
pinned:

| Library | Needed |
|---|---|
| FortGen | statement-level kernel IR with loops, neighbour access, reductions and atomic or sorted scatter ([FortGen #3](https://github.com/lazy-fortran/fortgen/issues/3)); host launch wrappers, XLA FFI handlers and Fortran `bind(c)` interfaces for batch and tensor kernels |
| FortSym | the targets FortGen gains, reachable from FortSym expressions |
| FortNum | one device-array, stream and launch layer for CUDA and Metal; batched GPU FFT with JVP/VJP; GPU Krylov with the adjoint of the converged solve; device Threefry and Sobol; ring gyroaverage and J_0 device leaves |
| FortSparse | the full solver set on the GPU: LU and LDLT, real and complex, sparse matrix-vector products, Krylov, AMG and auxiliary-space Maxwell (AMS) preconditioners with transposed application, each with JVP and VJP |
| FortFEM | particle gather and its transpose on B-spline and Whitney spaces; 3D polar regularity at the axis; matrix-free sum-factorised GPU apply; batched semi-Lagrangian spline interpolation with its VJP |
| FortAD | reverse mode of offloaded loops with neighbour access |

A GPU path of these libraries is accepted only when it passes, on a device
and without host fallback:
- every oracle of the CPU path;
- the adjoint identity of its JVP and VJP;
- repeatability on repeated runs;
- the CUDA memory and race checkers (compute-sanitizer) without findings;
- a run at the device-memory limit that fails with a status, not a crash;
- setup-inclusive and resident timings against the CPU path.

The device run is recorded in the pull request.

## Sources

The full texts are read before the rung that uses them is frozen.

1. H. Sugama, Phys. Plasmas 7, 466 (2000), doi:10.1063/1.873832.
2. A. J. Brizard and T. S. Hahm, Rev. Mod. Phys. 79, 421 (2007).
3. A. Bottino and E. Sonnendrücker, J. Plasma Phys. 81, 435810501 (2015),
   doi:10.1017/S0022377815000574.
4. A. Mishchenko, M. Cole, R. Kleiber and A. Könies, new variables for
   gyrokinetic electromagnetic simulations, Phys. Plasmas (2014), to obtain.
5. P. Angelino et al., Phys. Plasmas 13, 052304 (2006), doi:10.1063/1.2193947.
6. F. Jenko, W. Dorland, M. Kotschenreuther and B. N. Rogers, Phys. Plasmas
   7, 1904 (2000), doi:10.1063/1.874014.
7. D. Michels et al., Phys. Plasmas 29, 032307 (2022), doi:10.1063/5.0082413.
8. M. Barnes, F. I. Parra and M. Landreman, J. Comput. Phys. 391, 365 (2019),
   doi:10.1016/j.jcp.2019.01.025.
9. N. R. Mandell et al., J. Plasma Phys. 90 (2024),
   doi:10.1017/s0022377824000631.
10. M. Dorf et al., Contrib. Plasma Phys. 54, 517 (2014),
    doi:10.1002/ctpp.201410023.
11. G. Dif-Pradalier, V. Grandgirard et al., Commun. Nonlinear Sci. Numer.
    Simul. 13, 65 (2008), doi:10.1016/j.cnsns.2007.05.004.
12. A. M. Dimits et al., Phys. Plasmas 7, 969 (2000).
13. E. Sonnendrücker, A. Wacher, R. Hatzky and R. Kleiber, J. Comput. Phys.
    295, 402 (2015), doi:10.1016/j.jcp.2015.04.004.
14. H. Qin and W. M. Tang, Phys. Plasmas 11, 1052 (2004).
15. M. Kraus, K. Kormann, P. J. Morrison and E. Sonnendrücker, J. Plasma
    Phys. 83 (2017), doi:10.1017/S002237781700040X.
16. B. Perse, K. Kormann and E. Sonnendrücker, arXiv:2002.09386 (2020).
17. A. González-Jerez et al., J. Plasma Phys. 88, 905880310 (2022),
    doi:10.1017/s0022377822000393.
18. A. Könies et al., Nucl. Fusion 58, 126027 (2018),
    doi:10.1088/1741-4326/aae4e6.
19. A. Di Siena et al., Nucl. Fusion 58, 054002 (2018),
    doi:10.1088/1741-4326/aaaf26.
20. G. J. Wilkie et al., J. Plasma Phys. 81, 905810306 (2015), arXiv:1408.4967.
21. J. Citrin et al., Plasma Phys. Control. Fusion 56, 015008 (2014),
    arXiv:1303.2217.

Open-source repositories (commit recorded when first run): GX (MIT,
commit 3865a53778862e1686f414bf6f416339e24887c9: conventions of GK1 and
GK2; its Miller module generated the Cyclone fixtures in `test/data/gk-cbc`,
`cbc32` as every 16th point of a run with 512 points per `2 pi` and
`nperiod = 2`, `cbc24` from GX's nonlinear Cyclone input),
GENE-X (MPL-2.0, commit 7e00e13: the conservative Lenard-Bernstein/Dougherty
finite volumes of `src/operators/collisions/op_coll_lbd_cpu_s.f90` behind
`dougherty_fv_apply`, and the Strang splitting with RKC collision steps of
`src/timestep/strang_splitting_s.f90` behind `rkc_stages`), Gkeyll (MIT),
gyselalibxx (MIT), PSYDAC (MIT). Run only, for the fast ions: GS2 (MIT,
commit 4d8c94b).
