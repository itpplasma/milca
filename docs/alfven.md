# Shear-Alfvén continuum (P1h stage A1)

Stage A1 of [P1h](stability-alfven.md)
starts with the continuous spectrum of shear Alfvén waves on the flux surfaces
of a 3D equilibrium given in Boozer coordinates `(s, theta, phi_B)`, with `s`
the normalized toroidal flux, `psi' = dpsi_tor/ds` and the geometric Jacobian
`sqrt g = X_s . (X_theta x X_phiB)` of the [Boozer file](../src/equilibrium/boozer_file.f90).

## Model

Ideal MHD at low beta with the slow sound wave decoupled. On one surface the
potential `Phi(theta, phi_B)` makes the field-line bending and the inertia
stationary [1, eq. 5]:

```
int |sqrt g| (|grad s|^2/B^2) ( |B.grad Phi|^2 - mu0 rho omega^2 |Phi|^2 ) dtheta dphi_B = 0,     (1)
B.grad = (psi'/sqrt g) (iota d_theta + d_phi_B).                                                   (2)
```

With `Phi = sum_j x_j exp(i(m_j theta - n_j phi_B))` and `k_j = m_j iota - n_j`,
(1) is the Hermitian generalized eigenproblem

```
A x = mu0 rho omega^2 M x,                                                                         (3)
A_ij = k_i k_j < psi'^2 |grad s|^2/(B^2 |sqrt g|) e_ij >,    M_ij = < |sqrt g| |grad s|^2/B^2 e_ij >,  (4)
e_ij = exp(i((m_j - m_i) theta - (n_j - n_i) phi_B)),                                              (5)
```

with `< >` the average over one field period. Harmonics whose `n` differ by a
non-multiple of the field period do not couple. On a stellarator-symmetric
surface the real cos (`parity = +1`, as in STELLGAP) or sin (`parity = -1`, as
in AE3D) sector replaces (5) by half the sum of the difference and the sum
phase, `A_ij = k_i k_j (C_b(d) - p C_b(s))/2`, `M_ij = (C_i(d) + p C_i(s))/2`.

The two weights of (4) are FortSym leaves
([gen_alfven_continuum.f90](../gen/gen_alfven_continuum.f90)). Their Fourier
averages come from a uniform `ntheta x nphi` grid, and the dense problem (3)
is solved per surface by FortNum's `zhegv`, in parallel over surfaces.
`alfven_continuum INPUT` prints `s`, `f = omega/2 pi` and the dominant harmonic
of each branch.

## Verification

| check | case | result |
|---|---|---|
| cylinder limit `omega = |k| v_A/R0` | circular file, `R0/a = 2000` | 15 branches within 1e-3 (CTest `alfven_continuum_cylinder`) |
| parity identity | helical stellarator-symmetric file | complex spectrum on `S` and `-S` equals cos plus sin spectra on `S` to 1e-10 |
| CTOK tokamak [2], `n = 2`, `m = 0..12` | public STELLGAP/AE3D test problem | 99 surfaces: ALFVEX [R8] within 9.3e-6 (mean 1.4e-6), STELLGAP [R7] within 0.78 % (mean 0.50 %), the same as ALFVEX against STELLGAP |
| Landreman-Paul QA [3], VMEC++ `ns = 201` | 43 harmonics of the odd family, cos sector | 200 surfaces: ALFVEX within 4.5e-5 (mean 8e-7), STELLGAP within 0.30 % (mean 0.23 %), the same as ALFVEX against STELLGAP |
| W7-X, VMEC++ example deck, beta 4 % | 43 harmonics of the `n = 1` family, cos sector | 98 surfaces: ALFVEX within 2.2e-4 (mean 6.8e-6), STELLGAP within 0.20 % (mean 0.18 %), the same as ALFVEX against STELLGAP |
| precise QA of Knyazev et al. [4], archived finite-beta `boozmn` | AE3D's 162 harmonics of the `n = 0 mod 2` family, cos sector | 47 surfaces: ALFVEX within 1.6e-4 (mean 2.2e-5), archived STELLGAP within 3.0 % (mean 0.83 %), the same as ALFVEX against STELLGAP |

STELLGAP evaluates the metric on full-grid surfaces by averaging the
neighbouring half surfaces and labels surface `k` as `k/(ns - 1)`, which lies
at `(k - 1)/(ns - 1)`. Its remaining offset of 0.2 to 0.8 % comes from its
metric code `xmetric`, which samples `theta = 2 pi j/(ith - 1)` with the
endpoint repeated, while the continuum code transforms the data as
`2 pi j/ith`. With `xmetric` sampling `2 pi j/ith` and the label corrected,
STELLGAP differs from MILCA by a mean of 1.1e-6 (QA), 4.3e-6 (W7-X) and 7e-5
(CTOK, `s < 0.94`). booz_xform leaves modes above `m = 12` at its noise floor near the
axis, so the Boozer reader divides each mode only by the power of `s`
its data show there (`data_power`), which keeps the radial derivative of
these modes free of amplified noise.

Input files, scripts and commands are in
[benchmarks/alfven](../benchmarks/alfven/README.md). STELLGAP was built from ORNL-Fusion/Stellgap
9be3aa959bb36bd8c47e8598b6ed283e57a45336 with LIBSTELL of STELLOPT
c761def7d7ba6038840a77da6d4c18a503686778 and reproduces the published CTOK
answer to 1.2e-7. ALFVEX ran at uwplasma/ALFVEX cb7f1dabe7 (2.1.0), VMEC++ and
booz_xform as PyPI packages, the conversion to `.bc` with libneo's
`booz_xform_to_bc`.

## Global modes

The reduced ideal-MHD weak form of AE3D [5, eq. 4], without the current and
pressure terms, for the electrostatic potential `phi`:

```
omega^2 int mu0 rho/B^2 grad(phi~)* . grad(phi) dV = int grad(u~)* . grad(u) dV,           (6)
u = b.grad(phi) = B/(G + iota I) (iota d_theta + d_phi_B) phi,                              (7)
```

with the full contravariant metric of `(s, theta, phi_B)` (FortSym leaf
`alfven_inverse_metric`). `phi = sum_a f_a(s) exp(i(m_a theta - n_a phi_B))`
over one toroidal family, `f_a` in C0 Lagrange elements of order 1 to 3 on
`[s_in, s_out]` with Gauss quadrature, `phi = 0` at `s_out` and for `m /= 0` at
`s_in`. (6) is a Hermitian banded pencil `A x = omega^2 M x`
([alfven_global.f90](../src/mhd/alfven_global.f90)). The modes nearest a target
come from shift-invert Lanczos in the `M` inner product on the band LU of
`A - sigma M`, a dense solve gives all of them. `alfven_global INPUT` prints
frequency, residual, dominant harmonic and its peak, optionally the profiles.

| check | case | result |
|---|---|---|
| uniform cylinder | flat iota, constant B, `R0/a = 2000` | every radial mode at its continuum value within 1e-3 (CTest `alfven_global_modes`) |
| shift-invert | public tok02 tokamak, `n = 1`, `m = 0..5` | the six values nearest the target equal the dense ones to 1e-8 |
| ITPA-EP TAE [6], VMEC++ `ns = 201` | `n = 6`, `m = 5..16`, hydrogen 2e19 m^-3 | TAE 65.6852 kHz (omega = 4.127e5 rad/s), converged to 1e-9 with cubic elements, ALFVEX on the same file 65.6835 kHz (200 linear elements, MILCA's linear-element error there 3.1e-5), m = 10, 11 profiles coincide, inside the published MHD band 3.9 to 4.4e5 rad/s [6, fig. 2a] |
| CTOK [2] | `n = 2`, `m = 0..12`, AE3D's density | no isolated TAE: the `m = 2` modes peaked at `s = 0.435` between 265 and 280 kHz multiply with resolution (4, 9 and 15 with 98, 196 and 392 quadratic elements), so they belong to a continuum branch. ALFVEX's 266.98 kHz is one of them. AE3D's 337.9 kHz moves to 266.3 kHz with the `iota'` corrections of ORNL-Fusion/AE3D#6 |
| W7-X, as the continuum row | 43 harmonics of the `n = 1` family, 120 cubic elements | gap modes at 90.238, 100.731 and 231.098 kHz, peaks at `r/a` 0.80, 0.82 and 0.76, against ALFVEX 90.238, 100.731 and 231.096 kHz (within 1.1e-5). Both are extrapolated: MILCA's `s_out` to 1, where ALFVEX puts `phi = 0`, and ALFVEX's radial spacing to zero. These edge-near modes move by 1e-3 between `s_out = 0.9948` and 1 |
| precise QA [4] | as the continuum row, 48 elements, `s = 0.01..0.98` | the 26 to 35 kHz gap is crossed by continuum branches of the highest harmonics (`m = 25, 26`). The modes there multiply from 7 to 34 between linear and cubic elements, so no isolated mode exists to match the archived AE3D mode at 30.31 kHz |

Element orders 1, 2 and 3 converge as `h^2`, `h^4` and `h^6` in the TAE
frequency.

## Full ideal-MHD continuum

The continua of the compressible ideal-MHD operator of `milca_ideal_flux`
(docs/stability.md), shear Alfvén and slow together, on any chart of that
module (VMEC, PEST or Boozer angles of `milca_flux_sfl`). In the limit of
large radial wave number the radial density goes to zero, `D^rho -> 0`, while
its radial derivative `D^rho_rho` stays finite. The energy density
`D^H T^T C T D` of `flux_point` holds no radial derivative of `D^theta` or
`D^zeta` (`J delta B^i = d_j(D^i B^j - D^j B^i)`, `J div xi = d_i D^i`). The
angular shape of `D^rho_rho` is free, so it is eliminated at every point:

```
W_eff = W - W_{:,r} W_{r,:}/W_{r,r},   r the jet of D^rho_rho.                          (28)
```

Eliminating it only within a truncated harmonic set leaves perpendicular
compression in 3D: on W7-X the single harmonic `(1, -1)` then sits at
480 kHz instead of 26 kHz. The tangential densities are written in the field-aligned pair
`(mu, eta)`:

```
xi = mu B + eta (B x grad rho)/B^2,
D^theta = J mu B^theta + eta B_zeta/B^2,   D^zeta = J mu B^zeta - eta B_theta/B^2,         (29)
```

so that one harmonic of `eta` is the displacement of one harmonic of the
reduced stream function. With the harmonics `e^{i(m_a theta + n_a zeta)}` of
`mu` and `eta`, the surface `rho` gives the Hermitian pencil

```
K x = lambda M x,  K = <J^H W_eff J>,  M = <J^H rho T0^T T0 J>,                          (30)
```

with `<.>` the angle average over one field period and `J` the jets of (29),
whose angular derivatives are central differences
([ideal_flux.f90](../src/mhd/ideal_flux.f90), `flux_continuum`).
`ideal_continuum_vmec INPUT` prints `f = sqrt(lambda B0^2/(mu0 rho))/(2 pi)`
and the binormal share of the kinetic energy of each eigenvector.

| check | case | result |
|---|---|---|
| screw pinch with pressure, `gamma = 5/3` | `m = 1, 2, 3`, `n = -1` | `rho lambda = F^2` and `lambda = gamma p F^2/(B^2 + gamma p)`, `F = m B_theta/r + n B_z/R0`, to rounding; binormal share 1 and 0 (CTest `ideal_flux_continuum`) |
| same, relabeled angle `theta + 0.3 rho^2 sin theta` | 7, 13, 19 harmonics | `F^2` to 2e-11, 2e-15, 7e-16 |
| same, helically twisted angle, two periods | 15, 45, 91 harmonics | `F^2` to 6e-6, 8e-9, 5e-12 |
| ITPA tokamak at `beta = 1e-6`, `gamma = 0` | `n = -6`, `m = 5..16` | the six lowest branches equal the reduced continuum of `alfven_continuum` at `s = 0.5` to the last printed digit (33.46 to 356.55 kHz); only the top branches of the window differ |
| W7-X, VMEC++ example deck at `beta = 4e-5`, `gamma = 0` | 133 Boozer harmonics, 40 surfaces | the reduced continuum within 1.4e-4 (median) above 150 kHz, 7.2e-4 between 50 and 150 kHz and 1.7e-2 below 50 kHz |
| same deck at `beta = 4 %`, `gamma = 5/3` | same | Alfvén and slow branches hybridize, most binormal shares lie between 0.2 and 0.8; the branches with share above 0.5 differ from the reduced continuum by 4 to 6 % (median), which keeps neither pressure nor sound |

The 40 surfaces of either case take 114 s on 24 threads of an M3 Ultra.

Below 50 kHz the branches have the smallest `k_par`, and the two models
differ by a few percent there. The difference does not shrink with the
harmonic window or with the pressure: the same deck with the pressure scaled
to `beta = 4e-5` and `4e-7` gives a median of 2.0e-2 and 2.05e-2 below 50 kHz.
It is open.

### Global modes

The global operator of `milca_ideal_flux` takes the unknowns of (29) when
`flux_space_init` gets `aligned`, with the radial density scaled by `B^2`:

```
D^rho = E/B^2,   E in S_p,   mu, eta in S_(p-1).                                         (31)
```

At low beta the stiff fast-wave energy is
`B^2 |div xi_perp + 2 kappa.xi_perp|^2 ~ |div(B^2 xi_perp)|^2/B^2`, and
`(E, eta B_zeta, -eta B_theta)` is the density of `B^2 xi_perp`. Where
`B_theta` and `B_zeta` are flux functions, as in Boozer angles, its divergence
maps each harmonic of `(E, eta)` into the same harmonic, as the densities do
in the hybrid pair of `milca_ideal_cylinder`. Without the factor `B^2` it does
not, and the stable spectrum gets modes off the continuum that follow the
rigid core. `ideal_alfven_vmec` therefore requires Boozer angles for (31).

| check | case | result |
|---|---|---|
| screw pinch, core at `rho = 0.2` | kink, and `gamma = 5/3` unstable mode | densities within 1.3e-10 and 1e-9 (CTest `ideal_flux_aligned`) |
| Solov'ev torus in Boozer angles, core at 0.1 | internal kink | densities within 2.7e-4 |
| same | 8 stable `n = 1` modes nearest `omega^2 = 0.05` | on the full continuum at their peak radius within 2.1e-2, one radial element; without `B^2` five of them lie 0.17 to 0.40 off (CTest `ideal_flux_tokamak_aligned`) |
| W7-X at `beta = 4e-5`, 133 harmonics, 48 elements | 16 modes nearest 90 kHz, core at 0.1 and at 0.3 | the same spectrum for both cores, every mode on a shear-Alfvén branch at its peak within 1e-3 to 2e-2; before, all 16 sat next to the core |
| same deck, `m = -4..18`, `n = -1 + 5k`, core at 0.1 | 16 modes nearest 114.7 kHz | a gap mode with dominant `(12, -11)` at 50 %, peak at `rho = 0.50`, inside the continuum gap 97 to 121 kHz there (crossings at `rho = 0.385` and 0.62). It does not move with 48, 64 or 96 elements (113.351 kHz at `|k| <= 3`) and moves by 9e-4 with `m <= 22`. In the sidebands it converges as reduced MHD (`alfven_global`, same harmonics) does: `|k| <= 3, 4, 5` give 113.351, 111.622, 111.440 kHz against 113.291, 111.591, 111.399 kHz (5e-4, 2.8e-4, 3.7e-4), and reduced MHD reaches 111.366 kHz at `|k| <= 6`. The other modes of the window lie on continuum branches, sit next to the core and vanish with 64 elements, or follow the edge `m` of the window |

## Orbit spectrum (stage A2)

Thin guiding-centre orbits on one surface of an axisymmetric Boozer field,
with `lambda = eta B`, `v_par = sigma v sqrt(1 - eta B)`, `q = 1/iota` and a
perturbation `delta B = Re(dB_n(theta) e^{i n phi_B})`:

```
theta_dot = v_par iota B/(G + iota I),                                                      (8)
Omega_tB = (m v^2/(Z e)) q/(2 psi' B) (-(2 - eta B) dB/ds
           + 2 (1 - eta B) iota B/(G + iota I) (dI/ds + q dG/ds + G dq/ds)),                (9)
H_mb = <(m v^2/2) (2 - eta B) (dB_n/B) e^{i n q theta(t)} e^{-i k omega_theta t}>_orbit,   (10)
R = k omega_theta + n (Omega_tE + <Omega_tB>),  k = mb (trapped), mb + n q (passing),      (11)
```

with `omega_theta = 2 pi/tau` (signed for passing orbits), `<>` the time
average over one bounce or transit and `Omega_tE` the E x B rotation. At
`omega = 0` the collisionless resonant torque on a Maxwellian is

```
dT/ds = sgn(psi' iota) pi^3 n^2/(Z e) sum_mb int deta sum_{R(v) = 0}
        v^3 tau |H_mb|^2 f0(v) (A1 + A2 u^2)/|dR/dv|,                                         (12)
A1 = n'/n + Z e Phi'/T - 3 T'/(2 T),  A2 = T'/T,  Phi' = -Omega_tE iota psi',  u = v/v_th,
```

from `dP_phi/dt = -(pi n/2) int dGamma delta(R) |H_mb|^2 n dF/dp_phi` and the
thin-orbit phase-space volume `2 pi^2 v^3 |psi' iota| tau dv deta ds`. `R`
is quadratic in `v` at fixed `eta`, so the roots are exact. Each orbit leg is
a composite Chebyshev rule whose panels shrink towards the slow passage over
the maximum of `B`, and `eta - 1/B_max = span e^{-y}` is integrated in `y`
by adaptive Gauss-Kronrod, which resolves the logarithmic slow-down at the
trapped-passing boundary ([orbit_spectrum.f90](../src/mhd/orbit_spectrum.f90)).
`orbit_spectrum INPUT` prints the torque per harmonic and orbit class or the
orbit data of given `(class, eta)`.

| check | case | result |
|---|---|---|
| constant `B` | passing orbits, `m = 0` perturbation | `v tau = 2 pi (G + iota I)/(|iota| B sqrt(1 - eta B))` and `H_mb = delta_mb0 (2 - eta B) dB_n/B` to 1e-10 (CTest `orbit_spectrum_limits`) |
| `B = B0 (1 - eps cos theta)` | deeply trapped orbits | `omega_b -> v (iota B_min/G) sqrt(eta B0 eps/2)`, converging with the bounce amplitude |
| NEO-RT [7] golden-record case | AUG-like deuterium, `s = 0.5`, `|n| = 2` perturbation file | 400 resonances of NEO-RT's ledger: `omega_theta` and `tau` median below 1e-6, at most 1.3e-3, `|H_mb|^2` median 1e-6, at most 1.2e-4. Torque per harmonic within 4e-4 of NEO-RT at 8192 speeds, total -0.21490 against -0.21494 N m. NEO-RT's default 512 speeds miss two passing harmonics by 0.4 and 1.3 % |

The perturbation file holds `delta B = Re sum (bmnc - i bmns) e^{i(m theta + n phi)}`,
the NEO-2 convention that NEO-RT and the NTV kernel of
[drift-kinetics.md](drift-kinetics.md) use. MILCA turns the file's
left-handed chart around (`phi -> -phi`), so its co-passing orbits are
NEO-RT's counter-passing ones and the torque changes sign.

### Wells on 3D surfaces

On a 3D Boozer surface `|B|` varies along the field line
`phi_B = phi0 + q theta`. Trapped orbits then sit in several wells per
poloidal turn, and their bounce averages depend on the line label
`alpha = theta - iota phi_B`. A well of `eta` is an interval of `eta B < 1`
between two turning points. Per well,

```
v tau = 2 int dtheta/(h_theta sqrt(1 - eta B)),  h_theta = iota B/(G + iota I),             (12a)
J/(m v) = 2 int sqrt(1 - eta B)/h_theta dtheta,                                              (12b)
<s_dot> tau = (m v^2/(2 Z e)) 2 int S/(v h_theta sqrt(1 - eta B)) dtheta,
S = -(2 - eta B)(G dB/dtheta - I dB/dphi_B)/(B psi' (G + iota I)),                           (12c)
<alpha_dot> tau = (m v^2/(2 Z e)) 2 int (A - iota' S phi_B)/(v h_theta sqrt(1 - eta B)) dtheta,
A = ((2 - eta B) G dB/ds/B - 2 (1 - eta B) G' - iota (2 (1 - eta B) I' - (2 - eta B) I dB/ds/B))/(psi' (G + iota I)),   (12d)
```

with `S` and `A` the radial and binormal drift per `m v^2/(2 Z e)` from the
White-Chance equations at zero orbit width, ' = d/ds, `alpha = theta - iota phi_B`
and `phi_B = -alpha/iota + q theta` on the line, which fixes the origin of the
secular shear term `-iota' S phi_B`. The substitution `theta = c + h sin t` between the
turning points removes the inverse square root, and Gauss-Legendre points in
`t` integrate the rest ([orbit_wells.f90](../src/mhd/orbit_wells.f90)).

| check | case | result |
|---|---|---|
| `B = B0 (1 - eps cos theta)`, `eps = 0.1` | deeply trapped, `1 - eta B_min = 1e-6` | `v tau = 2 pi ((G + iota I)/(iota B_min)) sqrt(2/(eta B0 eps))` to 6e-7, `<s_dot> = 0` to 1e-13 |
| `B = B0 (1 - 0.08 cos(theta - 4 phi_B))` | quasi-helical, 19 wells | `<s_dot> tau` below 2e-11 |
| `B` with `(m, n) = (1, 0), (1, 5), (0, 5), (2, 5)` | generic, 5 wells over four poloidal turns | `<s_dot> tau = (1/(Z e psi')) dJ/dalpha` (Northrop) to 2e-7, `dJ/dalpha` by central differences in `phi0` (CTest `orbit_wells_invariants`) |
| same, with `B`, `G`, `I` and `iota` linear in `s` | 5 wells | `<alpha_dot> tau = -(1/(Z e psi')) dJ/ds` at fixed `alpha` to 2e-6 |

### 1/nu transport of the wells

At `nu << omega_alpha` the binormal drift drops out of the bounce-averaged
equation, field lines decouple, and pitch-angle scattering
`(4 nu/(v tau)) d_lambda(lambda I d_lambda g)`, `I = int B^-1 sqrt(1 - lambda B) dl`,
balances the radial drift. Integrated from the bottom of each well,

```
lambda I d_lambda g = -(v/(4 nu)) Upsilon F_M H,   H(lambda) = int_lambda^(lambda_bottom) <s_dot> tau dlambda',   (12e)
```

and `H` of a merged well is one integral over the merged region, so the
well tree needs no matching. With `<s_dot> tau` from (12c) and
`int (2 - lambda' B)/sqrt(1 - lambda' B) dlambda' = (2/(3B)) sqrt(w) (4 - lambda B)`,
`w = 1 - lambda B`, the flux is the effective ripple of Nemov et al. [9],

```
eps_eff^(3/2) = (pi R0^2/(8 sqrt 2)) (int dphi/B^2)/(int dphi |grad psi|/B^2)^2 int db' sum_wells H_j^2/I_j,   (12f)
H_j = int dphi sqrt(w)/B^2 (4 B0/B - lambda B0) k sqrt(lambda B0),   I_j = int dphi sqrt(w)/B^2,
k = (G dB/dtheta - I dB/dphi_B)/(G + iota I) = |grad psi| k_G,   b' = 1/(lambda B0),
```

along one field line of many poloidal turns, with `|grad psi| = psi' |grad s|`
([wells_ripple.f90](../src/mhd/wells_ripple.f90), `wells_eps_eff BC R0 B0 N_TURNS S...`, which also prints
[Gamma_c](wall-loads.md#fast-measures-of-the-losses)). The wells are searched with eight samples per shortest wave of `B` on the line
(`orbit_wells_samples`), since the 50 coils of W7-X give `B` about 60 short waves per poloidal turn. With 64 samples per turn the ripple of W7-X came out 6 % low.

| check | case | result |
|---|---|---|
| `B = B0 (1 - 0.08 cos(theta - 4 phi_B))` | quasi-helical | `eps_eff^(3/2)` 3e-30 (CTest `wells_ripple_limits`) |
| same `+ delta B0 cos theta` | `delta = 1e-3, 2e-3` | ratio 3.98, `delta^2` |
| `B = B0 (1 - 0.1 cos(40 phi_B) + 1e-3 cos theta)`, 108 wells per turn | limit of short wells: mean of `sin(theta)^2` times an integral over one well | 3e-4, expected error `(2 pi iota/40)^2 = 3e-3` (same CTest) |
| W7-X, VMEC++ low beta, C++ booz_xform | `s = 0.1, 0.25, 0.5, 0.75`, 40 turns | NEO within 0.2 to 0.9 % once its booz_xform phase sign is fixed; `<|grad s|>` equals the VMEC `A/V'` within 3e-4 |
| [7 stellarators](../benchmarks/effective-ripple), `s = 0.5` | NEO of STELLOPT, same Boozer harmonics | 64 levels of `B`, 60 turns: within 0.4 % on 5 surfaces, 1.5 % in CSX, 13 % in NCSX, whose `iota` is within 1e-4 of 3/7, 2 % after 240 turns. 16 levels: 1.3 % in W7-X, 3.0 % in ARIES-CS, 4.6 % in CSX |

### Binormal drift and the superbanana plateau

With the binormal drift the wells couple across field lines. At one speed
([wells_kinetic.f90](../src/mhd/wells_kinetic.f90))

```
R d_alpha g + nu d_lambda(lambda I d_lambda g) = -d,   R = <alpha_dot> tau + e tau,   g = 0 at lambda_c,   (12g)
```

with `d = <s_dot> tau` and `<alpha_dot> tau` from (12c, 12d) and `e` the
E x B rate `Phi'/psi'`. The lines are consecutive period segments of one
field line, `alpha_k = (k - 1) iota P mod 2 pi`, so each well belongs to
exactly one segment, and a well crossing the cut continues in the
neighbouring segment. Finite volumes in `lambda` follow the well tree and
conserve the collisional flux where wells merge. Wells longer than two
periods count as passing, so every segment sees the same trees. Along each
well family the advection is a centred difference between the wells of
alpha-adjacent segments, matched one to one by position along the line.
Where two wells merge along alpha, both link to the merged well with the
rate of the smaller one. The centred differences of the advective term are
exactly skew, so the flux is a sum of squares from collisions and the
chain ends, which absorb where the drift leaves them and are free where it
enters (upwind). Off resonance it carries no flux; near omnigeneity the
rate `R` is averaged over each level, as `omega_alpha` is alpha-independent
there at leading order [10].

| check | case | result |
|---|---|---|
| no binormal drift | five periods, several wells per period | `nu F` against the closed-form `<sum int H^2/(lambda I) dlambda>`: 9e-4 and 4e-3 for 32 and 64 levels (CTest `wells_kinetic_limits`) |
| superbanana plateau | `B = B0 (1 - 0.1 cos theta + 1e-3 cos(theta - 3 phi))`, the precession reverses at `lambda_r` | `F = A + B sqrt(nu)` from `nu = 1e-6, 3e-7` with 1024 levels gives `A` 2 % above `F_res = iota^2 pi sum_k |d_k|^2/(|k| |R'|)` (CTest `wells_kinetic_resonance`, slow, gate 5 %) |

## Fast-ion drive of a shear-Alfven mode (stage A2 at omega_A)

In this section the mode of (6) is written with `N = -n` as
`phi = Re sum_a f_a(s) e^{i(m_a theta + N phi_B) - i omega t}`, `f_a` the
components of the eigenvector `x`, and `v_d` is the magnetic drift of the
guiding centre. With `E_par = 0`, `A_par = b.grad(phi)/(i omega)`. Along an
unperturbed orbit `d phi/dt = -i omega phi + v_par b.grad(phi) + v_d.grad(phi)`,
so that

```
delta H = Z e (phi - v_par A_par) = Z e (v_d.grad(phi) - d phi/dt)/(i omega).              (13)
```

At resonance the total derivative has no harmonic, and the orbit harmonics
(10) are those of `Z e v_d.grad(phi)/(i omega)`. At zero orbit width the
drift is that of the White-Chance equations of
[boozer_orbit.f90](../src/equilibrium/boozer_orbit.f90) for vanishing
parallel gyroradius, per `m v^2/(2 Z e)` with `D = G + iota I`:

```
s_dot = -(2 - eta B) G dB/dtheta/(B psi' D),
theta_dot_d = ((2 - eta B) G dB/ds/B - 2 (1 - eta B) dG/ds)/(psi' D),                       (14)
phi_dot_d = (2 (1 - eta B) dI/ds - (2 - eta B) I dB/ds/B)/(psi' D).
```

`phi_dot_d - q theta_dot_d` is (9) without its secular `G dq/ds` term. In (10)
the factor `(m v^2/2)(2 - eta B) dB_n/B` is replaced by

```
delta H_N/(m v^2/2) = sum_a (s_dot df_a/ds + i (m_a theta_dot_d + N phi_dot_d) f_a) e^{i m_a theta}/(i omega).   (15)
```

In the frame rotating with `omega/N` the mode is static. The resonance (11)
and the torque (12) then hold with

```
Omega_tE -> Omega_tE - omega/N  (in R and in Phi' of A1),   P = (omega/N) T,                (16)
W = (1/2) int rho |grad phi|^2/B^2 dV = (2 pi)^2 x^H M x/(2 mu0),   gamma = -P/(2 W).       (17)
```

`T` is the torque (12) on the fast ions integrated over `s`, `P` the power
they receive and `W` the time-averaged energy of the wave, kinetic and
magnetic. `M` holds angle averages (`ca`, `cm` of
[alfven_global.f90](../src/mhd/alfven_global.f90)), hence `(2 pi)^2`. The
eigenvector serves both propagations `(N, +omega)` and `(N, -omega)`. Only the
one along the fast-ion diamagnetic drift is driven. `tae_drive INPUT`
([tae_drive.f90](../app/tae_drive.f90)) takes the propagation from the sign
of its target frequency `f_target`, solves for the mode, evaluates `f_a` and
`df_a/ds` on Gauss-Legendre surfaces and prints `W`, `dP/ds` per orbit class,
`P` and `gamma`.

| check | case | result |
|---|---|---|
| weak ripple | `B = B0 (1 - eps0 s cos theta)`, deeply passing orbit, one harmonic | `|H_{m+-1}|/(m v^2/2) = |eps0 m f -+ eps0 s df/ds|/(|psi'| omega)` to 3e-4 (CTest `orbit_spectrum_limits`) |
| ITPA-EP TAE [6], resolution | Maxwellian deuterons, `T_f = 400 keV`, the published density profile | `gamma = 8.655e4 1/s`, changing by 0.9 % from 24 to 48 surfaces and by less than 3e-4 with the `mb` range, `u_max` and the tolerance |
| ITPA-EP TAE [6], zero orbit width | `T_f = 25 ... 800 keV` | against CAS3D-K's zero-orbit-width line, digitized from [6, fig. 1a]: -22 % at 150 keV, -8 % at 200 keV, +2 % at 250 keV, +10 % at 300 keV, +16 % at 346 keV |

In the ITPA input the driven propagation has `f_target < 0`. CAS3D-K's mode
carries the background pressure gradient and its frequency is 4.01e5 rad/s. With that frequency
instead of MILCA's 4.127e5 rad/s, `gamma` moves by 4 to 6 %. The remaining
difference lies in the mode and is not resolved here. `itpa_drive.py` in
[benchmarks/alfven](../benchmarks/alfven/README.md) writes the inputs and runs
the scan.

### Finite orbit width

A finite-width orbit keeps its total energy `E`, magnetic moment `mu` and
canonical toroidal momentum per unit charge `P_zeta = rho G - psi_p` [T m^2],
`rho = m v_par/(Z e B)` and `psi_p` the poloidal flux per radian. It follows
the White-Chance equations of
[boozer_orbit.f90](../src/equilibrium/boozer_orbit.f90), integrated in time
from the point `(s0, theta0)` where it crosses the poloidal angle `theta0` of
the minimum of `B` on the surface `s0`. There `B0 = B(s0, theta0)`,
`lambda0 = mu B0/E`, `v` is the speed and `sigma` the sign of `v_par`. One
period `tau` ends when `theta` has advanced by `2 pi` (passing, poloidal
frequency `omega_theta = 2 pi sigma_theta/tau` with the sign of `theta_dot`)
or returns to `theta0` in the starting direction (trapped,
`omega_theta = 2 pi/tau`). `omega_zeta` is the mean toroidal frequency. Along
the exact orbit (13) needs no drift:

```
delta H = Z e sum_a f_a(s) (1 - v_par B (iota m_a + N)/((G + iota I) omega)) e^{i(m_a theta + N phi_B)},   (18)
H_l = (1/tau) int_0^tau delta H e^{-i (l omega_theta + N omega_zeta) t} dt,
R_l = l omega_theta + N omega_zeta - omega.                                                (19)
```

The guiding-centre phase space is `d^3x d^3v = (2 pi)^2 m^-2 dt dE dmu dP_zeta`
for each orbit of given `(E, mu, P_zeta)`. The distribution is
`F = F_M(E; n(s0), T(s0))`, a function of the invariants through
`s0(E, mu, P_zeta)`. With `P_zeta' = dP_zeta/ds0` at fixed `(E, mu)` and
`dP_zeta/dE = sigma G/(Z e B0 |v_par|)` at fixed `(s0, mu)`, the power to the
fast ions is, for `Omega_tE = 0`,

```
dP/ds0 = -pi^3 omega sum_{sigma, l} int dlambda0/B0 sum_{R_l(v) = 0} v^3 tau |H_l|^2
         (sgn(P_zeta') dF/ds0 (N/(Z e) - omega dP_zeta/dE) - |P_zeta'| omega F/T)/|dR_l/dv|.   (20)
```

The integral counts every orbit once. A trapped orbit crosses `theta0` once in
each direction and is taken where `theta` moves as for streaming along `Z e B`.
The sign of `v_par` does not tell the two crossings apart, because a wide orbit
about a stagnation point keeps one sign. Such orbits on the inboard side cross
only the maximum of `B` and are taken there. An orbit may pass the innermost
surface of the field file. The field then continues regularly to the axis,
`b_mn ~ s^(|m|/2)`, `I ~ s`, `G` and `iota` constant
([boozer_orbit.f90](../src/equilibrium/boozer_orbit.f90)). Without the
`dP_zeta/dE` term (`local`, `F` at fixed `s0` in `E`) and with
`P_zeta' -> -iota psi'`, (20) is the thin-orbit power of (16). The term is of
order `omega R/(N v_par)` against the drive. The pitch `(1 - lambda0)^(1/2)` is
integrated by Gauss-Legendre, and the roots of `R_l` are bracketed on a grid of
speeds and refined by regula falsi ([fow_drive.f90](../src/mhd/fow_drive.f90)).
`tae_drive` takes this route when its input ends with `n_lambda n_u [local]`.

| check | case | result |
|---|---|---|
| zero-width limit of (18) | `B = B0 (1 - eps0 s cos theta)`, `omega` on the resonance, orbit width (mass at fixed speed) reduced tenfold | relative difference of `|H_l|` to the thin form (15) from 7.7e-2 to 8.7e-3 (passing) and from 0.41 to 2.5e-2 (trapped), of `omega_theta` from 9.9e-3 to 1.1e-3 and from 5.5e-2 to 5.7e-3 (CTest `fow_drive_thin_limit`) |
| zero-width limit of (20), `local` | ITPA, mass and `T_f` divided by 100 and by 1000 (thermal speed kept), thin result recomputed at the same mass | relative difference of `gamma` 1.8e-2 and 1.7e-3 |
| ITPA-EP TAE [6], resolution | `T_f = 400 keV`, `local` | `gamma` changes by 1.7 % from 24 to 48 surfaces, by 0.8 % with doubled `lambda0` and speed grids (24, 48 to 48, 96) and by 0.2 % when `l` is widened from -5..25 to -15..40 |
| ITPA-EP TAE [6], finite orbit width | `T_f = 50 ... 800 keV`, no finite Larmor radius | maximum 3.67e4 1/s at 400 keV. Against the +-15 % band of the zero-Larmor-radius codes [6, fig. 1a] (digitized, `T_f >= 300 keV`): inside at 300 keV, at its lower edge at 400 keV (-0.3 %), below it by 5 % at 500 keV, 8 % at 600 keV, 11 % at 700 keV and 16 % at 800 keV. `local` lowers `gamma` by 2.4 % at 400 keV |

The curve turns over near 400 keV, as those of [6] do. Below 200 keV it
lies above MILCA's zero-width result and within 6 % of CAS3D-K's
zero-width line (+6 % at 100 keV, +4 % at 150 keV, -4 % at 200 keV). The
radial label of `F` is `s0` here. The orbit average and F0 at the position
follow below. Inputs, scans and the figure are in the same data repository.

### Finite Larmor radius

The fast ion sees (18) averaged over its gyro-ring of radius
`rho_L = sqrt(2 m mu/B)/|Z e|` about the guiding centre `X`. In the plane
normal to `b`, with `e1 = +-grad s/|grad s|` and `e2 = b x e1`, a ring point at
gyro-angle `alpha` is displaced in `(s, theta, phi_B)` by

```
Delta X(alpha) = rho_L (cos alpha (e1.grad s, e1.grad theta, e1.grad phi_B)
                        + sin alpha (0, e2.grad theta, e2.grad phi_B)),          (21)
```

to first order in `rho_L/r`, which fails only near the axis, where the mode
vanishes. `f_a` and the phase are evaluated at the displaced point. Two
options replace `delta H` in (19):

```
ring:  <delta H> = (1/n_g) sum_{j=1}^{n_g} delta H(X + Delta X(2 pi (j - 1)/n_g)),
J0:    f_a -> J0(k_perp,a rho_L) f_a,   k_perp,a = |(m_a grad theta + N grad phi_B) x b|.   (22)
```

The coefficient `1 - v_par B (iota m_a + N)/((G + iota I) omega)` is kept at
the guiding centre. The compressional term `delta B_par` stays out, as in the
shear-Alfven model, and `F` and the orbits carry no FLR. For `f_a` independent
of `s` the phase is linear in `Delta X`, and the ring average equals the J0
factor up to terms of order `J_{n_g}(k_perp rho_L)`. The ring
differs from J0 through the variation of `f_a` across the ring and through
ring points outside `[s_lo, s_hi]`, where `f_a = 0`. In `tae_drive` the last
input line reads `n_lambda n_u local flr n_g` with integers `local` (0 or 1),
`flr` (0 none, 1 J0, 2 ring) and `n_g` (default 16).

| check | case | result |
|---|---|---|
| ring geometry (21) | circular surfaces `r = a sqrt(s)`, `B = B0 (1 - eps0 s cos theta)`, `eps0 = 0.2`, `m = 40`, `N = -16 = -iota m` | `|grad s|`, `e1` radial and `k_perp = m sqrt(R^2 + iota^2 r^2)/(r R)`, maximum relative error 4e-16 (bound in CTest `fow_drive_thin_limit` 1e-10) |
| ring against J0 | same field, mode independent of `s`, passing proton, `k_perp rho_L = 0.45` | `H_l` agree to a relative 3e-13 (bound 1e-6) |
| J0 factor of `H_l` | same orbit | `|H_l|` falls to 0.956 of its value, against `J0(m rho_L/r) = 0.952` at the orbit-averaged `rho_L` (bound 15 % of `1 - J0` for the variation of `B` and `r` along the orbit) |
| ring resolution | ITPA, `T_f = 400 keV` | relative change of `gamma` 1.6e-6 from `n_g = 8` to 32 |

| `T_f` [keV] | 100 | 200 | 250 | 300 | 400 | 500 | 600 | 800 |
|---|---|---|---|---|---|---|---|---|
| no FLR, `gamma` [1e3 1/s] | 7.91 | 25.8 | 31.2 | 34.4 | 36.7 | 36.0 | 34.2 | 29.6 |
| J0 | 6.71 | 20.0 | 23.6 | 25.5 | 26.3 | 25.2 | 23.5 | 19.8 |
| ring | 5.89 | 17.6 | 20.7 | 22.3 | 23.0 | 22.0 | 20.4 | 17.2 |
| J0 against the mean of the FLR codes [6, fig. 1b] | | | +20 % | +17 % | +11 % | +9 % | +1 % | |
| ring against that mean | | | +5 % | +3 % | -3 % | -5 % | -12 % | |

The mean comes from the digitized band of [6, fig. 1b], the mean of the FLR
codes `+-20 %`, which spans 225 to 600 keV. FLR lowers the maximum at 400 keV
by 28 % (J0) and 37 % (ring), and the ring lies 12.5 % below J0 there. The
thermal Larmor radius of the deuterons is 0.043 m at 400 keV and 3 T.

### Radial label of F

`F` may instead depend on the invariants through the time average
`s_bar(E, mu, P_zeta) = (1/tau) int_0^tau s dt` of the orbit. In (20) the
bracket is in general `|P_zeta'| (N/(Z e) dF/dP_zeta + omega dF/dE)`, with

```
dF/dP_zeta = F_s (ds_bar/ds0)/P_zeta',
dF/dE      = -F/T + F_s (ds_bar/dE - (ds_bar/ds0) (dP_zeta/dE)/P_zeta'),          (23)
```

`F_s = dF_M/ds` at `s_bar`, `ds_bar/ds0` at fixed `(E, mu)` and `ds_bar/dE` at
fixed `(s0, mu)`. For `s_bar = s0` (23) is (20). The derivatives are central
differences with steps `1e-5` in `s0` and in `Delta E/E` over orbits that stay
co-passing, counter-passing or trapped. `local` applies to `s0` only.
`tae_drive` selects the label by a sixth integer on its last input line
(0 `s0`, 1 `s_bar`).

| check | case | result |
|---|---|---|
| `s_bar` | test field of (21), passing proton, `lambda0 = 0.2`, `s_bar - s0 = 3.4e-2` | against `int s dtheta/|theta_dot| / int dtheta/|theta_dot|` on the orbit of the same `P_zeta` found from its invariants: 5e-11 (CTest `fow_drive_thin_limit`) |
| zero-width limit | ITPA, mass and `T_f` divided by 100 and by 1000 | relative difference of `gamma` between the labels 4.5e-4 and 3.9e-5 |
| difference steps | ITPA, 400 keV, steps `1e-4` instead of `1e-5` | relative change of `gamma` 1.1e-4 |

| `T_f` [keV] | 100 | 200 | 300 | 400 | 500 | 600 | 800 |
|---|---|---|---|---|---|---|---|
| no FLR, `s0`, `gamma` [1e3 1/s] | 7.91 | 25.8 | 34.4 | 36.7 | 36.0 | 34.2 | 29.6 |
| no FLR, `s_bar` | 6.57 | 21.3 | 28.5 | 30.4 | 29.9 | 28.4 | 24.7 |
| ring FLR, `s0` | 5.89 | 17.6 | 22.3 | 23.0 | 22.0 | 20.4 | 17.2 |
| ring FLR, `s_bar` | 5.06 | 15.0 | 18.9 | 19.4 | 18.5 | 17.1 | 14.4 |

From 100 keV on `s_bar` lowers `gamma` by 16 to 17 % without FLR and by 14 to
16 % with the ring FLR. Without FLR, `s_bar` lies 13 % (300 keV) to 30 % (800 keV) below the lower edge of the
band of [6, fig. 1a], where `s0` lies +5 % to -16 % from it. With the ring FLR,
`s_bar` lies +9 % to -8 % from the lower edge of the band of [6, fig. 1b]
(300 to 600 keV), where `s0` lies +29 % to +10 % from it.

### F0 at the guiding-centre position

The codes of [6] take the fast-ion background as a function of the flux label
`s` rather than of `P_phi`, with the terms that relax it switched off
[6, section 4.4.1]. MILCA evaluates it at the guiding-centre position,
`F0 = F_M(E; n(s), T(s))`, as the delta-f module of M3D-C1 does, and drops the
relaxation term `s_dot dF0/ds` of the unperturbed motion. With
`F0_s = dF0/ds`, `F0_E = dF0/dE = -F0/T`, `zeta = phi_B` and
`D = G + iota I + rho (G I_s - I G_s)/psi'` of the orbit equations, the linear
response along the unperturbed orbit is

```
d delta f/dt = -delta s_dot F0_s - delta E_dot F0_E,                                       (24)
delta s_dot = -(G d/dtheta - I d/dzeta) delta H/(Z e D psi'),   delta E_dot = -i omega delta H - Z e dphi/dt.
```

`phi` is the potential, gyro-averaged as `delta H`. The derivatives act on the
phases `e^{i(m_a theta + N zeta)}` only. Those of the coefficient of `A_par` and
of the ring geometry are smaller by `O(eps/m)` and dropped. The term
`Z e F0_E dphi/dt` becomes `-Z e phi s_dot dF0_E/ds` by parts, because the
remainder is proportional to `R_l` and vanishes on the resonance. The source
harmonic [s^2 m^-6] and the power are

```
S_l = (1/tau) int_0^tau (-delta s_dot F0_s + i omega delta H F0_E - Z e phi s_dot dF0_E/ds)
      e^{-i (l omega_theta + N omega_zeta) t} dt,                                         (25)
dP/ds0 = pi^3 sum_{sigma, l} int dlambda0/B0 sum_{R_l = 0} v^3 tau |P_zeta'| Re(i omega H_l^* S_l)/|dR_l/dv|.   (26)
```

On the resonance the harmonic of `delta E_dot` is `-i omega H_l`. If the source
is instead `-delta P_zeta_dot dF/dP_zeta - delta E_dot dF/dE`, with `F` a
function of the invariants, then `S_l = i (N/(Z e) dF/dP_zeta + omega dF/dE) H_l`,
and (26) is (20) with (23). `tae_drive` selects (26) by the label 2 on its last
input line.

| check | case | result |
|---|---|---|
| flat profiles | test field of (21), passing proton | `S_l = -i omega F0 H_l/T` to 8e-14 (CTest `fow_drive_thin_limit`) |
| zero-width limit | same field, `n = n0 exp(-10 s)`, mass divided by 10 at fixed thermal speed | `P` of (26) against `P` of `s0`, relative to the density-gradient drive: 3.0e-2 and 2.1e-3 |
| zero-width limit | ITPA, mass and `T_f` divided by 100 and by 1000 | relative difference of `gamma` against `s0` 3.4e-3 and 3.2e-4 |

| `T_f` [keV] | 100 | 200 | 250 | 300 | 400 | 500 | 600 | 800 |
|---|---|---|---|---|---|---|---|---|
| no FLR, F0 at the position, `gamma` [1e3 1/s] | 8.31 | 27.1 | 32.9 | 36.5 | 39.3 | 38.9 | 37.2 | 32.7 |
| no FLR, `s0` | 7.91 | 25.8 | 31.2 | 34.4 | 36.7 | 36.0 | 34.2 | 29.6 |
| ring FLR, F0 at the position | 6.14 | 18.2 | 21.4 | 23.1 | 23.8 | 22.8 | 21.2 | 17.9 |
| ring FLR, `s0` | 5.89 | 17.6 | 20.7 | 22.3 | 23.0 | 22.0 | 20.4 | 17.2 |

- **Against the labels.** F0 at the position gives a 5 to 11 % higher `gamma` than `s0`, and a 26 to 32 % higher one than `s_bar` (no FLR, 100 to 800 keV).
- **Fig. 1a band.** Without FLR, the position model lies between +11 % (300 keV) and +1 % (600 keV) from the lower edge of the band [6, fig. 1a], and 2 % and 7 % below that edge at 700 and 800 keV. Against the band mean this is -5 % to -21 %.
- **Fig. 1b band.** With the ring FLR it lies +9 % (250 keV) to -9 % (600 keV) from the mean of the FLR codes [6, fig. 1b].
- **Model to compare.** The participants used an F0 of `s` with the relaxation switched off [6, section 4.4.1], so this is the MILCA result to compare with them. The models of the open and the benchmark codes, with source references, are collected in [writeups/theory/ep_alfven_drive_source_correspondence.md](https://github.com/itpplasma/writeups/blob/main/theory/ep_alfven_drive_source_correspondence.md).
- **Remaining fall-off.** Above 500 keV MILCA falls off faster than the published mean. The candidates are the mode, which here has no pressure term and a 3 % higher frequency than CAS3D's, and the fast-ion modification of the mode in the non-perturbative codes. Neither is tested here.

### Full ideal MHD

(6) leaves out pressure, current and compressibility. `ideal_alfven_vmec`
solves the full ideal-MHD pencil of `milca_ideal_flux` (docs/stability.md,
compressible, adiabatic index `gamma`, VMEC input) for the eigenvalues nearest a
target frequency at uniform mass density. For an axisymmetric equilibrium it
exports one mode as the potential of `tae_drive`,
`phi = sum_m phi_m(s) e^{i(m theta_B - n_c phi_B)}` in the chart of the Boozer
file (`n_c = chart n`, as for (6)). On each surface the Boozer points
`(theta_B, phi_B = 0)` are found on the VMEC surface by `(R, Z)`, where
`xi.grad s = 2 rho D^rho/J_V` with `D^rho` the radial density of
`milca_ideal_flux` and `J_V` the Jacobian of the VMEC chart `(rho, theta_V, zeta)`.
Its `theta_B` harmonics give

```
phi_m = omega psi' (G + iota I) (xi.grad s)_m/(G m + I n_c),                               (27)
```

from `E = i omega xi x B`, so `xi_perp = i B x grad phi/(omega B^2)`, and
`sqrt(g) B^2 = psi' (G + iota I)` of (2). `tae_drive` reads the table with a line
`table PATH`.

| check | case | result |
|---|---|---|
| ITPA TAE [6], `n = -6`, `m = 5..16`, `gamma = 5/3`, cubic elements | 120 and 240 radial elements | 63.863 kHz (`omega = 4.0126e5 rad/s`) at both. This agrees with the 4.01e5 rad/s of CAS3D [6] to its last digit. In a run in the straight-field-line angle, `m = 10, 11` have shares 0.54 and 0.46 of the normal displacement, with the peak at `r/a = 0.49` |
| no sound stiffness | `gamma = 0` | 62.840 kHz (-1.6 %) |
| exported potential (27) | `int rho |grad phi|^2/(2 B^2) dV` of `phi`, as in (17), against `(1/2) rho omega^2 int |xi|^2 dV` of the eigenvector, `xi_par` included | 0.11 % (CTest `ideal_alfven_itpa` with the data directory, bound 1 %). The check fixes the magnitude of (27), not its phase |
| compression of the mode | `delta W` terms | `|div xi_perp + 2 xi_perp.kappa|^2` term 5.6e-5 of the bending term |

The 2.8 % between (6) and full MHD (65.685 against 63.863 kHz) is the
frequency difference between MILCA's reduced mode and CAS3D.

On the full-MHD mode, with F0 at the position:

| `T_f` [keV] | 100 | 200 | 300 | 400 | 500 | 600 | 800 |
|---|---|---|---|---|---|---|---|
| zero orbit width, `gamma` [1e3 1/s] | 5.76 | 27.3 | 58.8 | 94.1 | | | |
| zero orbit width, reduced mode (6) | 5.12 | 24.6 | 53.8 | 86.5 | | | |
| no FLR | 9.01 | 26.3 | 33.8 | 35.4 | 34.5 | 32.7 | 28.4 |
| ring FLR | 6.42 | 17.2 | 20.9 | 21.0 | 19.8 | 18.2 | 15.2 |

- **Zero orbit width.** The full mode raises `gamma` by 9 to 13 % at these temperatures.
- **Finite orbit width.** Above 200 keV `gamma` falls, by 10 % at 400 keV and 13 % at 800 keV.
- **Fig. 1a band [6].** Without FLR the result lies +3 % (300 keV) to -19 % (800 keV) from the lower edge.
- **Fig. 1b band [6].** With the ring FLR it lies 0 % to -21 % from the mean between 250 and 600 keV.
- **Remaining fall-off.** The full ideal-MHD mode does not remove the fall-off above 500 keV.

### Zero orbit width against ALFVEX and CAS3D-K

**ALFVEX against MILCA.** On the same reduced eigenmode, the passing-orbit
`gamma` of ALFVEX [R8] is 0.78 to 0.86 of MILCA's from 100 to 400 keV.
MILCA's drive on ALFVEX's exported mode equals its drive on its own mode to
6e-4, and the mode energies agree to 7e-4. The rest of the difference splits
into two model choices:
- **Precession.** ALFVEX's resonance `omega = |j iota - k| omega_zeta` (`j`, `k` the poloidal and toroidal orbit harmonics) leaves out the bounce-averaged drift precession. MILCA's `R_l` of (19) keeps it. Without it MILCA's `gamma` falls by 11 % at 100 keV and 10 % at 400 keV.
- **Gradient weight.** ALFVEX weights the density gradient by `j dF/ds/(omega Z e psi')`, from the poloidal action. MILCA weights it by `N dF/dP_zeta`, which is `N/iota` in place of `j` for thin orbits. With `N/iota` ALFVEX rises by 5.5 % at 100 keV and 3.4 % at 400 keV.

With both choices aligned the two codes agree to 5e-4 (100 keV) and 1 % (400 keV).

**CAS3D-K.** Its model [8] averages along field lines with the bounce-averaged
drift in the surface, the zero-orbit-width model of `orbit_spectrum`, and it
keeps the precession. Its perturbed Lagrangian
`L = -(M v_par^2 - mu B) xi_perp.kappa + mu B div xi_perp`, with
`div xi_perp = -2 xi_perp.kappa - delta B_par/B`, is MILCA's drive plus the
compressional `-mu delta B_par`. The compression row above makes
`|delta B_par|` 7.5e-3 of `|Q_perp| = |k_par| B |xi|`, and
`k_par = 1/(2 q R)` is 0.3 of the curvature `1/R`, so `mu delta B_par` is about
2e-3 of the curvature drive.
On the full-MHD mode MILCA's zero-width `gamma` is 0.63, 0.86, 1.00, 1.09 and
1.27 of the digitized CAS3D-K curve at 52, 82, 192, 234 and 346 keV. No model
choice tested here changes this temperature dependence:
- **F0 label.** F0 at the position equals the label `s0` of (20) in the thin-orbit limit to 0.7 %.
- **Precession and label form.** Together they shift MILCA by at most 16 %, nearly uniformly in temperature.
- **Trapped orbits.** They carry 0 % to 25 % of the drive.
- **Convergence.** At 52 keV `gamma` changes by 6e-6 with the harmonic range and the speed range, and by 0.4 % from 48 to 96 surfaces.

Between 234 and 346 keV the digitized CAS3D-K curve has a constant slope of
0.224e3 1/s per keV. This is the dotted line through a few computed points, so
the values between those points are interpolated. The low-temperature factor of
1.6 stays unexplained.

## Markers in a prescribed mode (stage A3)

[alfven_mc.f90](../src/mhd/alfven_mc.f90) pushes guiding-centre markers in the
mode of (18) and measures the power to them and their losses. It uses neither
orbit frequencies nor harmonics, so it is independent of (20) and (26) up to
the field. With `alpha = A_par/B` and the canonical
`rho_par = m v_par/(Z e B) + alpha`, the Hamiltonian per unit charge is

```
H = (Z e/(2 m)) (rho_par - alpha)^2 B^2 + mu B/(Z e) + phi,
alpha = Re sum_a (iota m_a + N)/((G + iota I) omega) f_a e^{i(m_a theta + N zeta - omega t)},      (28)
```

and the White-Chance equations keep their form at any amplitude. They come from
the definition that also gives `boozer_drift`, the motion of alpha particles and of the
neoclassical markers ([gen_boozer_orbit.f90](../gen/gen_boozer_orbit.f90)).
`E - (omega/N) Z e P_zeta` is an exact invariant without collisions. Markers step
by RK4 in `(s^(1/2) cos theta, s^(1/2) sin theta, zeta, rho_par)`, which is regular
on the axis. The step resolves the fastest phase of a marker, by its streaming, by
`omega` and by the `E x B` drift in the mode.

With `F0(s, E)` at the guiding-centre position and its relaxation left out as in
(24), the weight `w = delta f/F0(start)` and the power follow from

```
dw/dt = -(F0(s, E)/F0(start)) (delta s_dot dln F0/ds - delta E_dot/T),
P = int d^3x d^3v F0(start) <w Z e dH/dt>_t.                                               (29)
```

The factor `F0(s, E)/F0(start)` is needed because a wide orbit crosses a
gradient of `F0`. In the linear mode the orbits are unperturbed, `w` and `dH/dt`
are complex amplitudes and the mean over `zeta` is exact. Markers lie on a randomly
shifted Kronecker sequence in `(s, theta, v, pitch, zeta)`, and independent shifts
give the standard error. A marker is lost where it crosses the outermost surface.
Pitch-angle scattering is the binary step of Boozer and Kuo-Petravic (Phys.
Fluids 24, 851 (1981)). `tae_drive` takes this route with a line
`mc n_particles [periods [steps [seed]]]`.

**Resonance sum from scattered orbits.** (26) labels an orbit by its crossing of the
minimum of `B` and integrates on a product grid in `s0`, pitch and speed. Losses and
the boundaries between passing and trapped orbits are sharp there, and the sum
approaches its limit from below with the first power of the spacing.
`fow_power_points` starts the orbits at scattered points `(s, theta, xi)` of phase
space, where each counts with its own volume:

```
P = (pi/2) int ds dtheta dxi (2 pi)^2 v^2 |psi' D|/B^2 sum_l sum_{R_l = 0} Re(i omega H_l^* S_l)/|dR_l/dv|,   (29a)
```

with `dR_l/dv` at fixed `(s, theta, xi)` and the boundaries bisected in `v`. Shifts of
the point sequence give the standard error. `tae_drive` takes this route with a line
`points n_points n_shifts`.

A marker on the resonance `R_l = 0` is trapped in the finite wave. At fixed `mu`
and `E - (omega/N) Z e P_zeta` its phase `psi` obeys

```
d^2 psi/dt^2 = (dR_l/dP_zeta) (N |H_l|/(Z e)) sin psi,   omega_b^2 = |(dR_l/dP_zeta) N H_l/(Z e)|.   (30)
```

CTest `alfven_mc_a3`, circular field `B = B0 (1 - eps0 s^(1/2) cos theta)`:

| check | against | result |
|---|---|---|
| resonant marker, linear | `w = S_l t/F0`, work `t^2 Re(i omega H_l^* S_l)/(4 F0)` of (19), (25) | 2e-7 (passing), 2e-8 (trapped) |
| island half width `2^(1/2) omega_b/abs(dR_l/dP_zeta)` and period `4 K(sin(pi/4))/omega_b` from a quarter turn off its centre | (30), no free parameter | 6e-3 and 4e-3 (passing), 1.2e-4 and 1.0e-4 (trapped) |
| two waves `omega` and `1.02 omega`, two islands for the same `l` | the last barrier breaks where the half widths fill about 0.7 of the distance (Escande and Doveil, J. Stat. Phys. 26, 257 (1981)) | of 16 markers none crosses in 6000 orbits for 0.5, 0.6 and 0.7, the first at 0.8, half of them at 1.0 |
| lost or confined without the wave | closed orbits of `fow_orbit` | the same for 600 of 600 orbits |
| orbit inside the innermost surface of a file | file that resolves the axis | 4e-14 in all coordinates |
| (26) under `(Z e, B) -> (-Z e, -B)`, which leaves all paths as they are | itself | equal to 1e-12 |
| pitch moments | `exp(-nu t)`, `exp(-3 nu t)` | within the standard error |
| lost share in a large wave | half the step | 3e-4 of all ions |
| period of an orbit from 400 starts along a banana | the first start | 1e-10 |
| (29a), 8 shifts of 512 points | (26) and markers | 1.3 %, within the standard error of 5 % |

Power of the linear mode in the field of this test (`omega = 1.5e5 rad/s`,
`n = n0 exp(-2.5 s)`), full resolution, +- one standard error:

| `T_f` | markers | (29a), 4 x 32768 points, 240 speeds | (26), 48 surfaces, 96 pitches |
|---|---|---|---|
| 20 keV | 6.79e-3 +- 0.03e-3 W | 6.819e-3 +- 0.004e-3 W | 6.64e-3 W |
| 80 keV | 2.87e-2 +- 0.01e-2 W | 2.861e-2 +- 0.003e-2 W | 2.81e-2 W |

- **Same starting points.** 1e7 markers against `sum_l` of their orbit harmonics with the kernel of the same time window differ by 0.2 +- 0.2 % after 10 wave periods.
- **Time.** 5, 10 and 20 periods give the same power within the standard error. From the harmonics it is 0.5 % below the limit after 5 periods and 0.2 % after 10.
- **Speeds.** From 60 to 120 speeds (29a) grows by 0.2 %, from 120 to 240 by 0.1 %. Harmonics up to 20 instead of 12 change it by 0.05 % or less.
- **Losses.** 88.0 and 71.1 % of the ions are on closed orbits at 20 and 80 keV, 88.2 and 71.1 % of the markers stay.

## Next

- **Fall-off above 500 keV.** Not removed by the full ideal-MHD mode. The next candidate is the fast-ion change of the mode in the non-perturbative codes.
- **CAS3D-K at low temperature.** The factor of 1.6 at 52 keV.
- **Independent label measurement.** The factor between F0(s) and F0(P_phi), measured in M3D-C1. Its default module `particle.f90` implements the first, and `particle_com.f90`, outside its default build, the second.
- **Gap modes at beta = 4 %.** On the VMEC++ W7-X deck at 4 % (`ns = 99`), `m = -4..18`, `n = -1 + 5k`, `|k| <= 3`, the full-MHD continuum with `gamma = 0` has a gap between about 90 and 118 kHz for `rho = 0.2 .. 0.45`. The 16 global modes nearest 103 kHz are `(13, -11)` modes at `rho = 0.16 .. 0.20` that move by 1 to 3 kHz between core radii 0.05 and 0.1 and between 48 and 64 elements, so they are continuum modes next to the core, not a gap mode. With `gamma = 5/3` the slow continuum fills 60 to 160 kHz at every radius.
- **E x B (sqrt(nu)) regime of (12g).** On the five-period surface of `wells_kinetic_limits` with `e = 1` and 64 alpha lines, `F` falls from 1.83e-3 at `nu = 1e-2` to 7.27e-4 at `1e-3` and rises to 7.88e-4 at `1e-4` and 2.32e-3 at `1e-5`. The flux at small `nu` comes from the chain ends, where wells open into wells longer than two periods (counted as passing) or into passing particles. The sqrt(nu) coefficient needs these transitions between helically and toroidally trapped particles and a reference.
