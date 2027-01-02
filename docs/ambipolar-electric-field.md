# Ambipolar radial electric field (K1)

Which radial electric field E_r makes the local neoclassical radial current
of a stellarator surface vanish, how many such fields exist (ion root,
unstable root, electron root), and which of them a plasma realises. The
operator is K1 of [drift-kinetics.md](drift-kinetics.md): local transport on
one 3D surface, no radial derivative of the unknown.

## Model

Per species a (charge Z_a e, density n_a, temperature T_a), the linearised
drift-kinetic equation of Beidler et al. (2011), Eq. (1), with pitch-angle
scattering at the deflection frequency nu_D^a = sum_b nu^{a/b} (their p. 2),
the incompressible E x B drift E_r x B/<B^2> and the radial magnetic drift
(1 + xi^2) of low beta. Tangential magnetic drift, electric velocity-space
transport and the in-surface potential are absent. With r = a sqrt(s), s the
normalised toroidal flux, psi = s Phi_a/(2 pi) and psi_r = dpsi/dr:

    Gamma_a = -n_a [L1_a (n_a'/n_a - Z_a e E_r/T_a - 3 T_a'/(2 T_a)) + L2_a T_a'/T_a],  (1)
    Lj_a = (2/sqrt(pi)) int_0^oo dK sqrt(K) e^-K K^(j-1) D_a(K, E_r),                   (2)
    D_a = (G m_a/(iota Z_a e B_0))^2 v^3 d11(nu_D^a(v)/v, Phi' G/((G + iota I) v))/psi_r^2, (3)
    J(E_r) = sum_a Z_a e Gamma_a(E_r) = 0,                                             (4)

primes radial derivatives, Phi' = dPhi/dpsi = -E_r/psi_r, G and I the
covariant Boozer components, B_0 the field unit of b = B/B_0, K = m v^2/(2T)
and d11 the radial coefficient of `mono_coefficients_3d`. Equations (1)-(2)
are Eq. (4) of Beidler et al. (2011) and Eqs. (20)-(21) of Kuczyński et al.
(2024). The electron temperature gradient drives the electron flux through
L2_e and the -3/2 term of the first bracket.

## Derivation

Radial drift in Boozer angles (theta, zeta), sqrt(g) = (G + iota I)/B^2:

1. v_d.grad psi = (m v^2 (1 + xi^2)/(2 Z e B^3)) (B x grad B).grad psi
   = (m v^2 (1 + xi^2)/(2 Z e)) (I d_zeta b - G d_theta b)/((G + iota I) b).
2. The drive of `dk_mono` at v = 1 is s1 = -kappa (1 + xi^2)(d_theta b - (I/G) d_zeta b)/(2 b),
   kappa = iota B_0/(G + iota I), so v_d.grad psi = (G m v^2/(iota Z e B_0)) s1.
3. Dividing the kinetic equation by v leaves the `dk_mono` operator at
   nu = nu_D/v with source (G m v/(iota Z e B_0)) s1, so the response is that
   factor times the `dk_mono` solution g.
4. D_psipsi = <int dxi/2 (v_d.grad psi) f> = (G m/(iota Z e B_0))^2 v^3 d11,
   and D = D_psipsi/psi_r^2 for the label r, which is Eq. (3).
5. The E x B rate per speed, v_E.grad/v = (Phi' G/((G + iota I) v)) (b^2/<b^2>)
   (d_theta - (I/G) d_zeta), is the electric parameter of `dk_mono`.
6. With v_d = m v^2/(2 Z e R_0 B_0), the plateau value of Beidler et al.
   (2011), p. 13, is D11_p = (pi/4) v_d^2 R_0/(v |iota|). Their normalised
   coefficient is then D11* = D/D11_p = 16 G^2 R_0 d11/(pi |iota| psi_r^2),
   with nu* = R_0 nu_D/(|iota| v) and v_E = E_r/(v B_0).

The generator `gen/gen_dk_ambipolar.f90` checks step 6 as an exact identity
and emits the conversions of E_r into Phi' and the E x B rate, the radial
fluxes and the ICNTS normalisation. `surface_transport` computes the energy
convolution (2) on its speed elements, and `test_dk_ambipolar convolution`
compares it with a direct Gauss quadrature of Eqs. (1)-(3).

## Roots and stability

Ampère's law averaged over the surface, with the polarisation current in
the perpendicular dielectric constant eps, gives (Hastings et al. 1985,
Eqs. (1), (24)):

    eps dE_r/dt = -J(E_r).                                                     (5)

A root E_0 of J is stable when dJ/dE_r(E_0) > 0 (their Eq. (25), p. 450).
A stable root with E_r < 0 is the ion root, with E_r >= 0 the electron root.
Between two stable roots lies an unstable one. `ambipolar_roots` evaluates J
on a scan, brackets every sign change and refines it by Newton steps on the
exact derivative

    dJ/dE_r = sum_a Z_a e (dGamma_a/dPhi' dPhi'/dE_r + dGamma_a/drate drate/dE_r),   (6)

safeguarded by bisection. Fluxes are linear in the forces, so the first term
is the flux of the force derivative. The second is the flux of the transport
matrix derivative `d_drate` of `surface_transport`. Without a parallel
electric field the radial fluxes need only the density and temperature
drives. The inductive drive is not solved: for 5 keV electrons with
pitch-angle scattering alone its FGMRES stagnates at a relative residual of
1.05e-10 against the tolerance 1e-10 (r = 0.153 m, 25 x 25 points).

A pair of roots can lie between two scan points with equal signs of J. An
interval is bisected while both end slopes point towards J = 0 (|J| falls
inwards) and the cubic Hermite interpolant through the ends dips below half
the smaller end value of |J| or changes sign, down to ten times the root
tolerance. `dk_ambipolar_pair` checks that two roots 600 V/m apart between
scan points 2.5 kV/m apart are found.

At E_r = 0 the incompressible E x B term vanishes. On a truncated grid of a
surface near a low-order rational iota, pitch-independent functions constant
along the field lines are then almost in the null space of the Lorentz
operator ([lessons](lessons/drift-kinetic-transport.md), null modes at
rational surfaces), and the derivative with respect to the E x B rate excites
them: its FGMRES stagnates at 3.2e-9 at r = 0.409 m. `ambipolar_current`
therefore returns J at E_r = 0 without a slope (NaN). Newton steps fall back
to bisection there, the stability of a root follows from the signs of its
bracket, and the potential U uses a trapezoid on the adjacent segments.

## Selection

Equation (5) alone keeps whichever stable root the history reached
(Hastings et al. 1985, p. 450). A radial coupling selects. With the E_r
diffusion of their differential formulation, Eq. (13), and a diffusivity D_E
that does not depend on E_r,

    eps dE_r/dt = d_r(eps D_E d_r E_r) - J(E_r).                                 (7)

Across a transition layer narrow compared with the profile scales, J depends
on r only as a parameter. Take the electron root E_e inside (x -> -oo) and
the ion root E_i outside (x -> +oo) of a front moving with speed c, x = r - c t:

1. eps D_E E'' + eps c E' = J(E), from Eq. (7) with d_t E = -c E'.
2. Multiplied by E' and integrated over x, with E' = 0 on both sides,
   eps c int E'^2 dx = int_{E_e}^{E_i} J dE = U(E_i) - U(E_e), U(E) = int^E J dE.
3. The front is at rest only if U(E_e) = U(E_i), the equal-area condition.
4. If U(E_e) < U(E_i), then c > 0 and the electron-root region grows, and
   vice versa: the root with the lower U takes over.

`ambipolar_select` returns the stable root with the lowest U, integrating J
by cubic Hermite segments through the scan and the roots, exact for a cubic
J. A diffusivity that depends on E_r weights J by D_E in steps 2-4, and the
selection then differs.

## Shares of the drives

Gamma_a is linear in the three forces, so it splits exactly into

    Gamma_a = -n_a [L1_a n_a'/n_a + (L2_a - 3 L1_a/2) T_a'/T_a - L1_a Z_a e E_r/T_a],     (8)

with L1_a, L2_a at the full E_r in the E x B rate. `ambipolar_point_t` holds the
three terms for particles and kinetic energy, `dk_ambipolar_profile` prints them in
its `drive` lines. `dk_energy_table` lists D_a(K) along the energy at given E_r and
the same shares from a Gauss quadrature of (2), a second route to the fluxes.
Both print numerical errors, of E_r and the fluxes at every stable root and of the
shares ([rule](bootstrap-current.md#numerical-errors)). In a field without symmetry
(`dk_programs`, E_r = -1.7 kV/m) the errors hold the distance to a solution with 17 x 15 points,
34 polynomials and 8 elements also if the points or the polynomials alone are coarse, and
both routes agree within 0.1 % for electrons and 2.5 % for ions, where the three shares
cancel to 6 %. Without `lnlambda` the Coulomb logarithms are those of each pair of the plasma.
The reference tables for other codes are in
[plasma-edge](https://github.com/itpplasma/plasma-edge/tree/main/cases/electric-field).

At r = 0.150 m of the W7-X case below and E_r = 9 kV/m, near the electron root, in
1e18/(m^2 s), 41 x 41 points with 160 polynomials, +- the change from 25 x 25 points
with 60:

| Species | dn/dr | dT/dr | E_r | sum |
|---|---|---|---|---|
| electrons | 0.34 | 7.21 +- 0.21 | -1.61 +- 0.04 | 5.94 +- 0.18 |
| protons | 0.44 | 0.64 +- 0.04 | 4.59 +- 0.03 | 5.66 +- 0.07 |

Without the share of dT_e/dr the electron flux is inwards, -1.27, and no electron root
exists: for E_r > -T_e n'/(e n) = 1.9 kV/m this flux is negative at any L1 > 0, while the
proton flux is positive, and at 1 kV/m it is 0.22 against 6.64.

## Radially global fluxes

`milca_neoclassical_mc` follows guiding centres with pitch-angle scattering and
measures the same fluxes with and without the local approximation. With a
Maxwellian f_M(r, K) and df = 0 at the start, the deviation along an orbit is

    df = -int f_M dW,   dW = dln n + (K/T - 3/2) dln T - dK/T,                           (9)

since pitch-angle scattering conserves K and leaves f_M unchanged, and
dK = -Z e dPhi along the orbit. The three terms of dW are the shares of (8). The
flux in a radial bin of volume V is

    Gamma = (1/V) sum_i P_i (1/tau) int df_i/f_M0 dr_i,                                  (10)

P_i the number of particles that marker i stands for, taken over the time tau after
the transient. The time unit of transient and average is the relaxation time
1/nu_D + 3 nu_D/(v iota B/(G + iota I))^2, the second term for the diffusion along B
in the Pfirsch-Schlueter regime.

| | local | global |
|---|---|---|
| r, K | fixed | follow the orbit, m v^2/2 + Z e Phi conserved |
| E x B | incompressible, (b^2/<b^2>) as in step 5 | exact |
| magnetic drift | radial, in the drive only | all components |
| result | D of Eq. (3) | flux between two radii, field and profiles vary along the orbit |

`width` multiplies the magnetic drift and leaves the E x B drift unchanged. Fluxes are
divided by width^2. For width -> 0 the orbits are thin, but K still changes by
Z e E_r dr, which the local model drops. The difference between width = 1 and
width -> 0 is the effect of the finite orbit width, that between width -> 0 and the
local model the effect of the constant K and the incompressible E x B drift.

The covariant component B_r is set to zero, exact for a vacuum field without
toroidal current. Collisions are pitch-angle scattering without momentum
conservation, as in the local model. E_r(r) is prescribed.

Motion, scattering, (9) and the weight of the markers at the start come from `gen/gen_neoclassical_mc.f90`, which proves that
the motion along B conserves the magnetic moment, that the scattering has the mean and the spread of the Lorentz operator
to first order in the step, and that the weight is the Maxwellian over the density from which the markers are drawn. The shares
of (9) are the derivatives of ln f_M.

Pitch-angle scattering leaves the total energy H = K + Z e Phi of a particle unchanged. Without a
source the particles of each H therefore spread over the radius like an isolated group, their flux falls
with time and ends at zero: no steady state exists. In a plasma heating, fuelling and energy
scattering hold the profiles, and the local equation assumes it, since its solution has <f_1> = 0. With
`source = T` (default) a source S(r, H) without dependence on angles and pitch does the same. Every `hold`
relaxation times

    df_i -> df_i - f_M(r_i, K_i) sum_j P_j df_j/f_M0j / sum_j P_j f_M(r_j, K_j)/f_M0j,        (11)

the sums over the markers of similar H (`groups` of equal number, each with one clock) in the radial cell of i.
The cells of width `cell` lie at a random place each time. A marker takes part in its own mean, which damps its df by one over the
number of markers in a cell per action, so each cell needs some hundreds. K has to change by less than T in a cell, which
excludes small `width` in a strong field: there `source = F` serves, as the width is small enough to diffuse little.

The markers then have to start in the whole field. From a part of it they spread into the empty rest, and the bins lose
markers, which looks like a flux that falls with time. In the torus of `neoclassical_mc_source` a start in 6 of 30 cm
gives 0.907 +- 0.012 of the particle and 0.852 +- 0.013 of the energy flux of dT/dr, a start in the whole field of 8 cm
0.989 +- 0.018 and 0.992 +- 0.025 (8 to 16 seeds, 1 is the local solution). The program therefore refuses `start` with the source.

Half of the markers of a global run take their energy from a Maxwellian of the highest temperature in the field. With the
local temperature alone, few fast markers from the cold edge, of a tenth of the temperature, carried the flux of a hot bin:
2 of 10 seeds were off by up to 7 in 1e18/(m^2 s), with errors that did not tell it in time.

Proton flux at r = 0.14 to 0.16 m of W7-X, E_r = 8.4 kV/m, width 1, in 1e18/(m^2 s), field from 0.064 to 0.46 m. Mean of the seeds
with the error from their scatter, 200000 markers each:

| | c0, c1 | flux | seeds |
|---|---|---|---|
| on the surface | 3, 3 | 5.286 +- 0.015 | 10 |
| with source | 1, 1 | 5.142 +- 0.028 | 10 |
| with source, 300000 markers | 3, 1 | 5.09 +- 0.09 | 3 |
| with source, field to 0.34 m | 1, 1 | 5.11 +- 0.04 | 8 |
| without source, start from 0.066 to 0.44 m | 1, 1 | 4.30 +- 0.14 | 1 |
| without source, start from 0.066 to 0.44 m | 3, 3 | 3.56 +- 0.12 | 1 |

The finite width of the orbits lowers the flux of the surface by 2.7 +- 0.6 %.

Markers that reach the edge of the field come back there with df = 0, so the bins have to be farther from the edge than an orbit
reaches in a relaxation time. Without a source none come in, and the range of `start` has to extend beyond the bins by more
than the distance that the markers diffuse in c0 + c1 relaxation times, which is longest for fast ions. In the torus of
`neoclassical_mc_global` with a start range of 2 cm, the ion share of dT/dr is then 10 % too small at
width = 0.01 and right at 0.001.

`neoclassical_mc` prints two changes below every line of fluxes or D*, each with its standard
error, which holds the noise of both runs: `error steps` with steps twice as long, in length and
in scattering per step, and with a source twice as coarse in time, radius and energy, and `error times` with c0 and c1 halved. The first is above the error of
the step once the error falls with it. The second is above the error of the transient from
c0 = c1 = 0.7 on (torus of the tests, nu* = 1), below that both runs are far from steady and it is too
small. Both together double the computing time (`errors = .false.` leaves them out). Not
contained are the grid of the field and, in the global case, a start range that is too narrow. The Coulomb
logarithms are those of the plasma at each radius and pair of species unless `lnlambda` is given.
The fluxes of W7-X below used 17.

With several threads the order of the markers, and with it the rounding of long orbits,
can differ between runs, so results repeat within their standard error only.

Fluxes at r = 0.15 m of W7-X, E_r = 8.397 kV/m, in 1e18/(m^2 s), deterministic as above,
orbits with 40000 markers on the surface and 1.2e6 markers of width 0.05 in
0.066 m < r < 0.36 m:

| Flux | deterministic | surface | across surfaces, width 0.05 |
|---|---|---|---|
| electrons, dT/dr | 7.52 +- 0.24 | 7.58 +- 0.27 | 7.47 +- 0.27 |
| electrons, sum | 6.32 +- 0.21 | 6.38 +- 0.25 | 6.30 +- 0.25 |
| protons, dT/dr | 0.64 +- 0.04 | 0.64 +- 0.02 | 0.67 +- 0.02 |
| protons, sum | 5.13 +- 0.08 | 5.15 +- 0.08 | 5.20 +- 0.09 |

D11* at r/a = 0.5 of the W7-X standard configuration, 40000 orbits, steps of 0.25 m,
against `mono_coefficients_3d` (35 x 35 points, 80 polynomials):

| nu* | v_E | orbits | deterministic |
|---|---|---|---|
| 0.0148 | 0 | 0.1705 +- 0.0023 | 0.1730 |
| 0.0148 | 3e-4 | 0.1755 +- 0.0024 | 0.1729 |
| 0.0148 | 1e-3 | 0.1712 +- 0.0023 | 0.1721 |

A start of the average after 8 instead of 3 relaxation times gives 0.1718 +- 0.0032 at v_E = 0.

## Checks

| Test | Claim | Oracle |
|---|---|---|
| `dk_ambipolar_cubic` | three roots, kinds, selection, U | cubic J with known roots and exact integral |
| `dk_ambipolar_pair` | root pair between scan points, with and without slopes | cubic J with roots 600 V/m apart |
| `dk_ambipolar_convolution` | particle fluxes of Eq. (1) at E_r = 0 and 3 kV/m | Gauss quadrature of Eqs. (1)-(3) over `mono_coefficients_3d`, nu_D written out, synthetic 3D surface, relative 1e-4 |
| `dk_ambipolar_convolution` | shares of Eq. (8), each force alone | the same quadrature with the other two forces zero, 1e-4 of the largest share |
| `neoclassical_mc_local` | D of orbits on a surface with E x B drift | `mono_coefficients_3d`, four standard errors of 3 to 4 % |
| `neoclassical_mc_global` (slow) | Gamma and Q of ions through the field at width = 0.001 and E_r = 3 kV/m, for dn/dr, dT/dr and E_r | `ambipolar_current`, four standard errors |
| `neoclassical_mc_source` (slow) | the same at width = 0.06 and E_r = 0.6 kV/m after 10 relaxation times, with the source | the same. Without the source the share of dT/dr is 21 % too small for particles, 30 % for energy |
| `neoclassical_mc_errors` | `error steps` and `error times` hold the distance of D to the solution, with its sign | `mono_coefficients_3d`, steps of 12 m and averages from 1 to 2 relaxation times, 5 to 10 % off |
| `neoclassical_mc_logarithm` | logarithm of each pair of species in the deflection frequency | sum over the species at one speed |
| `neoclassical_mc_energy` | v^2 from pitch and moment against energy conservation with E_r | falls with the step, below 1e-5 at 0.25 m |
| `dk_ambipolar_slope` | dJ/dE_r of Eq. (6) | central difference, relative 1e-6 |
| `dk_ambipolar_leaf_regeneration` | generated leaves, identity of step 6 | FortSym regeneration |
| `dk_ambipolar_icnts` (slow) | D11* at v_E = 0, W7-X standard | published code spread, Beidler et al. (2011), Fig. 17 |

At E_r = 0 the two flux routes agree to 3e-7. At 3 kV/m the ion flux needs
16 speed elements of order 6 on [0, 6] for 2e-5, and 8 elements give 0.6 %,
because the E x B parameter Phi' G/((G + iota I) v) is largest at small speed.

## Monoenergetic benchmark: W7-X standard configuration

Surface r/a = 0.5 of the ICNTS W7-X standard configuration (Beidler et al.
2011, Table 1: R_0 = 5.5267 m, a = 0.5109 m, iota = 0.870, b_01 = 0.0465,
b_11 = -0.0435, b_10 = -0.0190), from the file `w7x-sc1.bc` of the SFINCS
repository, whose header matches Table 1. The reference is the range of all
markers (DKES, NEO-2 and Monte Carlo codes) per collisionality in their Fig.
17, digitised with `tools/figure_data`
([benchmarks/ambipolar-w7x](../benchmarks/ambipolar-w7x/README.md)).

Resolution: n_theta = n_zeta = 41, 160 Legendre polynomials (51, 200 below
nu* = 1e-3 at finite v_E). Without electric field MILCA lies inside the code
spread widened by three digitisation standard deviations at all eleven
collisionalities from 6.4e-5 to 1.9, which `dk_ambipolar_icnts` checks:

| nu* | 6.4e-5 | 1.9e-4 | 6.4e-4 | 1.9e-3 | 6.3e-3 | 6.3e-2 | 0.63 | 1.88 |
|---|---|---|---|---|---|---|---|---|
| MILCA | 5.57 | 1.94 | 0.671 | 0.306 | 0.180 | 0.243 | 0.579 | 1.34 |
| ICNTS lowest | 4.48 | 1.42 | 0.549 | 0.259 | 0.125 | 0.198 | 0.449 | 1.00 |
| ICNTS highest | 6.23 | 2.01 | 0.651 | 0.317 | 0.186 | 0.273 | 0.595 | 1.52 |

With electric field (digitised up to nu* = 6.4e-4) MILCA lies inside the
spread at nu* = 1.9e-5 for all three v_E. Between 6.4e-5 and 6.4e-4, in the
transition from the 1/nu to the sqrt(nu) regime, it lies above the highest
published marker at eight of nine points, by 1 to 18 %:

| v_E | nu* | MILCA 41 x 41 | 51 x 51 | 61 x 61 | ICNTS highest |
|---|---|---|---|---|---|
| 1e-4 | 6.4e-5 | 1.90 | 1.85 | 1.85 | 1.57 |
| 1e-4 | 1.9e-4 | 1.39 | 1.35 | | 1.25 |
| 1e-4 | 6.4e-4 | 0.630 | 0.618 | | 0.607 |
| 3e-4 | 6.4e-5 | 0.659 | 0.644 | | 0.607 |
| 3e-4 | 6.4e-4 | 0.503 | 0.492 | | 0.459 |
| 1e-3 | 6.4e-5 | 0.175 | 0.176 | | 0.157 |
| 1e-3 | 1.9e-4 | 0.236 | 0.225 | 0.226 | 0.198 |
| 1e-3 | 6.4e-4 | 0.258 | 0.249 | | 0.247 |

The difference is recorded as disputed, not covered by a tolerance. Causes:

| Candidate | Status | Evidence |
|---|---|---|
| resolution | excluded, shown | below 1 % from 51 x 51 to 61 x 61 points and from 160 to 240 Legendre polynomials |
| defect in the E x B term of `dk_mono` | unlikely, probable | the same operator agrees with SFINCS to 2e-9 on a synthetic 3D field ([derivation](../theory/derivations/monoenergetic-electric-drift.md#independent-coefficient-reference)) |
| convention for v_E | likely, probable | v_E multiplied by 1.2 brings MILCA to within 3 % of the highest published marker at three of the points (nu* and v_E 1.93e-4 and 1e-3: 0.199 against 0.198, 6.4e-5 and 1e-4: 1.62 against 1.57, 6.4e-4 and 3e-4: 0.469 against 0.459, 41 x 41 points), and the published text gives v_E = E_r/(v B_0) and r = a sqrt(s) only. B_0 r instead of dpsi/dr changes v_E by 4.7 %, in the other direction |
| equilibrium | open | the identity of the ICNTS file is a hypothesis from its header, and its surfaces carry only the harmonics above a threshold |

An independent SFINCS run in the incompressible monoenergetic model on the
same file and surface separates a MILCA defect from a convention or
equilibrium difference.


## W7-X hydrogen case

Profiles of Kuczyński et al. (2024), Fig. 1(a) (hydrogen, n_e = n_i, T_e up
to 5 keV), on the same W7-X standard surfaces with a = 0.5109 m, against the
local ion and electron roots of their code Neotransp in Fig. 1(b), which uses
pitch-angle scattering without momentum correction (their p. 4 and p. 6),
the model of Eqs. (1)-(3).

Resolution: 25 x 25 points, 60 Legendre polynomials, 6 speed elements of
order 5 on [0, 5], ln Lambda = 17, scan of E_r from -20 to 20 kV/m refined to
50 V/m around 0, Newton tolerance 1 V/m. With the E_r = 0 point kept, the
ion root at r = 0.409 m is unchanged (-7.649 kV/m). Selected roots by the equal-area rule
are marked:

| r [m] | ion root [kV/m] | electron root [kV/m] | Neotransp ion | Neotransp electron | selected |
|---|---|---|---|---|---|
| 0.066 | | 4.85 | | 4.56 | electron |
| 0.102 | | 7.22 | | 6.66 | electron |
| 0.123 | -0.10 | 8.27 | -0.02 | 7.61 | electron |
| 0.143 | -0.28 | 8.98 | -0.19 | 8.26 | electron |
| 0.163 | -0.53 | 9.15 | -0.43 | 8.44 | electron |
| 0.184 | -0.89 | 8.41 | -0.79 | 7.84 | ion |
| 0.204 | -1.45 | | -1.35 | | ion |
| 0.255 | -4.26 | | -4.16 | | ion |
| 0.307 | -7.46 | | -7.21 | | ion |
| 0.358 | -8.71 | | -8.46 | | ion |
| 0.409 | -7.65 | | -7.45 | | ion |
| 0.460 | -4.53 | | -4.42 | | ion |

- Both roots coexist from r = 0.12 m to between 0.18 and 0.20 m, as in
  Neotransp (0.12 to 0.20 m). Below 0.12 m only the electron root exists.
- The electron root is 6 to 9 % above Neotransp, the ion root 0.1 to 0.25
  kV/m more negative. Resolution is excluded (shown, next item). The
  Coulomb logarithm of Neotransp is not published and moves the electron
  root by about 1 % per unit (probable for part of the offset). The
  equilibrium differs (Neotransp used its own vacuum equilibrium with
  a = 0.51 m) and is open as the rest of the cause. Both codes use
  pitch-angle scattering without momentum correction, so the collision model
  is not a candidate.
- At r = 0.143 m, 35 x 35 points, 80 polynomials and 8 speed elements move
  the electron root by 0.5 % (9.02 kV/m) and the ion root by 0.02 kV/m. At
  r = 0.307 m the ion root moves by 1.7 % (-7.58 kV/m). ln Lambda = 15
  instead of 17 raises the electron root at 0.143 m by 2.3 %.
- The equal-area rule switches from the electron to the ion root at
  r = 0.181 m (linear interpolation of U(E_e) - U(E_i) between 0.163 and
  0.184 m). The global EUTERPE field of Kuczyński et al. (2024), Fig. 1(b),
  has its inflection at about 0.177 m and its zero at about 0.20 m.



## Open

- The 6 to 9 % offset of the electron root from Neotransp: their
  equilibrium, Coulomb logarithm and speed integration are not published.
- The ICNTS v_E convention behind the disputed finite-v_E coefficients.
- Tangential magnetic drift is absent. Momentum conservation is absent from the
  Lorentz model and does not explain the offset: the full linearised operator
  (`collisions = 3`) moves the electron root of the W7-X surface r = 0.143 m
  from 9.021 to 9.055 kV/m (15 x 15 points, 60 polynomials).
- A root pair whose |J| dip is not visible in the end slopes and values of
  its scan interval (both slopes outward, or a dip shallower than half the
  end values) is still missed.
- Surfaces inside r = 0.063 m lie inside the first surface of the file.

## Sources

- C. D. Beidler et al., Nucl. Fusion 51, 076001 (2011),
  [doi:10.1088/0029-5515/51/7/076001](https://doi.org/10.1088/0029-5515/51/7/076001):
  Eqs. (1)-(4), pp. 2-3, the normalisation on p. 13, Table 1, Fig. 17.
- M. D. Kuczyński et al., Nucl. Fusion 64, 046023 (2024),
  [doi:10.1088/1741-4326/ad2d3b](https://doi.org/10.1088/1741-4326/ad2d3b)
  (CC BY 4.0): Eqs. (19)-(21), Sec. 4.1, Fig. 1.
- D. E. Hastings, W. A. Houlberg and K. C. Shaing, Nucl. Fusion 25, 445
  (1985), [doi:10.1088/0029-5515/25/4/005](https://doi.org/10.1088/0029-5515/25/4/005):
  Eqs. (1), (13), (24), (25), pp. 449-450.
- P. Helander, Rep. Prog. Phys. 77, 087001 (2014),
  [doi:10.1088/0034-4885/77/8/087001](https://doi.org/10.1088/0034-4885/77/8/087001):
  Sec. 4.4, p. 32 (ambipolarity, ion and electron roots).
- [SFINCS](https://github.com/landreman/sfincs) (BSD 2-Clause), commit
  02e5f68a, `equilibria/w7x-sc1.bc` (W7-X standard configuration, J. Geiger
  2004).
- [GORILLA_APPLETS](https://github.com/itpplasma/GORILLA_APPLETS) (MIT),
  branch `scef_benchmark`, commit 1999be1f,
  `SRC/self_consistent_electric_field/scef_target_profiles_mod.f90`: the
  analytic profiles of Kuczyński et al. (2024), Fig. 1(a).
