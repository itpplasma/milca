# Q1/Q1b: localized two-body quantum Coulomb encounter

Continuum (discretization) error is assessed by reference comparison and
convergence indicators, not by a rigorous bound. See also
[quantum-microscopic-validation.md](quantum-microscopic-validation.md) (QG1).

## Model

Two nonrelativistic point particles with masses m1, m2 and bare Coulomb
coupling g = q1 q2/(4 pi eps0) (declared reduced units, hbar declared, g > 0
repulsive, g < 0 attractive). Centre-of-mass and relative motion separate
exactly. The centre of mass is a free Gaussian (analytic spreading). The
relative coordinate is a full 3D Schroedinger problem for the reduced mass mu
with V = g/r. No softening, screening, absorber or radiation. v/c,
relativistic, spin-orbit and radiative corrections are omitted.

Preparation (Q1): the relative packet
psi0 = (2 pi sigma^2)^(-3/4) exp(-|r - r_c|^2/(4 sigma^2)) exp(i k z),
r_c = (b, 0, -z0), i.e. |psi0|^2 has rms sigma per axis, mean wave vector k
along z and impact parameter b along x. Rotational invariance makes this
choice general for isotropic Gaussians. For two equal-mass electrons with equal
rms width sigma_e this is the exact factorization of two independent Gaussian
electrons: sigma = sqrt(2) sigma_e, sigma_cm = sigma_e/sqrt(2) = sigma/2.
Configuration fields: `encounter_config_t` (src/quantum/coulomb_encounter.f90).

Spin/exchange: Y_lm(-r) = (-1)^l Y_lm(r). The spatial singlet keeps even l,
the triplet odd l, the product (|up,down>, distinguishable) preparation all l.
Every sector observable is normalized by its own sector norm.
Spin-unresolved detection of the antisymmetrized |up,down> state gives
(|psi(r)|^2 + |psi(-r)|^2)/2: no Mott cross term. Singlet/triplet carry the
cross term 2 Re f(theta) f*(pi-theta) ~ cos(eta ln tan^2(theta/2)).

Scales: lambdabar = 1/k, v = hbar k/mu, Sommerfeld eta = g/(hbar v),
head-on turning radius r0 = 2 eta lambdabar (milca_species and the generated
leaves, physics from gen/milca_symbolic_physics.f90).

## Representation

psi(r) = sum_{l, m>=0} u_lm(r)/r P_lm(cos theta) c_m cos(m phi): real
harmonics suffice because psi0 is even in y. H_l is independent of m.

Radial FEM-DVR (src/pairs/radial_dvr.f90): Gauss-Lobatto-Legendre Lagrange
elements, bridge functions, node r=0 removed (u(0)=0 built in) and node r=R
removed (hard wall). In the first element every retained basis function
vanishes at the origin, so chi_i chi_j/r and chi_i chi_j/r^2 are polynomials
of degree <= 2p-1 and the GLL rule integrates the Coulomb and centrifugal
matrix elements exactly: the singularity is handled by the basis, not
softened. The kinetic matrix is exact on every element. Remaining
approximation: diagonal (lumped) overlap/potential quadrature on smooth
elements, converging spectrally. Repulsive cases use uniform elements sized
for the packet's maximal wavenumber (default 6 GLL nodes per local
wavelength). Attractive cases grade geometrically from the Bohr radius.

Evolution is exact in the represented space: per l one banded symmetric
eigendecomposition (LAPACK dsbevx for small windows, dsbevd otherwise)
reused for all times, a(t) = V exp(-i E t/hbar) V^T a(0). Only eigenpairs in
an adaptive energy window are kept. The discarded initial weight is measured.

Projection onto Y_lm: Gauss-Legendre in cos theta (l_est + 16 nodes) and
periodic trapezoid in phi (sized by the Bessel content b r/(2 sigma^2)).
l_est = k_hi (|b| + z0 + 8 sigma) + 8, then l_max/m_max are trimmed to the
smallest values whose discarded weight fits tolerance/3.

At matched nodes per wavelength (ppw) a uniform Cartesian grid needs
(2 R k_hi ppw/2 pi)^3 points and a regularized singular point potential. The
partial-wave form needs n_radial (l_max + 1)(m_max + 1) unknowns with exact
singular integrals.

## Observables

- `encounter_angular_bins`: probability that r points into a theta bin (phi
  integrated) with |r| >= r_cut, per sector. Exact Gauss-Legendre bin
  matrices. A finite-time observable: Coulomb trajectories approach their
  asymptotes as O(r0/r), and long-range Coulomb phases mean finite-time bins
  are not asymptotic cross sections.
- `encounter_separation_density`, norm, independent banded-action energy,
  wall-layer probability, point synthesis.
- `encounter_relative_projection`: (x,z) density integrated over y
  (visualization path, bilinear table interpolation, relative amplitude error
  about (k dtab)^2/8, not a bound). `encounter_lab_projection`: one-body
  density of either particle, x1 = X + (m2/M) r, x2 = X - (m1/M) r, by
  convolution with the analytic free CM Gaussian.
- `encounter_classical_ensemble`: independent point pairs sampled from the
  positive initial Wigner function (relative and CM), relative motion by the
  shared nbody/interaction-laboratory step with encounter-resolved step
  control, CM free. Repulsive only. Statistical intervals are binomial.
- Q1b (src/quantum/coulomb_kepler.f90): one partial wave, radial Gaussian at
  rest at the outer turning point of nbar. <r>(t), breathing amplitude per
  period, radial density, autocorrelation A(t) and its oracle with every
  identified bound eigenvalue replaced by E_n = -mu g^2/(2 hbar^2 n^2).

## Derivatives

`encounter_bin_jvp` / `encounter_bin_vjp`: sector-normalized bin probability
P = <a|Pi Q|a>/<a|Q|a> w.r.t. (b, sigma, g). Equation level in the full
represented space (complete eigenbasis per l, O(n^2) scratch):
d a = U d a0 + dg V[(V^T dH/dg V o F) V^T a0] with the Duhamel
(Daleckii-Krein) kernel F_jk = -(i t/hbar) e^{-i(E_j+E_k)t/2hbar}
sinc((E_j-E_k)t/2hbar). d a0 is the projected FortSym JVP of the packet. The
VJP uses one backward propagation and the transposed contractions. The
discrete mesh, l_max and m_max are frozen design choices (not
differentiated). Finite differences must freeze them too (`cfg%hmax`,
`cfg%lmax`, `cfg%mmax`).

## Error ledger (`encounter_ledger_t`)

| Term | Label |
|---|---|
| e(t) <= e0 + t rho/hbar, e0 = ‖a0 - V V^T a0‖, rho = sqrt(sum_lm (sum_j abs(c_j) ‖H v_j - E_j v_j‖)^2) | finite-space bound (inputs in binary64, combination by outward interval leaf) |
| sector bin radius from e(t) | bound for the represented model, same caveat |
| spectral window discarded weight | bound (exact identity, binary64) |
| l/m truncation (discarded, edge weights) | indicator (quadrature-measured) |
| projection defect 1 - ‖a0‖^2, pointwise reconstruction rms | indicator |
| initial packet weight outside R (chi-3 tail) | analytic bound |
| wall-layer probability at output times | indicator for hard-wall influence |
| FEM-DVR vs continuum | reference comparison (hydrogen, Coulomb phases, F_l, free Gaussian) |
| finite time vs asymptotic cross section | model/observable difference, not an error |

The first three formulas give a deterministic certificate only with enclosed
eigenvectors, residual norms and orthogonality defects. With unenclosed
binary64 inputs they are indicators, not `certified-discrete`. See
[error-control-strategy.md](error-control-strategy.md).

## Reference solutions (test/test_coulomb_encounter.f90)

- GLL exactness and Legendre orthonormality.
- Hydrogen levels n <= 20, l <= 3.
- Coulomb phases sigma_l = arg Gamma(l+1+i eta) from box quantization, through
  the A&S 14.5 asymptotic expansion against a binary128 Stirling evaluation
  (repulsive and attractive, down to eta ~ 0.03).
- Regular Coulomb F_l shape against a binary128 power series.
- Analytic free 3D Gaussian with b != 0.
- Exchange parity and the identity singlet + triplet = spin-unresolved product.
- Late-time Mott ratio and Rutherford fluence.
- Quantum vs classical Wigner ensemble at eta >> 1.
- JVP/VJP vs central differences and the dot-product identity.
- Q1b autocorrelation vs exact levels, Kepler period, collapse, half and full
  revival.

## Physical content

1. Distinguishable particles follow Rutherford also quantum mechanically.
   Identical particles interfere: the singlet doubles and the triplet vanishes
   at 90 degrees, oscillating with eta ln tan^2(theta/2).
2. For eta >> 1 and sigma < r0 quantum bins approach the classical ensemble
   except for the exchange term.
3. A Rydberg packet breathes at the Kepler period T_K, collapses and revives
   near T_rev/2 and T_rev = (2 nbar/3) T_K. Cubic dispersion degrades the full
   revival by ~ (8 pi/3) dn^3/nbar.
4. When lambdabar is comparable to r0, exchange produces lambda/2 = pi/k
   standing-wave fringes along z in the singlet and triplet densities that the
   classical ensemble cannot show. The triplet has the nodal plane z = 0
   (psi_T(-r) = -psi_T(r)). Singlet and triplet fringes are complementary, and
   their average, the spin-unresolved product, is fringe-free and
   classical-like. Near the turning region the local wavelength exceeds the
   asymptotic one. On the axis the distinguishable density matches the
   classical ensemble except for the tunnelling tail inside r0: for
   sigma = r0/2 the incoming and reflected parts of one packet barely overlap,
   so no fringes form.
5. For eta << 1 (r0 << lambdabar) the packet passes almost undeflected with
   no classically forbidden hole r < r0, while the classical ensemble keeps an
   unresolved hole and rare large deflections. Two electrons with eta = 0.03
   have relative energy Ry/(2 eta^2) = 7.6 keV, the thermal relative speed of
   a 10 keV plasma. The large-angle diffracted wave lies below the Gaussian
   tails of the spreading packet, sigma(t) >= sqrt(2 z0) lambdabar.

## Limits

- No rigorous continuum (FEM-DVR discretization) bound. The finite-space
  bound uses binary64-evaluated residual norms.
- Classical comparison is repulsive only (interaction laboratory scope).
- Movie and slice projections are a visualization path without bounds.
