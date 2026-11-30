# Q2: reduced wave-packet models versus the Q1 encounter reference

The Q2 models measure model defect in one two-body encounter against the Q1
partial-wave reference ([coulomb-encounter.md](coulomb-encounter.md)), with a
full-Hamiltonian a-posteriori estimator. Campaign case Q2 is in
[hierarchy-campaign.md](hierarchy-campaign.md), gates QG2 and QG5 in
[quantum-microscopic-validation.md](quantum-microscopic-validation.md).

## Models

Each model changes one assumption. Physical parameters, preparation,
observables and bins equal Q1 (`packet_spec_t`,
`src/quantum/packet_models.f90`).

| ID | State manifold | Approximation added |
|---|---|---|
| M1 | positive Wigner ensemble of classical point pairs (Q1 `encounter_classical_ensemble`) | classical dynamics |
| M2 | product of two isotropic thawed electron Gaussians (WPMD, Heller/Klakow-Toepffer-Reinhard canonical form) | single Gaussian per electron; pair Coulomb seen through erf(q/sqrt(2(s1+s2)))/q; CM width tied to the relative width |
| M2S/M2T | the same pair symmetrized / antisymmetrized (two-determinant TDVP, exact overlap and exchange integrals) | as M2, with exchange in the dynamics |
| M3 | one thawed Gaussian in the relative coordinate under g/r, CM exactly free | single relative Gaussian (no CM tie) |
| M3S/M3T | M3 symmetrized / antisymmetrized | as M3, with exchange |
| M4 (K) | coherent sum of K relative Gaussians, complex amplitudes, all cross terms (variational multi-configuration Gaussians) | finite basis; K = 1 equals M3 |

Canonical TDVP (M2, M3): psi = (2 pi s)^(-3/4) exp(-(1/(4s) - i beta)|r-q|^2
+ i p.(r-q)/hbar + i gamma). With ps = 3 hbar beta the equations are
Hamilton's equations of <H>(q, p, s, ps) and hbar gammadot = p.qdot - s psdot
- <H> (Dirac-Frenkel phase). Energy, forces and JVP/VJP are FortSym leaves from
`gen/gen_packet_models.f90`. The Gaussian-averaged Coulomb potential is
`gaussian_coulomb_potential` in `gen/milca_symbolic_physics.f90`, with a series
form for q^2/(2s) < 0.02.

Metric engine (M2S/M2T/M3S/M3T/M4, cross-check for M2/M3): real parameters
(q, p, alpha, d) per Gaussian, McLachlan form Re(M) xdot = Im(h)/hbar
(equivalent to Dirac-Frenkel on this complex manifold), parity and CM ties
as linear parameter maps, Jacobi equilibration of populated directions, and
eigendecomposition with Tikhonov eps (1e-10, 1e-6 for M4). For K > 1 the run
starts from one Gaussian and the others have d = 0 at fixed phase-space
offsets. Zero-population Gaussians follow their own one-Gaussian TDVP in the
metric null space until the variational equations give them weight. This is
basis enrichment with an initial state identical to Q1.

Pair integrals (`src/quantum/gaussian_pair.f90`) give overlap, moments to
fourth order, kinetic, harmonic and Coulomb elements via the complex Boys
function E_n(T) = int_0^1 u^2n e^{T(1-u^2)} du (Gauss-Legendre for |T| <= 36,
erfc endpoint asymptotics beyond). They are hand-written complex closed forms
because FortSym emits no complex arithmetic.

## Estimator

The model state is projected onto the Q1 basis, a_m(t) = P psi_model(t)
(`encounter_project`, same quadrature as Q1's packet projection), together
with P dpsi/dt. With the Q1 banded Hamiltonian H_h,
r_h = i hbar da_m/dt - H_h a_m. P is linear and time independent, so

  ||a_m(t) - a_ref(t)|| <= ||a_m(0) - a_ref(0)|| + (1/hbar) int_0^t ||r_h|| ds

is a mathematical bound in the represented space. The binary64 residual and
trapezoidal time integral are not enclosed, so the computed quantity is an
indicator, not a certificate. No epsilon_b covers omitted quadrature and
arithmetic terms. The initial term equals Q1's spectral-window defect. For M2
the CM factor's free-Hamiltonian residual sqrt(6) s |c2| (closed form) is
added in quadrature, with Dirac-Frenkel phases split so the cross term
vanishes. Bin probabilities follow from |dP_bin| <= 2e + e^2 (sector radius
formula). Unbounded: the Q1 discretization error versus the continuum and the
projection defect of the model state.

The efficiency index I = B/e (estimator over state error) grows with eta,
because the residual integral grows with the number of phase cycles k z0
while the state distance saturates at the trivial bound 2. Once B exceeds 2
the estimator is uninformative.

## Derivatives

`packet_bin_jvp` gives the JVP of a sector-normalized bin probability with
respect to (b, sigma) for M3, through the FortSym JVP of the canonical RHS
(tangent ODE) and the exact polarization identity for the quadratic bin
functional, with the basis frozen.

## Physics of the model defects

- Single Gaussians (M2, M3) carry the centroid on a mean-field trajectory
  with erf-smeared Coulomb, a model error and not numerics. At b = 0 the
  centroid stays on the axis and the packet cannot split, so all large-angle
  Rutherford/Mott weight is missing.
- The free width grows without bound and the Coulomb width force only adds to
  it. M2's tie lets the Coulomb force widen the CM factor, so its two-body
  error exceeds the relative error.
- Exchange in the dynamics (M2S/M2T, M3S/M3T) changes the sector state only
  where the two parity images overlap. Without splitting it cannot produce the
  Mott interference of the reference.
- At large impact parameter the packet is deflected as a whole and single
  Gaussians improve.
- For eta >= 3 at r0/sigma = 0.5, b = 0 the scattered wave is a broad angular
  shell that isotropic Gaussians on the axis cannot represent. The classical
  ensemble M1 is the better reduced model there. Off-axis rings of Gaussians
  need m > 0 reference content.
- K-Gaussian enrichment with fixed guide offsets is not monotone in K, because
  the Tikhonov regularization that keeps small-amplitude vMCG directions
  non-stiff is not variational.
