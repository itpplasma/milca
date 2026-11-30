# Proton–proton fusion from a two-body potential

This is a one-body Gamow–Teller calculation of p+p → d+e⁺+νₑ. It solves the
nuclear bound and Coulomb-distorted scattering problems and inserts no
published overlap or S factor. A separate [pionless EFT calculation](pp-fusion-eft.md)
uses low-energy observables and a lattice two-body axial counterterm.

## Validity limits

No two-body axial current, vacuum polarization, magnetic-moment interaction,
finite-size nuclear Coulomb correction or plasma screening is included. The
model therefore agrees with the full recommended rate (Solar Fusion II,
S_pp(0)=4.01×10⁻²⁵ MeV b, S′(0)/S(0)=11.2±0.1 MeV⁻¹ from Bahcall–May) only at
the few-percent level, and the one-percent uncertainty quoted there does not
apply to it. Reference one-body values are Λ²(0)=6.92 (historical) and 6.975
(modern). Reid68 gives B_d=2.2246 MeV and P_D≈6.47%. P_D is potential
dependent, not a measurable fraction. Numerical, model and physical-input
uncertainty bounds are unavailable. Mesh/domain differences and residuals are
indicators.

## Sources and fixed conventions

* R. V. Reid, *Local phenomenological nucleon–nucleon potentials*, Ann. Phys.
  **50**, 411 (1968), [doi:10.1016/0003-4916(68)90126-7](https://doi.org/10.1016/0003-4916(68)90126-7).
  The singlet and coupled triplet soft-core coefficients below are retained
  without refitting. The triplet formulas are also printed in Rakityansky and
  Sofianos, *Jost function for coupled partial waves*,
  [arXiv:nucl-th/9710001](https://arxiv.org/abs/nucl-th/9710001).
* R. Schiavilla et al., *Weak capture of protons by protons*, Phys. Rev. C
  **58**, 1263 (1998), [doi:10.1103/PhysRevC.58.1263](https://doi.org/10.1103/PhysRevC.58.1263),
  especially the unit-amplitude scattering convention and Eq. (59).
* E. G. Adelberger et al., *Solar fusion cross sections II*, Rev. Mod. Phys.
  **83**, 195 (2011), [doi:10.1103/RevModPhys.83.195](https://doi.org/10.1103/RevModPhys.83.195),
  Eqs. (19)–(22). These supply the weak-input convention, radiative factor,
  one-body/full comparisons and slope comparison.
* CODATA 2022, [doi:10.1103/RevModPhys.97.025002](https://doi.org/10.1103/RevModPhys.97.025002),
  supplies α=0.0072973525643, ℏc=197.3269804 MeV fm,
  ℏ=6.582119569×10⁻²² MeV s, m_pc²=938.27208943 MeV,
  m_nc²=939.56542194 MeV and m_ec²=0.51099895069 MeV.

Mass symbols denote rest energies and c=1. Length is fm, energy MeV, time s,
1 barn=100 fm². The deuteron uses Reid's fitted kinetic coefficient
K_d=41.47 MeV fm². The pp kinetic coefficient uses the physical proton mass,
K_pp=(ℏc)²/m_p. This model convention is not a fit of the fusion observable.
The older singlet potential with modern pp kinematics and point Coulomb need
not reproduce the modern fitted pp scattering length (about −7.8 fm) to its
experimental uncertainty.

The nuclear-strength controls s_s,s_t default to one. Values near one evaluate
local model sensitivities, not a calibration.

## Radial Hamiltonian and tensor reduction

Write Ψ_d=(u_S(r)Y_{01}^{1M}+u_D(r)Y_{21}^{1M})/r with the spin-isospin
factors implicit. Normalize ∫₀∞(u_S²+u_D²)dr=1, so u has units fm⁻¹/².
With x=0.7 r/fm and Y_n=e^(−n x)/x, the singlet strong potential is

    V_s = −10.463 Y_1 −1650.6 Y_4 +6484.2 Y_7                  [MeV].

For the triplet, V=V_c+V_t S_12+V_ls L·S, where

    V_c  = −10.463 Y_1 +105.468 Y_2 −3187.8 Y_4 +9924.3 Y_6,
    V_t  = −10.463 [(1+3/x+3/x²)Y_1 −(12/x+3/x²)Y_4]
           +351.77 Y_4 −1673.5 Y_6,
    V_ls = 708.91 Y_4 −2713.1 Y_6.                            [MeV]

In the ordered (³S₁,³D₁) basis,

    S_12 = [0, sqrt(8); sqrt(8), −2],     L·S = diag(0,−3),

because L·S=[J(J+1)−L(L+1)−S(S+1)]/2. Hence

    H_d = −K_d d²/dr² I + s_t [V_c, sqrt(8)V_t;
                                sqrt(8)V_t, V_c−2V_t−3V_ls]
                            + diag(0,6K_d/r²),
    H_d u = −B_d u,                 P_D = ∫u_D² dr.

The singlet equation is

    [−K_pp d²/dr² + αℏc/r + s_s V_s] χ = E χ.

The origin condition is u(0)=χ(0)=0, with no softened Coulomb core. The
pointwise expressions and their radial/kinetic JVP/VJP products are FortSym
definitions in `gen/gen_pp_fusion.f90`. The singular potentials are never
evaluated at the removed origin node. FEM-DVR quadrature of the short-range
potentials is an approximation checked by h/p refinement.

`milca_radial_dvr` supplies the normalized GLL basis with coefficients
c_i=√w_i u(r_i). A scalar nodal potential adds to the Hamiltonian diagonal.
The coupled matrix interleaves the two channels at every radius, so its lower
half-bandwidth is 2(order−1) and it stores O(n p) entries. Banded solves cost
O(np²) for the factorization. The band eigensolver for the single bound
eigenpair needs O(n²) reduction workspace. The default mesh
has order 8, graded elements from 0.05 fm growing by a factor 1.15 to 0.8 fm,
and R=100 fm.

## Coulomb normalization and scattering length

Define k=√(E/K_pp), η=αℏc/(2K_pp k), ρ=kr and

    C_η² = 2πη/[exp(2πη)−1],
    F₀′G₀−F₀G₀′ = 1,                    (prime in ρ)
    χ(r) → F₀(η,kr) cos δ + G₀(η,kr) sin δ.

FortNum supplies the bounded S-wave Coulomb functions.

For scattering the radial mesh retains R, while the bound mesh removes it.
Set the temporary boundary value y(R)=1 and solve the interior band system
(H−E)c=0. The weak boundary residual determines the derivative:

    y′(R) = √w_R [(H−E)c]_R / K_pp.

This follows by integration by parts: the interior differential residual
vanishes and the boundary term is K_pp φ_i(R)y′(R). Matching y=A F+B G with
the Wronskian gives

    A = G y′/k − G′,       B = F′ − F y′/k,
    χ = y / sqrt(A²+B²),   δ = atan2(B,A).

These formulas set the scattering amplitude, not an origin slope. The phase
shift at keV energies is of order 10⁻¹⁰ rad. Its smallness is Coulomb barrier
suppression, not a negligible nuclear overlap.

The Coulomb-modified effective-range function is

    K_C(k) = C_η² k cot δ + 2kη h(η),
    h(η) = Re ψ(1+iη) − ln η,
    K_C(k) = −1/a_pp + (r_pp/2)k² + O(k⁴).

K_C is extrapolated as a quadratic in E to E=0 and a_pp=−1/K_C(0). The
neutral scattering length or k cot δ is not a_pp.

## Overlap and weak rate

In the allowed one-body approximation only the deuteron S component enters
the initial ¹S₀ matrix element. The D component affects its normalization
through the coupled bound-state problem. Schiavilla's convention is

    Λ(E) = sqrt(γ³/2) exp(iδ)/(C_η k) ∫₀∞ u_S(r) χ(r;E) dr,
    γ = sqrt(B_d/K_d).

The phase drops out of Λ². The integrand sqrt(γ³/2) u_S χ/(C_η k), in fm⁻¹,
integrates to Λ. `u_pp` is χ with unit asymptotic Coulomb amplitude and
`u_pp_over_Ck_fm` the barrier-divided wave, in fm. Neither is normalized to
unit probability in the finite radial box.

At zero energy, Adelberger's Eq. (20) gives in these units

    S_pp(0) = [6π² m_p α ln2 ℏ/(100 ℏc)]
              × g_A² Λ²(0) f_pp^R(0) / [γ³ ft].              [MeV b]

The phase-space factor multiplies this expression. This is equivalent to a
rate proportional to G_F² |V_ud|² g_A² Λ² f_pp^R. The corrected superallowed
ft=3071.4 s and g_A=1.2695 are those of Solar Fusion II. Instead of combining
incompatible radiative conventions for G_F and V_ud, the effective vector
coupling follows from

    K = 2π³ ln2 ℏ/m_e⁵,    |M_F|²=2,    ft = K/(2 G_V²),

so that `pp_vector_coupling()` gives G_V=1.14974681×10⁻¹¹ MeV⁻². The weak
normalization thus comes from beta decay, not from the target S factor. Solar
Fusion II relates its convention to |V_ud|=0.97418. The inner electroweak
correction is already in G_V.

Let W₀=(m_p−m_n+B_d+E)/m_e, W=E_e/m_e, p=√(W²−1), β=p/W. Neglecting recoil
and neutrino mass,

    f_pp^R(E) = 1.0162 ∫₁^W₀ W p (W₀−W)² F_+(W) dW,
    F_+(W) = [2πα/β]/[exp(2πα/β)−1].

F_+ accounts for repulsion of the positron by the charge-one daughter. The
outer radiative factor 1.0162 is literature input, not a computed QED
correction. The integral uses 128-point Gauss–Legendre quadrature.
Finite-size, recoil and more complete radiative effects are not modelled.

At E=h,2h,4h with h=0.0001 MeV, a quadratic extrapolation gives
Q(0)=(8Q(h)−6Q(2h)+Q(4h))/3. The difference to 2Q(h)−Q(2h) is the
energy-extrapolation indicator. The derivative weights (−2,5/2,−1/2)/h applied
to S(E) give S′(0). At these energies the finite-E factor 1/[1−exp(−2πη)]
differs from unity by less than 2×10⁻¹¹ and is neglected.

## Derivatives and structure

The two public strength products return derivatives of
(B_d,P_D,a_pp,Λ²(0),S_pp(0)) with respect to (s_s,s_t). Constants, energy
nodes and meshes are frozen. The coefficient pairing is Euclidean after the
DVR mass normalization, and the physical radial pairing is ∫u v dr. Real
symmetric potentials and symmetric kinetic assembly preserve self-adjointness.
Neither stationary Hamiltonian contains a dissipative, open-system or
stochastic term.

For a normalized isolated eigenpair Hc=εc,

    dε = cᵀ(dH)c,
    (H−εI)dc = −(dH−dεI)c,        cᵀdc=0.

`radial_bound_response` fixes a nonzero coefficient for the singular solve,
then projects onto c-perp to enforce the normalization tangent. The sign
convention is u_S(3 fm)>0. For scattering, y(R)=1 is fixed, so

    (H_II−E) dc_I = −(dH c)_I,       dc_R=0.

Generated matching/overlap/phase-space products finish the chain. The VJP
contracts the transpose of the five-by-two parameter response without storing a
state Jacobian or differentiating LAPACK iterations. Derivatives in physical
constants are not provided.

The reaction conserves baryon number (2→2), electric charge (2→1+1) and lepton
number (0→−1+1). The neutrino carries the remaining energy
m_p−m_n+B_d+E−E_e. The two-body Schrödinger calculation is a stationary
nuclear input to the weak transition, not a time-resolved weak conversion or a
model of the solar medium.
