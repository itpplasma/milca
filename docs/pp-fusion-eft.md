# Proton–proton fusion in pionless EFT

Pions are integrated out. The degrees of freedom are nonrelativistic nucleons,
point Coulomb photons and an external weak current. No nuclear potential or
fusion rate is fitted. This complements the [Reid68 calculation](pp-fusion.md).
The EFT and lattice uncertainties below are estimates, not certificates.

## Primary sources

Equation numbers refer to these versions. Butler–Chen was also checked against
the published journal version.

| Source | Version, equations used | DOI |
|---|---|---|
| Kong–Ravndal, LO | [nucl-th/9902064v2](https://arxiv.org/pdf/nucl-th/9902064v2), (21)–(23), (28) | [10.1016/S0375-9474(99)00314-0](https://doi.org/10.1016/S0375-9474(99)00314-0) |
| Kong–Ravndal, NLO | [nucl-th/0004038v1](https://arxiv.org/pdf/nucl-th/0004038v1), (30)–(33), (54)–(56), (60) | [10.1103/PhysRevC.64.044002](https://doi.org/10.1103/PhysRevC.64.044002) |
| Butler–Chen (BC) | [nucl-th/0101017v1](https://arxiv.org/pdf/nucl-th/0101017v1), (4)–(10), (13)–(14) | [10.1016/S0370-2693(01)01152-2](https://doi.org/10.1016/S0370-2693(01)01152-2) |
| Ando et al. | [0801.4330v1](https://arxiv.org/pdf/0801.4330v1), (22)–(30), (31) | [10.1016/j.physletb.2008.08.040](https://doi.org/10.1016/j.physletb.2008.08.040) |
| Savage et al., NPLQCD | [1610.04545v2](https://arxiv.org/pdf/1610.04545v2), (7)–(9), (13)–(14), supplement (19) | [10.1103/PhysRevLett.119.062002](https://doi.org/10.1103/PhysRevLett.119.062002) |
| Chen–Liu–Yu (CLY) | [1209.2552v2](https://arxiv.org/pdf/1209.2552v2), (3), (7a–d), (8)–(13), (19)–(21) | [10.1016/j.physletb.2013.02.019](https://doi.org/10.1016/j.physletb.2013.02.019) |
| De-Leon–Gazit | [2207.10176v2](https://arxiv.org/pdf/2207.10176v2), (1)–(2), uncertainty discussion | [10.1016/j.physletb.2023.138093](https://doi.org/10.1016/j.physletb.2023.138093) |

The PLB **450**, 320 (1999) Kong–Ravndal paper concerns scattering lengths,
not LO fusion. De-Leon–Gazit use a tritium calibration and a different
expansion arrangement. Their result is context, not an input.

## Inputs and conventions

Masses denote rest energies. Length is fm, energy MeV, time s and
1 barn = 100 fm². Set m = m_p/(ℏc), μ = μ_MeV/(ℏc) and
γ = sqrt(2 m_p m_n B_d/(m_p+m_n))/(ℏc), the reduced-mass convention stated
after CLY (3). The weak/physical constants are shared with
`src/quantum/pp_fusion.f90`.

| Input | Default | Origin/type |
|---|---:|---|
| B_d | 2.224575 ± 0.000009 MeV | measured, Wiringa et al., Table X, [10.1103/PhysRevC.51.38](https://doi.org/10.1103/PhysRevC.51.38), [nucl-th/9408016](https://arxiv.org/pdf/nucl-th/9408016) |
| a_pp | −7.8063 ± 0.0026 fm | Coulomb-modified fit, Bergervoet et al., [10.1103/PhysRevC.38.15](https://doi.org/10.1103/PhysRevC.38.15), reproduced in Wiringa Table VIII and Ando §5 |
| r_pp | 2.794 ± 0.014 fm | same scattering analysis and table |
| ρ_d | 1.764 ± 0.002 fm | deuteron **pole** effective range, BC (7), NPLQCD supplement input list |
| L_1,A(μ) | 3.9(0.2)(1.0)(0.4)(0.9) fm³ | lattice/EFT matching, Savage **v2**, (14) |
| μ_MeV | 140 MeV | PDS convention μ ≈ physical m_π, CLY (11) |
| g_A, ft | 1.2695, 3071.4 s | Solar Fusion II convention, [10.1103/RevModPhys.83.195](https://doi.org/10.1103/RevModPhys.83.195), (20)–(22) |
| G_V | 1.14974681 × 10⁻¹¹ MeV⁻² | derived from that superallowed ft, including the Fermi isospin factor 2 |
| α, ℏc, ℏ, m_p, m_n, m_e | CODATA 2022 | [10.1103/RevModPhys.97.025002](https://doi.org/10.1103/RevModPhys.97.025002), values in [pp-fusion.md](pp-fusion.md) |
| f_pp^R(0) | computed | from B_d and the beta-decay phase integral of [pp-fusion.md](pp-fusion.md), including its outer factor 1.0162 |

ρ_d is the pole-residue parameter, not the zero-energy triplet effective
range 1.760 fm in Wiringa Table VIII. In the S-wave pole approximation
A_S² = 2γ/(1−γρ_d), so no potential-dependent D-state probability is needed.
The pp parameters retain the literature electromagnetic convention. Higher
electromagnetic corrections are not recomputed.

**Hypothesis:** the two-body axial quantity changes mildly from the lattice
pion mass m_π ≈ 806 MeV to physical quark masses. NPLQCD uses this assumption
with a 50% additive uncertainty on its short-distance quantity, so L_1,A is not
a direct physical-mass lattice measurement. The four v2 uncertainties are
statistical, fitting/analysis, mass extrapolation and EFT matching/higher
orders. The v1 values 0.1 and 0.3 are superseded by 0.2 and 0.4.
μ ≈ 140 MeV is a subtraction/matching convention, not a propagating pion.

## Threshold derivation and counterterm conversion

With χ = αm/γ, BC (5) fixes the reduced-amplitude normalization. The Coulomb
ladder sum in Kong–Ravndal (22), (28), or NLO (30), (31), gives

\[
 I(\chi)=\int_0^\infty\frac{2x}{e^x-1}
 \frac{\exp[(x/\pi)\arctan(\pi\chi/x)]}{x^2+\pi^2\chi^2}\,dx
 =\frac1\chi-e^\chi E_1(\chi),\qquad J=\chi I.
\]

Define A = exp(χ) − γ a_pp J and z = γρ_d. The LO result is Λ_LO=A.
At zero Coulomb, χ→0 and J→1, so Λ_LO→1−γa_pp with that scattering length
held fixed. Physically, switching electromagnetism off changes which
scattering length applies.

BC (9), (10) prescribe the PDS matching, with γ_E the Euler constant:

\[
 D=\frac1a-\mu+\alpha m\left[\ln\frac{\mu\sqrt\pi}{\alpha m}
               +1-\frac32\gamma_E\right],\quad
 C_0^{pp}=\frac{4\pi}{mD},\quad
 C_2^{pp}=\frac{m r_{pp}}{8\pi}(C_0^{pp})^2,\quad
 C_2^d=\frac{2\pi\rho_d}{m(\mu-\gamma)^2},
\]
\[
 \overline L_{1,A}=-\frac{\mu-\gamma}{m C_0^{pp}}
 \left[\frac{L_{1,A}(\mu)}{g_A}-\frac m2(C_2^{pp}+C_2^d)\right],
 \qquad B=-\gamma^2a\overline L_{1,A}.
\]

C_0 has units fm², C_2 fm⁴, L_1,A fm³ and Lbar fm. A, B, z and Λ are
dimensionless. The g_A division belongs to the conversion, not to the lattice
input. Lbar stays fixed when L_1,A runs between scales. Setting L_1,A(μ)=0
leaves range terms in Lbar and defines a scale-dependent diagnostic, not a
unique one-body observable.

Expanding BC (7) through ε², with ε then set to one, gives

\[
 c_0=A,\qquad c_1=\tfrac12Az+B,\qquad
 c_2=\tfrac38Az^2+\tfrac12Bz,\qquad
 \Lambda^{[n]}=\sum_{j=0}^n c_j.
\]

CLY (12) requires expanding the **rate** to the same order:

\[
 R_0=A^2,\quad R_1=A^2+2Ac_1,\quad
 R_2=A^2+2Ac_1+c_1^2+2Ac_2.
\]

These R_n are the reported Λ². Squaring the truncated amplitude instead adds
uncomputed higher-order terms. The range-resummed diagnostic
Λ_res=(A+B)/sqrt(1−z), R_res=Λ_res², is **not** another EFT order. BC's
K_1,A contribution starts at ε³ and needs an additional pp shape parameter
through (9), (10). Without it, NNLO is the last complete order.

The rate uses Solar Fusion II (20) as in [pp-fusion.md](pp-fusion.md), with
Λ² replaced by R:

\[
 S(0)=\frac{6\pi^2m_p\alpha\ln2\,\hbar}{100\hbar c}
       \frac{g_A^2 R\,f_{pp}^R(0)}{\gamma^3 ft}\quad[\mathrm{MeV\,b}].
\]

The weak transition conserves baryon number 2→2, charge 2→1+1 and lepton
number 0→−1+1. Positron and neutrino share m_p−m_n+B_d+E. The result is a
stationary reaction amplitude, not a time-dependent nuclear model.

## Energy slope

CLY (7a–d), (8)–(11) give the energy-dependent amplitudes. Put t=p² with
p in fm⁻¹ and define F(k)=C_η(k)² exp[(αm/k) atan(k/γ)]. Their real
Coulomb Green integral, after removing its principal-value pole, gives

\[
 J(t)=\frac{2\gamma}{\pi}\operatorname{PV}\int_0^\infty
 \frac{k^2F(k)}{(k^2+\gamma^2)(k^2-t)}\,dk,\quad J(0)=J,
 \quad J_p=\frac{2\gamma}{\pi}\int_0^\infty
 \frac{F(k)}{k^2(k^2+\gamma^2)}\,dk.
\]

For repulsive Coulomb the origin is exponentially suppressed, so the threshold
derivative exists. Penetration-dependent imaginary terms are flat at threshold
and do not change these Taylor coefficients. Expanding CLY (9), (10) uses
αm h(η)=t/(3αm)+O(t²), not h=0. Hence

\[
 A_p=-\frac{e^\chi(1+\chi/3)}{\gamma^2}-\gamma aJ_p
           +\frac{\gamma a^2J}{3\alpha m},\quad
 B_p=\frac{\gamma^2a^2\overline L}{3\alpha m}
           -\frac12\gamma a^2r_{pp}J,\quad
 C_p=-\frac12\gamma^2a^2r_{pp}\overline L,
\]
\[
 (c_{0,p},c_{1,p},c_{2,p})=
 (A_p,\;zA_p/2+B_p,\;3z^2A_p/8+zB_p/2+C_p),\qquad
 \frac{S'}S=\frac{m_p}{(\hbar c)^2}\frac{R_p}{R}+\frac{f'}f.
\]

R_p is the exact derivative of the order-truncated R. C_p is required at NNLO
and changes the slope. The resummed diagnostic uses (A_p+B_p+C_p)/sqrt(1−z)
with the same missing-order qualifications. The neutral energy-slope limit is
nonuniform and outside the repulsive-Coulomb evaluator.

## Uncertainty components

**Hypothesis/estimate:** with breakdown scale Λ_b=140 MeV and
Q=γℏc/Λ_b≈0.32645, the truncation estimate is
δΛ_n=Q^(n+1) max_{j≤n}(|c_j|/Q^j). The rate estimate is
2|Λ^[n]|δΛ_n+δΛ_n², mapped through the weak prefactor. The resummed
diagnostic keeps the NNLO estimate. The breakdown scale stays fixed when the
PDS subtraction scale changes. This rule is neither probabilistic nor a proof
of the omitted remainder.

The four lattice uncertainty components of L_1,A propagate to S as separate
absolute linear sensitivity estimates, not jointly sampled errors. NPLQCD's
systematic already includes scattering-input variations, and its matching
error can overlap the EFT truncation estimate, so no quadrature sum or
combined confidence interval is formed. Slope uncertainty, rigorous numerical
bounds and higher electromagnetic/model-error bounds are unavailable.

## Source differences

Ando's LO resums ranges and gives Λ≈2.641 (first input set), Kong–Ravndal's
zero-range LO about 2.51. This is a counting choice, not an inconsistency.
Ando's l_1A in (29) is not BC's dimensional L_1,A, and its tritium-based
calibration is not substituted for the lattice input.

KR NLO (55), evaluated with γℏc=45.7 MeV, a=−7.82 fm, ρ_d=1.76 fm,
r_pp=2.79 fm, m_N=938.9 MeV and α=1/137, gives Λ²≈6.47852, while the paper's
prose quotes 6.45. BC (7),(9),(10) with its stated inputs and μ=140 MeV give
c_1/c_0≈0.037899 and c_2/c_0≈0.028593, where (13) prints 0.039 and 0.029.
These rounded values are not used as high-precision calibration data.

Savage v2 near (14) prints the resummed relation Λ≈2.62+0.0105 L_1,A and
quotes Λ=2.659(2)(9)(5). Direct BC PDS matching and range resummation with the
defaults here give 2.649281+0.0115535 L_1,A, hence 2.694340 for L_1,A=3.9.
The NNLO amplitude before resummation is about 2.652393. The resummed
numerical conversion in Savage v2 is not reconciled. Savage supplement (19)
prints the triplet C_2 twice, whereas BC (9),(10) and CLY (11) distinguish pp
and triplet terms and define the implemented conversion. The lattice
counterterm is used as quoted. Neither it nor a range is adjusted to reach
2.659 or S=4.01.

## Code mapping and quadrature

`gen/gen_pp_fusion_eft.f90` holds the pointwise formulas and generated
primal/JVP/VJP leaves. The rate Jacobian covers (B_d,a,r,ρ,L_1,A) with
Euclidean parameter pairing. J′(χ)=(1+1/χ)J−1/χ follows from the integral,
not from differentiated quadrature.

With x=πχ tanθ, the Coulomb integral is
J=(2/π)∫₀^(π/2) C₀²(χ tanθ/2) exp[χ tanθ(π/2−θ)]dθ.
Multiplication by tan²θ gives γ²J_p. FortNum supplies C₀² and Gauss–Legendre
quadrature. Orders 128, 256, 512 and 1024 are tried until successive integrals
agree, an indicator, not an enclosure. The supported domain is χ=0 for the
neutral overlap or 0.01≤χ≤1. Nonpositive pole residue, nonfinite inputs and
failed quadrature are rejected. For N_q nodes the rule setup costs O(N_q²)
and the quadrature O(N_q) work in O(N_q) scratch.
