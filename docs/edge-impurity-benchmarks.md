# Trace-impurity benchmarks

Published values reproduced by the trace-impurity model of
[edge-impurities.md](edge-impurities.md), with their source and the
tolerance applied, and the differences found. Monte Carlo results are
compared within the tolerance plus three standard errors. A comparison
whose stated precondition does not hold (for example λ_mfp/Δs > 0.1 for a
fluid retention estimate) is reported as outside validity, neither pass
nor failure. Test `edge_impurity_<name>`.

| Quantity | Reference | Source | Tolerance | Test |
|---|---|---|---|---|
| β_i, α_e for C⁴⁺ in D⁺ | 32.76, 11.36; β_i/Z² → 15√2/8 for μ → 1 | Stangeby (2000), Eqs. 6.27–6.29, p. 300 | 10⁻³ | coefficients |
| τ_s, τ_T | 15.75 µs (C⁴⁺, 50 eV, 10¹⁹ m⁻³); C¹⁺…C⁶⁺ at 10 eV and C⁺ at 100 eV, evaluated with m = 12, 2 amu | Eqs. 6.35, 6.97; Problem 6.9 | 10⁻³ or half the last printed digit | coefficients |
| T_z(t) of Eq. 6.98 | 65.1, 87.1, 95.3 eV, lifetime mean 87.1 eV | Eq. 6.98, Problem 6.13(c) | printed digits | coefficients |
| Mean motion under friction and field | closed form | Problem 6.15, p. 344 | 10⁻⁶ deterministic; 3 s.e. | parallel |
| Relaxation to T_i, D∥ | T_i; 6.3·10³ m²s⁻¹ (C⁴⁺, 50 eV) | Eqs. 6.30–6.31 | 1 %; 2 % | parallel |
| Profiles between absorbing targets (C⁴⁺, 50 eV, 10²⁰ m⁻³) | flux = target deposition on either side of the source; T_z = T_i; flux = −D∥ dn/ds | continuity; Eq. 6.31 | 3 s.e.; 1 %; 2 % | parallel |
| Kinetic mean force, W³⁺ in H⁺ | Tables 3–4 theory: −3.83, −2.70, −1.95, −22.5, −24.2, −1.38, −5.78 (10⁻¹⁷ N); thermal parts 1.125, 1.875, −1.7 | Homma and Hatayama (2012), Eqs. 5–6, pp. 3219–3224 | 1 % (formula and sampled) | kinetic |
| Force-balance profile, constructed background | quadrature of Eqs. 6.54–6.58 | Stangeby (2000), pp. 309–310 | 5 % of the exponent | retention |
| Shallow-injection retention, C⁴⁺ in D⁺ (12, 2 amu), n_t = 10¹⁹, c_st = 9788 T_t^{1/2} m/s, FF and FiG | ln n_z(s_v)/n_p of Eq. 6.54 for the background of Eqs. 6.71–6.76 in closed form: −36.69 (25 eV), −9.947 (50 eV), −2.540 (100 eV). Monte Carlo at 25 eV (λ_mfp/Δs ≤ 0.093); 50 and 100 eV outside validity (0.33, 1.28), reported; force-balance quadrature at all three | Stangeby (2000), Eqs. 6.54–6.57, 6.67–6.80, Problems 6.9–6.10, Figs. 6.17–6.18 | Monte Carlo 10 % of the exponent, step error a third of it; quadrature 10⁻³ | retention |
| Plateau density | s_inj Γ/D∥ (λ_mfp/s_inj = 0.024) | Eq. 6.41; Problem 6.6 | 10 %, for λ_mfp/s_inj ≤ 0.05 | retention |
| Collisionless density at the source, reflecting end | n_p = Γ⟨1/\|v\|⟩ = (π/2)^{1/2} Γ/v_th for births from the flux-weighted Maxwellian at T_i (derived; published estimate ≈ Γ/v_th, Eq. 6.45) | Eqs. 6.32, 6.43, 6.45, Problem 6.6; derived | 2 %, for 2L/λ_mfp ≤ 0.01 and a change below 1 % when n_i is halved; step error a third | retention |
| Leakage temperature, friction only (uniform T_t, v_i = −c_st, M_i = 1) | Δs/λ_t = 10 with λ_t of Eq. 6.70 and τ_s of Eq. 6.35: 165.3 eV (10²⁰ m⁻³), 52.28 eV (10¹⁹ m⁻³); printed ≈ 150 and 50 eV reported | Eqs. 6.84–6.88, p. 317 | force-balance root 10⁻³ | retention |
| Leakage against T_t, n_e = 10²⁰ m⁻³, M_i = 0.1, f_cond = 1 | slope of ln(Γ_leak/Γ_in) against T_t⁻²: −2.6·10⁴ eV² (read from the figure); disputed, not asserted, see below | Fig. 6.17, pp. 319–320 | (15 %) | leakage |
| Leakage chain | 2.69·10⁻³, 2.08·10²², 5.6·10¹⁹ m⁻²s⁻¹, 1.1·10¹⁶ m⁻³ | Eqs. 6.65, 6.84, Problem 6.11 | 2 % | coefficients |
| Central density, radial diffusion | 4·10¹⁷ m⁻³; ratios 5.44, 22.2 | Eqs. 6.4–6.7, Problems 6.3–6.4 | 2 % | perp |
| Cross-field spread | variance 2D⊥t (D⊥ = 0.5 m²s⁻¹, 330 µs) | Problem 6.13(f) | 3 s.e. | perp |
| Return of scrape-off-layer ions to the confined region near a limiter | f_rdn = (L_iz/L)^{1/2} exp(λ_iz/λ_SOL^eff) = 7.106·10⁻⁴ (printed 6.7·10⁻⁴), L = 10 m, L_iz = 0.1 m, D⊥ = 0.5 m²s⁻¹, 25 eV, c_s = 9788·25^{1/2} m/s, λ_iz = −5 mm; radial Monte Carlo of Eq. 6.7 with the dwell time L_iz/c_s | Eqs. 6.7, 6.19–6.20, Problem 6.18(c), p. 345 | 10⁻³; Monte Carlo 2 % (as for Eq. 6.7) | return |
| Ionisation depth of atoms | mean v/(n_e S₀), S₀ constant and tabulated in (T_e, n_e) | derived | 1 % | charge |
| Linear charge-state chain | populations (constant and tabulated rates); n₅/n₆ = α₆/S₅ | derived from Problem 3.15 | 3 s.e.; 1 % | charge |
| Sputtering thresholds | 36.3, 415, 42.3, 29.6, 37.0, 214 eV (printed 37, 418, 42, 30, 37, 216) | Eq. 3.8, p. 118, solution 3.5 | 2 % | coefficients |
| Three-parameter yields | D→W, W→W, D→C, C→C, D→Be at 100, 300, 1000 eV, four digits (W→W at 100 eV: 1.4246·10⁻²) | Eqs. 3.9–3.11, Table 3.2 | 10⁻³ | sputtering |
| Yamamura–Tawara yields | D→W, W→W, D→C, D→Be, Be→Be at 100, 300, 1000 eV, four digits; He→Au at 1 keV: α* = 3.42, E_th = 54.5 eV, Y = 0.139 (Eq. 15; printed 0.140) | Yamamura and Tawara (1996), Eqs. 15–22 (Eq. 21 coefficient 84.78 eV Å² as in the worked example), Table I, p. 156 | 10⁻³; three digits | sputtering |
| Tabulated yields and R_N read back | W→W 0.00954, 0.2281, 1.065, 2.380 (55°); D→W 0.00220, 0.00655; D→C, C→C 0.00818, 0.00884; R_N(W→W, 100 eV) 0.00069 (0°), 0.49115 (75°) | Eckstein (1998), IPP 9/117 | exact at nodes | sputtering |
| Thompson distribution | normalisation 2E_B, 216 eV, 17.1 eV; mean 2.14, 22.4, 7.9 eV; sampled mean | Eqs. 3.12–3.13, Problems 3.11–3.14 | 10⁻³; 3 s.e. | sputtering |
| Cosine emission | ⟨cos θ⟩ = 2/3, fraction within θ = sin²θ | p. 124 | 3 s.e. | sputtering |
| Reflection fit | R_N → 0.825; D→W R_N/R_E 0.754/0.592, 0.613/0.426, 0.437/0.254 | Krasheninnikov et al. (2020), Eqs. 3.1–3.3, Table 3.1 | 10⁻³ | sputtering |
| Flux-weighted Maxwellian impact energy, D⁺ → C at 5 eV | Y_eff against a composite Simpson integral; tail mean (x₀² + 2x₀ + 2)/(1 + x₀); mean launch weight 1 | Stangeby (2000), pp. 97, 118; derived | 10⁻⁶; 3 s.e. | wall |
| Impact angles of cosine-emitted atoms | fraction of impacts with cos θ in [a, b]: b² − a² | p. 124; derived | 3 s.e. | wall |
| Floating sheath, impact energy, gross erosion | −86.5 V, 136.5 eV, 2.6·10²¹ m⁻²s⁻¹ | Stangeby (2000), Eq. 2.60, p. 97, solution 3.7 | 2 % | coefficients, wall |
| Magnetic pre-sheath drop at ψ = 80° | −1.751 | Eq. 2.109 | 10⁻³ | coefficients |
| Prompt return, B ∥ wall | 1 − exp(−p), p = m_z n_e S₀/(ZeB) = 0.1, 1, 10; standalone orbit and full transport run (W atoms of 5 eV from a side wall, B = 2 T) | derived | 3 s.e. | wall, prompt |
| Prompt return in the pre-sheath layer, ψ = 80°, T_e = T_i = 20 eV, B = 2 T, C⁺ in D⁺ | ions born at rest across the layer all return; impact energy uniform on [\|V_DS\|, \|V_DS\| + T_e\|ln cos ψ\|], mean T_e(\|ln cos ψ\|/2 + \|Δφ_sh\|/T_e + ln cos ψ); energy theorem on orbits; mirrored target | Eqs. 2.106–2.111; derived | 3 s.e.; 10⁻⁹ | prompt |
| Guiding-centre restart of ions that do not return, W⁺ born isotropically at 5 eV, B = 2 T | mean x unchanged; variance of x v₀²/(3ω_c²); largest ρ/d to the other wall v₀/(ω_c · 5 m) | derived | 3 s.e.; 10⁻³ | prompt |
| Self-sputtering amplification | Y_pΓ/(1 − Y_s); no steady state for Y_s ≥ 1 | Stangeby (2000), p. 117 | 3 s.e. | wall |
| Ledger and per-element balances | exact | derived | rounding | every Monte Carlo run |

Differences found and how they are treated:

- Yamamura and Tawara (1996), worked example: Eq. 15 gives 0.1391 for
  He→Au at 1 keV (masses 4 and 197; 0.1392 with 4.0026 and 196.97),
  compared with 0.139; the printed 0.140 follows from the rounded
  intermediate values of the example (fed into Eq. 15 they give 0.13975);
  all printed intermediates are reproduced. Eq. 21 prints the coefficient
  8.478; only 84.78 eV Å², as used in the example, reproduces its
  S_n = 19.0 eV Å² and yield.
- Shallow-injection retention: the fluid balance neglects inertia, an
  error of order λ_mfp/Δs. At Mach 1 the impurity mean free path exceeds
  the friction length λ_t = kT τ_s/(m_z c_st) by c_st/v_th =
  (2m_z/m_i)^{1/2} ≈ 3.5 for every target state, so λ_mfp/Δs = 0.09,
  0.33 and 1.28 at 25, 50 and 100 eV (largest value over the region). The
  converged Monte Carlo of the fluid force model gives
  ln n_z(s_v)/n_p = −38.6 ± 0.3 at 25 eV (reference −36.69, 5 %),
  −11.65 ± 0.06 at 50 eV (−9.95) and −4.07 ± 0.01 at 100 eV (−2.54);
  halving step and path changes these within a third of the tolerance.
  At 50 and 100 eV kinetic layers of width λ_mfp at the source and at s_v
  fill Δs; the Monte Carlo then finds less leakage than the fluid model,
  the direction stated for this regime in Fig. 6.18 and p. 321 (outside
  validity, reported). The closed form Eq. 6.80 (constant integrand, β_i ≈ 2.6Z²)
  gives −39.35, −9.838 and −2.459 (reported).
- Collisionless density: slow ions are the last to become collisionless.
  Velocity diffusion turns ions slower than about (v_th² L/τ_s)^{1/3}
  within their transit, so the residual excess of n_p falls only as
  n_i^{1/3}: n_p v_th/Γ = 1.334 ± 0.004 at n_i = 10¹⁵ m⁻³, although
  2L/λ_mfp = 0.006 there, against 1.256 ± 0.003 at 10¹¹ m⁻³ (derived
  1.2533). The density is tallied at the midpoint of each step, which
  aliases near a point source when a step spans a bin; the step is
  limited to a tenth of a bin at v_th.
- Leakage temperature: the published threshold Δs/λ_t = 10 neglects the
  ion thermal force (p. 317). The printed 150 and 50 eV drop the factor
  (1 + m_i/m_z)^{1/2} = 1.080 of Eq. 6.35 (Eq. 6.86 with m_i/m_z → 0).
  The Monte Carlo of the friction-only model (λ_mfp/Δs = 0.35 at the root
  for every density) has ln n_z(s_v)/n_p = −11.63 at the fluid root, a
  root near 178 and 56 eV (outside validity, reported).
- Leakage against target temperature (Fig. 6.17), disputed: the caption
  names Eq. 6.80, but with M_i = 0.1 and f_cond = 1 Eq. 6.79 gives
  FiGf/FFf = −0.1 f_cond/M_i = −1, so the exponent of Eq. 6.80 vanishes;
  the published line corresponds to friction alone (FiG neglected as in
  Eq. 6.84), and the publication does not give the background that
  settles which is meant. Inputs not given are taken as γ = 7,
  κ₀ = 2000 (as in Eq. 6.79), T_e = T_i from Eq. 6.91 (with the factor
  1/2 of Eqs. 5.5 and 6.72, which the print of Eq. 6.91 lacks) and q_t of
  Eq. 6.73, uniform density, no field, a frozen charge state, Maxwellian
  injection at T_i(s_inj) and a line open at s_v; Γ_leak/Γ_in is the
  fraction of injected ions that reach s_v. The Monte Carlo slope is
  −4.2·10³ eV², the force balance −5.0·10³ eV², friction alone
  −2.2·10⁴ eV² (0.85 of the line); reported, not asserted.
- Return to the confined region near a limiter (Problem 6.18(c)): the
  printed 6.7·10⁻⁴ is exp(−5)/10, i.e. λ_SOL^eff rounded to 1 mm; with
  c_s = 9788·25^{1/2} m/s, λ_SOL^eff = 1.011 mm and f_rdn = 7.106·10⁻⁴,
  which the radial Monte Carlo reproduces. The publication calls the
  model crude. Resolving the convection (C⁺ in D⁺ at an assumed
  10²² m⁻³, so that friction couples the ions to the flow at −c_s over
  L_iz) gives a fraction 5.1·10⁻⁴ ± 0.5·10⁻⁴ of ions crossing the
  separatrix, against erfc(|λ_iz|/(2λ_SOL^eff)) = 4.7·10⁻⁴ for exact
  convection at c_s; this is a crossing probability, not the density
  ratio f_rdn (reported).
- Kinetic thermal force of W³⁺ in H⁺ at ṽ → 0 is 24.00 ∇kT against the
  fluid β_i = 23.67.
- Published Monte Carlo forces (Homma and Hatayama 2012, Table 3) lie
  1–3 % below their own theory; MILCA's sampled force equals the theory
  within its statistics, since the mean of one step of the scheme is the
  analytic force.

## Sources

- P. C. Stangeby, The Plasma Boundary of Magnetic Fusion Devices (IOP,
  2000), doi:10.1201/9780367801489: Sects. 2.6–2.10 (Eqs. 2.60,
  2.102–2.111, p. 97), 3.3 (Eqs. 3.6–3.13, Table 3.2), 6.4–6.6
  (Eqs. 6.4–6.7, 6.19–6.98), problems and solutions of Chs. 3 and 6.
- Y. Homma and A. Hatayama, J. Comput. Phys. 231, 3211 (2012),
  doi:10.1016/j.jcp.2011.12.037: Eqs. 2–9, Tables 1–4.
- S. Krasheninnikov, A. Smolyakov and A. Kukushkin, On the Edge of
  Magnetic Fusion Devices (Springer, 2020), doi:10.1007/978-3-030-49594-7:
  Eqs. 3.1–3.3, Table 3.1.
- Y. Yamamura and H. Tawara, At. Data Nucl. Data Tables 62, 149 (1996),
  doi:10.1006/adnd.1996.0005.
- W. Eckstein, Sputtering, reflection and range values for plasma edge
  codes, report IPP 9/117 (1998).
- S. I. Braginskii, Reviews of Plasma Physics 1, 205 (1965), p. 250 and
  Table 2, p. 251: thermal-force coefficient 0.7110 for Z = 1 (exact
  0.7033), 1.521 for Z → ∞; the fluid model uses 0.71 Z².
- R. Behrisch and K. Wittmaack (eds.), Sputtering by Particle Bombardment
  III (Springer, 1991), p. 60, Eqs. 2.44–2.45 with m = 0: the energy
  spectrum E/(E + U_s)³ and the cosine factor of the emitted atoms.
- P. Helander and D. J. Sigmar, Collisional Transport in Magnetized
  Plasmas (Cambridge, 2002), Ch. 3: Rosenbluth potentials and the
  Chandrasekhar function.
