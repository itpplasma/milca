# Linear per-n MHD response (L4)

The ideal response is computed in the FEEC form of Albert, Lainer and Biro,
Comput. Phys. Commun. 277 (2022) 108401, as used by MEPHIT, not in the
ξ-form of the 3D design: the plasma current follows from linear force balance
on flux surfaces and the field from the per-n Ampère operator.

## Model

A perturbation is `X(R, Z) e^{i n φ}` (physical field `X e^{i n φ} + c.c.`,
the convention of `milca_coils_3d`), `n ≠ 0`, static (`ω = 0`), on an
axisymmetric G-EQDSK equilibrium.

- **Coil field**: closed-form Biot–Savart of the 3D coils (L3), projected on
  `e^{i n φ}`.
- **Response field** of the plasma currents: `B = curl_n A`, `A` in the
  Nédélec space in the gauge `R A_φ = 0` (exact for `n ≠ 0`). Outside the
  plasma `B = grad_n u` with the exact exterior Steklov–Poincaré map `S_n`
  (`fortfem_toroidal_mode_boundary_operators_2d`). The operator
  `K + C^H S^{-1} C` (`C` the normal-flux pairing,
  `fortfem_meridian_magnetic_coupling`) is Hermitian positive definite and
  factored once per mesh and `n` (`milca_mhd_ampere_n`). With MUMPS it is
  factored in its equivalent real SPD form.
- **Shielding sheets** on the rational surfaces `q = m/n`: surface currents
  `n̂ × grad_n Λ`, `Λ = λ e^{i(nζ − mθ_s)}`, with `λ` fixed by zero total
  resonant flux (`milca_mhd_response_n`).
- **Volume current** (`model = 'ideal'`, `milca_mhd_ideal_n`):
  `B0·∇p = −p0' B·∇ψ`, `J⊥ = B0 × (∇p − J0 × B)/B0²`,
  `B0·∇(J∥/B0) = −∇·J⊥`, with the magnetic differential equations solved
  exactly in the geometric-angle Fourier basis. The current leaving through
  the plasma boundary continues in a field-aligned boundary sheet. Surfaces
  with `|q| < qlow` carry no volume response (the DCON `qlow` start).
  The fixed point `a = K⁻¹ L(B(a))` is solved by GMRES (fortnum) with the
  shielding sheets eliminated.

Cut boundary. With `p0_edge > 0`, vacuum outside and `B0` continuous (the
cut G-EQDSK), the linearised force balance has a `p0_edge ξ_n δ'` term that
no finite field perturbation balances: the cut is not an equilibrium
plasma–vacuum interface, and DCON/GPEC drop this term as well. The traction
`ξ_n [[∂_n(p0 + B0²/2μ0)]]` vanishes identically for continuous `B0`. The
remaining boundary terms are the field-aligned closure sheet and, with
`edge_moved_current`, the moved current `ξ_n J0` of the displaced boundary.
Not modelled: rotation, resistivity, kinetic terms.

## Discretisation

Flux-aligned mesh (`milca_mhd_mesh`): rings at `u = sqrt(ψ_N)`, uniform plus
every rational surface, vertices per ring doubling outward, isoparametric
geometry of order ≤ 2 whose ring-edge nodes lie on the flux surfaces. FEEC
order `k` (P_k Nédélec). The volume current of the strip between two rings is
that of its mid surface, sampled at `np_sample` uniform angles.

## Error estimators

**Algebraic energy residual.** `ampere_n_solve` stores in `amp%error` the
quantity `(r^H (K + C^H S^-1 C)^-1 r)^(1/2)`, evaluated with the retained
coupled operator and one correction solve. It is the algebraic error in the
interior-plus-exterior energy norm with the `R dR dZ` pairing and toroidal
amplitude convention of the solve. Arithmetic and factorization errors are
not enclosed, so it is an indicator.

**Interior equilibrated reconstruction.** Given `fs`, an enriched `fsd` on the
same mesh and quadrature, and a thread-safe `current` callback (the
`mu0`-scaled smooth volume current in T/m), `ampere_n_solve` also computes
FortFEM's per-mode equilibrated reconstruction (`amp%error%interior`, with
per-cell indicators, and `ampere_n_equilibrated_error` for any candidate). It
estimates the interior problem with the candidate's tangential trace fixed,
without surface-current loads or the exterior Steklov remainder.

**Coupled bound with sheet data.** `ampere_n_coupled_error` imposes the sheet
jump and the boundary dual trace in a broken scalar potential
`sigma = R H_phi`. It bounds the coupled problem with the Galerkin exterior
and interpolated sheet data. Its zero Steklov term is an algebraic identity
for that exterior operator and does not bound the difference from the exact
exterior map.

**Sheet interpolation remainder.** An optional `sheet_derivative` callback
returning `dG/dtau` adds `sheet_remainder` to `coupled_bound`. For each
oriented sheet edge let `r = G - I_k G`. On its adjacent triangle the
potential `sigma_r = -(lambda_a + lambda_b)^4 r(tau)`,
`tau = lambda_b/(lambda_a + lambda_b)`, vanishes on the other two edges and
has jump `-r`. Summing these lifts gives
`H_r = (grad(sigma_r)/(i n), sigma_r/R)`, which satisfies
`(curl_n v,H_r)_R = L_r(v)` by cellwise integration by parts. Testing the
correction equation with its solution gives `|||A_G-A_IG||| <= ||H_r||_R`,
also with a nonnegative exterior energy. This continuous inequality has
constant one. The norm is evaluated with sampled quadrature.

**Constants.** The same integration-by-parts identity gives constant one for
the interior Prager--Synge reconstruction:
`||curl_n e||^2 + ||H-B||^2 = ||H-B_h||^2`. No Friedrichs constant is needed.
For an equilibration volume defect `d`, the gauge implies
`||v/sqrt(R)|| <= ||curl_n v||_R/|n|`, so the additional term is
`||R^(3/2) d||/|n|` (or `Rmax ||d||_R/|n|`). The nonnegative exterior term
only strengthens this estimate. Quadrature and floating-point evaluation are
not enclosed.

**Missing pieces.** The exact-exterior remainder requires a computable
continuous trace residual norm and its reliability constant, which the
assembled BEM matrices do not provide. A small coupled algebraic residual does
not close that gap. Derivative enclosures are unavailable, so response
sensitivities are not bounded. Mode `n = 0` needs a separate gauge and is
rejected.

**Ideal fixed-point defect.** `ideal_response(..., error=report)` evaluates
the returned GMRES vector with the production current and sheet elimination.
With `F(a) = K^-1 L(B(a))`, `K` the coupled discrete Ampère operator, `T` the
homogeneous response map and `d = F(a)-a`, the report contains the algebraic
Ampère diagnostic for the load frozen at the final state and
`defect_energy = ||d||_K`. The bound

\[
\|a^*-a\|_K \le \frac{\|d\|_K}{1-q}
\]

needs `||T||_K <= q < 1`. The code measures only the direction
`q_probe = ||T d||_K/||d||_K`, which can miss nonnormal amplification and is
not an operator-norm bound. With `q_probe < 1` the geometric-tail formula
gives a practical estimate, otherwise no finite estimate is returned. The
exact zero-current case returns zero. The diagnostic is independent of the
GMRES stopping norm. Its norm refers to the volume-response coefficients with
the discrete exterior energy and does not bound the combined volume and
resonant-sheet field, sheet amplitudes or pointwise observables. Current
reconstruction, current sampling and ideal stability are not bounded, and a
continuous `curl_n` reconstruction of the frozen load alone would not control
the feedback of the ideal current. Smooth ratio/tail leaves and their JVP/VJP
are generated by `gen/gen_ideal_response_error.f90`.

**Complexity.** The fixed-point diagnostic adds state linear in coefficient
and sample counts, but it inherits factored solves. The sheet reconstruction
needs FortFEM's global potential solve (one complex factorization, serial
SuperLU), and the BEM path is dense, so neither is O(N).

## Analytic references (ctest `mhd_*`)

| Test | Oracle |
|---|---|
| `mhd_ampere_n_error_status` | affine/curved meshes, both mode signs, independent coupled energy, exactly representable field |
| `mhd_ampere_n_sheet_interpolation_remainder` | continuous cosine-series solution for a cylinder sheet, cubic exact recovery, mode parity |
| `mhd_ampere_n_sheet_coupled_equilibrated` | toroidal ring sheets with perturbed candidates and missing loads |
| `mhd_ampere_n_exterior_manufactured` | current `curl_n W` of a compact bump; field from toroidal-angle quadrature of `1/(4π\|x−y\|)`; field order k for P_k, exterior trace order ≥ 2 |
| `mhd_shielding_cylinder_limit_reciprocity` | screened response of a periodic cylinder (modified Bessel functions), approached at second order in a/R0; sheet reciprocity (M Hermitian) |
| `mhd_newcomb_screw_pinch_limit` | Newcomb ODE (fortnum Cash–Karp), shape of the response inside the plasma, second order in a/R0 at β = 0; β_p ≈ 2 converges to the same limit, so a pressure-sensitive test needs a periodic-cylinder chart |
| `mhd_ideal_n_mde_force_free_identity` | MDE inverse; force-free `μ0 J = σ B` against a direct FEEC solve; charge conservation with `p' ≠ 0`, `F' ≠ 0`; second order in the ring spacing |
| `mhd_ideal_n_final_state_error` | zero-current exact recovery; force-free discrete reference; ratio/tail derivative identities; noncontraction rejection |
| `gs_response_3d_ideal_error_contract` | production response with resonant and boundary sheets |
| `mhd_closure_tearing_delta_prime` | step-profile closed form `r_sΔ' = −2m(m−1−nq0)/(m−1−nq0+(nq0/m)^m)` for an independent Newcomb-type ODE, approached as O(w²) in the step width w; FEEC closure Δ' against the ODE (Wesson `j=(1−r²)²`, m/n = 2/1, extrapolated in δ; tanh step); edge current jump for uniform current, response `1+1/(m−nq0−1)`; `D_I = −1/4` at `p' = 0` |

The edge-current oracle fails without the boundary sheet.

## Ideal closure (L6)

L4, L5 and L6 use the shared `layer_closure_t` constraint representation.
With `rat_auto`, every rational in the requested psin interval receives the
selected closure, including unlisted toroidal sidebands. For Frobenius and
asymptotic resistive closures, `layer_delta` is an upper bound: each fit
stencil is capped to 0.45 of the distance to the nearest rational or
fit-domain boundary. The effective per-rational delta is written to
`prefix_layer.dat`. Cap and discovery are mesh setup without a smooth
derivative. A rational outside the fit domain is refused.

`milca_mhd_closure_n`, `closure = 'frobenius'`. Near a rational `q = m/n` at
`psin_s`, `x = psin − psin_s`, the resonant flux of an ideal outer solution is
`Φ_m = A|x|^(1/2−μ) + B|x|^(1/2+μ) + Cx + …` on each side
(Glasser–Greene–Johnson, `μ = sqrt(−D_I)`, Mercier index from the DCON
formula). The layer `|x| < δ` carries no volume current. Two resonant sheets
on its edge rings are fixed by vanishing large coefficients `A±`, read from
fits of `Φ_m` on three graded rings outside the layer on each side (basis
`t^−ε, t, (t^(1+ε)−t)/ε`, `ε = μ − 1/2`, which tends to `1, t, t ln t` at zero
beta). Prescribed `A±` give Δ' data. The net layer current (sum of the edge
sheets) is the jump of `dΦ_m/dpsin` across the layer. Carried to GPEC's
`sing_spot` with `(spot/δ)^(μ−1/2)` it is GPEC's `singcur`, and its self flux
per area is GPEC's `singflx`. For `μ ≠ 1/2` GPEC's value depends on
`sing_spot`. Rings are graded geometrically (`layer_ratio`) from `±δ` up to
the uniform spacing or 0.45 of the distance to the next rational and smoothed
(`ring_labels_smooth`). Ampère operator, coil drive and volume current are
those of L4.

Edge model. DCON/GPEC take the plasma energy with continuous `B0`, zero
traction and no `p_edge` term. Its natural boundary condition is linearised
total-pressure balance. In the current picture this is the field-aligned
boundary sheet plus the moved current `ξ_n J0` (its perpendicular part is the
diamagnetic sheet `δp/B0` of pressure balance, the parallel sheet is fixed by
charge conservation), i.e. `boundary_sheet = .true.`,
`edge_moved_current = .true.`. This is the exact ideal response of the
pressure-offset cut equilibrium (`p_edge = 0`, same `p'`, `FF'`). A cut
gfile with `p_edge > 0` and vacuum outside is not an equilibrium at the cut.
At zero beta the moved current reduces to the boundary sheet.

## Resistive closure with rotation (L5)

`milca_mhd_layer_n`, `closure = 'resistive'`. The outer region is the static
ideal response above. Each rational keeps the L6 layer and its two edge
sheets, but their amplitudes follow from matching to the resistive inner
layer of a rotating plasma instead of ideal shielding:

- continuous large coefficient across the layer, `a1(in) = a1(out) = A`
  (the reconnected flux of the outer solution);
- net layer current `J = junit (λ_in + λ_out) = Δ_layer A` (`J` the jump of
  `dΦ_m/dψ_N`, with the sheet amplitudes entering the constraint directly,
  `layer_closure_t%wl`).

Layer response. Slab resistive-inertial(-viscous) layer of the MARS-F
single-fluid model (Doppler rate `γ = −i(ω − nΩ)`, `γ = inΩ` for the static
coil field), `γ b = iF'x v + (η/μ0) b''`, `γ v'' − ν v'''' = i(F'x/μ0ρ) b''`,
scaled with `L⁴ = |γ|ρη/F'²` to two parameters `ε = Q^(−3/2)` and `P`
(viscosity) and solved by finite differences on a sinh grid with Richardson
extrapolation: `Δ = Δ̂(γ/|γ|, ε, P)/L` and the flux at the rational relative
to the matching value, `b(0)/b0` (1 in the constant-ψ regime, small in the
inertial one). No constant-ψ assumption. Toroidal coefficients are the
cylinder-equivalent ones: `F' = n|q'|⟨B·∇θ⟩G`, `⟨B·∇θ⟩ = 4π²ψ_o/V'`,
`G = ⟨|∇ψ_N|²⟩^½`, `Δ_ψN = Δ/G`. Not included: curvature (Glasser) terms of
the layer (the large coefficient is referred to the layer edge `δ`), the
toroidal inertia enhancement (option `inertia_q2`, ρ → ρ(1 + 2q²)), MARS-F's
parallel sound-wave damping and compressibility, and rotation in the outer
region (`γτ_A ≪ 1`).

Limits. η → 0 at fixed Ω does not give L6. It gives the ideal-inertial
layer, with a finite `Δ` of order `1/x_ii`, `x_ii = |γ|(μ0ρ)^½/F'`
(dissipated at the Alfvén resonances `|x| = x_ii`). The flux at the rational
`b(0) → 0`, but the layer current differs from the static ideal one by
`O(x_ii Δ')`. L6 is recovered as `x_ii → 0`.

Analytic references (`ctest mhd_resistive_layer_rotation`,
`test_mhd_closure resistive`):

- constant-ψ resistive-inertial limit
  `Δ̂ = 2πΓ(3/4)/Γ(1/4) g^(5/4)/ε`, `g = 1, i, e^(−iπ/4)`;
- conjugation symmetry `g → ḡ`;
- viscous-resistive scaling `Δ̂ ∝ g P^(1/6)/ε` (literature constant 2.104);
- cylinder, Wesson `q = 2/1`, static drive, rotating plasma: the matched
  solution (ODE Δ', drive jump E, layer Δ and `b(0)/b0`) against the full
  linear resistive reduced-MHD BVP without matching, constant-ψ to inertial
  regime, Ω → −Ω conjugation;
- FEEC resistive closure in a large-aspect-ratio torus against the cylinder
  BVP;
- ideal limit ρ → 0 at fixed γ, layer current against L6 with order 1 in
  `x_ii`.

Finite-μ (ε > 0) asymptotic matching fails its declared test: the net layer
current exponent and the spread of its far-field limit `J_inf` at q = 3 and
10/3 miss the declared criteria. The closure is
kept as the ideal/asymptotic check. Resistive and finite-pressure layers use
resolved strips ([response-unified.md](response-unified.md)).

## Reconnected closure

`closure = 'reconnected'` is the resistive matching with `Δ_layer = 0`:
zero net layer current and continuous reconnected flux `A`. This is the ideal
outer solution without shielding current, the zero-sheet-current matching
`[f']_s = Δ' f_s + D f_b = 0` of
[island-driven-cylinder.md](island-driven-cylinder.md), so `f_s/f_b = −D/Δ'`
in the cylinder. Test `gs_response_3d_reconnected_closure`: zero net layer
current, unshielded `A`, and the total-field harmonic on the rational ring
equal to `A/area`.

At finite pressure `A` depends on the layer half-width like a layer term
`∝ 1/δ`, so `A → 0` as `δ → 0`. At zero pressure `A` converges linearly in
`δ`. The shielded closures (`'frobenius'`, `'sheet'`) are insensitive to the
pressure. The origin of the `1/δ` term is open.

## Inputs and output conventions

`gs_response_3d input.nml`, namelist `/l4/`: `eqdsk`, `coils`, `currents`
(one table per phasing), `n`, `rat_num`/`rat_den`, `nrad`, `nth_max`,
`order`, `model` (`'shield'` or `'ideal'`), `np_sample`, `qlow`,
`boundary_sheet`, `rat_pad`/`rat_grade` (rings graded geometrically toward
each rational), `edge_moved_current`, `closure` (`'sheet'`, `'frobenius'`,
`'resistive'`, `'kinetic'` or `'reconnected'`), `layer_delta`, `layer_ratio`,
`layer_nfit`, `spot`, `error_estimate` (default true: coupled bound of every unit-sheet
solve in `prefix_sheet_error.dat`, ideal fixed-point defect in
`prefix_res.dat`). With `closure = 'resistive'` also `profiles` (table ψ_N,
η [Ω m], ρ [kg/m³], Ω [rad/s]), `omega_drive`, `layer_nu`, `eta_scale`,
`inertia_q2`.

- `prefix_res.dat`: per phasing and rational surface the vacuum resonant flux
  `Φ_vac` and `b_vac = Φ_vac/area`, the sheet amplitude `λ` and
  `b_shield = −M_ss λ/area`, and the resonant flux of the shielding current
  alone per area (GPEC's `singflx`). `m = n q` with the signed `q` of
  `milca_vacuum_surfaces` (GPEC labels it `−m`). A comment
  `# ampere_discrete_energy_error_max` carries the worst algebraic energy
  indicator of the unit-sheet Ampère solves.
- `prefix_resist.dat`: Δ_layer, L, Q, A, A/area, layer jump at δ and at spot,
  |Φ_vac|, `b(0)/b0` and the flux at the rational per area `A b(0)/b0/area`.
  The reconnected closure has `L = Q = 0`.
- `prefix_helicity.dat`: per phasing and rational the PEST flux harmonics
  (`ring_flux_*`, peak amplitudes per area, T) on the rational ring of the
  coil field and of the total field for `m = n q` and the opposite helicity
  `−m`. The resonant harmonic does not depend on the straight-field-line
  angle, `−m` does.

## Perturbation export (L7 core)

`milca_mhd_perturbation_n` (`src/mhd/mhd_perturbation_n.f90`), test
`mhd_perturbation_l7_xi_lagrangian_charts`. From the total Eulerian per-n field
`dB_E` (coil + plasma + sheets, coefficient of `e^{i n phi}`, physical field
`dB_E e^{i n phi} + c.c.`, cylindrical `(R, phi, Z)`, SI) on a flux surface it
reconstructs the ideal displacement `xi = xi_n nhat + xi_b ebin`
(`nhat = sgn grad psi/|grad psi|` outward, `ebin = b x nhat`, `xi_par = 0`) from
`dB.grad psi = B0.grad(xi.grad psi)` and the binormal component of
`dB = curl(xi x B0)`. Both are first-order ODEs along the field line, solved
by periodic Fourier collocation in the geometric angle, and `div xi` drops
out. It returns `dB_L = dB_E + (xi.grad) B0`, `|B|_L = b.dB_E + xi.grad|B|`,
`kappa = (b.grad) b` and `kappa.xi` (`perturbation_t`). `gs_response_3d`
writes it for `export_psin(:)`, `export_np`, `export_mmax` to
`prefix_l7_ph<k>.dat` (format `milca-l7-v1`: header with n, n-sign, declared
COCOS 3, `sgn_dpsi`, `s_pol`, `ip` sign, chart definitions, point table, PEST
and Hamada spectra) with a `sha256sum`-compatible sidecar. The spectrum
quantity `phi_n` is the one-sided flux-density harmonic of the normal
Eulerian field in T m^2 per rad^2. The peak-amplitude `phi_mn` of
`surface_harmonics`, `res.dat` and GPEC/MARS is twice it.

Limits. The singular set is `n q = m`: surfaces with `dist_rational < 1e-3`
are refused (status 2). `xi` near a rational layer is the ideal-equivalent
displacement of the sheet-closed field, not a resolved layer solution.
`xi_par` is a gauge that shifts `|B|_L` by `xi_par b.grad|B|` and is set to
zero. `grad B0` comes from central differences of the spline equilibrium.
Boozer angles are not provided, so no `.bc` file is written. NEO-2/NEO-RT,
PENTRC and MARS (`BPLASMA`/`XPLASMA`) conversions consume this file or the
in-memory type.
