# Mean-field models of the jellium cell (Q5)

## Model and assumptions

The reference is the [jellium cell](jellium-cell.md): N electrons, periodic
cube, neutralizing background, bare Coulomb interaction, plane-wave spin
orbitals in the spherical cutoff. Every mean-field model uses the same basis,
N, spin filling, r_s and cutoff, and the same generated definitions: kinetic
energy `qf_kinetic`, interaction coefficient `qf_coulomb` (q = 0 removed) and
the density operator `jellium_density_model`. Each row changes one assumption
relative to the exact sector solution:

| Model | Assumption | Code |
|---|---|---|
| Hartree | product of orbitals, direct term only (self-interaction kept) | `mf_ground(exchange=.false.)` |
| RHF | one Slater determinant, C_up = C_dn (N even) | `mf_ground(restricted=.true.)` |
| UHF | one determinant, separate real orbitals per spin, collinear | `mf_ground` |
| Mermin HF | grand-canonical orbital ensemble at Theta, paramagnetic | `mf_mermin` |
| TDHF (static) | linear response of the UHF state, exchange in kernel and eps (RPAx) | `mf_static_response` |
| TDH = RPA | same with exchange switched off (Hartree reference) | `mf_static_response` |

Orbitals are real combinations of the cell modes. Complex (spiral) and
spin-mixing (GHF) determinants are not searched. In the homogeneous cell the
Hartree potential vanishes (q = 0 removed), so Hartree orbitals are plane
waves and the Hartree energy equals the ideal kinetic energy. Hartree enters
through the static response (TDH = RPA) and broken-symmetry states.

## SCF and multiple solutions

T = 0: Roothaan iterations with fixed filling per spin, Pulay DIIS
(8 vectors) on the commutator `F P - P F` and a constant virtual level
shift. DIIS stalls on the flat landscapes of degenerate open shells, so
`mf_newton` finishes with trust-region second-order steps
x = -(A+B)^(-1) F_ov in the eigenbasis of the real orbital Hessian.
`mf_ground` scans the spin fillings nup = ceil(N/2)..N (RHF: N/2) and
`nstarts` starts: the plane-wave determinant and symmetry-broken starts
(eigenvectors of T + E_F R, R a fixed pseudo-random symmetric matrix). Every
run ends with instability following (steps along negative Hessian modes
until (A+B) >= 0) and an aufbau-repair attempt. The lowest converged energy
is kept. The result is a stable local minimum in the real collinear
determinant manifold and a candidate global minimum.

Two properties matter for packet and orbital models. (1) For the open shells
N = 3, 4 the plane-wave UHF determinant is a saddle, and the stable minimum
breaks translation symmetry already at r_s = 0.5. (2) The stable minima are not
aufbau (an empty orbital lies below an occupied one) and refilling relaxes
back. The no-unfilled-shell theorem needs a pointwise nonnegative interaction,
and the neutralized periodic Coulomb kernel is not.
Mermin: damped density mixing with mu by bisection on 2 sum f = N.

## Error estimator for HF as a model of the full parent

The UHF determinant Phi is expanded exactly in the engine's determinant basis
(`mf_slater_vector`, amplitudes det C_occ[S,:]). `mf_slater_sector` restricts
to the (S_z, K) sectors in which Phi has weight. With the matrix-free Fock
action, rho = <Phi|H|Phi> (= E_HF) and sigma = ||(H - rho) Phi||.
Variationally E0 <= rho. Temple's inequality gives
E0 >= rho - sigma^2/(beta - rho) for rho < beta <= E1 of that space. beta is
the Lanczos E1 minus its residual, and the Temple formula is evaluated in
outward interval arithmetic. The window [Temple, rho] is a rigorous
finite-basis statement only if no eigenvalue of the space lies between E0 and
the Lanczos E1, which is not proved ("Temple bound, candidate gap input").
Kato/Weinstein [rho - sigma, rho + sigma] contains some eigenvalue and is only
an indicator for the ground state. Neither bounds the cutoff error. When Phi
breaks translation symmetry its space is a union of K sectors with nearly
degenerate ground states, rho >= beta and Temple does not apply. Then only
sigma (indicator) and the variational upper bound remain.

## Derivatives

dE_HF/dg = <Phi|V1|Phi> (Hellmann-Feynman at the SCF stationary point,
orbital relaxation does not enter): `mf_coupling_derivative`. The exact N = 2
dE/dg comes from `jellium_coupling_derivative`, giving dE_c/dg.

## Reference identities (`mean_field_cell_oracles`)

- Mean-field energy functional = <Phi|H|Phi> of the exact engine for converged
  and arbitrary symmetry-broken determinants (N = 2, 3).
- N = 2 opposite-spin UHF in a two-mode cell = brute-force angle minimization
  of <Phi|H|Phi>. The strong-coupling minimum is a spin-density wave with zero
  Hartree energy.
- Koopmans (frozen-orbital N-1 energies) and E = sum_occ (eps + t)/2.
- g -> 0: HF = ideal ground energy, TDHF = canonical same-cell Lindhard.
- Exchange off: TDH = same-cell RPA. Homogeneous Hartree energy = 0.
- E_HF >= exact E0, Temple lower <= sector E0 <= rho, UHF <= RHF.
- Hellmann-Feynman = finite differences of warm-started SCF energies.
- All Slater cumulants vanish (N = 2, 3).
- Mermin at g = 0 = ideal grand-canonical energy, Theta -> 0 = RHF,
  dF/dT = -S.
- N = 2: E_HF = 0 exactly (both electrons at k = 0, no exchange between
  opposite spins), so E_c = E_exact.

## Limits

Open-shell exact rows (N = 3, 4) are ground-multiplet averages, a single
determinant is not, so g(r) and chi compare with care there. Mermin HF is
grand-canonical while the exact thermal rows are canonical. In so small a cell
the grand-canonical orbital ensemble, not exchange, dominates the thermal
difference. The Temple gap input is a Lanczos candidate. There is no
cutoff or thermodynamic-limit bound. There is no thermal UHF, and the TDHF
response is static only (no dynamical RPAx spectrum).
