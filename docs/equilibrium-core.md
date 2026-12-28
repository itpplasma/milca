# Common equilibrium core

Refines [R12](../ROADMAP.md) and [equilibria-inference.md](equilibria-inference.md).

## Problem

MILCA has a 2D ψ Grad–Shafranov lane (fixed, prescribed-q, free boundary with
coils and inverse, CHEASE/FreeGS/CEDRES++ class), the frozen-in map lane N1
(`spline_fourier_map`, VMEC/GVEC/DESC class), the per-n linear response lane L3–L8
(MARS-F/GPEC class) and a non-nested Eulerian branch (MRX/HINT class). With
separate state, residual, boundary coupling, readback and tests these would be
four codes. They are constrained parametrisations of one problem. Each lane keeps its unknowns
and seed and shares the pieces D1–D8.

## D1. One physical state

The state is 𝒮 = (B, p, Λ, 𝒞, π):

- B: closed 2-form in physical space, held as parametric H(div) data on a
  (possibly deformed) mesh (Piola-mapped RT ⊕ DG per toroidal mode n), or as
  map plus reference form. Evaluation exposes Cartesian components
  ([geometry.md](geometry.md)).
- p: pressure in L², optionally p(label).
- Λ: label field(s) where they exist, profile laws (`gs_profile_law_t`),
  invariants Φ_tor, ψ_pol, I_p, F_vac. May be empty in the non-nested lane.
- 𝒞: chart X = H(q) with jet H, dH, d²H, d³H (`ideal_chart_t`). Cylindrical
  first. The curve frame (G-frame, Figure-8) is a later chart and changes
  nothing else.
- π: provenance (lane, seed, continuation history, claim label).

The core stores B, never a vector potential. Its harmonic content (toroidal
flux, poloidal circulation) is data in Λ, and lane gauges stay inside lanes
(D2). The absolute poloidal flux is defined from B,

\[
\psi(R,Z) = \frac{1}{2\pi}\int_{\text{disk}} B\cdot dS = R A_\varphi,
\]

with ψ = 0 on the symmetry axis (the `gs_free` gauge). No ψ = 0 condition on
the mesh boundary is assumed.

## D2. Parametrisations are reduced spaces

Each lane is a map P: U_lane → 𝒮 with a declared constraint set.

| Lane | Unknown U | B = P(U) | Constraint set | Gauge | Seed |
|---|---|---|---|---|---|
| ψ (2D) | nodal ψ, ψ_b, ψ_a | ∇ψ×∇φ + F(ψ)∇φ | axisymmetry; p, F as functions of ψ (or q prescribed) | ψ = 0 on the symmetry axis (free boundary) or on Γ (fixed boundary) | analytic or previous ψ |
| map (nested) | X: Ω̂ → R³, P_k × Fourier | DX b̂ / det DX | topology, fluxes and p per label frozen | parallel relabelling (fixed transversal + axis expansion), ω_0 pin | nested seed from boundary + profiles, never the target |
| free B (non-nested) | B ∈ H(div) with div B = 0 (or A ∈ H(curl) internally) | identity | only div B = 0, B·∇p = 0 by a declared p-model | A-gauge internal, harmonic part from Λ | 𝒮 from ψ or map lane |

Only states satisfying all constraint sets (the axisymmetric, nested, smooth
ideal state) are fixed points of every lane. Elsewhere the lanes give
different equilibria, stored separately
([equilibria-inference.md](equilibria-inference.md)). A lane is admitted with
a P and a declared constraint set, never with its own residual.

## D3. One residual: weak Maxwell-stress form

\[
\mathcal R(B,p)[\xi] = \int_\Omega \Big( \tfrac{1}{\mu_0}B\cdot\nabla\xi\cdot B
 - \big(\tfrac{|B|^2}{2\mu_0}+p\big)\nabla\cdot\xi \Big)\,dV
 + \text{boundary terms},
\]

equal to −⟨J×B − ∇p, ξ⟩ for smooth fields.

- It needs no derivatives of B or p, so it is defined for the ψ lane (P_k ψ
  gives tangential B jumps and face currents), the map lane and states with
  current sheets. A strong J×B − ∇p is not.
- For the map lane it is exactly −δW[ξ], so Newton gradient and residual are
  one object. For a smooth ψ-lane state it is the GS residual tested with
  v = ξ·∇ψ/(μ0R²).
- Scale-aware normalisation: with B_0 the prescribed curl-free background
  (e.g. TF F_vac/R ∇φ), drop ∇·T(B_0) = 0 analytically and evaluate only cross
  and quadratic terms in b = B − B_0. Normalise by σ = ⟨|b|²⟩/μ0 + ⟨p⟩
  (B_p²-scale in a tokamak), never by ⟨B²⟩, whose toroidal-field part hides
  the force imbalance. Report ‖𝓡‖ in the dual norm of the displacement space
  with σ. Edge F consistency |F_edge − F_vac|/F_vac ≤ 1e-6 is a separate gate.
- Plasma-boundary position is never a [[B²]] relaxation. It is set through
  the Γ_c coupling (D6).

## D4. One certificate interface

The interface is ‖U − U_h‖ ≲ 𝓜(U_h)/β_h. 𝓜 is a computable majorant of 𝓡 in
the dual norm (ψ lane: Repin D + C_F B plus the coupling term N). β_h is an
inf-sup estimate of the lane Jacobian on the gauge complement, replacing
coercivity α where the problem is indefinite (free boundary, vertical mode).
Lanes implement 𝓜 and β_h. The core owns the claim labels (candidate,
residual verified, practical estimate, certified). A lane without β_h reports
"residual verified" at most.

Code: `equilibrium_certificate` (`equilibrium_certifier_t`, `certify` forms
𝓜/β_h and the label). `gs_certificate` wraps `gs_functional_majorant`
(status 4 → residual verified, 5 → practical estimate, 0 → certified) and
`gs_fb_majorant` (practical estimate).

## D5. One operator chain

The linearisation of 𝓡 (second variation of W) at an axisymmetric state, per
toroidal mode n, is the ideal δW_n. It is assembled once (L4) from the
generated K-E1 leaves and used as

1. the per-n block preconditioner of the map-lane Newton, exact at the reference,
2. the regular-space linear ideal response operator,
3. the base of the closures L5 (resistive) and L6 (ideal, broken + Frobenius)
   for MARS-F/GPEC-class response.

The local γ = 0 plasma-volume ξ form, its FortSym Hessian identities and
per-n cylindrical displacement jets are in [ideal-xi.md](ideal-xi.md).

Required identities:

- Hess W |_{X=id} on mode n equals L4_n to roundoff.
- At N = 0 the map lane is prescribed-q GS (pointwise reduction proved by the
  generator). At a solution its reduced Hessian equals the linearised
  prescribed-q GS operator pulled back by δψ = −ξ·∇ψ on the gauge complement.
  Forward GS is not the partner: p and F fixed as functions of the moving flux
  add profile-response terms.

## D6. One boundary layer

- A fixed axisymmetric surface Γ_c in vacuum encloses the plasma, so the
  exterior separates in n. It carries the per-n Steklov–Poincaré map S_n of
  the decaying exterior field (kernel Q_{|n|−1/2}, symmetric Costabel
  coupling) acting on the tangential trace of the interior field, and the
  coil drive g_{k,n}.
- One coil layer: `gs_coils` rectangles and `coils_3d` polylines share an
  interface returning B_coil and its per-n traces on Γ_c.
- The ψ coupling is the scalar n = 0 instance. ψ = R A_φ is the n = 1 vector
  mode of the kernel. `gs_coupling` is an adapter.
- Every lane exposes the field in a vacuum shell between Γ_p and Γ_c. The
  free-boundary Newton acts on the Γ_c trace with exact coil Green's
  functions. The plasma position follows from flux matching, as in FreeGS and
  the ψ lane, which are well conditioned, not from [[B²]] targets.
- Γ_p conditions are lane-specific: implicit in the ψ lane (weak continuity,
  cut-cell interface term), natural traction [[p + B²/2μ0]] = 0 with B·n = 0
  on a material surface in the map lane, absent in the free-B lane, where
  vacuum is the region with p = 0 and J = 0.
- The coil inverse acts on functionals of 𝒮 (disk flux, point B), not nodal
  ψ. Its Gauss–Newton, BVLS and GSVD parts are lane-independent.

Code: `equilibrium_boundary` holds the Γ_c chain from a mesh boundary, P2
panels, trace restriction and the per-(kind, n) cached map (`GAMMA_C_SCALAR`:
L_n of the scalar potential, any n, `GAMMA_C_FLUX`: ψ, n = 0). Coils enter
through `axisymmetric_coils_t` (over `gs_coils`) and `polyline_coils_t` (over
`coils_3d`) with per-n traces Φ_n and ∫ R B·n N_j ds on Γ_c. The test
`equilibrium_core_d6_*` checks S_n u + h = 0 for a tilted loop inside Γ_c,
n = 0..3, at third order.

## D7. One readback and export layer

Every consumer reads 𝒮 through one evaluator: batched point values of B, p,
J, ∇B (as `sample_gs_many`), the magnetic axis as a fixed point of the
poloidal field-line map, label level sets where Λ has a label, q, Φ_tor and
volume from flux integrals of B over them, SFL angles (PEST, Hamada, Boozer)
and exports (G-EQDSK for axisymmetric states with ψ from D1, Boozer `.bc`
through libneo, L7 spectra). In the map lane q per label is an input (frozen
fluxes). Readback recomputes it from B in physical space as the cross-lane
check and never copies the reference. `vacuum_surfaces` is an import adapter
that builds a core state, not a second readback.

Code: `equilibrium_readback` on `labelled_field_t`, with
`read_gs_equilibrium` as caller (takes `psi_bound` and `plasma_cell` for free
boundary). The N = 0 map adapter supplies label primitives on the P_k
projection of its frozen label, physical volume and flux quadrature, and
toroidal flux by contour integration of the physical B, without assuming
R B_φ constant on a label. The contour calculation requires labels
star-shaped about the axis and rejects unresolved intersections. Label
projection and quadrature errors are not enclosed, so readback reports a
candidate with unavailable bounds and keeps the source claim separately.

### G-EQDSK interchange

The optional `milca_geqdsk` adapter (`MILCA_WITH_LIBNEO`) samples a GS state's
D7 evaluator and profiles into a rectangular SI record, converts explicitly to
libneo's CGS memory convention and delegates format and convention operations
to `LIBNEO::geqdsk`. Native COCOS is 3,

```
B_R = -psi_Z/R,  B_Z = psi_R/R,  B_phi = F/R
```

(`gen/gen_grad_shafranov.f90`), and signed q uses `sign(psi_bound-psi_axis)`
(`src/equilibrium/equilibrium_readback.f90`). Four Solov'ev polarity tests
check these signs, Ampère's current and libneo's classification
([Sauter and Medvedev, Comput. Phys. Commun. 184 (2013), Table 1](https://doi.org/10.1016/j.cpc.2012.09.010)).

- `export_geqdsk` writes COCOS 3 and requires an explicit D7 continuation when
  the rectangle leaves the represented domain. It never supplies an implicit
  vacuum.
- `import_geqdsk` requires the source COCOS, rejects a classification
  mismatch and left-handed conventions, keeps the original SI record, records
  any classifier profile repair and standardizes a copy to COCOS 3.
- Both require well-formed files, because libneo's reader terminates on
  malformed input.
- `geqdsk_grid` feeds the surface consumer.
- `resolve_geqdsk` solves a cold P2 Newton problem from the LCFS and
  piecewise-linear derivative profiles in absolute flux, in the boundary
  gauge. `curved_lcfs=.true.` keeps a periodic cubic spline of smooth LCFS
  samples in the mesh, the default keeps the polygon including corners.
  Interior refinement does not change this choice. The absolute gauge is
  restored by adding the imported boundary flux. Provenance records the
  boundary choice and any edge-pressure offset.

Interchange and reconstruction return candidates without derivatives or
continuous bounds. The legacy reader is kept with a fixture equivalence test.
The [fixture recipe](../test/fixtures/shield_torus_a10.md) distinguishes the
stored CHEASE grid from reconstructed q/LCFS records.

### Kinetic geometry view

`src/equilibrium/equilibrium_geometry.f90` (axisymmetric states) returns on a
surface ψ = ψ_0 of the evaluator: B, |B|, ∇|B| (five-point stencil), ∇ψ,
b·∇θ, (b × ∇ψ)·∇θ, the field-line label α = φ − ν with ∇α and dα/dψ (shear),
q, q′, dV/dψ, flux-surface averages (`surface_average`) and the ∇B drift
factors (b × ∇|B|)·∇ψ/|B|² and (b × ∇|B|)·∇α/|B|², at geometric, PEST or Boozer
angles (unwrapped for field lines). Boozer uses θ_B with Jacobian ∝ 1/B² and
ζ_B = φ + q(θ_B − θ*). Covariant components F, I are not exported. Surfaces
are assumed star-shaped about the axis. The finite-β curvature drift (needs
p′) is not included. Tests: `equilibrium_core_d7_geometry_{solovev,circle,drift,state}`.

### Boozer files

`src/equilibrium/boozer_file.f90` reads a Boozer `.bc` file through libneo's
`bc_file` in the six-column (stellarator-symmetric) or ten-column (up-down
asymmetric) layout. It interpolates c_mn/s^(m/2), ι and the currents in s
with FortNum's not-a-knot cubic splines (as NEO-2) and returns R, Z, φ, |B|,
the Jacobian and |∇s| at Boozer angles, plus Jacobian-weighted averages. A
surface outside the tabulated range is refused.

Producers use two toroidal conventions (NEO-2, `COMMON/neo_sub.f90`), with N
field periods and v the file's angle shift:

```
J. Geiger:      a = m theta - n N phi_B,  phi = phi_B - (2 pi/N) sum v
E. Strumberger: a = m theta + n N phi_B,  phi = phi_B + (2 pi/N) sum v
```

In Boozer coordinates |B| |e_φ + ι e_θ| = |G + ιI| is constant on a surface.
Read in the wrong convention the file is the mirror image, where this holds
only for −ι. The reader takes the second convention, n → −n and v → −v, if it
at least halves the variation on the middle surface. A file without the
major radius in its (0, 0) mode, such as a perturbation file with or without
displacements, has no geometry and is read as the first. The perturbation files of the NTV device and of
`orbit_spectrum` keep the n of the file (`boozer_adopt_chart`).

The file has no handedness flag and producers differ in the sign of the flux.
With J the signed geometric Jacobian of (s, θ, φ_B), Ampère's law in the
orientation of the chart gives

```
G    = sign(J) mu0 N curr_pol/(2 pi)
I    = sign(J) mu0 curr_tor/(2 pi)
psi' = sign(J (G + iota I)) |flux|/(2 pi)
```

from 1/√g = B²/(ψ′(G + ιI)). A left-handed file (J < 0) is converted to the
right-handed chart φ_B → −φ_B: n, ι and G change sign, ψ′ and I do not, and
φ = −φ_B + (2π/N) Σ v. A Jacobian of mixed sign is refused. A perturbation
file without geometry follows its equilibrium file into that chart
(`boozer_adopt_chart`: n, ι and I change sign). The NTV device takes the
toroidal mode number in the file's chart, as NEO-2. NEO-2 uses the
flux-function Jacobian ψ′(G + ιI)/B² instead of the geometric one, and
`boozer_jacobian_ratio` compares the two. The metric and the axis factor
s^(m/2) are FortSym leaves with JVP/VJP (`gen/gen_boozer_file.f90`). Test:
`equilibrium_boozer_file_geometry`.

## D8. One verification harness

One case registry, `run(case, lane, resolution) -> 𝒮 + report`, reports per
lane:

1. Oracle error through D7 (Solovev A3, shaped Solovev, Cerfon–Freidberg,
   cylinder, Landreman E0, exact vacuum coil fields, FreeGS free-boundary
   parity) and the σ-normalised D3 residual.
2. Reductions: map lane at N = 0 against prescribed-q GS, no leakage for
   N ≥ 1 with axisymmetric data, a free-B lane seeded from an axisymmetric
   state stays there.
3. Offset-start return: displaced-axis, -boundary or -shape seeds (15 mm,
   2 % elongation) must return. Reference stationarity alone is not
   acceptance, because a solver that stays at a seeded exact solution can
   still fail to converge to it from nearby starts.
4. Cross-lane: 𝒮 of lane A is evaluated by D3/D7 in lane B's discretisation
   and seeds lane B, which must stay stationary to discretisation accuracy.
5. The D5 identities.

The [harness and case registry](equilibrium-harness.md) routes the
manufactured ψ ladders through one report contract, including return
ladders for ±15 mm axis offsets and 2 % elongation. Reports name their residual
norms and unavailable state and derivative bounds.

Solvers are Newton(–Krylov) with exact derivatives and shared globalisation
(Armijo or trust region, quadrature tightening, det DX > 0 guard). Heuristic
gradient descent is not an acceptance path.

## Module classification

| Module | Class |
|---|---|
| `grad_shafranov` | split: mesh, curved cells, jets, axis search, sampling → core; Δ* operator, profile loads, response cache → ψ |
| `gs_nonlinear` | ψ lane; Newton globalisation → shared driver; level-cut quadrature generic in FortFEM |
| `gs_profile_law` | core (profile data of Λ) |
| `gs_readback` | B-based D7 caller |
| `gs_coarea` | core: level-set integration of any scalar label; ψ is one label |
| `gs_field_readback` | core: batched evaluator of 𝒮 |
| `gs_axis_recovery` | D7 |
| `gs_majorant` | ψ-lane implementation of D4 |
| `gs_free_boundary` | ψ lane (LCFS modes, cut at ψ_b, interface mass, ψ-level refit); Newton/factor driver → shared |
| `gs_coupling` | per-n Γ_c layer (D6); ψ adapter remains |
| `gs_coils` | core (n = 0 coil set), shared interface with `coils_3d` |
| `gs_coil_inverse` | core: rows as functionals of 𝒮; GN/BVLS/GSVD generic |
| `gs_prescribed_q`, `gs_inverse` | ψ lane |
| `gs_csr`, `gs_direct`, `gs_options`, `gs_timers` | core infrastructure |
| `coils_3d` | core (boundary layer) |
| `vacuum_surfaces` | import adapter + SFL harmonics on D7 |
| `spline_fourier_map` | map lane; Hessian assembly → D5 |

Core state and adapters: `equilibrium_state` (𝒮, evaluator
`equilibrium_field_t`), `equilibrium_chart` (`ideal_chart_t`, cylindrical),
`gs_equilibrium` (ψ → 𝒮), `equilibrium_residual` (D3, FortSym stress leaf).
An adapter of the nested map is open ([roadmap](mhd-roadmap.md), B2).

The core is mostly existing `gs_*` code behind ψ-specific interfaces, not new
code.

Library boundaries: FortFEM owns FEEC spaces, Piola maps, commuting
projections, level-cut quadrature and per-n BEM. FortNum owns Q_{n−1/2},
elliptic integrals, BVLS, GSVD and Krylov. FortSparse owns the
factorisations, libneo G-EQDSK/Boozer I/O. Energy and residual leaves are
generated by FortSym into MILCA `gen/`.

## Migration order

The CTest `gs_mini_case_regression` runs `gs_phase1` → cubic-profile Newton
(`gs_nonlinear`, P3, direct factor) → `gs_readback`, `gs_coarea`,
`gs_majorant` on a synthetic Solov'ev fixture
([recipe](../test/fixtures/gs_synthetic/README.md)) against reference outputs
in `MILCA_DATA_DIR` and must reproduce them to ≤ 1e-12 relative at every step.
No step changes the numerics of `grad_shafranov` or `gs_nonlinear`. Only
interfaces and callers move.

| Step | Content | Gate |
|---|---|---|
| M0 | `equilibrium_state_t`, chart module, evaluator interface, mini regression test | builds; mini regression bitwise |
| M1 | Adapters ψ → 𝒮 and map → 𝒮; D3 residual evaluator with σ normalisation | D3 of exact Solovev → 0 at the expected order in both lanes; mini regression |
| M2 | D7 readback from 𝒮 (axis, label sets, q, Φ_tor, volume, ψ from disk flux); `gs_readback` a thin caller | equals existing readback on fixed-boundary meshes to ≤ 1e-12; `gs_free` gains q |
| M3 | D4 interface; `gs_majorant` as ψ implementation; claim labels in core | status 4/5 unchanged on existing tests |
| M4 | D6 per-n Γ_c layer; `gs_coupling` → adapter; unified coil set | P6–P9 tests and `gs_free_app_contract` unchanged; FreeGS parity unchanged |
| M5 | D5: L4 assembled in core from K-E1 leaves; identity tests | Hess W = L4_n to roundoff; N = 0 map Hessian = prescribed-q Jacobian |
| M6 | D8 harness and case registry; offset-start return tests for the ψ free-boundary and map lanes | existing ladders reproduced through the harness |
| M7 | Mesh container moved out of `gs_state_t` (composition) | mini regression bitwise; full suite |

Remaining gaps: curved-chart D7, the 3D D3 dual norm and D4 state-error
estimator for `map_3d_equilibrium`, offset-start recovery and a shared
registry runner, and the cross-lane and free-B gates of D8.

### Dependencies of later steps

| Step | May proceed now | Must wait for |
|---|---|---|
| N2 (NL-1 axisymmetric ladder, 3D mode) | solver work | M1 + M2: it reports through the core residual and readback |
| N3 (NL-2, Landreman/VMEC/DESC/GVEC) | – | N2, M6 (offset-start return) |
| N4 (3D free boundary) | – | M4; no map-lane-specific vacuum; D3 normalisation and return tests (M6) |
| L4 | – | M0 (chart, state); it *is* M5 |
| L5, L6 | – | L4 |
| L7 (spectra, Boozer, exports) | – | M2; built on D7, not on `vacuum_surfaces` ψ grids |
| L8 | – | L7 |
| Non-nested branch | [NN1](equilibrium-nonnested.md): prescribed-trace vacuum and the N = 0 constant-p′ restriction | finite-pressure and free-boundary work needs M3, M4, M6; seeds come from 𝒮 and the p-model is declared first |
| Island equilibrium | [closure menu and I1–I11](island-equilibrium.md), on NN1/NN2 and D1–D8 | design review, closure compatibility, scalable coupled actions, verification gates |

L3 (vacuum response) needs no core piece. Its Γ_c/BEM_n and coil code is
written as the D6 layer, which M4 reuses for `gs_coupling`.

## Novelty

Not novel: GS FEM-BEM coupling on a fixed curve (CEDRES++, FEEQS), the
frozen-in energy over maps (Kruskal–Kulsrud, VMEC, GVEC, DESC), per-n toroidal
Green's functions (VACUUM), δW (Bernstein et al.), FEEC magnetic relaxation in
physical space (MRX), the Maxwell-stress weak form, Newton–Krylov, the
second-kind boundary integral exterior on the plasma boundary (NESTOR: Merkel,
J. Comput. Phys. 66 (1986) 83, low order; BIEST: Malhotra et al., J. Comput.
Phys. 397 (2019) 108791 and Plasma Phys. Control. Fusion 62 (2020) 024004,
high order), which the roadmap's X2 follows.

New in combination, subject to a literature check, and with no performance
claim against MRX or VMEC++/GVEC/DESC without time-to-accuracy measurements:

1. One residual and certificate interface across ψ, nested-map and Eulerian
   lanes, with D8 cross-lane checks. The families above certify, if at all,
   only within their own representation.
2. A nested-map lane on an unstructured curved FE reference mesh with an
   abstract chart and no flux coordinates in the solver (VMEC: flux surfaces,
   GVEC: radial B-spline, DESC: Zernike). Benefit near separatrix-adjacent
   boundaries is unproven.
3. The discrete identity between nonlinear map Hessian and per-n linear ideal
   operator, used as preconditioner and consistency test.

## Open mathematical questions

1. **Push-forward exactness.** B = DX b̂/det DX is exactly divergence-free
   cellwise and has continuous normal flux. With b̂ = rot χ̂ + b̂_3 and X
   polynomial per cell, it lies in parametric (Piola-mapped) RT on the
   deformed mesh. Open: (a) transfer to a fixed Eulerian mesh (free-B seed,
   comparison) is exact only with a conservative 2-form remap (supermesh) or a
   commuting projection on the deformed geometry, cost and accuracy
   unmeasured. (b) Fourier truncation of B itself breaks exactness, so export
   carries the map and b̂, not truncated B modes.
2. **Gauges.** Map lane: parallel relabelling. ω_0 = f(χ) is a continuum null
   direction at n = 0 that N1 leaves to damping. An unbiased gauge keeping P_k
   order is not settled (candidate: flux-aligned reference mesh K-M1). Free-B
   lane: B with a div multiplier versus A ∈ H(curl) with tree–cotree gauge is
   undecided. The harmonic data in Λ is common.
3. **Certificate for the map lane.** W is non-convex. δW has continuous
   spectrum and, with sheared ι, no uniform inf-sup in H¹ at rationals, so β_h
   may tend to 0 with h. Expected: "residual verified", with error bounds only
   away from rationals. The displacement norm that makes the D3 dual norm
   stable is open.
4. **ψ lane against ideal constraints.** Forward GS fixes p(ψ), F(ψ). The map
   lane fixes mass and flux per label, hence D5 pairs it with prescribed-q GS.
   It is open whether a current-constrained f(χ̂) map lane reproduces the
   forward ψ-lane Jacobian exactly.
5. **Pressure in the free-B lane.** B·∇p = 0 makes the Eulerian Jacobian
   singular on rational and ergodic sets. Anisotropic diffusion (χ_∥/χ_⊥),
   MRX-type relaxation and resistive closure are model choices (R12). The core
   does not decide.
6. **3D free-boundary conditioning.** That shell + Γ_c keeps the ψ lane's
   position conditioning when Γ_p is a material surface of the map is a
   hypothesis. NL-3a with offset starts decides it. Gauge, saddle and
   convergence obligations: [free-boundary-theory.md](free-boundary-theory.md).
