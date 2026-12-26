# Non-nested equilibrium: NN2 (resistive relaxed lane)

NN2 is the resistive relaxed lane of the three-dimensional programme
([benchmarks.md](benchmarks.md)). It fixes open question 5 of
[equilibrium-core.md](equilibrium-core.md) for this lane only. The ideal
topology-preserving lane (MRX class) and MRxMHD (SPEC/SPECTRE class) are
separate lanes and are not compared against NN2 results.

## Continuous problem

Unknowns: B = B_h + curl A on the NN1 complex
([equilibrium-nonnested.md](equilibrium-nonnested.md)), the pressure p, an
electric potential Phi and the loop voltage V. The harmonic part
B_h = F_vac/R e_phi and the normal trace of B on the boundary are data.

1. Pressure transport. The transported scalar is p, with uniform density,
   so p = n0 T and the heat flux is -K grad p:

       -div(K grad p) = S,   K = chi_par b b + chi_perp (I - b b),
       b = B/|B|,  p = p_b on the boundary.

   p rather than T: D3 needs p directly, and a nonuniform n would need a
   density transport model that the non-nested topology cannot borrow from
   flux labels. A nonlinear p(T) adds a constitutive law but no structure
   and is not modelled. The source S(x) is declared input. Dirichlet p_b
   (default 0) on the computational boundary matches the Sovinec test and
   the HINT2 edge treatment, where p is set to zero on lines that leave the
   domain before the averaging length.
2. Force balance. J x B = grad p holds when Ampere's law is satisfied with

       J = J_perp + J_par,  J_perp = B x grad p / |B|^2,
       J_par = g_par b b.E - G grad Phi,  E = V grad(phi)/(2 pi),
       G = g_par b b + g_perp (I - b b),

   in the weak form <curl dA, B>/mu0 = <dA, J> for all dA in V1_0. The
   common D3 residual is the independent check and is evaluated, never
   replaced. Its smooth form vanishes exactly when J_perp is as above.
   g_perp acts on grad Phi only. It regularises the potential equation on
   closed surfaces and carries the O(g_perp) perpendicular current that
   the ideal limit removes. The inductive field drives parallel current
   only. g_par may be a declared profile g_par(x) = g0 w(x).
   `nc_problem_t%bootstrap` holds an optional vector field k and adds the
   current (k.grad p) B, which needs no electric field. With a flux label s
   of the state without islands and a flux function c, k = c grad s/|grad s|^2
   gives the bootstrap current c dp/ds B, which vanishes where an island
   flattens the pressure. [Its drive of an
   island](reduced-mhd-nn2.md#bootstrap-current) is verified in the reduced
   model.
3. Current continuity. The weak Ampere system is solvable only when
   <grad chi, J> = 0 for all chi in V0. This condition is the Phi equation:

       -div(g_par b b.grad Phi + g_perp grad Phi)
           = -div(J_perp) - div(g_par b b.E).

   It is the same anisotropic operator as (1). In the limit
   g_perp/g_par -> 0 it becomes the magnetic differential equation
   B.grad(J_par/B) = -div J_perp of PIES. Its zero-loop-voltage solvability
   sets the parallel current averaged over each surviving surface to zero.
4. Fixed quantities: the boundary normal trace of B (NN1 trace, coils
   through D6), the harmonic F_vac, the source S, the boundary p_b,
   chi_par, chi_perp, g_par and g_perp, and the net toroidal current I_phi.
   V is the Lagrange multiplier of I_phi. The default I_phi = 0 is the
   current-free stellarator class. A q or iota profile is rejected as a
   constraint: it is undefined on islands and stochastic regions. Helicity
   is not conserved in this resistive lane.

The ideal limit is the sequence chi_perp/chi_par -> 0, g_perp/g_par -> 0
at fixed S and I_phi. It is measured as a sequence and extrapolated with
reported rates, never assumed. A smooth p becomes constant on ergodic
components only in that limit, so islands below the critical width for
finite chi_perp/chi_par keep a pressure gradient.
[Fitzpatrick 1995](https://doi.org/10.1063/1.871434), Eq. (27), gives the
scale width W_c = sqrt(8) (kappa_perp/kappa_par)^(1/4) (r_s R_0/(s_s n))^(1/2)
(cylindrical large-aspect-ratio slab, constant conductivities, island width
W of its Eq. (9)). The temperature is flattened inside the separatrix for
W >> W_c and not for W << W_c. A toroidal annulus with walls is outside
those assumptions, so the formula is a comparison for measurements, not a
gate.

## Discretisation

- p and Phi lie in the Fourier-extended V0 space: P_k Lagrange in (R, Z)
  times the real modes 1, cos(n phi), sin(n phi), n <= N. A phi-dependent
  B couples all modes. FortFEM `fortfem_meridian_fourier_scalar` assembles
  with nphi >= 2N + 1 uniform phi points. The isotropic forms are exact.
  The anisotropic tensor carries a declared phi-aliasing error that is part
  of the Fourier truncation error. The weak load uses the same rule, so
  manufactured consistency is exact.
- B stays the closed NN1 2-form, and div B = 0 is an algebraic identity. b
  enters only through K and J_par at quadrature points. |B| = 0 at a
  quadrature point is a reported failure, never regularised silently.
- K and its JVP/VJP in (B_R, B_phi, B_Z) come from the generated leaf
  `anisotropic_conductivity` (gen/gen_nonnested.f90). J_perp, J_par
  (`coupled_current`), K grad p (`anisotropic_flux`) and the D3 stress
  follow the same rule.
- The Newton Jacobian on (A, p, Phi, V) has these blocks:
  - A-A: curl-curl/mu0 minus the B-derivatives of J_perp and J_par
    (generated JVPs),
  - A-p: B x grad dp/|B|^2,
  - A-Phi: -g_par b b.grad dPhi,
  - A-V: g_par b b.grad(phi)/(2 pi),
  - p-A: div(dK grad p) with dK from the conductivity JVP,
  - p-p: the transport matrix,
  - Phi-A, Phi-p, Phi-Phi: the same pattern with g,
  - V row: the current constraint.

  Derivatives are equation-level. Adjoints transpose the same factorised
  system. No solver iteration is differentiated.
- Gauge and nullspaces follow NN1: R A_phi = 0 for n > 0 and the scalar
  R A_phi at n = 0. Phi is fixed by Dirichlet data on the boundary (an
  electrode-free wall: Phi = 0).
- Assembly cost is O(cells x nq x nphi x (nl(2N+1))^2), OpenMP over
  triangles, with a sparse direct solve and no global pairwise matrices.

## Perpendicular pollution

Large chi_par/chi_perp on a mesh not aligned with b pollutes the
perpendicular transport. Field-aligned meshes are rejected because the
lane exists for islands and stochastic regions. The choice is high-order
conforming P_k (k >= 3) on unaligned triangles with spectral phi.
[Sovinec et al. 2004](https://doi.org/10.1016/j.jcp.2003.10.004)
(pp. 374-375) found p >= 3 adequate up to 1e9 and bilinear elements
inadequate at 1e6. [Günter et al. 2005](https://doi.org/10.1016/j.jcp.2005.03.021)
reach anisotropy-independent error with a symmetric finite-difference
scheme on the same test. If P_k refinement stops converging, the fallback is
an asymptotic-preserving reformulation
([Degond, Deluzet, Negulescu 2010](https://doi.org/10.1137/090754200)).

Fixed-mesh pollution is exact for the Sovinec field. If a cell polynomial q
obeys `cos(pi x) sin(pi y) q_x - sin(pi x) cos(pi y) q_y = 0` on an open
triangle, real analyticity extends the identity to the plane. At every
integer x it forces q_x to vanish for all y. A polynomial with infinitely
many such roots has q_x = 0 identically, and the identity then gives
q_y = 0. The parallel Gram operator G is therefore positive definite on the
conforming zero-trace polynomial space. At fixed mesh and order,
`(L + (chi_par-1) G) p_h = f` gives p_h -> 0 as chi_par -> infinity,
whereas the exact solution is psi.

Rounding of the assembled operator adds a second floor. An entry of
chi_par G rounds by eps chi_par in a direction that need not lie in the
range of G. It reaches the near-kernel of the parallel operator and is
amplified by about chi_par/chi_perp. Evaluating the flux as
chi_perp grad p + (chi_par - chi_perp)(b.grad p) b rounds b.grad p instead,
an error in the range of the parallel operator, which A^-1 maps back to
O(eps). `nt_solve` therefore factors the assembled operator once and
refines with the residual of FortFEM's `meridian_fourier_anisotropic_apply`.
Refinement stops when the correction falls to 4 eps or stops halving (at
most 30 steps). A correction larger than the previous one is discarded,
since the factor then no longer contracts. The reported residual is the
normwise backward error |r|/(||A|| |p| + |rhs|). The coupled NN2 residual
forms b.grad p first (`anisotropic_flux`), so Newton is not subject to the
assembled-entry floor.

## Anisotropy estimator correction

The tensor patch minimisation uses the full A^(-1) metric. FortFEM's opt-in
`correction_sweeps` adds divergence-free RT corrections on the same vertex
patches. A simultaneous sweep is damped by 1/3, since three vertex patches
overlap each triangle. Orthogonal projection and Cauchy--Schwarz give

    ||e_next||^2 <= ||e||^2 - sum_a ||delta_a||^2/3

in the sampled A^(-1) metric. Divergence is unchanged in exact arithmetic,
and its measured defect still enters the bound. The correction solves use
block scaling to retain the constraint accuracy. At fixed degree and sweep
count work and storage are O(N). No anisotropy-uniform contraction is
proved, and the sampled integrals remain approximate.

## Transport error estimate

`nt_solve(..., estimate_error=.true.)` uses the N = 0 tensor estimator for a
phi-independent K. For phi-dependent K and N > 0 it reports a practical
energy majorant of the retained, phi-sampled Fourier-Galerkin system
(`scope='phi-sampled-fourier-galerkin'`). FortFEM reconstructs
`R (K grad p - f)_pol` mode by mode in H(div), retaining the toroidal flux
and its cosine/sine derivative in the equilibrium constraint. The residual
uses the domain-wide lower ellipticity constant chi_perp and Parseval
weights. Local divergence defects and data oscillation are included.
Phi and meridional quadrature, the omitted Fourier complement and the error
of the imposed Dirichlet trace are not enclosed
(`practical-fixed-dirichlet-trace`). The lower-ellipticity defect norm can
become loose at large anisotropy. FFT sampling costs O(cells nphi log nphi),
and reconstruction and storage are O(cells modes) at fixed spatial degree.

## Coupled Newton solve

`milca_nonnested_coupled` solves modes 0..N. The unknowns are
x = [A | lambda | p | Phi | V]. A = (A_pol, a = R A_phi) is the whole V1
space, so B_phi = F_vac/R - rot A_pol is free and poloidal current obeys
Ampere. Every V0/V1/V2 unknown uses FortFEM's real block layout (block 0,
then cos(n phi), sin(n phi)). NN1's complex modes map by 2 B_n = c - i s.
FortFEM `fortfem_meridian_fourier_curl` supplies the block curl,
curl^T M2 curl and M1 grad, so the constant blocks are exact.

- Gauge. The Nedelec curl has the kernel grad V0_0, so a Coulomb multiplier
  lambda in V0_0 adds the rows <A, grad chi> = 0 and the column
  <dA, grad lambda> in every block. The current equation is Ampere tested
  with grad chi. Lambda therefore vanishes identically once that equation
  holds, which is the discrete solvability of weak Ampere, and is reported
  as a check.
- Dirichlet data: the A trace (normal B and the toroidal flux), p_b and
  Phi = 0. V is the multiplier of the I_phi row.
- Fourier coupling. J and K grad p are evaluated at nq x nphi points
  (nphi = 4N + 1 by default, at least 2N + 1) with phi-dependent B. The
  toroidal derivatives enter through the phi components of grad p and
  grad Phi. The A-A, A-p, A-Phi and A-V blocks are contractions of the
  generated JVPs with the block trial and test operators, so a
  phi-dependent b couples all mode pairs.
- Shell domains. A shell (the NN1 coil annulus) has a harmonic A at n = 0:
  curl grad f = 0 with f = 1 on the inner wall. `problem%floating` marks the
  inner-wall V0 nodes as a floating conductor. Its mode-0 lambda and Phi
  nodes are tied to one unknown each, which removes the null space and
  imposes zero net current into the wall.
- Newton. `nc_newton` drives the full and the reduced model with a general
  sparse LU (MUMPS unsymmetric, otherwise SuperLU). The residual measure is the
  blockwise backward error |r|/(|J| m), where m is |x| plus the block maximum
  and the source load |<v, S>| is included. The line search is scaled by
  |J|(|x| + |dx|) so that a seed with p = 0 or Phi = 0 is admissible. It takes a
  step that lowers this measure or passes the natural monotonicity test of
  Deuflhard:
  the next correction with the same factors must be shorter than the present one. The
  residual alone rejects good steps at a high anisotropy, where it mixes rows
  that differ by chi_par/chi_perp: a 2/1 island at 1e8 took 389 steps with
  the residual test and takes 21 with both. Convergence needs the backward
  error below the tolerance and a remaining correction below 1e-8 of the
  block maximum. A later step first runs FGMRES on the current exact Jacobian,
  right-preconditioned by the LU of an earlier step, and accepts it at
  relative residual 1e-10 within 20 iterations, otherwise it refactors.
  Tangents and adjoints of a converged state are solves with that Jacobian.
- The Jacobian holds dense element blocks of size ((n1 + 2 n0)(2N + 1))^2
  for every element before compression, so memory and time grow like N^2
  per element. S and g_par_shape are axisymmetric. The phi aliasing of K
  and J is declared, not bounded.

The transport condition number grows like chi_par/chi_perp, so two
converged states from different seeds agree only to cond x eps, i.e.
max(1e-11, 10 (chi_par/chi_perp) eps).

At n = 0 the discrete B_pol is rot90(grad a_h)/R, so b_h.grad(p' a_h) = 0
at every point and the discrete pressure has no parallel gradient to
pollute. The axisymmetric nested limit therefore does not test
perpendicular pollution. The ratio changes mainly the conditioning.

### Continuation in the anisotropy

The pressure rows carry chi_par b(A).grad p, so an error in b enters times
chi_par and the Newton basin shrinks like 1/ratio, while the discrete
solution barely moves with the ratio. `nc_continue` solves at
chi_par/chi_perp = rc^s and g_par/g_perp = rg^s for s from 0 to 1 in steps
of at most one decade, on FortFEM `fortfem_parameter_continuation`. Each
stage runs Newton to the final tolerance from the previous state. A stage
that fails, or needs more than 12 steps, is retried with half the step.
Every stage converges to the discrete solution at its own s, so the end
point does not depend on the path. The check is a second run with 2-decade
steps on the coarsest mesh, agreeing blockwise within 1e-6 of the block
maximum in A, p and V.

### Derivatives in the data

An observable $Q(x)$ of a converged state $R(x, \theta) = 0$ needs one transposed solve for all data $\theta$
(`nc_state_gradient`):

$$\frac{dQ}{d\theta} = -\mu^T\partial_\theta R,\qquad R_x^T\mu = \partial_x Q. \tag{G1}$$

The data are the external field at every quadrature point, the boundary data, the residual (sources), $\chi_\parallel$,
$\chi_\perp$, $g_\parallel$, $g_\perp$ and the net current. The product of the external-field part with the field of a unit
coil current is the derivative in that current. Test `island_provider_data_p2`: random functional of an island state,
seven data against central differences of re-solved states, largest error $3\times10^{-8}$ of the functional.

### Closed-line pollution

With rational iota every field line closes, and the discrete b.grad has a
near-kernel of functions constant on closed lines. b in the pressure and
Phi rows is built from the same V2 coefficients as curl A in the Ampere
rows, but P_k on unaligned triangles cannot be constant on discrete field
lines, so exact b.grad p = 0 is out of reach. The discrete B violates the
closed-line condition (oint dl/B constant on surfaces) that the exact state
satisfies. Ampere tested with a function constant on a closed line then
forces g_perp grad Phi to carry the mismatch, so Phi grows like
g_par/g_perp and feeds V through Ohm's law. The amplitude depends on the
discrete line closure of each mesh, not on h alone, so it is not monotone
in the mesh size. On Landreman family 1 with four toroidal modes the relative errors
of the converged states against the exact one are:

| chi_par/chi_perp | element | rings | B | p | V | Phi |
|---|---|---|---|---|---|---|
| 1e4 | P2 | 4, 8, 16 | | | 3.4e-4, 1.2e-4, 3.1e-5 | 1.6e-2, 5.1e-3, 1.2e-3 |
| 1e6 | P2 | 4, 8, 16 | | | 8.6e-5, 6.3e-5, 2.5e-5 | 0.09, 0.82, 0.68 |
| 1e4 | P3 | 8, 16 | 5.7e-5, 7.4e-6 | 4.7e-6, 2.0e-6 | 2.7e-6, 3.4e-7 | 4.2e-5, 2.6e-5 |
| 1e6 | P3 | 8, 16 | 5.9e-5, 1.2e-5 | 7.7e-5, 4.7e-5 | 4.4e-7, 3.4e-7 | 0.10, 0.06 |

At 1e4 P3 has the orders 2.9 in B and 3.0 in V. At 1e6 the order in B drops to 2.3
and the pressure error is 20 times larger, so P3 weakens the pollution without
removing it. On 4 rings at 1e6 the residual of the seed is below the tolerance, but
its Newton correction is 240 times the state, and no solution is found. A result at
1e6 on closed lines needs a mesh refinement of the quantity in question. A
robust P2 would need a closed-line gauge for Phi paired with a matching
source so that weak Ampere stays solvable, or a ratio-dependent mesh.

## Reference cases

1. Manufactured 3D transport. An exactly divergence-free helical torus
   field B = grad phi x grad psi_h + F grad phi with
   psi_h = ((R-R0)^2+Z^2)/2 + eps((R-R0)^2-Z^2)cos phi, and a smooth
   non-flux-function p_e with modes 0..2. The load is weak (flux K grad p_e
   from analytic gradients). The P3 rate is limited by the flux-mesh axis
   fan, whose polar geometry map is not polynomial.
2. Sovinec test on the periodic-cylinder chart:
   psi = cos(pi x)cos(pi y) on [-1/2, 1/2]^2, B = z x grad psi,
   S = 2 pi^2 psi and exact p = psi/chi_perp, on an affine concentric-square
   mesh not aligned with psi.
3. Solov'ev nested limit (n = 0). The coupled solve with
   S = -div(K grad p_GS) = -chi_perp p' lap(psi) for p_GS = p' psi returns
   the analytic Solov'ev state. B.grad p = 0 holds exactly, so the
   transport sees only chi_perp. With constant F the exact current is
   J = R p' e_phi, whose parallel part is J_par = p' F B/|B|^2. With
   Phi = 0 this is Ohmic only if g_par V/(2 pi R^2) = p'. A uniform g_par
   therefore cannot hold Solov'ev, and the case declares
   g_par = g0 (R/R0)^2, V_exact = 2 pi R0^2 p'/g0, Phi_exact = 0 and
   I_phi = p' int R dR dZ on the discrete domain.
4. Landreman family 1 (uniform iota, p = p_a - 2 psi), below.
5. Finite-pressure island. The NN1 helical-filament vacuum field on the
   annulus u in [0.3, 1.2], a source shell u in [0.75, 1.05] and p = 0 on
   both walls, solved from the vacuum seed (p = Phi = 0) for each
   chi_par/chi_perp = g_par/g_perp. The flattening measure G is |dp/dR| at
   the O point (Z = 0, phi = 0, +-0.03 m) over the mean slope on
   R_O +- 0.12 m: G = 1 for an unaffected profile and 0 when p is flat at O.

### Landreman family 1 data

1. Source. B.grad p = 0, hence K grad p = chi_perp grad p and
   S = -div(K grad p) = -chi_perp lap p = -chi_perp div(J x B), because
   J x B = grad p. S(R, Z, phi) is evaluated by complex step from the closed
   form and declared through `source_3d`.
2. Phi = 0. With g_perp > 0 the current contains -g_perp (I - b b) grad Phi.
   The exact J has no such part, so grad Phi is parallel to b. For a nested
   state with no parallel potential Phi is constant and equals the wall
   value 0.
3. Ohm. J.B = g_par V B_phi/(2 pi R), so
   g_par(x) = 2 pi R (J.B)/(V B_phi). With w = R J.B/B_phi (positive on the
   domain for eps up to 0.25) take g_par = g0 w/w_ref (`g_par_shape_3d`)
   and V = 2 pi w_ref/g0. The shape carries the Pfirsch-Schlueter part, so
   no Ohmic mismatch remains.
4. I_phi is the phi mean of int J_phi dR dZ of the exact state on the
   discrete domain. V is the unknown and is compared with 2 pi w_ref/g0.
5. Wall data are the L2 projection of the exact potential onto V1 in every
   Fourier block (gauge A_z = 0) and the nodal projection of p.
6. Truncation. B_phi = a b F/R. The Fourier content of B decays like
   (eps/2)^(n/2): n = 2/4/6 carry 1.2e-2/1.9e-4/3.8e-6 at eps = 0.02. Errors are measured against the exact state projected on
   modes 0..N. At large chi_par/chi_perp the truncation of b.grad p (not
   zero for truncated B) is amplified by the ratio, so N = 4 is needed
   there.

Parameters: disk wall R_c = 0.99, r_w = 0.3, eps = 0.02, p_a = 0.25,
F_vac = 1, w_ref = 5. `nc_problem_t%source_3d` and `%g_par_shape_3d`
(`nc_scalar3_i`: x(2), phi) supply the data. Exactly one of source and
source_3d and at most one g_par shape are admitted.

## Comparability

Compare only within the resistive relaxed lane. Other lanes are context.

| Code | Pressure model | Admissible when |
|---|---|---|
| HINT2 ([Suzuki et al. 2006](https://doi.org/10.1088/0029-5515/46/11/L01)) | p averaged along lines over L_in, p = 0 if L_C < L_in, B relaxed at fixed p | same boundary and vessel, I_phi = 0, matched p on surviving surfaces and beta. Compare in the ideal-limit extrapolation only, since L_in is not chi_perp |
| HINT ([Harafuji, Hayashi, Sato 1989](https://doi.org/10.1016/0021-9991(89)90069-7)) | not read from the source | none |
| PIES ([Reiman, Greenside 1986](https://doi.org/10.1016/0010-4655(86)90059-7)) | pressure-driven current, Ampere update, zero net current per surface | ideal limit with V = 0, I_phi = 0, same boundary and p on surviving surfaces |
| Zhang, Zhu, Hegna ([CPC 2026](https://doi.org/10.1016/j.cpc.2025.109961)) | parallel-only hyperbolic damping of p (chi_perp = 0) with artificial resistivity and flow, not a chi_par/chi_perp closure | their published case verbatim |
| JOREK saturated states | full resistive MHD with chi_par, chi_perp, eta and sources | negligible flows, identical chi, eta, S, boundary and current. Compare p, island width and phase ([island-pressure-jorek](../benchmarks/island-pressure-jorek/README.md)) |

In a fixed field with a 2/1 island ([island-heat-jorek](../benchmarks/island-heat-jorek/README.md)), MILCA and JOREK model 183 agree in `T/T(axis)` through the O and X points to 1.6e-6 at `chi_par/chi_perp = 1e3, 1e5` and to 4.5e-4 at `1e7`.

[MRX](https://arxiv.org/abs/2510.26986) relaxes by admissible variations
and is not an NN2 reference.

## Error band of the coil box

`coil_box_equilibrium` solves the state at two coarser resolutions and prints the estimated error of the pressure, of beta,
of the voltage and of the position and width of every island chain. The coarser solves take 2/3 and 4/9 of `nring` and
`ncore` and one and two toroidal harmonics fewer. With the last changes $d_1$ and $d_2$ of a result and the ratio $q$ of the
norms of these changes, the band is

$$
\frac{\hat q}{1-\hat q}\max(|d_2|,\,q|d_1|),\qquad \hat q=\max(q,1/2).
$$

There is no band for $q>0.8$.

Pressure and beta share one $q$, the voltage and every chain have their own.

| Synthetic box, `nring`, `modes` | $p_{max}$ (Pa) | $\langle p\rangle$ (Pa) | Voltage, normalized |
|---|---|---|---|
| 4, 10 | 62.8 ± 2.0 | 16.5 ± 0.5 | 0.88 ± 0.59 |
| 5, 12 | 63.4 | 16.7 | 1.02 |

With a net current of 20 kA the magnetic axis lies at $R=3.0203\pm0.0033$ m with 4 rings and 10 harmonics and at 3.0206 m with 5 rings and 12.
The band of an island width has not been compared with a finer solve.

If ripple of the coils lies above the highest harmonic, all three solves miss it and agree on a wrong state. The ripple of the synthetic
box has the harmonics 4, 8, ... With 5 to 7 harmonics its pressure stays between 57.9 and 58.4 Pa, 8 % too small, and the harmonics above hold
14.5 % of the non-axisymmetric coil field half way to the wall. The program gives no band above 10 %.

`error_band = .false.` in `&box` turns the two solves off.

## Island diagnostics

`neo_island_measure` of libneo, shared with TIAGO, measures islands. `equilibrium_lines` of
`milca_island_diagnostics` passes it any `equilibrium_field_t`. It traces
`d(R,Z)/dphi = R (B_R,B_Z)/B_phi` with FortNum Cash--Karp, adaptive with
declared absolute/relative tolerances or on a fixed-step ladder. The chart
requires nonzero B_phi and R > 0 along the trace. The section angle, the
number of toroidal turns, the centre and the helicity `(m,n)` are inputs.
Phase is `m atan2(Z-Zc,R-Rc) - n phi` modulo 2 pi. The residue is Greene's
`(2 - tr DP^N)/4`. The determinant checks flux-area preservation at a
periodic point, without assuming canonical (R,Z) coordinates away from it.

Fixed points use FortNum Newton with a centred map Jacobian at a declared
displacement. If Newton fails and the caller supplies a bracket, the point whose Z
returns to 0 after half the turns starts complete-map Newton again. Both
routes are checked against the complete N-turn closure. A reflected continuous coil does not guarantee a
reflected triangulation, so a small half-turn residual alone never
establishes an FEEC periodic orbit.

`nn_point` evaluates the H(div) basis of one selected element, and
tangential components can jump across a face. Stage and face crossings can
therefore dominate a differenced map on a fixed-step schedule, so a small
root residual on one schedule does not establish tracing accuracy. The
claim is bounded to measured map closure, not a differentiable continuous
FEEC flow across faces. Field and observable derivatives across topology
changes are unavailable.

Position, residue and phase indicators compare two solves with tracing
tolerances divided by eight, maximum step halved and map displacement
halved (or a doubled fixed-step count). They are refinement indicators, not
certified error bars. Width is the finite-time libration on a declared
straight chord of the section. Its indicators are trace refinement, doubled observation time and radial
bracket resolution. It does not claim an invariant separatrix in a
stochastic layer. An exact pendulum map is the regression oracle for this
finite-time width, N = 2 points, phase, residue and determinant.

The vacuum reference is the NN1 192-segment filament.
`milca_coil_quadrature_field` integrates the exact polygon source with
FortNum Gauss--Legendre nodes and is compared with the closed
straight-segment formula. The width oracle uses the closed segment field.
The observation-window uncertainty (doubling the number of turns) can
exceed the spatial error and then precludes a separatrix convergence claim.

A direct-coil fit on a one-mode coarse FEEC field fails because the
spatial error of the field exceeds the content of the omitted harmonics
n >= 2. Three modes at P3 bring the field-pitch error below the angle
uncertainty of the fit.

### Island orbit derivatives

`milca_island_sensitivity` differentiates an N-turn periodic orbit
$z^* = M(z^*;\kappa)$, $z = (R, Z)$, and its residue $r$ with respect to
parameters $\kappa_p$ of B. The field supplies its (R, Z) jet to second
order (`field_jet_t`), and each parameter a tangent field
$\partial B/\partial\kappa_p$ with its first derivatives. Along the orbit of
$f = R\,(B_R, B_Z)/B_\phi$, with $A = D_z f$ and $\phi$ as time,

$$\Phi' = A\Phi,\qquad H_{ijk}' = A_{il}H_{ljk} + \partial_{lm}f_i\,\Phi_{lj}\Phi_{mk}, \tag{I1}$$

$$s_p' = A s_p + \partial_{\kappa_p}f,\qquad G_p' = A G_p + \left(\partial_{lm}f\,s_{p,m} + D_z\partial_{\kappa_p}f\right)\Phi, \tag{I2}$$

from $\Phi = I$ and $H = s = G = 0$ give $DM = \Phi$, $D^2M = H$,
$\partial_\kappa M = s$ and $\partial_\kappa DM = G$ after N turns. Then

$$(DM - I)\,\frac{dz^*}{d\kappa_p} = -s_p, \tag{I3}$$

$$\frac{d\,DM}{d\kappa_p} = G_p + H\,\frac{dz^*}{d\kappa_p},\qquad \frac{dr}{d\kappa_p} = -\frac14\operatorname{tr}\frac{d\,DM}{d\kappa_p}. \tag{I4}$$

The chain rule from the B jet to the f jet and the coil-segment jet are
FortSym leaves. Newton with the variational $DM$ finds $z^*$ and is not
differentiated. On a fixed-step schedule the Cash--Karp steps of the
augmented system are the exact derivatives of the discrete map; adaptive
steps give those of the continuous map within the tolerances. A parabolic
orbit, $\det(DM - I) = 0$, has no tangent. `coil_jet_field_t`, the
straight-segment coil field plus $F/R$, is linear in the currents and $F$,
so its tangents are the same type with unit weight.

- Pendulum oracle (2 turns): $dz^*/d\alpha$, $dz^*/d\varepsilon = 0$ and
  $dr/d\varepsilon$ at the O- and X-points agree with the closed forms to
  $10^{-10}$.
- NN1 filament, O- and X-point, current and $F$: central differences of
  re-solved orbits converge as $h^2$ to a relative error of $10^{-9}$ for
  $z^*$ and $10^{-9}$ to $10^{-8}$ for $r$. $I\partial_I + F\partial_F$
  vanishes to $10^{-13}$, as scaling B leaves the field lines unchanged.

The finite-time libration width has no derivative. FEEC fields do not
provide the jet: their tangential components jump across faces, which
adds saltation terms to (I1) and (I2).

## Exact coil field in the coil box

The coil box (`coil_box_equilibrium`) splits the field into the coil field
and the field of the plasma currents:

$$B = B_c + \nabla\times A,\qquad \nabla\times B_c = 0 \text{ in } \Omega, \tag{C1}$$

with $B_c$ the closed-form field of the straight coil segments
(`coil_set_b_cart`) and $F_\mathrm{vac} = 0$. For $\delta A$ with zero
tangential trace,

$$\langle\nabla\times\delta A, B_c\rangle = \langle\delta A, \nabla\times B_c\rangle + \oint_{\partial\Omega}(n\times\delta A)\cdot B_c = 0, \tag{C2}$$

so Ampere's law keeps its operator and $B_c$ enters only the closures,
evaluated at the physical quadrature points:

$$B(x_q,\varphi_j) = P\,(\nabla\times A)_\mathrm{ref} + B_c(X(x_q,\varphi_j)),\qquad P = Q P_2 . \tag{C3}$$

The wall condition $n\times A = 0$ is the former condition
$n\times A_\mathrm{tot} = n\times A_c$ on the total potential, so the
continuous problem is unchanged and only the discretisation of $B_c$ is
gone. Field lines are
traced in the reference domain with the 2-form
$(\nabla\times A)_\mathrm{ref} + P^{-1} B_c(X)$ (`nn_split_field_t`).
Without heating and current, $p = 0$, $\Phi = 0$, $V = 0$ and $A = 0$
exactly, so $B = B_c$. A background with $\nabla\times B_c \ne 0$ keeps
(C3) but not (C2): its curl is then a fixed external current that enters
neither Ampere's law nor the force balance, as in
[island-pressure-jorek](../benchmarks/island-pressure-jorek/README.md).

## Nested equilibrium as input

What pressure and bootstrap current does a plasma have in real coils once islands may form? `coil_box_equilibrium` takes both
from a nested equilibrium of the same coils with the surfaces $s = \rho^2$, Jacobian $\mathcal J$ and pressure $p_0(\rho)$:

- `flux_label_t` finds $(\rho, \theta, \zeta)$ of every quadrature point by Newton's method.
- The heat source is minus the divergence of the heat flux of the nested state, zero outside the plasma. With test functions $\chi$

$$\langle\nabla\chi, K\nabla p\rangle = \langle\nabla\chi, \chi_\perp\nabla p_0\rangle. \tag{N1}$$

  In the nested field $b\cdot\nabla p_0 = 0$, so $p = p_0$ solves (N1) for every $\chi_\parallel/\chi_\perp$. A source averaged over
  each surface does not have this property: its variation on the surface has to be carried along $B$ and leaves pressure
  differences of the relative size $(k_\perp/k_\parallel)^2\chi_\perp/\chi_\parallel$.
- The current $(k\cdot\nabla p)B$ has $k$ of the [reduced model](reduced-mhd-nn2.md#bootstrap-current), zero outside the plasma, and there
  is no loop voltage.

Without islands the state is then the nested one, with its pressure, net current and rotational transform.

The precise QA stellarator of the [coil tolerances](../benchmarks/coil-tolerances/README.md) at 256 kPa on the axis and a bootstrap current of
1.37 MA, `coil_box_equilibrium` with a free boundary, 8 rings of elements of degree 3 and $\sigma_\parallel/\sigma_\perp = 10^6$:

| toroidal modes | $\chi_\parallel/\chi_\perp$ | $p$ on the axis (kPa) | net current (MA) |
|---|---|---|---|
| 8 | $10^5$ | 237.6 | 1.226 |
| 8 | $10^4$ | 254.3 | 1.340 |
| 8, 12 rings | $10^4$ | 254.3 | 1.342 |
| 10 | $10^4$ | 255.4 | 1.348 |
| 5 | $10^3$ | 255.2 | 1.345 |
| 8 | $10^3$ | 256.4 | 1.361 |
| nested | | 256.1 | 1.371 |

Rotational transform with 8 modes and $\chi_\parallel/\chi_\perp = 10^3$, VMEC++ with $m\le10$, $n\le9$ on the surface with the same mean $s$:

| $s$ | 0.29 | 0.36 | 0.44 | 0.52 | 0.59 | 0.67 | 0.75 | 0.82 | 0.94 |
|---|---|---|---|---|---|---|---|---|---|
| box | 0.5351 | 0.5446 | 0.5572 | 0.5717 | 0.5821 | 0.5927 | 0.5997 | 0.5995 | 0.5868 |
| nested | 0.5382 | 0.5477 | 0.5586 | 0.5712 | 0.5800 | 0.5892 | 0.5963 | 0.5983 | 0.5891 |

- The transform agrees within 0.6 %. The coils alone have 0.41.
- $s$ varies by 0.012 to 0.028 (standard deviation) on a surface of the box.
- **Leakage of the parallel conduction.** The discrete $B$ is not exactly tangential to the surfaces, so $\chi_\parallel$ also conducts across them.
  The loss of pressure is 7.2 % at $10^5$ and 0.7 % at $10^4$, proportional to $\chi_\parallel/\chi_\perp$, and falls with more modes.
- **Conductivity.** $\sigma_\perp$ short-circuits the parallel current unless $\sigma_\parallel/\sigma_\perp\gg(k_\perp/k_\parallel)^2$. $10^4$ is too small here,
  $10^6$ and $10^8$ give the same state. The default of the program is $10^6$.

## Frozen-current field

`milca_frozen_current` computes the field of a prescribed current density
J on the Fourier FEEC spaces of the coupled solver: the same Coulomb-gauge
saddle point (curl-curl block, gradient coupling, multiplier lambda) with J
held fixed and no transport or Ohm rows. Testing Ampere with grad chi shows
that lambda vanishes iff the discrete J is divergence free, so
||grad lambda||/||J_h||, with J_h the L2 projection of J into V1, is the
removed non-solenoidal fraction and is reported with every solve.

Boundary data are the exterior field of J itself, which is exact because J
is frozen and the boundary lies outside its support. `fc_exterior` evaluates
it from the volume quadrature of J on the same mesh: mode-0 R A_phi by the
ring Green function and the n > 0 modes of B_R, B_Z by a convolution in the
toroidal angle. The kernel modes come from an nphi-point DFT, whose aliasing
decays like exp(-nphi d/R) for a boundary at distance d from the support.
The A_pol trace in the gauge A_phi = 0 follows from vacuum_gauge and
FortFEM's boundary trace projection. The mode-0 A_pol trace carries the
toroidal flux of the poloidal (diamagnetic) current. Its circulation is one
extra unknown, fixed by the condition that the toroidal field of J vanishes
on the boundary. Coil fields are added by the consumer.

Oracles: a smooth toroidal and poloidal ring current against the
cross-section integral of the exact ring field and the exact toroidal flux,
a manufactured helical field with modes 0..2, and the exterior field from
the FE boundary traces against direct Biot-Savart of a localized current
with all toroidal harmonics.
