# Coupled finite-pressure island: MILCA NN2 against JOREK model 183

Steady state of the island case of [island-heat-jorek](../island-heat-jorek/README.md)
in which the pressure acts back on the field. Both codes take the field (2)
there as fixed external field $B_\mathrm{ext}$ and solve, in units with
$\mu_0 = 1$ ($p = \mu_0 p_\mathrm{SI}$, $J = \mu_0 J_\mathrm{SI}$),

$$-\nabla\cdot(K\nabla p) = S,\qquad K = \chi_\parallel bb + \chi_\perp(I - bb),\qquad b = B/|B|,\tag{1}$$

$$B = B_\mathrm{ext} + B_p,\qquad \nabla\times B_p = J,\tag{2}$$

$$J\times B = \nabla p,\qquad J_\parallel = -\sigma_\parallel\, b\cdot\nabla\Phi,\qquad \nabla\cdot J = 0,\tag{3}$$

on the torus $R = R_0 + r\cos\theta$, $Z = r\sin\theta$, $r \le a$, with
$S = s_0 \chi_\perp \exp(-(r/0.3a)^2)$, $p = p_b$, $\Phi = 0$ and
$n\cdot B_p = 0$ on $r = a$, and zero loop voltage. $J$ is the plasma current
only: $\nabla\times B_\mathrm{ext} \ne 0$ (the poloidal flux of (2) is not
harmonic) is a rigid external current that enters neither (2) nor the force
in (3). $\Phi$ is the electrostatic potential and $\sigma_\parallel$ the
parallel conductivity.

Parameters: those of (2), $\chi_\perp = 10^{-5}$, $s_0 = 0.15$, so that
$p(\mathrm{axis}) = 1.0\times10^{-2}$ and $\beta(\mathrm{axis}) = 2\%$,
$p_b = 10^{-6}$, $\sigma_\parallel = 1/\eta = 10^{7}$, toroidal modes
$n \le 4$. Observables: $p$ on the rays $\theta = 0, \pi/2, \pi, 3\pi/2$ at
$\varphi = 0$, the resonant field

$$c_{21}(r) = \left\langle \frac{R\,B\cdot e_r}{B_\varphi}\, e^{-i(2\theta + \varphi)} \right\rangle_{\theta,\varphi},\tag{4}$$

whose modulus sets the island width and whose argument its phase, and the
2/1 O and X points of the total field.

| Code | Model of (1)-(3) |
|---|---|
| MILCA ([island_pressure.f90](../../app/island_pressure.f90)) | the NN2 coupled Newton solve `nc_continue` ([NN2 spec](../../docs/equilibrium-nonnested-nn2.md)) with $B_\mathrm{ext}$ as `nc_background`, drive $V = 0$ |
| JOREK model 183 ([iterorganization/JOREK](https://github.com/iterorganization/JOREK) 963d5790a, LGPL-3.0) | reduced MHD with $B_\mathrm{ext}$ as `use_ext_field`, implicit Euler to the steady state |

## Term correspondence

JOREK 183 (`models/model183/mod_equations.f90`) evolves $\Psi, \Phi, j, w,
\rho, T$ with $B = B_v + \nabla(\Psi/F_0)\times B_v$, $B_v = B_\mathrm{ext}$, and no
parallel flow. Cross products are in JOREK's right-handed frame
$(R, Z, \varphi_J)$, $\varphi_J = -\varphi$, in which $B_v$ has the component
formulas of (2), so JOREK solves the mirror image of MILCA's case. Both models
are invariant under the reflection, and the observables compare directly. The stored $\Psi$ is $F_0$ times that of the equations
(`mod_elt_matrix_fft.f90` divides it by $F_0$). The labels are the term
comments of `mod_equations.f90`. At $\partial_t = 0$:

| MILCA NN2 | JOREK 183 term | Matched by |
|---|---|---|
| $p$ | $\rho T$ | $\rho_0 = 1$, $D_\perp = D_\parallel = \chi_\perp$, so $\rho - 1 = O(\mathrm{Pe})$ |
| $\chi_\perp$, $\chi_\parallel$ | `K_perp grad(T)`, `(K_par - K_perp) grad_par(T)` with total $B$ | `ZK_perp`, `ZK_par`, T-independent |
| $S$ | `heat source`, Gaussian in $\psi_n = r/a$ | `heatsource_gauss(1)` $= s_0\chi_\perp$, width 0.3 |
| $p = p_b$ on the wall | Dirichlet $T = T_0$ | $p_b = T_0 = 10^{-6}$ |
| $B_\mathrm{ext}$ | $B_v$ from `gvec2jorek.dat` | the file of island-heat-jorek, exact for $n \le 1$ |
| Ampere (2) with $J$ only | `current definition` $\vert B_v\vert^2 j = \nabla\cdot(\vert B_v\vert^2\nabla_\perp\Psi)$ | $\nabla\times B_v$ is absent from both |
| $n\cdot B_p = 0$ on the wall | $\Psi = 0$ on the wall | |
| Ohm, $J_\parallel = -\sigma_\parallel b\cdot\nabla\Phi$, $V = 0$ | `v x B ideal component` $+$ `resistivity`: $B\cdot\nabla\Phi = -\eta\vert B_v\vert^2 j$ | $\sigma_\parallel = 1/\eta$, `S_j` $= 0$, fixed $\Psi$ on the wall |
| $\nabla\cdot J = 0$ with $J_\perp = B\times\nabla p/\vert B\vert^2$ | `j x B component` $B\cdot\nabla j$ and `grad(p) component` $\nabla\cdot(B_v\times\nabla p/\vert B_v\vert^2)$ | |
| $\Phi = 0$ on the wall | Dirichlet $\Phi$, $w$ | |

Unmatched terms, with the condition under which they drop out:

1. Flow. JOREK convects $p$ and $\rho$ with $v$ (`v_ExB.grad(p)`,
   `gamma p div(v_ExB)`, `div(rho v)`). The Ohmic potential is
   $\Phi \sim \eta J_\parallel q R$. MILCA gives $\max|\Phi| = 2\times10^{-8}$
   at ratio $10^5$, so over gradient lengths $\ge 0.1a$ the Peclet number is
   $\mathrm{Pe} = |v| a/\chi_\perp \lesssim 2\times10^{-2}$.
   `compare.py` reports $\max|u|$ and $\max|\rho - 1|$.
2. Perpendicular closure of $\Phi$. MILCA regularises with
   $\sigma_\perp\nabla\Phi$, $\sigma_\perp = \sigma_\parallel\chi_\perp/\chi_\parallel$.
   JOREK has `Ad-hoc viscous tensor` ($\nu\nabla^2 w$, fourth order in $\Phi$,
   $\nu = 10^{-7}$) and inertia. Both are regularisations that vanish in the
   ideal limit, not the same operator.
3. Reduced field. JOREK has no $\delta B_\parallel$ and evaluates $J_\perp$ with
   $B_v$ instead of $B$. MILCA solves full Ampere, including the field of
   $J_\perp$. The difference in $|B|$ is $O(\beta)$, in the island
   observables of the order of the reduced-MHD ordering error at
   $a/R_0 = 1/3$, and is what this case measures.
4. Wall current. JOREK fixes $j = 0$ on the wall nodes (`bc_natural_open = .f.`).
   MILCA leaves $J$ free there.
5. Toroidal truncation and grid. JOREK `n_tor = 9` ($n \le 4$) on the
   $41\times64$ Bezier grid of the heat case. MILCA $n \le 4$, P3 on the
   polar flux mesh.
6. Transient. JOREK reaches the steady state by implicit Euler up to
   $t = 3.1\times10^8 \gg a^2/\eta = 10^7$. `compare.py` reports the change
   of $p$ between outputs 50 and 60.

## Files

- `input`: model-183 namelist. `input_init` and `gvec2jorek.dat` are those
  of island-heat-jorek.
- `run.sh RATIO [N_TOR [KEY=VALUE ...]]`, `run.sbatch`: one $\chi_\parallel/\chi_\perp$
  with namelist overrides, then
  `jorek2_postproc` with the commands of `post_cmd.py`.
- `compare.py OUT.png MILCA.txt RUN_DIR`: $p$ profiles, stationarity, flow and
  $c_{21}$ of both codes. JOREK's $c_{21}$ uses
  $B\cdot e_r = B_v\cdot e_r + (\nabla(\Psi/F_0)\times B_v)\cdot e_r$ from $\Psi$
  on 32 rays in 9 planes.
- `jorek_island.py RUN_DIR`: 2/1 O and X points and residues of JOREK's total
  field by field-line tracing, and the alignment $|b\cdot\nabla p|/|\nabla p|$
  of JOREK's own pressure with that field.
- `cont.sh RUN_DIR NSTEP TSTEP`: continues a run from its last restart.
- MILCA: `island_pressure RATIO NR ORDER MODES S0 SIGMA_PAR [P_B [SIGMA_PAR/SIGMA_PERP]]` prints
  $c_{21}$, the O and X points and the $p$ profiles.
