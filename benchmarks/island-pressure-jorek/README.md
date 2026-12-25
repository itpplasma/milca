# Coupled finite-pressure island: MILCA NN2 against JOREK model 183 and M3D-C1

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
3. Reduced field. JOREK has no $\delta B_\parallel$, evaluates $J_\perp$ with
   $B_v$ instead of $B$, and its Ampere law carries the $B_v$ component of
   the current only. MILCA's reduced model
   ([reduced-mhd-nn2](../../docs/reduced-mhd-nn2.md), `island_pressure ...
   reduced`) is the same reduction of the NN2 problem. The section Reduced
   model compares it with both codes.
4. Wall current. JOREK and MILCA's reduced model fix $j = 0$ on the wall
   nodes (JOREK `bc_natural_open = .f.`). The full MILCA model leaves $J$
   free there.
5. Toroidal truncation and grid. JOREK `n_tor = 9` ($n \le 4$) on the
   $41\times64$ Bezier grid of the heat case. MILCA $n \le 4$, P3 on the
   polar flux mesh.
6. Transient. JOREK reaches the steady state by implicit Euler up to
   $t = 3.1\times10^8 \gg a^2/\eta = 10^7$. `compare.py` reports the change
   of $p$ between outputs 50 and 60.

## Slice $n \le 1$

$B_\mathrm{ext}$ has the toroidal modes $n = 0, 1$ only. The slice keeps
$n \le 1$ in both codes at $\chi_\parallel/\chi_\perp = 10^5$:

- JOREK: `GRID=21x32 run.sh 1e5 3` (`n_tor = 3`, $21\times32$ grid, 7 min
  on 8 cores; binaries from `N_TOR=3 N_PLANE=16`
  [island-heat-jorek/build.sh](../island-heat-jorek/build.sh)),
- MILCA: `island_pressure 1e5 16 4 1 0.15 1e7 1e-6 1e10` (P4, `NR = 16`
  rings, 4 min on 6 threads, 12 GB).

The last argument of `island_pressure` is $\sigma_\parallel/\sigma_\perp$, a
regularisation independent of $\chi_\parallel/\chi_\perp$ (item 2), driven
here to its limit. $c_{21}$ is evaluated at $u = r/a = 0.65, 0.70, 0.75$.
Neither code has a helically symmetric chart, and the 2/1 field couples to
its $m \pm 1$ sidebands through the toroidal metric, so $n \le 1$ is the
smallest slice that keeps the toroidal geometry. It keeps the residual of
the $n \le 4$ comparison (MILCA P3, 16 rings, $\sigma_\parallel/\sigma_\perp = 10^9$
for $n \le 4$ and $10^{10}$ for $n \le 1$; JOREK $41\times64$):

| $\vert c_{21}\vert$, MILCA/JOREK - 1 | $u = 0.65$ | $0.70$ | $0.75$ |
|---|---|---|---|
| $n \le 4$ | 2.37 % | 1.76 % | 1.16 % |
| $n \le 1$, same resolutions | 2.25 % | 2.05 % | 1.39 % |
| $n \le 1$, both extrapolated (tables below) | 1.86 % | 1.66 % | 1.05 % |

### Convergence

$\vert c_{21}\vert$ in units of $10^{-4}$ (vacuum 6.5, 7.0, 7.5),
$s_0 = 0.15$.

| MILCA, $n \le 1$ | $u = 0.65$ | $0.70$ | $0.75$ |
|---|---|---|---|
| $\sigma_\parallel/\sigma_\perp = 10^5$ (P3, 12 rings) | 6.6586 | 7.0209 | 7.3660 |
| $10^7$ | 6.2649 | 6.5239 | 6.8408 |
| $10^9$ | 6.2194 | 6.4682 | 6.7883 |
| $10^{10}$ | 6.2188 | 6.4676 | 6.7877 |
| $10^{11}$ | 6.2188 | 6.4675 | 6.7877 |
| P3, 8 / 16 / 32 rings ($10^{10}$ in all ring rows) | 6.3183 / 6.2326 / 6.2081 | 6.5925 / 6.4649 / 6.4415 | 6.8887 / 6.7943 / 6.7707 |
| P3, 12 / 24 / 48 rings | 6.2188 / 6.2154 / 6.2062 | 6.4676 / 6.4484 / 6.4384 | 6.7877 / 6.7755 / 6.7684 |
| P4, 8 / 16 / 32 rings | 6.2363 / 6.2085 / 6.2059 | 6.4764 / 6.4419 / 6.4377 | 6.7962 / 6.7697 / 6.7680 |
| P4, measured order | 3.4 | 3.0 | 4.0 |
| P4, Richardson | 6.2056 | 6.4371 | 6.7679 |
| $n \le 1$ / $2$ / $4$ (P3, 12 rings, $10^9$) | 6.2194 / 6.1967 / 6.1964 | 6.4682 / 6.4398 / 6.4395 | 6.7883 / 6.7600 / 6.7597 |

`NR` refines the angular spacing only in steps of two: the flux mesh
doubles a ring's edge count where the arc exceeds 1.5 ring spacings, so
near the island 12 to 20 rings have 64 edges, 24 and 32 have 128 and 48
have 256. From 12 to 16 rings only the radial spacing changes, and the
sequence is not monotone. Doubling `NR` (8, 16, 32 and 12, 24, 48) keeps
the element shape and halves both spacings.

| JOREK, `n_tor = 3` | $u = 0.65$ | $0.70$ | $0.75$ |
|---|---|---|---|
| grid $16\times24$ / $21\times32$ / $31\times48$ | 6.0991 / 6.0982 / 6.0965 | 6.3387 / 6.3372 / 6.3363 | 6.7044 / 6.7036 / 6.7026 |
| grid $41\times64$ / $61\times96$ | 6.0954 / 6.0943 | 6.3352 / 6.3341 | 6.7013 / 6.7001 |
| Richardson, order 1 | 6.0921 | 6.3319 | 6.6977 |
| `visco` $10^{-8}$ / $10^{-6}$ ($41\times64$) | 6.0953 / 6.0960 | 6.3350 / 6.3358 | 6.7012 / 6.7019 |
| 20 more steps of $10^8$ ($41\times64$) | 6.0951 | 6.3348 | 6.7009 |
| `n_tor = 5` / `9` ($41\times64$, `N_PLANE` 16 / 32) | 6.0726 / 6.0649 | 6.3281 / 6.3222 | 6.6910 / 6.6862 |

On 30, 40 and 60 radial elements the grid changes are equal (0.0011 at
$u = 0.65, 0.70$, 0.0013 and 0.0012 at $0.75$), as for first order. The
modes $n \ge 2$ lower $\vert c_{21}\vert$ at $u = 0.65$ by 0.37 % in MILCA
and 0.50 % in JOREK, at $u = 0.70, 0.75$ by 0.42 to 0.44 % in MILCA and 0.2 % in
JOREK.

### Reduced model

MILCA's reduced model makes JOREK 183's reduction of the NN2 problem
([reduced-mhd-nn2](../../docs/reduced-mhd-nn2.md)). It differs from JOREK
183 only in the current-continuity form $\nabla\cdot(jB)$, the $\Phi$
closure (item 2) and the flow (item 1). Run:
`island_pressure 1e5 NR 4 1 S0 1e7 1e-6 1e10 reduced` (P4; 16 rings: 4 min
on 16 threads, 3.2 GB). $\vert c_{21}\vert$ in units of $10^{-4}$:

| $\vert c_{21}\vert$, $s_0 = 0.15$ | $u = 0.65$ | $0.70$ | $0.75$ | O point $u$ at $\theta = 0$ |
|---|---|---|---|---|
| MILCA full, 8 / 16 / 32 rings | 6.2363 / 6.2085 / 6.2059 | 6.4764 / 6.4419 / 6.4377 | 6.7962 / 6.7697 / 6.7680 | 0.7030 (16) |
| MILCA reduced, 8 / 16 / 32 rings | 6.1435 / 6.1111 / 6.1120 | 6.3712 / 6.3293 / 6.3338 | 6.7144 / 6.6872 / 6.6933 | 0.6994 / 0.6994 (8, 16) |
| JOREK (Richardson; O point $61\times96$) | 6.0921 | 6.3319 | 6.6977 | 0.6996 |
| reduced/JOREK - 1, 16 rings | 0.31 % | -0.04 % | -0.16 % | |
| reduced/JOREK - 1, 32 rings | 0.33 % | 0.03 % | -0.07 % | |
| full/JOREK - 1, 16 rings | 1.91 % | 1.74 % | 1.07 % | |

The reduced model takes 1.57, 1.75 and 1.22 % off $\vert c_{21}\vert$ at 16
rings and puts the O point $2\times10^{-4}$ from JOREK's. It is less
converged in $\sigma_\parallel/\sigma_\perp$ than the full model: from
$10^9$ to $10^{10}$ $\vert c_{21}\vert$ falls by 0.0052, 0.0052 and 0.0065
(full model 0.0006).

At $s_0 = 0.015$ the reduced model meets JOREK's $41\times64$ value within
0.0002 (0.003 %):

| $\vert c_{21}\vert$, $s_0 = 0.015$ | $u = 0.65$ | $0.70$ | $0.75$ |
|---|---|---|---|
| MILCA full, 8 / 16 / 32 rings | 6.4598 / 6.4579 / 6.4578 | 6.9320 / 6.9298 / 6.9296 | 7.4156 / 7.4144 / 7.4142 |
| MILCA reduced, 8 / 16 / 32 rings | 6.4560 / 6.4542 / 6.4538 | 6.9275 / 6.9257 / 6.9251 | 7.4136 / 7.4121 / 7.4114 |
| JOREK, $41\times64$ | 6.4537 | 6.9252 | 7.4116 |

Reduced minus full model at 16 rings, $\Delta\vert c_{21}\vert$:

| $s_0$ | $0.15$ | $0.075$ | $0.0375$ | $0.015$ |
|---|---|---|---|---|
| $u = 0.65$ | -0.0974 | -0.0326 | -0.0122 | -0.0037 |
| $u = 0.70$ | -0.1126 | -0.0384 | -0.0138 | -0.0041 |
| $u = 0.75$ | -0.0825 | -0.0263 | -0.0088 | -0.0023 |

The local order in $s_0$ falls from 1.6 between $s_0 = 0.15$ and 0.075 to
1.3 ($u = 0.65, 0.70$) and 1.5 ($u = 0.75$) between 0.0375 and 0.015. The note derives this as a linear part from the field
representation ($\delta B_\parallel$ and the field of the currents
perpendicular to $B_v$) plus a quadratic part from $J_\perp$ at $B_v$, of
relative size $\beta_p$. The reduced terms take 1.2 to 1.8 % of the 1.1 to
1.9 % MILCA-JOREK difference at 16 rings. The rest is at most 0.33 % at 32 rings. The
reduced model's change from $\sigma_\parallel/\sigma_\perp = 10^9$ to
$10^{10}$ (0.08 to 0.10 %) and its discretisation are of the same size, and
JOREK's flow and $\Phi$ closure are not separated from them.

## M3D-C1

M3D-C1 (full MHD in three dimensions, 12 toroidal planes of 3456 triangles with edges of 0.042 to 0.060) solves the same case with resistivity
$\eta$, kinematic viscosity $\nu = \eta$, $\chi_\perp = 10^{-2}$ and $\chi_\parallel/\chi_\perp = 10^5$, in units with $a = |B| = \rho = \mu_0 = 1$.
The flow of the steady state carries heat and exerts a viscous force, so it changes the island until $\eta$ and $\nu$ are small. The reduced
model includes both as the steady state of its time evolution:
`island_pressure 1e5 12 3 2 0.15 1e4 1e-6 1e10 reduced 1e-2 0 1e-4` with $\sigma_\parallel = 1/\eta = 10^4$ and $\nu = 10^{-4}$ as last argument.

$|c_{21}|$ in units of $10^{-4}$. The column MILCA is the reduced model with viscosity plus the difference of full and reduced model without
viscosity, 0.094, 0.104 and 0.075 at the three radii:

| $\eta = \nu$ | $u$ | M3D-C1, $\Delta t = 50$ (40 in the last block) | 20 | 10 | $\Delta t\to0$ | MILCA, reduced | MILCA | MILCA/M3D-C1 - 1 |
|---|---|---|---|---|---|---|---|---|
| $10^{-4}$ | 0.65 | 6.868 | 6.725 | 6.653 | 6.582 | 6.520 | 6.614 | 0.5 % |
| | 0.70 | 7.211 | 7.050 | 6.968 | 6.886 | 6.813 | 6.917 | 0.4 % |
| | 0.75 | 7.560 | 7.385 | 7.293 | 7.201 | 7.122 | 7.196 | -0.1 % |
| $3\times10^{-5}$ | 0.65 | | 6.462 | 6.425 | 6.388 | 6.315 | 6.409 | 0.3 % |
| | 0.70 | | 6.744 | 6.688 | 6.632 | 6.573 | 6.677 | 0.7 % |
| | 0.75 | | 7.062 | 7.003 | 6.944 | 6.884 | 6.958 | 0.2 % |
| $10^{-5}$ | 0.65 | 6.258 | 6.262 | 6.276 | 6.290 | 6.220 | 6.314 | 0.4 % |
| | 0.70 | 6.553 | 6.525 | 6.524 | 6.523 | 6.458 | 6.562 | 0.6 % |
| | 0.75 | 6.893 | 6.849 | 6.842 | 6.836 | 6.776 | 6.851 | 0.2 % |

- Both codes agree within 0.7 % at all three viscosities.
- The steady state of M3D-C1 depends on the time step because the code advances flow, field and pressure one after the other. $\Delta t\to0$
  is linear in $\Delta t$ from 20 and 10. It changes $|c_{21}|$ by up to 1.3 % and is the largest uncertainty.
- The runs with $\Delta t = 10$ start from $\Delta t = 20$. For $\eta\ge3\times10^{-5}$ their values are extrapolated in time from the last three slices,
  by at most 0.3 %.
- Without viscosity and flow the full model gives 6.206, 6.438 and 6.768 (32 rings).
- The Gaussian heat source of M3D-C1 contains a factor $1/R$. The runs use it without this factor (`ri_79` in `transport.f90`), as (1) has none.
- `m3dc1.py time_NNN.h5` evaluates $c_{21}$ and pressure profiles from the output.

## Files

- `input`: model-183 namelist. `input_init` and `gvec2jorek.dat` are those
  of island-heat-jorek.
- `[GRID=NFLUXxNTHT] run.sh RATIO [N_TOR [KEY=VALUE ...]]`, `run.sbatch`: one
  $\chi_\parallel/\chi_\perp$ with namelist overrides on the $41\times64$ grid
  or on `gvec2jorek_NFLUXxNTHT.dat` from island-heat-jorek's
  `gvec2jorek_island.py NFLUX NTHT`, then
  `jorek2_postproc` with the commands of `post_cmd.py`.
- `compare.py OUT.png MILCA.txt RUN_DIR` (`MILCA.txt` the output of `island_pressure`): $p$ profiles, stationarity, flow and
  $c_{21}$ of both codes. JOREK's $c_{21}$ uses
  $B\cdot e_r = B_v\cdot e_r + (\nabla(\Psi/F_0)\times B_v)\cdot e_r$ from $\Psi$
  on 32 rays in 9 planes.
- `jorek_island.py RUN_DIR`: 2/1 O and X points and residues of JOREK's total
  field by field-line tracing, and the alignment $|b\cdot\nabla p|/|\nabla p|$
  of JOREK's own pressure with that field.
- `cont.sh RUN_DIR NSTEP TSTEP [N_TOR]`: continues a run from its last restart.
- MILCA: `island_pressure RATIO NR ORDER MODES S0 SIGMA_PAR [P_B [SIGMA_PAR/SIGMA_PERP [MODEL]]]`,
  `MODEL` = `full` (default) or `reduced`, with `CHI_PERP SHIFT VISCOSITY` after it a viscous steady state (section M3D-C1), prints $c_{21}$, the O and X
  points and the $p$ profiles.
