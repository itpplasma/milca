# Vacuum response for JOREK free-boundary runs

MILCA writes the vacuum-response file `starwall-response.dat` that JOREK's
free-boundary path reads. A JOREK free-boundary run for the
NN2 comparison then uses a vacuum computed by MILCA's verified exterior
operators. The response for an ideal wall at infinity, an ideal wall at a
given surface and (later) coils is defined below. The definitions come only
from JOREK's LGPL-3.0 reader and from published papers. No STARWALL material
is used.

## Sources

| Element | Source |
|---|---|
| Meaning of the response, weak form of the boundary term | [H12] Hoelzl et al., J. Phys.: Conf. Ser. 401 (2012) 012010, Eqs. (1)-(3), (12)-(17) [R] |
| Thin-wall vacuum problem, current potentials | [MS15] Merkel and Strumberger, arXiv:1508.04911, Sec. 2 [R] |
| File layout, record markers, array names, dimensions, versions | JOREK `vacuum/vacuum_response.f90`, `read_starwall_response`, `read_intparam_parallel`, `read_array_not_distr`, `read_array_par` |
| Response index of a boundary DOF and harmonic | JOREK `vacuum/vacuum_response.f90`, `det_psibnd_vec`, `vacuum_boundary_integral`, `grids/mod_boundary.f90`, `boundary_from_grid` |
| Boundary geometry handed to the vacuum code | JOREK `communication/export_boundary.f90` (`boundary.txt`, version 2) |
| Toroidal basis | JOREK `elements/mod_interp.f90` (`HZ`) |
| Derived matrices of the time step, ideal-wall limit | JOREK `vacuum/vacuum_response.f90`, `update_response` and the import normalisation, [H12] Eq. (9) |

The JOREK files are those of [iterorganization/JOREK](https://github.com/iterorganization/JOREK)
develop at 963d5790a (LGPL-3.0). They define what a reader accepts, not how a
vacuum code computes it.

## Response

JOREK's current equation carries the boundary term [H12, Eq. (14)]

$$-\oint dA\,\frac{j_l^*}{R}\,B_\mathrm{tan},\qquad B_\mathrm{tan} = \frac{\nabla\Psi\cdot\hat n}{R},\qquad \oint dA = \sum_\mathrm{bnd}\int du\,d\varphi\,R\sqrt{R_u^2 + Z_u^2}.\tag{R1}$$

$\hat n$ is the outward unit normal of the interface $\Gamma$, $\Psi$ the
poloidal flux, and $B_\mathrm{tan}$ the component of $B - B_\varphi e_\varphi$
tangential to $\Gamma$ [H12, footnote 4]. The vacuum code supplies $B_\mathrm{tan}$
in the boundary basis $b_i$ (cubic Bezier along $\Gamma$ times
$1, \cos n\varphi, \sin n\varphi$) as a linear map of the boundary values
$\Psi_j$ [H12, Eqs. (1), (2)]:

$$B_\mathrm{tan} = \sum_i b_i\Big(\sum_j M^{ee}_{ij}\Psi_j + \sum_k M^{ey}_{ik} Y_k\Big),\qquad \dot Y_k = -\frac{\eta_w}{d_w}M^{yy}_{kk}Y_k - \sum_j M^{ye}_{kj}\dot\Psi_j.\tag{R2}$$

$Y_k$ are wall-current potentials [MS15, Eq. (11)], $M^{yy}$ is diagonal
(the wall basis diagonalises the wall inductance against its resistance).
The ideal-wall map is $M^{id} = M^{ee} - M^{ey}M^{ye}$ (reader, no-resistive-wall
branch).

MILCA computes $B_\mathrm{tan}$ from $\Psi$ on $\Gamma$ as follows. The normal
field $B_n = \partial_s\Psi/R$ ($s$ the arc length along $\Gamma$ in the
poloidal plane) is continuous across $\Gamma$. For $n \ge 1$ the vacuum field
is $\nabla u$ with $\partial_n u = B_n$ on $\Gamma$, $\partial_n u = 0$ on an
ideal wall and $u \to 0$ at infinity, and $B_\mathrm{tan} = -\partial_s u$
for either orientation of $s$. For
$n = 0$ the vacuum flux solves $\Delta^*\psi = 0$ with $\psi = \Psi$ on
$\Gamma$, and $B_\mathrm{tan} = \partial_n\psi/R$. The coefficients are the
$L^2(\Gamma)$ projection of $B_\mathrm{tan}$ onto the $b_i$ with JOREK's
boundary measure, so that (R1) evaluated with the expansion equals (R1)
evaluated with the exact $B_\mathrm{tan}$ for every test function.

The exterior problems use FortFEM's toroidal-mode Steklov-Poincare maps $S_n$
(axisymmetric $\Gamma$, as in `ideal_free_boundary`) and, for a 3D wall,
`milca_exterior_nystrom` ([nonnested-exterior-operators.md](nonnested-exterior-operators.md)).
With the conormal flux $t = R\,\partial_n u = \partial_s\Psi$, the trace basis
$\phi_i$ of the boundary-element curve and $b_k$ as above,

$$M = G^{-1}F^{T}u,\qquad G_{kj} = \oint b_k b_j\,ds,\qquad F_{ij} = \oint \phi_i\,\partial_s b_j\,ds,\qquad u = -S_n^{-1}F.\tag{R4}$$

An axisymmetric ideal wall $\Gamma_w$ makes the domain an annulus. FortFEM
assembles the operators $V$, $K$ of one curve, so the annulus system takes
the self blocks of $\Gamma$ and $\Gamma_w$ from FortFEM and adds the
smooth cross blocks by Gauss quadrature of FortFEM's kernel $G_n$:

$$\begin{aligned}(\tfrac12 - K_{\Gamma\Gamma})u_\Gamma + K_{\Gamma w}u_w &= -V_{\Gamma\Gamma}t,\\ -K_{w\Gamma}u_\Gamma + (\tfrac12 + K_{ww})u_w &= -V_{w\Gamma}t,\end{aligned}\tag{R5}$$

tested with discontinuous quadratic fluxes and solved by least squares
(module `milca_jorek_vacuum`).

## File layout

Stream access, native byte order, no record markers (MPI I/O). Integers are
default `integer`, reals `real*8`, arrays column-major.

1. `42` (integer), `42.d0` (real), then a `character(512)` comment.
2. Integer parameter: `character(12)` marker `#@intparam`, `character(24)`
   name, the value. In order: `file_version` (6), `n_bnd` (number of boundary
   elements, checked against JOREK's grid), `nd_bez`, `nv`, `n_points`,
   `ncoil`, `npot_w`, `n_w`, `ntri_w`, `iwall`, `nwu`, `nwv`, `mn_w`,
   `MAX_MN_W`, then the arrays `m_w`, `n_w_fourier`, `rc_w`, `rs_w`, `zc_w`,
   `zs_w`, then `n_tor` and the array `i_tor`, then `ntri_c`, `n_pol_coils`,
   `n_rmp_coils`, `n_voltage_coils` (must be 0), `n_diag_coils`,
   `ind_start_pol_coils`, `ind_start_rmp_coils`, `ind_start_voltage_coils`,
   `ind_start_diag_coils`, and for `ncoil > 0` the coil arrays `jtri_c`,
   `x_coil`, `y_coil`, `z_coil`, `phi_coil`, `eta_thin_coil`, `coil_resist`,
   `coil_name`.
3. Array: `character(12)` marker `#@array`, `character(24)` name, integer
   rank, `character(24)` type (`int`, `float`, `char`), two integer
   dimensions, then the data. After the coil block: `eta_thin_w` (1),
   `yy` ($M^{yy}$ diagonal, `n_w`), `ye` (`n_w` x `nd_bez`), `ey`
   (`nd_bez` x `n_w`), `ee` (`nd_bez` x `nd_bez`), `s_ww`, `s_ww_inv`
   (`n_w` x `n_w`), `xyzpot_w` (`npot_w` x 3), `jpot_w` (`ntri_w` x 3, int),
   `phi0_w` (`ntri_w` x 3).

The reader multiplies `ee` and `ye` by $2\pi$, so the file holds
$M^{ee}/2\pi$ and $M^{ye}/2\pi$.

Response index. Boundary node $b$ (JOREK boundary-node order) carries two
DOFs $d = 1, 2$ (value and derivative along the boundary, scaled by the
element `size`) and the file harmonics $h = 1..$`n_tor`. Its row is

$$i = 2\,n_\mathrm{tor}(b - 1) + 2(h - 1) + d,\qquad \texttt{nd\_bez} = 2\,n_\mathrm{tor}\,n_\mathrm{bnd\,nodes}.\tag{R3}$$

The harmonic code $h$ is JOREK's: 1 is $n = 0$, $2k$ is $\cos k\varphi$ and
$2k + 1$ is $\sin k\varphi$ for field period 1 (the reader maps it to the run's
`n_period`). The geometry of $\Gamma$ comes from JOREK's own `boundary.txt`
(per element the Bezier nodes, their derivative vectors and `size`, then per
boundary node its `index_starwall` pair).

An ideal wall at infinity has no wall unknowns: $M^{ee}$ only, `ncoil = 0`,
`ntri_w = 0`, and inert wall modes for the reader (see Open).

## Verification before any comparison

1. Round trip: JOREK reads the file without complaint, `log_starwall_response`
   reports the written dimensions and the boundary check passes.
2. Closed form: outside a torus of circular cross-section, a toroidal
   coordinate surface $\eta = \eta_0$, the potentials
   $u = \sqrt{\cosh\eta - \cos\theta}\,P^n_{m-1/2}(\cosh\eta)\,e^{i(m\theta + n\varphi)}$
   are exact, regular and decaying harmonic functions. Their $B_n$ fixes
   $\Psi$ on $\Gamma$ and their $B_\mathrm{tan}$ is the target of $M^{ee}\Psi$, to
   discretisation accuracy for every written harmonic. In JOREK, the growth
   rate of the 2/1 tearing mode with a concentric ideal wall is compared with
   the published JOREK-STARWALL curve [H12, Fig. 2].
3. Fixed-boundary limit: as an ideal wall approaches $\Gamma$ ($b \to a$),
   the boundary flux freezes, and the JOREK free-boundary run converges to
   the JOREK fixed-boundary run.

## Discretisation

Each block is computed by the best available method, verified by its own
convergence order against an analytic oracle, and only then exported into the
file's representation. The export error is reported separately.

- Plasma boundary: Galerkin boundary integrals on the exact cubic geometry of
  JOREK's boundary, with the same C1 cubic Hermite space for the traces as for
  the geometry (isogeometric), so that $M$ needs no projection beyond JOREK's
  own basis. Singular integrals by Duffy transformation with graded rules, as
  in FortFEM's toroidal-mode operators.
- Thin walls: surface current $J = n\times\nabla\Psi_w$ with $\Psi_w$ in a
  conforming $H^1$ space (high-order Lagrange or splines on a smooth wall
  map), so $\nabla\cdot J = 0$ exactly. Holes and the toroidal and poloidal
  loops carry harmonic (cohomology) currents with their net currents as extra
  unknowns. Inductance by Galerkin with singular quadrature, resistance from
  the $H^1$ structure of $\Psi_w$.
- Coils: filament or finite-section Biot-Savart with high-order quadrature.

Measured on the toroidal oracle (boundary of $N$ cubic elements, 4 P2 panels
each), the relative $L^2$ error $e$ of $B_\mathrm{tan}$ against the best
approximation $e_\mathrm{best}$ of the exact $B_\mathrm{tan}$ in JOREK's cubic
space:

| $(n, m)$ | $e$ at $N$ = 16, 32, 64 | $e_\mathrm{best}$ at $N$ = 16, 32, 64 | order of $e$, 32 to 64 |
|---|---|---|---|
| (1, 1) | 4.4e-4, 3.5e-5, 2.5e-6 | 2.3e-4, 1.9e-5, 1.3e-6 | 3.8 |
| (1, 2) | 3.5e-3, 2.9e-4, 2.0e-5 | 1.0e-3, 9.2e-5, 6.6e-6 | 3.8 |
| (2, 3) | 1.3e-2, 1.2e-3, 8.9e-5 | 3.1e-3, 3.1e-4, 2.3e-5 | 3.8 |

$e$ does not change from 4 to 8 panels per element, so the boundary-element
error is below the export error, and the remaining factor of 2 to 4 comes from
representing $\Psi$ in the same cubic space. The annulus traces converge at
order 3.6 (32 to 64 panels) and the ideal-wall response at orders 3.4 and 4.1 (32 to 64 and 64 to 128 elements) in
self-convergence. The P2 operators therefore already reach the order of the
cubic $C^1$ space. Cubic isogeometric panels would reduce the panel count,
not raise the order, and are not built.

## Roadmap

The generator is to supply every block the reader accepts, in this order,
each stage landing with its gate.

| Stage | Feature | File fields | Sources | Gate |
|---|---|---|---|---|
| 1 | $n \ge 1$ response of an axisymmetric $\Gamma$, no wall and ideal wall | `ee`, `i_tor` | [H12], reader | toroidal oracle, cylinder wall limit, JOREK reads and runs, wall at $\Gamma$ gives the fixed-boundary run, 2/1 tearing growth with ideal wall [H12, Fig. 2] |
| 2 | $n = 0$ vacuum (Grad-Shafranov exterior) and PF coils | `ee` $n = 0$ block, `ncoil`, `n_pol_coils`, coil arrays, coil rows of `ey`, `ye`, `s_ww` | [H12, Eq. (17)], reader (`coil_current_source`, `det_psibnd_vec`) | exterior flux of a ring current, JOREK free-boundary equilibrium against MILCA `gs_free` |
| 3 | RMP and other non-axisymmetric coils, diagnostic coils | `n_rmp_coils`, `n_diag_coils`, coil triangles | [MS15], reader | Biot-Savart field of the coil on $\Gamma$ against the response |
| 4 | thin resistive 3D wall: triangulated shell, current potentials, holes and ports, wall modes diagonalising $L^{-1}R$ | `yy`, `ye`, `ey`, `s_ww`, `s_ww_inv`, `eta_thin_w`, `npot_w`, `ntri_w`, `xyzpot_w`, `jpot_w`, `phi0_w`, wall Fourier data | [MS15, Sec. 2], [H12, Eqs. (1)-(3)], reader (`update_response`, `evolve_wall_currents`) | L/R decay of a thin cylinder shell (closed form), RWM growth rate of a cylinder with a thin wall (analytic), published JOREK-STARWALL RWM growth rates, port currents against ThinCurr ([wall-model.md](wall-model.md), WG5) |
| 5 | coupled plasma-wall-coil blocks for time-dependent runs, active and feedback coils as current-driven circuits | coil rows and columns of all blocks, `coil_resist`, `eta_thin_coil` | reader; voltage-driven coils are rejected by the reader (`n_voltage_coils` must be 0) | VDE growth on the wall time ([wall-model.md](wall-model.md), WG4), coil current response against a circuit model |
| 6 | non-axisymmetric $\Gamma$ (`n_coord_tor` > 1) | harmonic-coupling blocks of `ee` | `export_boundary`, [nonnested-exterior-operators.md](nonnested-exterior-operators.md) | Nystrom exterior against the axisymmetric limit |

## Open

- The toroidal measure is consistent by reading: model 600 integrates the
  current equation, $\int (v\,j + \nabla v\cdot\nabla\psi)/R\,dR\,dZ$, with the
  same unit-weight plane sum as the boundary term, and (R4) is a projection per
  harmonic, so the $\varphi$ measure cancels from $M$.
- Gate 1 (JOREK 963d5790a, 2 MPI tasks): the reader stops at `n_w = 0` in
  `MPI_Type_create_subarray`, and `npot_w = 0` corrupts the heap in
  `reconstruct_triangle_potentials`. With $n_w$ decoupled wall modes ($n_w$ at
  least the number of MPI tasks) and one wall potential the file is read and
  `log_starwall_response` reports the written dimensions.
- `export_boundary` writes the derivative vector of the second node with the
  direction index of the first. Both agree on the usual grids.
