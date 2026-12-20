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
ideal wall and $u \to 0$ at infinity, and $B_\mathrm{tan} = \partial_s u$. For
$n = 0$ the vacuum flux solves $\Delta^*\psi = 0$ with $\psi = \Psi$ on
$\Gamma$, and $B_\mathrm{tan} = \partial_n\psi/R$. The coefficients are the
$L^2(\Gamma)$ projection of $B_\mathrm{tan}$ onto the $b_i$ with JOREK's
boundary measure, so that (R1) evaluated with the expansion equals (R1)
evaluated with the exact $B_\mathrm{tan}$ for every test function.

The exterior problems use FortFEM's toroidal-mode Steklov-Poincare maps $S_n$
(axisymmetric $\Gamma$, as in `ideal_free_boundary`) and, for a 3D wall,
`milca_exterior_nystrom` ([nonnested-exterior-operators.md](nonnested-exterior-operators.md)).
No new boundary-element method is written.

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

An ideal wall at infinity has no wall unknowns: `n_w = ntri_w = npot_w = 0`,
`ncoil = 0` and $M^{ee}$ only. Whether the reader accepts empty wall arrays is
verification step 1.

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

## Open

- The toroidal measure of the boundary term (unit-weight sum over the
  `n_plane` planes) against the volume terms is fixed by step 2, not by
  reading.
- RMP and PF coils enter as coil current potentials in the wall block and as
  coil data for $n = 0$ [H12, Eq. (17)]. Their file fields are listed above, and
  their construction follows once the no-wall and ideal-wall responses pass.
