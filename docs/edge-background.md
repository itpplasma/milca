# Prescribed edge background B1

B1 is the first background that MILCA supplies to tracer codes: analytic
scrape-off-layer profiles that follow the basic two-point model with a
floating sheath on every open field line. It lives in
`milca_edge_background` and `milca_edge_background_wall` (`src/edge/`), its
formulas in `gen/gen_edge_background.f90`, and `edge_background` writes it.

## Model

Hydrogenic ions of mass \(m_i\), \(n_e=n_i=n\), \(T_e=T_i=T\) (energies).
A field line ends on two targets. \(s\) is the distance along it to the
nearer target and \(L\) the half connection length, so the upstream
stagnation point is at \(s=L\). \(\rho\) is the distance outside the
reference surface in the first chart coordinate.

Upstream density and conducted parallel heat flux:

$$n_u(\rho)=n_{\rm sep}e^{-\max(\rho,0)/\lambda_n},\qquad
q_\parallel(\rho)=q_{\rm sep}e^{-\max(\rho,0)/\lambda_q}. \tag{1}$$

Floating sheath without secondary emission, \(\mu=m_e/m_i\),
\(\tau=T_i/T_e\) (Power et al. 2023, Eq. (2), citing Stangeby):

$$\frac{e\,\Delta\phi_{\rm sh}}{T_e}=-\tfrac12\ln\!\left[2\pi(1+\tau)\mu\right],\qquad
\gamma_e=2+\frac{e\,\Delta\phi_{\rm sh}}{T_e},\qquad \gamma_i=\tfrac52,\qquad
\gamma=\gamma_e+\gamma_i\tau. \tag{2}$$

The drop makes the electron flux \(\tfrac14 n\bar v_e e^{-e\Delta\phi/T_e}\)
equal to the ion flux \(n c_s\), \(c_s=\sqrt{(T_e+T_i)/m_i}\); the generator
proves this.

Spitzer–Härm conduction \(\kappa_\parallel=3.2\,nT\tau_e/m_e\) with the
NRL electron collision time (NRL Plasma Formulary 2019, p. 37), in SI

$$\kappa_\parallel=\kappa_0T^{5/2},\qquad
\kappa_0=\frac{3.2\cdot6\sqrt2\,\pi^{3/2}\varepsilon_0^2}{\sqrt{m_e}\,e^4\ln\Lambda}. \tag{3}$$

Basic two-point model (particle, pressure and power balance with Spitzer–Härm
conduction and \(T_e=T_i\), Zhu et al. 2022, Sec. 6.1): \(q_\parallel\) constant along the tube, Mach 1 at the target,

$$T_u^{7/2}=T_t^{7/2}+\frac{7q_\parallel L}{2\kappa_0},\qquad
n_uT_u=2n_tT_t,\qquad q_\parallel=\gamma n_tT_tc_{st},\quad c_{st}=\sqrt{2T_t/m_i}. \tag{4}$$

The sheath and pressure relations give \(T_t(T_u)\); the residual
\(1-(T_t/T_u)^{7/2}-7q_\parallel L/(2\kappa_0T_u^{7/2})\) increases with
\(T_u\) and is solved by safeguarded Newton.

Prescribed profiles along the tube:

$$T(s)=\Bigl(T_t^{7/2}+\frac{7q_\parallel s}{2\kappa_0}\Bigr)^{2/7},\quad
M(s)=1-\frac sL,\quad n(s)=\frac{n_uT_u}{T(s)\,(1+M^2)},\quad
u_\parallel=\pm M\sqrt{2T/m_i}, \tag{5}$$

with the flow towards the nearer target. The potential (wall at 0 V)
follows the parallel electron force balance with the thermal force
(NRL Formulary, p. 37):

$$e\phi(s)=e\Delta\phi_{\rm sh}+\int_0^s\Bigl[\frac1n\frac{d(nT)}{ds'}
+0.71\frac{dT}{ds'}\Bigr]ds'. \tag{6}$$

The Mach profile in (5) is prescribed, not solved: B1 has no momentum or
particle balance along the line. B2 replaces (4)–(6) by a parallel fluid
solution.

## Geometries

| geometry | chart | field | targets | other wall | \(\rho\) |
|---|---|---|---|---|---|
| slab | \((x,y,z)\), \(0\le x\le r_w\), \(0\le y\le h\) | \(B_0\mathbf e_z\) | \(z=\mp L\) | \(x=r_w\) | \(x-\rho_{\rm lcfs}\) |
| cylinder | \((r,\theta,z)\), \(r\le r_w\) | \(B_0\mathbf e_z\) | \(z=\mp L\) | \(r=r_w\) | \(r-\rho_{\rm lcfs}\) |
| torus | \((r,\theta,\varphi)\), \(R=R_0+r\cos\theta\) | \(\frac{B_0R_0}{R}\bigl(\mathbf e_\varphi+\frac{r}{q_sR_0}\mathbf e_\theta\bigr)\) | limiter \(\varphi=0\), \(\rho_{\rm lcfs}\le r\le r_w\) | \(r=r_w\) | \(r-\rho_{\rm lcfs}\) |

The torus field has constant safety factor \(q_s\); \(RB_\theta\) does not
depend on \(\theta\), so \(\nabla\cdot\mathbf B=0\). Field lines obey
\(d\theta/d\varphi=R/(q_sR_0)\) and \(dl/d\varphi=R\sqrt{1+(r/q_sR_0)^2}\)
and are integrated by RK4 to the limiter. Lines with \(r<\rho_{\rm lcfs}\) are
closed and carry the upstream state of the tube at \(\rho=0\) with
\(L=\pi R_0\sqrt{1+(\rho_{\rm lcfs}/q_sR_0)^2}\). In slab and cylinder the
region \(\rho<0\) has the upstream values of \(\rho=0\).

## Wall loads

Each target triangle receives, at its centroid, the incidence
\(c=|\mathbf b\cdot\mathbf n|\) and

$$\Gamma_w=n_tc_{st}c,\quad q_{w,i}=\Gamma_w(\gamma_i+e\Delta\phi_{\rm sh}/T_t)T_t,\quad
q_{w,e}=2\Gamma_wT_t,\quad q_w=q_{w,i}+q_{w,e}=q_\parallel c. \tag{7}$$

Walls parallel to \(\mathbf B\) receive nothing. Ions carry
\(\gamma_iT_i\) into the sheath and gain the sheath drop; electrons arrive
with \(2T_e\).

## File format

`edge_background [--config FILE]` reads the namelist group
`&edge_background` and writes `output/edge_background.nc` (NetCDF-4) with
MILCA's result provenance ([tooling](tooling.md)). Global attributes
`background_schema = milca-edge-background-v1`, `geometry`, `chart` and
`wall_tags` (`target_low,target_high,wall`).

| variable | dimensions | unit | content |
|---|---|---|---|
| `chart1`, `chart2`, `chart3` | own axis | m or rad | chart coordinates of the grid |
| `x`, `y`, `z` | `chart1,chart2,chart3` | m | Cartesian node position |
| `bx`, `by`, `bz` | same | T | Cartesian field |
| `density`, `temperature` | same | m^-3, eV | \(n\), \(T\) |
| `u_par`, `phi` | same | m/s, V | ion flow along \(\mathbf b\), potential |
| `s_target`, `half_length`, `closed` | same | m, m, 1 | \(s\), \(L\), closed-line flag |
| `wall_vertex` | `xyz,wall_vertex` | m | triangle vertices |
| `wall_triangle` | `corner,wall_triangle` | 1 | vertex indices, 1-based |
| `wall_tag` | `wall_triangle` | 1 | index into `wall_tags` |
| `wall_area`, `wall_normal`, `wall_incidence` | per triangle | m^2, 1, 1 | area, unit normal into the plasma, \(c\) |
| `wall_ion_flux` | per triangle | m^-2 s^-1 | \(\Gamma_w\) |
| `wall_q_total`, `wall_q_ion`, `wall_q_electron` | per triangle | W/m^2 | (7) |
| `kappa0`, `sheath_drop`, `gamma`, `gamma_ion` | scalar | | (2), (3) |

NetCDF stores arrays in C order, so a reader in C or Python sees the
dimensions reversed: `density[chart3][chart2][chart1]`. Indices and tags are
stored as doubles. Slab and cylinder grids with one node along `chart2`
are invariant in that direction; the torus grid includes \(\varphi=0\) and
\(\varphi=2\pi\), the two faces of the limiter.

## Checks

`test_edge_background`: zero sheath current; \(\kappa_0\) against the NRL
numerical form \(3.2\cdot3.44\times10^{11}e^2/(m_e\ln\Lambda)\) per
\({\rm eV}^{7/2}\); the balances (4) to rounding; the conduction limit
\(T_u\to(7q_\parallel L/2\kappa_0)^{2/7}\) and the sheath limit
\(T_t\to T_u\); profile ends; one poloidal turn of a torus field line,
\(\Delta\varphi=2\pi q_sR_0/\sqrt{R_0^2-r^2}\) and length
\(2\pi q_sR_0\sqrt{1+(r/q_sR_0)^2}\); target power of the triangulation
against \(\int q_\parallel c\,dA\).

## Sources

- D. Power, S. Mijin, M. Wigram, F. Militello, R. Kingham, Scaling laws for
  electron kinetic effects in tokamak scrape-off layer plasmas,
  [arXiv:2208.10862](https://arxiv.org/abs/2208.10862) (2023), Eq. (2) and
  \(\gamma_i=2.5\).
- NRL Plasma Formulary (2019), p. 37: \(\tau_e\), \(\kappa_\parallel^e\),
  thermal force.
- B. Zhu et al., Data-driven model for divertor plasma detachment
  prediction, [arXiv:2206.09964](https://arxiv.org/abs/2206.09964) (2022),
  Sec. 6.1: content of the basic two-point model.
