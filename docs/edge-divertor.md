# Divertor geometry and thermal-ion wall loads

Thermal test ions of [edge wall loads](edge-wall-loads.md) in a general
static field with triangulated targets: the field, field lines, open flux
tubes with the B1 background of [edge background](edge-background.md), and
guiding-centre Monte Carlo to the targets. The layer is
`milca_edge_field`, `milca_edge_targets`, `milca_edge_fieldline`,
`milca_edge_background_3d`, `milca_edge_grid_field`, `milca_edge_plates`
(`src/edge/`), `milca_edge_coil_field`, `milca_coil_fourier`
(`src/equilibrium/`) and `milca_edge_wall_3d` (`src/continuum/`);
`edge_divertor` runs the cases. The fields are Solov'ev tokamaks with one
or two X-points and vacuum fields of filament coils.

## Field

A field supplies \(\mathbf B(\mathbf x)\) and its Jacobian
\(J_{ci}=\partial B_c/\partial x_i\) at Cartesian \(\mathbf x\), and its number of
field periods (0 for axisymmetry).

### Solov'ev equilibria with X-points

With \(x=R/R_0\), \(y=Z/R_0\) and \(\Psi=\psi_0\psi(x,y)\) [Wb/rad], the
Grad–Shafranov equation \(\Delta^*\Psi=-\mu_0R^2p'-FF'\) with constant
\(p'\), \(FF'\) reads

$$\psi_{xx}-\frac{\psi_x}{x}+\psi_{yy}=(1-A)x^2+A, \tag{1}$$

so that

$$\mu_0\frac{dp}{d\Psi}=-\frac{(1-A)\psi_0}{R_0^4},\qquad
F^2=R_0^2B_0^2-\frac{2A\psi_0}{R_0^2}\Psi. \tag{2}$$

The solution is the particular solution and twelve homogeneous solutions
of Cerfon and Freidberg (2010): the seven even in \(y\) of their Eq. (8) and
the five odd ones

$$y,\quad yx^2,\quad y^3-3yx^2\ln x,\quad 3yx^4-4y^3x^2,\quad
8y^5-45yx^4-80y^3x^2\ln x+60yx^4\ln x. \tag{3}$$

`gen_cerfon_freidberg` proves that each homogeneous solution solves (1)
with zero right-hand side. The twelve coefficients follow from linear
conditions on the boundary \(\psi=0\), with \(\epsilon\), \(\kappa\), \(\delta\) the
inverse aspect ratio, elongation and triangularity and the curvatures
\(N_{1,2,3}\) of Cerfon and Freidberg (2010), Eq. (11):

| point | conditions |
|---|---|
| \((1\pm\epsilon,0)\) | \(\psi=0\), \(\psi_y=0\), \(\psi_{yy}+N_{1,2}\psi_x=0\) |
| lower X-point \(\mathbf x_l\) | \(\psi=\psi_x=\psi_y=0\) |
| single null: \((1-\delta\epsilon,\kappa\epsilon)\) | \(\psi=0\), \(\psi_x=0\), \(\psi_{xx}+N_3\psi_y=0\) |
| double null: upper X-point \(\mathbf x_u\) | \(\psi=\psi_{\rm up}\), \(\psi_x=\psi_y=0\) |

\(\psi_{\rm up}=0\) gives a connected double null, \(\psi_{\rm up}>0\) a
disconnected one whose upper separatrix lies outside the lower one. The
X-points default to \((1-1.1\delta\epsilon,\mp1.1\kappa\epsilon)\). \(\psi_0\)
is scaled until the safety factor at \(\psi_n=0.95\) takes the requested
\(q_{95}\); for \(A=0\), \(q\propto1/\psi_0\) exactly.

The field \(\mathbf B=\nabla\Psi\times\nabla\varphi+F\nabla\varphi\) and its
Jacobian follow from the jet \((\Psi,\Psi_R,\Psi_Z,\Psi_{RR},\Psi_{RZ},\Psi_{ZZ})\)
in the generated leaf `solovev_cart`, whose generator proves
\(\nabla\cdot\mathbf B=0\) and

$$(\nabla\times\mathbf B)\cdot\mathbf e_\varphi=-\frac{\Delta^*\Psi}{R},\qquad
(\nabla\times\mathbf B)\cdot\mathbf e_R=-F'\frac{\Psi_Z}{R}. \tag{4}$$

The current density of (1) does not vanish outside the separatrix, so the
scrape-off layer and the divertor legs carry current; their flux
expansion therefore differs from a vacuum divertor region.

The safety factor on a surface is, with the polar angle \(\theta\) and
distance \(\rho\) about the magnetic axis,

$$q=\frac{|F|}{2\pi}\oint\frac{dl}{R|\nabla\Psi|}
=\frac{|F|}{2\pi}\int_0^{2\pi}\frac{\rho\,d\theta}{R\,\partial_\rho\Psi}, \tag{5}$$

since the area between neighbouring contours is
\(dl\,d\Psi/|\nabla\Psi|=\rho\,d\rho\,d\theta\); the trapezoidal rule in
\(\theta\) converges spectrally.

### Coil fields

Filament coils are closed polygons; their field and Jacobian are the
closed-form straight-segment Biot–Savart expressions of `milca_coils_3d`.
Coils given as Cartesian Fourier series (the coil files of simsopt,
`CurveXYZFourier`) are sampled at equally spaced parameter values,
rotated about \(z\) through \(2\pi k/N\) for \(N\) field periods and, with
stellarator symmetry, mirrored as \((x,y,z)\mapsto(x',-y',-z')\) of the rotated
point with the current reversed. MAKEGRID coil files are read by
`milca_makegrid_circuits`. For tracing, a cubic tensor B-spline of
\((B_R,B_\varphi,B_Z)\) on a grid \((R,\varphi,Z)\) over one field period
replaces the direct sum; its Jacobian is the exact derivative of the spline
(`cyl_to_cart`, whose generator proves that its trace is
\(\nabla\cdot\mathbf B\) in cylindrical form).

The magnetic axis is the fixed point of the map over one field period,
found by Newton with a Jacobian \(M\) from centred differences, and

$$\cos\frac{2\pi\iota_0}{N}=\tfrac12\operatorname{tr}M \tag{5a}$$

for \(0<\iota_0/N<1/2\). Off the axis, \(\iota\) is \(N/2\pi\) times the mean
advance of the polar angle about the axis between successive crossings of
the section. Island O-points are fixed points of the map over as many
periods as the island chain needs to close.

## Targets

Surfaces are triangle meshes with a tag per triangle (wall, inner target,
...). A closed polygon in \((R,Z)\) revolved about the \(z\) axis gives an
axisymmetric wall; each polygon segment is a strip, and target segments
are split into strips of at most `target_ds_m`, so that toroidally summed
profiles follow from strip sums. A segment meets the mesh where its chord
meets a triangle (Möller–Trumbore test), found through a uniform grid
of cells; inside points have an odd number of crossings along a ray.

A model plate follows an island: in each plane \(\varphi\) of its range the
plate is the straight segment perpendicular to the direction \(\mathbf e\) from
the magnetic axis to the island O-point, centred a distance \(d\) beyond
the O-point, of half width \(w\). Axis and O-point lines are traced from
\(\varphi=0\). With stellarator symmetry the mirror image is added, and
the plates repeat in every field period. Every quad between neighbouring
planes and across the plate is one strip.

## Field lines

With the toroidal angle as parameter (\(B_\varphi\) of one sign along the
line),

$$\frac{dR}{d\varphi}=\frac{RB_R}{B_\varphi},\qquad
\frac{dZ}{d\varphi}=\frac{RB_Z}{B_\varphi},\qquad
\frac{dl}{d\varphi}=\frac{R|\mathbf B|}{|B_\varphi|}, \tag{6}$$

integrated by classical RK4 in steps \(\Delta\varphi\) (`fieldline_phi`). A
line ends where the chord of a step meets the mesh; the arc length there
is interpolated linearly within the step.

## Open flux tubes and the B1 background

On the nodes of a grid \((R,\varphi,Z)\) over one field period every line
inside the wall is followed along \(+\mathbf b\) and \(-\mathbf b\). A line that
reaches the mesh both ways within \(l_{\max}\) is open, with the target
distances \(L_+\), \(L_-\) and the half length

$$L=\tfrac12(L_++L_-),\qquad s=\min(L_+,L_-). \tag{7}$$

Its stagnation point is the arc-length midpoint. Its label \(\rho\) is the
distance, in the poloidal plane of the midpoint, from the midpoint to the
boundary of the closed region, represented by the midpoints between
neighbouring closed and open nodes of the nearest grid plane. A closed
node gets \(-\rho\), its distance to that boundary, and the upstream state
of \(\rho=0\) with the half length \(l_{\rm closed}\). The B1 two-point state of
[edge background](edge-background.md), Eqs. (1)–(6), with \(\rho\), \(L\) and
\(s\) gives \((\Phi,n,T,u_\parallel)\); the flow points to the nearer target.
Target distances below 1 mm are raised to 1 mm. Nodes outside the wall
take the mean of their assigned neighbours, front by front, so that a cubic
tensor B-spline in \((R,\varphi,Z)\), periodic in \(\varphi\), interpolates
\((\Phi,n,T,u_\parallel,\rho,L)\) up to the wall without the values behind
it. For axisymmetric fields one plane is traced and copied.

In this tokamak the label is the distance of the stagnation point outside
the separatrix, which for up-down symmetric legs lies near the outer
midplane; it reduces to the B1 torus label \(r-r_{\rm lcfs}\) of a circular
torus.

## Monte Carlo

The guiding-centre equations of [edge wall loads](edge-wall-loads.md),
Eq. (11), in Cartesian coordinates for any static field:

$$\nabla|B|=J^{\mathsf T}\mathbf b,\qquad
\nabla\times\mathbf b=\frac{\nabla\times\mathbf B+\mathbf b\times\nabla|B|}{|B|},\qquad
\mathbf B^*=\mathbf B+\frac{mu}{Ze}\nabla\times\mathbf b, \tag{8}$$

$$\dot{\mathbf X}=\frac{u\mathbf B^*+\mathbf E\times\mathbf b+(\mu/Ze)\,\mathbf b\times\nabla|B|}{B^*_\parallel},\qquad
m\dot u=\frac{(Ze\mathbf E-\mu\nabla|B|)\cdot\mathbf B^*}{B^*_\parallel}, \tag{9}$$

with \(\mathbf E=-\nabla\Phi\) from the spline. `gen_edge_divertor` proves
that (9) conserves \(mu^2/2+\mu|B|+Ze\Phi\) for any \(J\) and emits the leaf
`gc_cart`. Steps are classical RK4 at fixed \(\mu\), followed by the
collision kicks in the frame of the background flow as in the torus. The
time step is \(c\min(\ell/v,\Delta t_c)\) with the transit length \(\ell\)
(`step_length_m`) and the collision step \(\Delta t_c\).

Test ions are born per volume at the rate \(S_0n_u(\rho)/n_{\rm sep}\) on open
lines with \(0\le\rho\le\rho_b\) inside the wall: uniform draws in the grid
box are accepted with probability \(n_u(\rho)/n_{\rm sep}\), and the source
rate is \(S_0V_{\rm box}\) times the accepted fraction, with its binomial
error. A marker ends where its chord meets a triangle, on the core
boundary \(\rho<-\delta_{\rm core}\), or at \(t_{\max}\) (confined), and carries
its energy against the grounded wall. Flux densities are per strip; the
standard errors exclude the error of the source rate.

The B1 fluid reference per strip uses the label and the lengths of the line
through the strip midpoint 1 mm in front of the wall, traced as above:
\(\Gamma=n_tc_{st}c\) and \(q_i=\Gamma(\gamma_i+e\Delta\phi_{\rm sh}/T)T_t\), with
the incidence \(c=|\mathbf b\cdot\mathbf n|\) (edge background, Eq. (7)).

## Cases

X01–X03: \(R_0=1.65\) m, \(\epsilon=0.32\), \(\kappa=1.7\), \(\delta=0.33\),
\(A=0\), \(B_0=2.5\) T (ion \(\nabla B\) drift upward), \(q_{95}=4\), a flat
floor at \(Z=-1.10\) m (11 cm below the lower X-point) with inner and outer
targets, and for the double nulls a ceiling at \(Z=1.10\) m; deuterium,
\(n_{\rm sep}=10^{19}\) m\(^{-3}\), \(q_{\rm sep}=10^8\) W/m\(^2\),
\(\lambda_n=\lambda_q=1\) cm, \(\rho_b=5\) cm, \(\delta_{\rm core}=2\) cm,
\(2\times10^4\) markers, grid \(136\times221\) nodes over the wall box. With
\(\lambda_n>1.5\lambda_q\) the conduction-limited B1 target density grows
without bound in the far scrape-off layer, so the cases keep
\(\lambda_n=\lambda_q\).

| case | null | inner low | outer low | inner up | outer up | core |
|---|---|---|---|---|---|---|
| X01 | single | 29.7 % | 57.2 % | | | 13.1 % |
| X02 | connected double | 15.4 % | 37.6 % | 16.6 % | 24.0 % | 6.2 % |
| X03 | disconnected, gap 2.4 mm | 17.7 % | 43.0 % | 11.6 % | 19.4 % | 8.0 % |

Shares of the source, standard errors below 0.4 %. In the connected
double null the outer lower target receives 1.6 times the outer upper one,
an asymmetry from the drifts alone. The target profiles of the Monte Carlo
particle flux follow the shape of the B1 fluid ion flux, and the outer
profiles are broader on their outer flank. The energy per ion on the
targets lies within 6 % of the fluid \((\gamma_i+e\Delta\phi_{\rm sh}/T)T_t=772\)
eV near the strike points. Without the core offset (\(\delta_{\rm core}=0\),
coarse grid) the core boundary takes 74 % in X01, as in the torus
([edge wall loads](edge-wall-loads.md), Core boundary).

S01 is the W7-X standard configuration in vacuum: the simsopt coils with
equal non-planar currents and zero planar currents, scaled to
\(|B|=2.52\) T on the axis at \(\varphi=0\), the field spline above, and model
plates. The device targets and wall are not public, so the plates are
model surfaces and not the W7-X divertor: in \(-20^\circ\le\varphi\le20^\circ\)
of every period a plate of half width 25 cm passes through the O-point of
the 5/5 island at the upper tip of the bean-shaped section (\(R=5.645\) m,
\(Z=0.924\) m at \(\varphi=0\)), with its stellarator image below; the wall is a
revolved rectangle \(4.6\le R\le6.6\) m, \(|Z|\le1.35\) m. The plasma
parameters are those of X01 with \(q_{\rm sep}=3\times10^7\) W/m\(^2\), the
background grid has \(81\times24\times109\) nodes per period, \(l_{\max}=600\)
m, \(2\times10^4\) markers.

| | plates | wall | core | other |
|---|---|---|---|---|
| S01 | 3.7 % | 23.2 % | 73.1 % | 0.07 % |

The plates take 336 eV per ion. Lines through the cut islands reach the
plates after 30 to 100 m, shorter than the 300 to 500 m published for
the device targets, because the model plates cut every island at its
O-point over 40° of each period. The islands are closed in the grid
labels, so ions that reach an island interior count as core losses.

## Checks

`test_edge_divertor`:

- `solovev`: the shape conditions of single, connected and disconnected
  double null to \(10^{-14}\); Newton finds the X-point from a 4 cm offset
  to \(10^{-12}\); the connected double null has zero odd coefficients;
  \(\nabla\cdot\mathbf B\) below \(10^{-12}\|J\|\), the toroidal current of (4)
  against \(-\psi_0x^2/R_0^2\) to \(10^{-12}\), and \(J\) against centred
  differences at 40 points;
- `q95`: (5) against the toroidal angle of one poloidal turn of a traced
  line on \(\psi_n=0.95\), relative difference \(4\times10^{-10}\); \(\Psi\) along
  20 toroidal turns constant to \(1.4\times10^{-13}|\Psi_{\rm axis}|\);
- `torus`: in the B1 torus of [edge background](edge-background.md) the
  traced connection length to a poloidal limiter plate against the B1
  field-line quadrature to \(2\times10^{-12}\), and one poloidal turn against
  \(\Delta\varphi=2\pi qR_0/\sqrt{R_0^2-r^2}\) to \(2\times10^{-12}\);
- `gc`: `gc_cart` against the toroidal leaf `torus_gc_e` with an electric
  field at 20 points (the torus Jacobian by centred differences);
- `mesh`: area, inside test and segment hit of a closed cube;
- `balance`: every marker ends once; without collisions the energy at the
  ends equals the birth energy to \(10^{-6}\).

`test_edge_coils` (the W7-X checks fetch the coil file first and skip
when it cannot be fetched):

- `loop`: a 4096-gon of the same area per angle against the
  elliptic-integral field of a circular filament at 12 off-axis points,
  largest relative error \(5.6\times10^{-14}\);
- `wire`: a long rectangle against the angle form
  \(\mu_0I(\cos\theta_1-\cos\theta_2)/4\pi h\) of its sides to \(10^{-12}\),
  and the infinite-wire limit;
- `symmetry`: for the 70 W7-X coils, \(\nabla\cdot\mathbf B\) and
  \(\nabla\times\mathbf B\) of the exact Jacobian below \(7\times10^{-15}\|J\|\),
  periodicity in \(2\pi/5\) and \(\mathbf B(R,-\varphi,-Z)=(-B_R,B_\varphi,B_Z)\) to
  \(10^{-14}\);
- (slow) `grid`: the spline on \(97\times72\times117\) nodes per period
  (2.5 cm, 1°) against the direct field inside the plasma: field
  \(1.4\times10^{-5}\), Jacobian \(9\times10^{-4}\), divergence \(5\times10^{-4}\)
  relative to \(\|J\|\);
- (slow) `w7x_iota`: \(\iota_0=0.857\) on the axis at \(R=5.949\) m and
  \(\iota=0.977\) on the last surface scanned inside the 5/5 islands.
  Published vacuum values of the standard configuration are 0.85 to 0.87
  on the axis and about 0.97 at the last closed surface (see Sources).

`edge_divertor_sn_app` runs a coarse X01, `edge_divertor_w7x_app` (slow) a
coarse S01. OpenMP over nodes and markers:
the coarse X01 takes 20.3 s on 1 thread, 5.9 s on 4 and 2.0 s on 16
(Apple M-series, mixed cores).

Open: a self-consistent background, a vacuum divertor region (coil
fields), and the resolution of the spline across the strike points, where
the target width is a few node spacings.

## Sources

- A. J. Cerfon and J. P. Freidberg, Phys. Plasmas 17, 032502 (2010),
  doi:10.1063/1.3328818: particular and homogeneous solutions, shape
  curvatures, X-point positions. The odd basis (3) is checked by the
  generator, not copied from the paper.
- P. Helander and D. J. Sigmar, Collisional Transport in Magnetized
  Plasmas (Cambridge, 2002), Eq. (6.24): guiding-centre equations.
- simsopt (https://github.com/hiddenSymmetries/simsopt, MIT, commit
  05258a65d5673ae66475fa7eef951bca0e6d123b): W7-X coil file
  `src/simsopt/configs/W7-X.dat`, fetched with its SHA-256 by
  `tools/fetch_coil_data.sh` into `MILCA_COIL_DATA_DIR` (default
  `~/.cache/milca/coil-data`) and not part of MILCA; its
  standard-configuration currents (equal non-planar, zero
  planar) and the symmetry expansion of `coils_via_symmetries`.
- W7-X rotational transform of the standard configuration: T. Andreeva
  et al., Nucl. Fusion 62 (2022), configuration table (\(\iota_0=0.853\) to
  0.864 with planar trim currents, \(\iota_b=0.984\)); S. Lazerson et al.,
  Nucl. Fusion (2019), on the tuning of the rotational transform; and the
  free-boundary PIES study (2010), vacuum \(\iota_0=0.87\).
- B1, sheath and collision operator: [edge background](edge-background.md)
  and [edge wall loads](edge-wall-loads.md).
