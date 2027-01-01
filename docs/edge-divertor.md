# Divertor geometry and thermal-ion wall loads

Thermal test ions of [edge wall loads](edge-wall-loads.md) in a general
static field with triangulated targets: the field, field lines, open flux
tubes with the B1 background of [edge background](edge-background.md), and
guiding-centre Monte Carlo to the targets. The layer is
`milca_edge_field`, `milca_edge_targets`, `milca_edge_fieldline`,
`milca_edge_background_3d`, `milca_edge_grid_field`, `milca_edge_plates`,
`milca_edge_divertor_coils`, `milca_edge_obj_mesh` (`src/edge/`),
`milca_edge_coil_field`, `milca_edge_gs_field`, `milca_coil_fourier`
(`src/equilibrium/`) and `milca_edge_wall_3d` (`src/continuum/`);
`edge_divertor` runs the cases. The fields are Solov'ev tokamaks with one
or two X-points, optionally shaped by circular divertor coils, free-boundary
Grad–Shafranov tokamaks of `gs_free`, tokamaks from the flux in a G-EQDSK file (`kind = 'geqdsk'`, with
\(B_\varphi=F_{\rm edge}/R\) also inside the plasma and the sign of the flux from the plasma current in the file), and vacuum fields of filament coils.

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

### Divertor coils

Circular coils add vacuum flux to the Solov'ev \(\Psi\) and shape the
divertor: a snowflake (second-order null), a split snowflake (two nearby
first-order nulls), an X-divertor (a second null near the outer target)
and a Super-X (a long outer leg). The plasma is that of X01 (the snowflake
changes \(\delta\) and \(A\), see (15)), the coils are generic positions
below the plasma, and the currents follow from a linear solve. The ASDEX
Upgrade coil geometry is not public and is not used.

A loop of radius \(a\) at height \(b\) carrying \(I\) has, with
\(\rho^2=(R+a)^2+(Z-b)^2\) and \(m=4aR/\rho^2\),

$$A_\varphi=\frac{\mu_0Ia}{4\pi}\int_0^{2\pi}
\frac{\cos\varphi'\,d\varphi'}{\sqrt{R^2+a^2+(Z-b)^2-2aR\cos\varphi'}}. \tag{10}$$

With \(\varphi'=\pi-2\vartheta\), \(\cos\varphi'=2\sin^2\vartheta-1\) and the
root becomes \(\rho\sqrt{1-m\sin^2\vartheta}\):

$$A_\varphi=\frac{\mu_0Ia}{\pi\rho}\int_0^{\pi/2}
\frac{2\sin^2\vartheta-1}{\sqrt{1-m\sin^2\vartheta}}\,d\vartheta, \tag{10a}$$

$$\int_0^{\pi/2}\frac{\sin^2\vartheta\,d\vartheta}{\sqrt{1-m\sin^2\vartheta}}
=\frac{K(m)-E(m)}{m}, \tag{10b}$$

$$\Psi_c=RA_\varphi=\frac{\mu_0I}{2\pi}\,\rho\left[\Big(1-\frac m2\Big)K(m)-E(m)\right], \tag{11}$$

using \(aR/(\rho m)=\rho/4\). The generated leaf `loop_jet` returns
\(g=\Psi_c/(\mu_0Ir_0)\) and its first and second derivatives in
\((x,y)=(R,Z)/r_0\). The total flux is

$$\Psi=\psi_0\Big[\psi(x,y)+\sum_kw_kg(x,y;a_k,b_k)\Big],\qquad
w_k=\frac{\mu_0I_kr_0}{\psi_0}, \tag{12}$$

so that the currents scale with \(\psi_0\) when \(q_{95}\) is set. Since
\(\Delta^*g=0\) off the filament, (1) holds unchanged, and
\(F^2=R_0^2B_0^2-2A\psi_0\Psi/R_0^2\) of the total \(\Psi\) keeps the field an
equilibrium with the same \(p(\Psi)\) and \(F(\Psi)\).

The currents minimise

$$\sum_i W_i^2\,(L_i\psi-t_i)^2+\lambda\sum_kw_k^2 \tag{13}$$

over linear conditions \(L_i\) on the jet of \(\psi\), by the normal
equations. Every shape keeps the primary null \(\mathbf x_s\)
(\(\psi_x=\psi_y=0\)) and puts the points \((1\pm\epsilon,0)\) and
\((1-\delta\epsilon,\kappa\epsilon)\) on the flux of \(\mathbf x_s\) with
\(W=1\). With \(W=10^4\) the shapes add

| shape | conditions |
|---|---|
| snowflake | \(\psi_{xx}=\psi_{xy}=0\) at \(\mathbf x_s\) |
| split | \(\psi_x=\psi_y=0\) at \(\mathbf x_2\) |
| X-divertor | \(\psi_x=\psi_y=0\) at \(\mathbf x_2\), \(\psi_n(\mathbf x_2)=1+\Delta\psi_n\) |
| Super-X | \(\psi(\mathbf p_k)=\psi(\mathbf x_s)\) at points \(\mathbf p_k\) of the outer leg |

with \(\lambda=10^{-6}\), which halves the largest current of the
snowflake at a shape error below \(10^{-2}\) in \(\psi_n\). The Super-X takes
\(\lambda=10^{-8}\): at \(10^{-6}\) the points \(\mathbf p_k\) still lie on the
separatrix flux, but on a branch that is not connected to \(\mathbf x_s\). The magnetic
axis is then the lowest \(\psi\) near the old axis, refined by Newton.

**Null order.** Near a null \(\mathbf x_s\) the flux is
\(\psi-\psi_s=\sum_{j\ge2}P_j\) with homogeneous polynomials \(P_j\) of degree
\(j\) in \(\mathbf r=\mathbf x-\mathbf x_s\). If \(P_{n+1}\) is the first nonzero
one,

$$B_p=\frac{|\nabla\Psi|}{R}\propto r^n, \tag{14}$$

\(n=1\) for an X-point and \(n=2\) for a snowflake, where the Hessian
vanishes.

**Current at the null.** At a snowflake null \(\psi_x=0\) and the Hessian
vanishes, so (1) requires

$$(1-A)x_s^2+A=0,\qquad A=-\frac{x_s^2}{1-x_s^2}. \tag{15}$$

Otherwise the quadratic part \(\tfrac14sr^2\) with \(s=(1-A)x_s^2+A\)
remains. With the cubic \(Cr^3\cos3\theta\), \(\partial_\theta\psi=0\) needs
\(\sin3\theta=0\) and \(\partial_r\psi=\tfrac12sr+3Cr^2\cos3\theta=0\) then gives

$$r=\frac{|s|}{6|C|}, \tag{16}$$

three X-points about an O-point instead of one null. A Solov'ev
snowflake therefore takes \(A\) from (15): the current density vanishes on
the line \(R=x_sR_0\) and reverses inboard of it. The X04 case uses
\(\delta=0.65\), where the null at \(x_s=0.771\) gives \(A=-1.47\) and the
reversed layer \(0.68<x<0.771\) is thinner than at \(\delta=0.33\).

**Connection length.** With \(B_\varphi=F/R\) dominant, \(dl=|F|\,dl_p/|\nabla\Psi|\)
and the length a line on \(\Psi_s+\delta\) spends near the null is

$$L=|F|\frac{dA}{d\Psi}=|F|\int\frac{r\,d\theta}{\partial_r\Psi}, \tag{17}$$

since the area between neighbouring contours is
\(r\,dr\,d\theta=r\,d\Psi\,d\theta/\partial_r\Psi\). With
\(\Psi-\Psi_s=r^{n+1}P(\theta)\) the contour is \(r=(\delta/P)^{1/(n+1)}\) and

$$L=\frac{|F|}{n+1}\,\delta^{-\frac{n-1}{n+1}}\int P(\theta)^{-\frac{2}{n+1}}\,d\theta. \tag{18}$$

For \(n=1\) the integrand \(1/P\) is not integrable at the separatrix
directions \(P=0\), the cut at a finite radius gives \(L\propto\ln(1/\delta)\).
For \(n=2\) it is integrable and \(L=c\,\delta^{-1/3}+O(1)\). A line started a
distance \(d\) outside the separatrix at the midplane has \(\delta\propto d\),
so the ratio of successive differences of \(L\) at \(d,d/2,d/4\) tends to
\(2^{1/3}=1.260\) for the snowflake and to 1 for an X-point.

**X-divertor.** At a target a distance \(s\) from the second null,
\(B_p=|H\mathbf u|s/R+O(s^2)\) with the Hessian \(H\) of \(\Psi\) and the direction
\(\mathbf u\), so the poloidal flux expansion
\((RB_p)_{\rm mid}/(RB_p)_t\) grows as \(1/s\).

**Super-X.** A flux tube has the cross-section \(A_\perp\propto1/B\) and
\(B\simeq|F|/R\), so a strike point at \(R_t\) lowers the parallel heat flux
density by

$$\frac{q_{\parallel t}}{q_{\parallel x}}=\frac{R_x}{R_t} \tag{19}$$

against one at the X-point radius \(R_x\).

### Free-boundary equilibria

The Solov'ev current density of (1) does not vanish outside the separatrix,
so the legs and the private flux region of X04–X06 carry plasma current.
The cases X01-GS, X05-GS and X06-GS use instead the free-boundary
equilibrium of [free-boundary Grad–Shafranov](gs-free-boundary.md),

$$\Delta^*\Psi=\begin{cases}-\mu_0R^2p'-FF' & \Psi>\Psi_b \text{ in the region of the axis},\\
-\mu_0Rj_{\rm coil} & \text{in a coil},\\ 0 & \text{elsewhere},\end{cases} \tag{20}$$

with \(\Psi_b\) the flux of the bounding X-point and the Solov'ev profile
class, constant \(p'=3.4\times10^5\) Pa/(Wb/rad) and \(FF'=1.1\)
T\(^2\)m\(^2\)/(Wb/rad), \(F_{\rm edge}=R_0B_0=4.125\) T m. Inputs are in
`test/edge_divertor_gs/`.

1. Coils: 17 one-turn rectangular coils of 15 cm, each its own circuit with
   limits \(\pm5\) MA: a central solenoid at \(R=0.5\) m, inner, outer and top
   poloidal-field coils, and divertor coils D1–D6 at \(Z=-1.9\) m. The
   positions are generic around a vessel of ASDEX Upgrade size and use no
   device data. The FEM-BEM interface \(\Gamma_c\) is the superellipse
   \((R-1.77)^{10}/0.9^{10}+(Z+0.2)^{10}/1.5^{10}=1\) [m], which encloses
   every wall and excludes every coil.
2. Single null X01-GS: `gs_coil_inverse` with 14 points of the X01 boundary
   on \(\Psi_b\) and \(B_R=B_Z=0\) at \((1.458,-0.987)\) m, regulariser
   \(\lambda=10\), start flux from 1.45 MA on filaments. Result:
   \(I_p=1.48\) MA, \(q_{95}=3.5\), \(\Psi_a-\Psi_b=0.207\) Wb/rad, largest coil
   current 0.99 MA.
3. Shapes, continued from X01-GS in six steps: X05-GS adds \(B_R=B_Z=0\)
   at \((1.74,-1.30)\) m and \(\Psi=\Psi_b-0.002(\Psi_a-\Psi_b)\) there, X06-GS
   puts \((1.80,-1.22)\) and \((2.15,-1.32)\) m on \(\Psi_b\).
4. Field: \(\Psi\) of the mesh file on 5 mm nodes of
   \(0.97\le R\le2.55\) m, \(-1.62\le Z\le1.2\) m (inside \(\Gamma_c\)),
   \(\mathbf B=\nabla\Psi\times\nabla\varphi+F_{\rm edge}\nabla\varphi\), the
   spline of [coil fields](#coil-fields) (`milca_edge_gs_field`). Inside the
   plasma \(F^2=F_{\rm edge}^2+2FF'(\Psi-\Psi_b)\) exceeds \(F_{\rm edge}^2\) by at
   most 2.7 %, so \(B_\varphi\) is low by at most 1.3 % on the axis.

The fits reach the shapes only partly, at large coil currents:

| case | shape reached | largest coil currents |
|---|---|---|
| X05-GS | second null at \((1.732,-1.310)\) m on \(\psi_n=1.005\) (requested 1.002) | OL2, D3, D5 at the 5 MA limit |
| X06-GS | leg points on \(\psi_n-1=1.2\times10^{-2}\), \(2.6\times10^{-3}\) | OL2 \(-4.6\), D5 3.0, D4 2.5 MA |

The single null has 0.3 to 0.8 T poloidal field in the divertor, and the
divertor coils sit 0.4 to 0.9 m from the legs, so a second null or a
displaced leg needs several MA. A snowflake, \(B_R=B_Z=0\) also 3 cm from
the null, is not reached with this coil set: at \(\lambda=10\) the fit leaves
\(B_p\) 3 cm from the null at 0.05 T, the single-null value, and at
\(\lambda=0.5\) the continuation stalls.

### Coil fields

Filament coils are closed polygons; their field and Jacobian are the
closed-form straight-segment Biot–Savart expressions of `milca_coils_3d`.
Coils given as Cartesian Fourier series (the coil files of simsopt,
`CurveXYZFourier`) are sampled at equally spaced parameter values,
rotated about \(z\) through \(2\pi k/N\) for \(N\) field periods and, with
stellarator symmetry, mirrored as \((x,y,z)\mapsto(x',-y',-z')\) of the rotated
point with the current reversed. A file may instead list every coil with
its own current (`expand_coils = .false.`). `tools/simsopt_json_coils.py`
writes such a file from a coil set saved by simsopt as JSON: a
`RotatedCurve` with angle \(\phi\) and flip maps the points \(\mathbf p\) of its
curve to \(R_z(\phi)F\mathbf p\), \(F=\mathrm{diag}(1,-1,-1)\) with flip and the
identity without, and since the map is linear it acts on the Fourier
coefficients of each order. MAKEGRID coil files are read by
`milca_makegrid_circuits`. For tracing, a cubic tensor B-spline of
\((B_R,B_\varphi,B_Z)\) on a grid \((R,\varphi,Z)\) over one field period
replaces the direct sum; its Jacobian is the exact derivative of the spline
(`cyl_to_cart`, whose generator proves that its trace is
\(\nabla\cdot\mathbf B\) in cylindrical form). Coils that pass through the
grid box make the node values near the filaments large; the spline error
decays away from them over a few node spacings, so the node spacing must
be several times smaller than the distance from the coils to the region
traced (`field_grid = .false.` keeps the direct sum).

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

A vessel may also come as a triangle mesh in Wavefront OBJ format
(`wall_obj`). Its triangles are bisected at their longest edge until no
edge exceeds `wall_obj_ds_m`, and every piece is one strip. CAD vessels are
solid sheets of finite thickness, each a closed surface, so the plasma lies
outside all of them: a point is inside the vessel when it is outside every
sheet (even crossing number) and each of eight rays in its poloidal plane,
at multiples of \(45^\circ\) from \(\mathbf e_R\) and cut at the \(z\) axis,
meets a sheet.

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
\((\Phi,\ln n,\ln T,u_\parallel,\rho,L)\) up to the wall without the values behind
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

X04–X06 are the X01 plasma with twelve generic divertor coils at
\((R,Z)\) = (1.05, −1.25), (1.35, −1.50), (1.70, −1.60), (2.05, −1.60),
(2.40, −1.45), (2.60, −1.10), (2.60, −0.70), (1.20, −1.65), (1.55, −1.75),
(1.90, −1.80), (2.25, −1.75), (2.60, −1.50) m, all outside the wall:

| case | shape | plasma | targets |
|---|---|---|---|
| X04 | snowflake at \((1.272,-0.987)\) m | \(\delta=0.65\), \(A=-1.47\) from (15) | floor \(Z=-1.20\) m, lower \(R<1.55\) m and outer, inner wall \(R=1\) m, ceiling \(R<1.6\) m |
| X05 | X-divertor, second null \((1.70,-1.30)\) m on \(\psi_n=1.002\) | X01 | inner floor \(Z=-1.20\) m, outer plate \(Z=-1.33\) m |
| X06 | Super-X, separatrix through \((1.80,-1.20)\), \((1.975,-1.26)\), \((2.15,-1.35)\) m | X01 | inner floor \(Z=-1.30\) m, outer plate from \((2.10,-1.60)\) to \((2.50,-1.20)\) m |

Of the six separatrix branches of X04 two bound the core, one leg runs
to the outer floor, one loops about the coil at (1.35, −1.50) m and
meets the lower floor twice, and two run up the inboard side to the
inner wall at \(Z=-0.73\) m and \(0.64\) m and the ceiling at \(R=1.24\) m.
The X04 coil currents reach 4.4 MA because \(\psi_0=10.8\) Wb/rad of the
reversed-current equilibrium sets their scale in (12). The outer leg of
X06 strikes the outer plate at \(R_t=2.28\) m, so (19) gives
\(q_{\parallel t}/q_{\parallel x}=0.64\). Twelve coils and fewer conditions
leave the currents of X04–X06 underdetermined, and the penalty
\(\lambda|w|^2\) selects the smallest. With only the two outer points
of X06 those currents put the points on a separatrix branch that does not
start at the primary null, so X06 adds a third point between them. A
point higher than \(Z=-1.26\) m again leaves the branch. The inner leg
meets the floor at \(R=1.49\) m, just outside the inner target, so the
inner scrape-off layer loads the floor. Coil evaluation costs 180 ns per coil and
point (Apple M-series), so the twelve coils dominate the field evaluation
and the coarse X04 (`edge_divertor_sf_app`) is labelled slow.

X01-GS, X05-GS and X06-GS are X01, X05 and X06 on the free-boundary
equilibria of (20) (`test/edge_divertor_gs/x0*.nml`), with the background,
source and grid of X01 and the field on 5 mm nodes. Both alternative shapes
run their inner leg almost horizontally at \(Z\approx-1.2\) m, so their inner
target is the vertical wall \(R=1.00\) m between \(Z=-1.05\) m and the floor.
X05-GS has its outer target on the floor \(Z=-1.40\) m for \(R\ge1.45\) m and on
the plate \(R=2.05\) m up to \(Z=-1.00\) m, which the scrape-off layer crosses
beyond the second null. X06-GS keeps the outer plate of X06.

| case | inner | outer | wall | core | Solov'ev version: inner, outer, wall, core |
|---|---|---|---|---|---|
| X01-GS | 34.0 % | 52.4 % | 2.4 % | 10.8 % | X01: 29.7, 57.2, 0, 13.1 % |
| X05-GS | 36.6 % | 2.3 % | 0.3 % | 60.5 % | X05: outer 0.6 %, core 60 % |
| X06-GS | 23.8 % | 37.1 % | 12.0 % | 26.5 % | X06: inner 13.9 %, outer 27.5 %, wall 36.1 %, core 20.0 % |

Shares of the source, \(2\times10^4\) markers, standard errors below 0.4 %,
particle balance \(5\times10^{-17}\). The plasma itself does not change the
loads: X01-GS lies within 5 % of the source of X01 on every surface. The
Super-X changes most. Its outer target, the plate of X06, receives 37 %
instead of 27.5 % and the floor 12 % instead of 36 %: the free-boundary
inner leg reaches the inner target. The
X-divertor keeps 2.3 % on the outer target and 60 % in the core in both
equilibria, so its low outer share does not come from the Solov'ev current.
Both alternative shapes return more ions to the core than the single null.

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

S02 is STAR_Lite design A (Harrer et al. 2026), a quasi-axisymmetric
stellarator with two field periods, \(R_0=0.5\) m, \(B_0=0.0875\) T and
unpaired X-points (\(\iota=0\)) above and below the plasma, whose four
divertor legs cross the vessel. The coils are the four L- and two T-coils
of the simsopt file `STAR_Lite-A.json` with the medium-\(\iota\) currents
(\(-41.08\) and \(-27.74\) kA, coil set 1), listed one by one; the field is
the spline on 5 mm nodes. The vessel is the origami vessel of the paper
(`sheetmetal_chamber.obj`, Zenodo record 10.5281/zenodo.19056414), split
into strips of at most 2 cm. Hydrogen ions, \(n_{\rm sep}=2\times10^{17}\)
m\(^{-3}\), \(q_{\rm sep}=10^5\) W/m\(^2\), \(\lambda_n=\lambda_q=1\) cm, \(\rho_b=2\) cm,
\(\delta_{\rm core}=1\) cm, background grid \(67\times36\times73\) nodes per
period, \(l_{\max}=150\) m, \(10^5\) markers, 490 s on 26 threads.

The magnetic axis has \(\iota_0=0.237\). The target-to-target connection
length \(L_C=L_++L_-\) on the open nodes reaches 43.8 m next to the X-point
manifolds, and four bands of 10 to 40 m follow the legs to the vessel;
10 to 43 % of the open nodes of the planes \(\varphi=0^\circ,30^\circ,60^\circ,90^\circ\)
have \(L_C<1\) m. The paper reports \(L_C\) of tens of metres on the legs,
above 50 m only in a tiny region, and drops below 1 m (0.36 m on its
example line) where the vessel shadows the legs. The strike pattern
against the paper, with \(\theta\) the geometric poloidal angle about the
magnetic axis and \(\varphi\) in the first half period:

| leg | ion flux above 10 % of the band maximum, MILCA | heat-flux stripes, paper Fig. 7(b) (read by eye, \(\pm2^\circ\)) | \(\theta\) of the largest \(L_C\) minus the paper's leg intersection, mean and rms |
|---|---|---|---|
| upper outboard | \(\varphi=2\)–\(40^\circ\) | 0–38° | \(-10^\circ\) (outside the \(\pm12^\circ\) window at 55 of 105 points) |
| upper inboard | 14–32°, 60–68° | 18–30°, 62–68° | \(-3.7^\circ\), \(6.5^\circ\) |
| lower outboard | 58–80° | 48–57°, 62–68° | \(0.0^\circ\), \(3.6^\circ\) |
| lower inboard | 60–76° | 62–80° | \(+1.5^\circ\), \(1.7^\circ\) |

The leg intersections are the medium-\(\iota\) dashed lines of Fig. 7(b),
digitised with `tools/figure_data` (\(\sigma_\theta\le0.6^\circ\)). The stripes are
toroidally interrupted as in the paper, because the vessel shadows the
legs elsewhere, and they sit on the same legs and toroidal ranges within
a few degrees. The ion flux of the upper legs lies 5 to 15° below the
paper's lines, that of the lower legs on them, and the band of long \(L_C\)
of the upper outboard leg lies about 10° below its line. The paper's heat
flux comes from anisotropic heat diffusion without drifts (EMC3-Lite), so
the shapes of the stripes are not expected to agree. The vessel takes
\(77.0\pm0.1\) % of the source and the core boundary 23.0 %, at 75.9 eV per
ion.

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
- `obj`: an OBJ hollow box (outer and inner cube as one solid sheet,
  quads in `v/vt/vn` form) refined to edges of at most 0.3 m keeps its
  area 39.36 m\(^2\) and closure \(|\sum\mathbf n\,dA|<10^{-15}\); the cavity is
  inside, the sheet, the outside and the side towards the axis are not;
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
- `star_lite`: the six STAR_Lite coils converted from simsopt JSON obey
  field-period and stellarator symmetry to \(4\times10^{-15}\); the magnetic
  axis and the upper X-point at \(\varphi=0\) and \(90^\circ\) agree with the
  simsopt design curves of the same file to \(2\times10^{-5}\) m, the X-point
  map has trace 2.99 (hyperbolic) and \(\iota_0=0.237\) against 0.23 of
  simsopt;
- (slow) `star_lite_grid`: the spline on 5 mm nodes against the direct
  field at 9000 points inside the vessel: field \(2.5\times10^{-6}\),
  Jacobian \(7\times10^{-5}\) (1 cm nodes: \(6\times10^{-4}\) and \(1.4\times10^{-2}\));
- (slow) `w7x_iota`: \(\iota_0=0.857\) on the axis at \(R=5.949\) m and
  \(\iota=0.977\) on the last surface scanned inside the 5/5 islands.
  Published vacuum values of the standard configuration are 0.85 to 0.87
  on the axis and about 0.97 at the last closed surface (see Sources).

`test_edge_divertor_shapes`:

- `loop`: `loop_jet` against the on-axis field
  \(\mu_0Ia^2/2(a^2+\Delta z^2)^{3/2}\) at \(R=10^{-3}a\) to \(7.5\times10^{-7}\)
  (the off-axis correction is \(O(10^{-6})\)), against the dipole
  \(\Psi\to\mu_0Ia^2R^2/4r^3\) with an error falling by 4.01 per doubling of
  \(r\), and \(\Delta^*g=0\), field and Jacobian against a 4096-gon
  Biot–Savart field at 12 points to \(2.2\times10^{-12}\). FortSym does not
  prove \(\Delta^*g=0\) symbolically, so this numerical check stands in
  for it;
- `snowflake`: first and second derivatives below \(5\times10^{-12}\) at the
  null; \(d\ln B_p/d\ln r=2.001\) at 1.4 mm (single null: 1.007), (14);
  connection-length difference ratios 1.278, 1.275, 1.272 at
  \(d=10^{-3}r_0/2^k\), approaching \(2^{1/3}=1.260\) of (18), against
  1.013, 1.008, 1.004 for the single null;
- `split`: both nulls 3 cm apart to \(10^{-10}\) in 72 directions; both
  are X-points in 61, and among those the second null lies in the private
  flux region (\(\psi_n=0.99988\)) or in the scrape-off layer
  (\(\psi_n=1.00006\)); in the others the current gradient of (15) makes
  it an O-point;
- `xdivertor`: the target null of X05 to \(1.5\times10^{-12}\) on the
  requested flux to \(10^{-6}\), and \(B_p(2s)/B_p(s)=1.976\) at
  \(s=1.65\) mm, approaching 2;
- `superx`: the leg points of X06 on the separatrix to \(10^{-11}\), the
  line at \(\psi_n=1+10^{-4}\) from the outer midplane passes them at
  0.5, 0.9 and 0.6 mm, and the strike radius on the outer plate is
  \(R_t=2.28\) m.

`test_edge_divertor_gs` (on the equilibria of `edge_divertor_gs_equilibrium_*`,
all labelled slow):

- `xdivertor`: the second null of X05-GS at \((1.732,-1.310)\) m, within 2 cm
  of the requested point, on \(\psi_n=1.0051\) in the scrape-off layer
  (below \(1+5\Delta\psi_n\)); \(B_p(2s)/B_p(s)=1.92\) at \(s=1\) cm towards the
  primary X-point, flux flaring \(\propto1/s\);
- `superx`: the leg points of X06-GS at \(\psi_n-1=1.2\times10^{-2}\) and
  \(2.6\times10^{-3}\), the line on \(\psi_n=1+10^{-3}\) from the outer midplane
  passes them at 4.1 and 0.4 mm, strike radius at \(Z=-1.40\) m
  \(R_t=2.334\) m, \(R_x/R_t=0.625\) in (19).

`edge_divertor_gs_loads` runs X01-GS, X05-GS and X06-GS with \(2\times10^3\)
markers and the field on 1 cm nodes and requires particle balance to
\(10^{-12}\), inner and outer targets of X06-GS above 5 % of the source and
its outer target above its inner, and the inner target of X05-GS above 5 %.

`edge_divertor_sn_app` runs a coarse X01, `edge_divertor_w7x_app` (slow) a
coarse S01 and `edge_divertor_star_lite_app` (slow) a coarse S02. OpenMP over nodes and markers:
the coarse X01 takes 20.3 s on 1 thread, 5.9 s on 4 and 2.0 s on 16
(Apple M-series, mixed cores).

Open: a self-consistent background, a Solov'ev scrape-off layer that
carries current (a vacuum divertor region needs a free-boundary
equilibrium), wall loads of X04–X06 at full resolution, and the resolution of the spline across the strike points, where
the target width is a few node spacings.

## Sources

- A. J. Cerfon and J. P. Freidberg, Phys. Plasmas 17, 032502 (2010),
  doi:10.1063/1.3328818: particular and homogeneous solutions, shape
  curvatures, X-point positions. The odd basis (3) is checked by the
  generator, not copied from the paper.
- Loop flux (11): derived above from the Biot–Savart vector potential
  and checked against a polygon Biot–Savart field.
- Null order (14), split null (16), connection length (17)–(18) and
  the Super-X ratio (19): derived above.
- P. Helander and D. J. Sigmar, Collisional Transport in Magnetized
  Plasmas (Cambridge, 2002), Eq. (6.24): guiding-centre equations.
- simsopt (https://github.com/hiddenSymmetries/simsopt, MIT, commit
  05258a65d5673ae66475fa7eef951bca0e6d123b): W7-X coil file
  `src/simsopt/configs/W7-X.dat`, fetched with its SHA-256 by
  `tools/fetch_coil_data.sh` into `MILCA_COIL_DATA_DIR` (default
  `~/.cache/milca/coil-data`) and not part of MILCA; its
  standard-configuration currents (equal non-planar, zero
  planar) and the symmetry expansion of `coils_via_symmetries`.
- G. F. Harrer, A. Giuliani, M. Padidar, R. Davies, S. Naik and C. Lowe,
  J. Plasma Phys. 92, E124 (2026), doi:10.1017/S0022377826102128 (CC BY
  4.0): STAR_Lite design A, its three current sets, Figs. 7(b) and 8 of
  the strike pattern and connection lengths on the origami vessel.
- simsopt `src/simsopt/configs/STAR_Lite-A.json` (MIT, commit above) and
  `zoo.py` (which coil set is low, medium and high \(\iota\), \(\iota_0\)), and
  `RotatedCurve` and `CurveXYZFourier` in `src/simsopt/geo/` for the
  conversion; the JSON file and the origami vessel `sheetmetal_chamber.obj`
  of the data set of the paper (Zenodo 10.5281/zenodo.19056414, CC BY 4.0,
  read as one member of its archive by `tools/zip_member.py`) are fetched
  with their SHA-256 by `tools/fetch_coil_data.sh` and not part of MILCA.
- W7-X rotational transform of the standard configuration: T. Andreeva
  et al., Nucl. Fusion 62 (2022), configuration table (\(\iota_0=0.853\) to
  0.864 with planar trim currents, \(\iota_b=0.984\)); S. Lazerson et al.,
  Nucl. Fusion (2019), on the tuning of the rotational transform; and the
  free-boundary PIES study (2010), vacuum \(\iota_0=0.87\).
- B1, sheath and collision operator: [edge background](edge-background.md)
  and [edge wall loads](edge-wall-loads.md).
