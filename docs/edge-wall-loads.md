# Thermal test ions and wall loads

Reference cases for collisional losses of thermal ions to walls and the energy
they deposit, computed twice in MILCA: as a steady continuum solution
(`milca_edge_wall_slab`) and by Monte Carlo along guiding-centre
characteristics (`milca_edge_wall_mc`). In a torus with a limiter, drifts and
mirror trapping enter, and Monte Carlo along guiding-centre orbits
(`milca_edge_wall_torus`) is checked against limits. `edge_wall_losses` runs
the benchmark cases; the floating sheath and the B1 background are in
[edge background](edge-background.md), divertor geometries in
[edge divertor](edge-divertor.md).

## Model

Test ions of the background species (mass \(m\), charge \(e\)) are born
uniformly in \(-l<z<l\) at the rate \(S\) per volume with the background
Maxwellian \(F\) (density \(n\), temperature \(T\)), move along
\(\mathbf B=B\mathbf e_z\), collide with the Maxwellian background and are
absorbed at \(z=\mp l\):

$$v\xi\,\partial_zf=C[f]+S\,F/n,\qquad f(\mp l,v,\pm\xi>0)=0. \tag{1}$$

\(C\) is the test-particle Landau operator on a Maxwellian of the same
temperature (Helander and Sigmar 2002, Ch. 3), \(x=v/v_t\), \(v_t=\sqrt{2T/m}\):

$$C[f]=\frac{\nu_D}{2}\partial_\xi(1-\xi^2)\partial_\xi f
+\frac{1}{v^2}\partial_v\Bigl[v^2K F\partial_v\frac fF\Bigr],\quad
\nu_D=\hat\nu\frac{{\rm erf}\,x-G(x)}{x^3},\quad K=\hat\nu v_t^2\frac{G(x)}{x}, \tag{2}$$

with the Chandrasekhar function \(G\) and
\(\hat\nu=ne^4\ln\Lambda/(4\pi\varepsilon_0^2m^2v_t^3)\). The collisionality is
\(\nu_*=2l/\lambda\), \(\lambda=v_t/\hat\nu\).

Observables, with the inventory \(N\), the outflow \(\Gamma\) and the energy
outflow \(Q\) per wall area:

$$\tau=\frac{N}{2lS},\qquad \varepsilon=\frac{Q}{\Gamma T},\qquad q_w=Sl\,\varepsilon T. \tag{3}$$

In steady state \(\Gamma=Sl\) per wall, \(\tau\) is the mean time from birth to
loss and \(\varepsilon T\) the mean energy of a lost ion.

## Continuum

\(f=Fh\), continuous Galerkin elements in \(x\) (the speed basis and the
Galerkin blocks of `milca_dk_collop`), Gauss–Legendre ordinates in \(\xi\).
With the even and odd pitch parts \(e,o\) of \(h\), (1) becomes

$$Ve'=To,\qquad Vo'=Se+R, \tag{4}$$

where \(S\) and \(T\) are the even and odd collision blocks, \(V\) the streaming
block and \(R\) the source. Its solution is exact in \(z\):

$$e=az^2\mathbf 1+w+c_0\mathbf1+\sum_k\alpha_k\bigl(e^{\lambda_k(z-l)}+e^{-\lambda_k(z+l)}\bigr)\hat e_k,
\qquad (-S)\hat e_k=\lambda_k^2(-VT^{-1}V)\hat e_k. \tag{5}$$

The Maxwellian \(\mathbf1\) spans the null space of \(S\); \(a\) and \(w\) are the
diffusive particular solution, and the absorbing conditions fix
\(c_0,\alpha_k\). The modes span about 17 decades of \(\lambda_k\) (slow ions at
high Legendre degree), so they are computed from the reciprocal pencil on
the complement of \(\mathbf1\), which keeps the slowly decaying modes accurate;
rates beyond \(10^6\) times the slowest are capped, which changes the
observables below the resolution error. The outflow equals the source to
\(10^{-12}\).

The same discretization gives the diffusive coefficient
\(D=-\langle v\xi\,C^{-1}(v\xi F)\rangle/n\).

## Monte Carlo

Per marker, in units \(v_t/\hat\nu\), \(1/\hat\nu\) and \(T\): exact streaming
over a step, then the kick of the velocity by drag and random steps along and across it,
[Eqs. (1) and (2) of the orbits in the whole device](wall-loads.md#collisions), the only
collision operator of the test particles in MILCA. With \(\nu_D\) and \(K\) of (2) the step is

$$\Delta t=c\min\Bigl(\frac1{\hat\nu},\frac1{\nu_D},\frac{v^2}{K}\Bigr). \tag{6}$$

The generator proves that \(e^{-x^2}\) is stationary. The scheme is first order
in \(c\); runs at \(c\) and \(c/2\) are extrapolated linearly.

A sheath with the drop \(\phi T/e\) (argument `phi`) reflects markers with \(x^2\xi^2<\phi\), as in the
[drift kinetics along open lines](edge-line-kinetics.md).

## Limits

- collisionless, \(\nu_*\to0\): \(\varepsilon\to3/2\), every ion leaves with its
  birth energy;
- diffusive, \(\nu_*\to\infty\): \(\tau\to l^2/(3D)\) with a correction of first
  order in \(1/\nu_*\) from the extrapolation length at each wall. The mean
  free path grows as \(x^4\), so this limit is reached only for
  \(\nu_*\gtrsim10^3\).

## Torus

The B1 torus ([edge background](edge-background.md)) has the position
\((r,\theta,\varphi)\), \(R=R_0+r\cos\theta\), the constant safety factor \(q\) and

$$\mathbf B=\frac{B_0R_0}{R}\Bigl(\mathbf e_\varphi+\frac{r}{qR_0}\mathbf e_\theta\Bigr),\qquad
RA_\varphi=\frac{B_0r^2}{2q}. \tag{7}$$

A poloidal limiter with faces at \(\varphi=0\) and \(\varphi=2\pi\) covers
\(r_{\rm lcfs}<r<r_w\), the wall is at \(r=r_w\), and \(r=r_{\rm lcfs}\) is the
core boundary: an ion that crosses it inward returns to the confined plasma
and leaves the test population. A field line runs from one face to the other
in one toroidal turn and covers \(2\pi/q\) in \(\theta\).

Guiding centres (charge \(Ze\), magnetic moment \(\mu=mv_\perp^2/2B\),
\(u=v_\parallel\)) follow Helander and Sigmar (2002), Eq. (6.24) without
electric field, and the component of that equation along \(\mathbf B^*\):

$$\dot{\mathbf X}=\frac{u\mathbf B^*+(\mu/Ze)\,\mathbf b\times\nabla B}{B^*_\parallel},\qquad
m\dot u=-\mu\frac{\mathbf B^*\cdot\nabla B}{B^*_\parallel},\qquad
\mathbf B^*=\mathbf B+\frac{mu}{Ze}\nabla\times\mathbf b,\quad B^*_\parallel=\mathbf b\cdot\mathbf B^*. \tag{8}$$

The energy \(mu^2/2+\mu B\) and the toroidal canonical momentum
(ibid., Eq. (7.19))

$$\bar p_\varphi=mRb_\varphi u+ZeRA_\varphi \tag{9}$$

are exact invariants of (8). The ion \(\nabla B\) and curvature drift points
to \(+Z\): outward on the upper half (\(\sin\theta>0\)), inward on the lower.

Test ions are born per volume at the rate \(S_0n(r)/n_{\rm sep}\) in
\(r_{\rm lcfs}<r<r_w\) with the local Maxwellian of
\(n(r)=n_{\rm sep}f_n(r)\) and \(T(r)=T_{\rm sep}f_T(r)\), where \(f=1\) at
\(r_{\rm lcfs}\) and \(f=e^{-(r-r_{\rm lcfs})/\lambda}\) outside, with
\(\lambda_n\) and \(\lambda_T\). The background is uniform along field lines and
at rest, and collisions are the operator (2) on the local background. The
collisionality is \(\nu_*=2L\hat\nu/v_t\) at \(r_{\rm lcfs}\) with
\(L=\pi R_0\sqrt{1+(r_{\rm lcfs}/qR_0)^2}\).

Monte Carlo: one classical Runge–Kutta step of (8) at fixed \(\mu\), then the
collisions with the local \(\hat\nu\) and \(v_t\), and \(\mu\) from the new pitch.
The step is \(\Delta t=c\min(qR_0/v,\Delta t_c)\), with \(\Delta t_c\) the step of
(6) in seconds, so the scheme is first order in \(c\). Crossings of the
limiter faces, the wall and the core boundary are interpolated linearly
within the step. Each of \(M\) markers carries \(S_{\rm tot}/M\) per second,
\(S_{\rm tot}=4\pi^2R_0S_0\int f_n\,r\,dr\), and its energy at the crossing.
Flux densities are per annulus of a limiter face and per poloidal band of
wall and core boundary, of area \(2\pi r_s[R_0\Delta\theta+r_s\Delta\sin\theta]\)
at radius \(r_s\).

### Torus limits

- Slab, \(r/R_0\to0\) and \(\rho/r\to0\) (\(\rho\) the Larmor radius): no mirror
  force and no drift. Each face receives \(\Gamma=\pi R_0S\), and the loss
  time and the energy per lost ion are those of the slab (1) with
  \(l=L(r)\).
- Collisionless without drifts: an ion stays trapped if
  \(v_\perp^2/v^2>B/B_c\), with \(B_c\) the lower of the largest fields between
  its position and either face along its field line (Helander and Sigmar
  2002, p. 129, for a single well). For an isotropic Maxwellian the confined
  fraction is the volume average

  $$f_t=\Bigl\langle\sqrt{1-B/B_c}\Bigr\rangle,\qquad
  dV\propto\frac{R(\theta)^2}{R(\theta_0)}\,d\theta_0\,d\varphi, \tag{10}$$

  over field lines labelled by \(\theta_0\) at \(\varphi=0\). One line covers only
  \(2\pi/q\) of the poloidal angle, so \(f_t\) lies well below the
  \(\sqrt{2\epsilon/(1+\epsilon)}\) of a full turn, \(\epsilon=r/R_0\): for
  \(q=3\), \(f_t=0.020\) at \(\epsilon=0.075\) and \(0.084\) at \(\epsilon=0.425\).
- Collisional, \(\nu_*\gg1\): collisions detrap ions before their bounce
  drift accumulates, but the parallel loss time grows as \(\nu_*\) and the
  radial drift displacement with it, so the drift losses do not vanish.
  Stangeby (2000), Sec. 1.6, bases the one-dimensional scrape-off layer on
  this collisionality and neglects the drifts.

In W05 (\(R_0=1\) m, \(r_{\rm lcfs}=0.25\) m, \(r_w=0.30\) m, \(q=3\), \(B_0=1\) T,
deuterium at 20 eV) the core boundary and the wall receive 7.9 %, 8.7 % and
15.0 % of the source at \(\nu_*=0.1\), 1 and 10, the wall alone 0.5 % to
1.8 %.

### Core boundary

Most ions that cross \(r_{\rm lcfs}\) inward are on drift orbits that return
to the scrape-off layer. With the absorbing core boundary moved to
\(r_c=r_{\rm lcfs}-\delta\), and closed field lines that pass the limiter
plane in \(r_c<r<r_{\rm lcfs}\), the W05 core loss at \(\nu_*=1\) falls from
8.3 % at \(\delta=0\) to 3.3 %, 1.8 %, 0.9 % and 0.2 % at \(\delta=10\), 20,
40 and 80 mm (\(10^5\) markers each), and the limiter takes up the
difference. The core loss does not depend on the time step: at
\(\nu_*\approx0.3\), \(c=0.08\) and 0.02 (each extrapolated with its half)
give 10.48 % and 10.40 %, standard error 0.22 %. W05 and W07 keep
\(\delta=0\). Their limiter loads are therefore lower bounds near the edge,
and `r_core_m` sets \(\delta\).

## B1 background

The torus kind `torus_b1` uses the full B1 background
([edge background](edge-background.md)): density, temperature
\(T_e=T_i\), parallel flow \(V\) and potential \(\Phi\) (wall at 0 V) of the
two-point model on every open field line, with the floating-sheath drop of
the W01 case at \(T_i=T_e\) at the limiter faces. A cubic tensor B-spline
in \((r,\theta,\varphi)\), periodic in \(\theta\), interpolates
\((\Phi,n,T,V)\) between \(21\times64\times129\) nodes, and its exact
gradient gives \(\mathbf E=-\nabla\Phi\).

Guiding centres follow (6.24) of Helander and Sigmar (2002) with the static
field \(\mathbf E\):

$$\dot{\mathbf X}=\frac{u\mathbf B^*+\mathbf E\times\mathbf b+(\mu/Ze)\,\mathbf b\times\nabla B}{B^*_\parallel},\qquad
m\dot u=\frac{(Ze\mathbf E-\mu\nabla B)\cdot\mathbf B^*}{B^*_\parallel}, \tag{11}$$

which conserve \(H=mu^2/2+\mu B+Ze\Phi\) (ibid., p. 108). The source is
\(S_0n_u(r)/n_{\rm sep}\), uniform along field lines as for a source in the
confined plasma (Stangeby 2000, Sec. 1.7). Collisions act in the frame of
the background flow: the kick changes \(\mathbf v'=\mathbf v-V\mathbf b\) at the local
\(n\), \(T\), in substeps of at most (6). A shifted Maxwellian
is then stationary, because the test-particle operator on a Maxwellian
background is Galilean invariant. An ion reaching a boundary carries
\(H\), the kinetic energy it has at the wall after falling through the
potential, including the sheath drop \(Ze\Delta\phi_{\rm sh}\) at the limiter
faces.

### Larmor radius at the limiter edge

The guiding-centre model places an ion on the limiter where its centre
crosses the face. A full orbit spreads impact points by the Larmor radius
\(\rho=mv_\perp/ZeB\), so ions whose centre lands within \(\rho\) of the
limiter edge \(r=r_{\rm lcfs}\) may hit its side or pass inside it. The
Monte Carlo counts this share per face. For a Maxwellian with \(\Gamma\)
decaying over \(\lambda_\Gamma\) at the edge it is about
\(\bar\rho/\lambda_\Gamma\), \(\bar\rho=\sqrt\pi v_t/2\Omega\). The estimate holds
for \(\bar\rho\ll\lambda_n\), the bin width and \(r_{\rm lcfs}\). The tilt of the
gyration plane against the face, \(\arctan(r/qR_0)\), moves impact points by
less than \(\rho r/qR_0\).

### W07

W07 runs `torus_b1` in the W02 torus background (\(R_0=1\) m, \(q=3\),
\(B_0=2\) T, \(r_{\rm lcfs}=0.5\) m, \(r_w=0.55\) m, \(n_{\rm sep}=10^{19}\) m\(^{-3}\),
\(q_{\rm sep}=10^8\) W/m\(^2\)): sheath limited, \(T_u=144.7\) eV,
\(T_t=144.2\) eV, \(e\Delta\phi_{\rm sh}=2.84T_e\). With \(2\times10^5\)
markers:

- limiter faces 50.2 % and 45.2 %, wall 0.5 %, core boundary 4.1 % of
  the source,
- energy per ion on the face at \(\varphi=2\pi\) within 2.5 % of the fluid
  value \((\gamma_i+e\Delta\phi_{\rm sh}/T)T_t\) of B1 outside the edge bin
  (6 % below it there), and between 8 % below and 16 % above it on the face
  at \(\varphi=0\),
- Larmor share at the edge 2.9 % and 2.2 % of the particles on the two
  faces (4.7 % and 3.7 % of the energy), estimate \(\bar\rho/\lambda_\Gamma\)
  3.7 % and 3.5 %, \(\bar\rho=1.1\) mm.

## Checks

`test_edge_wall_losses`: particle balance, pitch convergence, the
collisionless energy, the diffusive limit and its \(1/\nu_*\) correction,
Monte Carlo against the continuum at \(\nu_*=0.3\) and 3 (four standard
errors), the sheath sample against \(e^{-\phi}\) and \(\gamma_e=2+\phi\).

`test_edge_wall_torus`:

- energy and \(\bar p_\varphi\) along a drifting trapped orbit, to
  \(10^{-13}\) after \(2\times10^5\) steps,
- births per radial shell against the source, and the total outflow against
  \(S_{\rm tot}\),
- at \(r/R_0=10^{-5}\) and \(\nu_*=1\), the limiter flux \(\pi R_0S_0\) per face
  and the slab loss time and energy (time step extrapolated, four standard
  errors),
- the collisionless drift-free confined fraction against (10) in four
  radial shells from \(r/R_0=0.1\) to \(0.5\),
- the B-spline background against B1 at 3784 random points away from the
  stagnation point, largest relative error \(8\times10^{-6}\),
- without collisions in the W02 background, \(H\) summed over all
  boundaries equals its birth value to \(7\times10^{-9}\), and the limiter ions
  carry more than \((1.5+e\Delta\phi_{\rm sh}/T)\times100\) eV,
- collisions with a background flowing at \(0.7v_t\) relax ions at rest to
  the mean flow and the temperature within four standard errors and 1 %,
- (slow) the W05 core loss at two time steps.

`gen_edge_torus_orbit` proves with FortSym that (8) conserves the energy and
(9), that (11) conserves \(H\), that \(A_\varphi\) gives the poloidal field of
(7) and that drift-free orbits follow the B1 field lines.

## Benchmark cases

`edge_wall_losses --config CASE` reads the benchmark case groups
`&benchmark_case`, `&background`, `&geometry`, `&scan`, `&acceptance` and
the MILCA resolution group `&milca`, and writes `<csv_dir>/<case_id>.csv`:

| kind | case | content |
|---|---|---|
| `sheath` | W01 | floating-sheath drop, \(\gamma_e\), Monte Carlo electrons |
| `slab` | W03 | \(\tau\), \(\varepsilon\), \(q_w\) over a \(\nu_*\) scan |
| `cylinder` | W04 | end-plate particle and energy flux densities over radius for \(n(r)\), \(T(r)\) flat inside \(r_{\rm lcfs}\) and exponential outside, source \(\propto n(r)\) |
| `torus` | W05 | particle and energy flux densities per limiter face over radius and on wall and core boundary over \(\theta\), for each \(\nu_*\) of `&scan`, and the slab limit per limiter bin |
| `torus_prompt` | W06 | collisionless drift-free confined fraction after `prompt_time_s` per radial bin |
| `torus_b1` | W07 | W05 observables in the B1 background with \(\mathbf E\), flow and sheath drop, and the Larmor share at the limiter edge |

The torus kinds read `r0_m`, `safety_factor`, `b0_t`, `poloidal_bins`,
`prompt_time_s` and `r_core_m` from `&geometry`, `torus_b1` also
`q_sep_w_m2` and `lambda_q_m`, with `density_m3` as \(n_{\rm sep}\) and
`coulomb_log` for conduction and collisions. Without `coulomb_log` the collisions
take that of the ions at their place and the conduction that of the electrons
at the last closed surface ([formulas](bootstrap-current.md)), 12.6 for ions at
\(10^{19}\,\mathrm{m^{-3}}\) and 20 eV. `background_nodes` in `&milca`
sets the B-spline nodes. For `torus`, the `nustar` values of `&scan` set
\(n_{\rm sep}\) at fixed \(T_{\rm sep}\) and \(S_0\).

Open: a self-consistent background (B1 prescribes the flow and has no
particle balance), full orbits at the limiter edge instead of the Larmor
estimate, and the kink of B1 at the stagnation point, which the spline
smooths over one node spacing.

## Sources

- P. Helander and D. J. Sigmar, Collisional Transport in Magnetized Plasmas
  (Cambridge, 2002), Ch. 3: test-particle operator and frequencies.
- P. Helander and D. J. Sigmar (2002): guiding-centre equations with
  \(\mathbf B^*\) and \(\mathbf E\), Eqs. (6.19), (6.20), (6.24) and p. 108,
  toroidal canonical momentum, Eq. (7.19), trapping condition, p. 129.
- P. C. Stangeby, The Plasma Boundary of Magnetic Fusion Devices (IOP,
  2000), Secs. 1.5–1.7, pp. 19–25: connection length, neglect of toroidal
  effects in a collisional scrape-off layer, source uniform along field
  lines, poloidal limiter.
- C. de Boor, A Practical Guide to Splines (2001), Ch. XIII: not-a-knot
  tensor B-spline interpolation (FortNum `fortnum_tensor_bspline`).
- D. Power et al., [arXiv:2208.10862](https://arxiv.org/abs/2208.10862), Eq. (2):
  floating sheath.
