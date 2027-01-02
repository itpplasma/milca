# Drift kinetics along open field lines

Electron heat flux and wall losses along a field line between two walls for any mean free path. It gives the length \(L_c\) that the
[fluid transport in 3D](transport-3d.md), Eq. (5), needs where the mean free path \(\lambda=v_t\tau\) is not short. Roadmap item
[F11](prediction-roadmap.md). A tokamak and a stellarator differ only in \(B(s)\), \(n(s)\) and \(T(s)\).

## Model

\(s\) is the length along the line, \(x=v/v_t\), \(v_t=\sqrt{2T/m}\), \(\xi=v_\parallel/v\), \(F\) the Maxwellian of the given \(n(s),T(s)\) and
\(f=F(1+h)\):

$$v\xi\,\partial_sh-\frac{v(1-\xi^2)}{2}\frac{d\ln B}{ds}\partial_\xi h+v\xi\Bigl(x^2-\tfrac52\Bigr)\frac{d\ln T}{ds}
=C[h]+\frac{S_n}{n}+\frac{2S_E}{3nT}\Bigl(x^2-\tfrac32\Bigr). \tag{1}$$

\(C\) is the linearised Landau operator of electrons on electrons and ions at rest, or the test-particle operator, from `milca_dk_collop`. The
pressure gradient balances the electric field. The heat source \(S_E(s)\) is the one with which \(T\) stays the given one,

$$\int h\,\Bigl(x^2-\tfrac32\Bigr)F\,d^3v=0. \tag{2}$$

A constant in \(h\) is a change of the potential and carries no heat.

| Wall | Condition |
|---|---|
| sheath with the drop \(\phi T/e\) | \(x^2\xi^2<\phi\) returns, the rest leaves |
| warm wall | a Maxwellian of the wall temperature comes back |

The drops at both walls are those at which electrons leave at the rate \(n_tc_s\) of the ions, so that no current flows along the line. The
heat flux and the energy per lost electron are

$$q=\int\tfrac12mv^2\,v\xi f\,d^3v-\tfrac52T\Gamma,\qquad \gamma_e=\frac{Q_w}{T\Gamma_w}. \tag{3}$$

| Dropped | Size |
|---|---|
| \(h\) against 1 in the gradient of \(T\) and in \(C\) | \((\lambda/L_T)^2\), \(L_T=T/\lvert dT/ds\rvert\), more for \(x^2\gtrsim5\) |
| drift across the field | gyroradius over the width of the layer |
| time dependence | steady state |

## Discretisation

Galerkin elements in \(x\), Legendre polynomials \(P_l(\xi)\) up to an odd \(l_{max}\), even degrees \(e\) at the nodes of the line and odd
ones \(o\) between them. With the streaming \(D\) from even to odd degrees, the collisions \(C_e,C_o\) and the matrix \(W\) of the wall flux

$$o=C_o^{-1}(De+d),\qquad \bigl(-C_e-D^TC_o^{-1}D+W\bigr)e=D^TC_o^{-1}d+S, \tag{4}$$

with \(d\) the drive by \(dT/ds\). The matrix is block tridiagonal along the line. Particles are conserved to rounding, because the same \(D\) acts
in both equations. An element edge at \(x=\sqrt\phi\) is needed: without it the residence time behind a sheath is 6 % low.

## Limit without collisions

For \(T=T_0(1+\delta\cos ks)\), (1) gives

$$h=-\Bigl(x^2-\tfrac52\Bigr)\delta+\frac{2S_E}{3nT}\Bigl(x^2-\tfrac32\Bigr)\frac{\pi\,\delta(\xi)}{kv},\qquad
q=\frac{1.8}{\sqrt\pi}nv_tT_0\,\delta, \tag{5}$$

$$L_c=\frac{q}{n\sqrt{T/m}\,k\,\delta\,T_0}=1.8\sqrt{\frac2\pi}\,\frac1k=0.457\,l,\qquad l=\frac\pi k. \tag{6}$$

Electrons with \(v_\parallel\approx0\) collide longer than they stream, so that the limit is approached only as \((l/\lambda)^{1/3}\).

## Heat flux for any mean free path

\(q_{SH}\) is the fluid value and \(L_c\) the length with which \(q=q_{SH}/(1+\kappa/\kappa^{fs})\) meets the kinetic one. Reflecting ends, one half
wave of \(T\) on the length \(l\):

| \(\lambda/l\) | 0.01 | 0.032 | 0.1 | 0.32 | 1 | 3.2 | 10 | 32 | \(\infty\) |
|---|---|---|---|---|---|---|---|---|---|
| \(q/q_{SH}\) | 0.980 | 0.866 | 0.569 | 0.275 | 0.113 | 0.043 | 0.016 | 0.005 | 0 |
| \(L_c/l\) | 1.10 | 0.46 | 0.30 | 0.27 | 0.29 | 0.32 | 0.36 | 0.39 | 0.457 |

A solution of the mesh between two plates, line of 80.6 m, uniform heating and density, sheaths at both ends, \(\alpha_e\) without limit. The ratio
kinetic over fluid is taken outside of 5 m from the walls and 8 m from the middle, where \(q\) vanishes:

| \(\lambda/L\) | \(T_e\) in the middle | ratio, \(L_c=\infty\) | ratio, \(L_c=0.3L\) | \(\gamma_e\) |
|---|---|---|---|---|
| 0.006 | 43 eV | 1.002 to 1.006 | 1.03 to 1.05 | 5.1, 5.5 |
| 0.06 | 87 eV | 0.74 to 0.82 | 0.92 to 1.14 | 5.1 |
| 0.46 | 166 eV | 0.57 to 0.63 | 0.86 to 1.25 | 4.6 |
| 5.3 | 395 eV | 0.36 to 0.41 | 0.82 to 1.38 | 4.1 |

- \(L_c=0.3\) of the length between the walls keeps the electron heat flux of the fluid within 40 %. The [fluid transport](transport-3d.md)
  uses it on every open line. With a fixed length of 12 m the kinetic flux is 1.1 to 2.2 times that of the fluid at \(\lambda/L\ge0.06\).
- \(q/(nT\sqrt{T/m})\) reaches 0.1, so that these cases do not test the limit \(\alpha_e=0.2\).
- The sheath takes 4.1 to 5.5 \(T_e\) per electron, against \(\gamma_e=4.5\) of the fluid.

## Checks

`test_edge_line_kinetic`, at most 50 s each:

| Check | Expected | Found |
|---|---|---|
| conductivity, \(\lambda/l=10^{-4}\) | \(3.2\,nT\tau_e/m_e\) | 3.202 |
| walls of two temperatures without collisions | \(q=nv_t\Delta T/\sqrt\pi\) | 0.9999 |
| the same with a maximum \(2B\) in the middle | half of it | 0.513 |
| \(L_c/l\) without collisions, from \(\lambda/l=10\) and 32 | 0.457 | 0.452 |
| heat flux of the fluid at \(\lambda/L=0.006\) | 1 | 1.002 to 1.006 |
| time behind a sheath on a coarse grid for \(l_{max}=95\) and 191 | equal | within \(10^{-6}\) |

Ions born uniformly between two walls and scattered by ions, against [Monte Carlo and ordinates](edge-wall-loads.md), with \(\nu_*\) of that page,
\(\tau\hat\nu\) the time to the wall and \(\varepsilon\) the energy over \(T\):

| \(\nu_*\) | \(\phi\) | \(\tau\hat\nu\) | Monte Carlo | \(\varepsilon\) | Monte Carlo |
|---|---|---|---|---|---|
| 0.3 | 0 | 0.480 | 0.471 ± 0.005 | 1.602 | 1.609 ± 0.010 |
| 0.3 | 1 | 4.512 | 4.516 ± 0.003 | 2.275 | 2.275 ± 0.001 |
| 0.3 | 3 | 68.5 | 68.61 ± 0.06 | 4.115 | 4.116 ± 0.001 |
| 3 | 0 | 4.86 | 4.85 ± 0.04 | 1.939 | 1.946 ± 0.011 |
| 3 | 1 | 16.07 | 16.08 ± 0.02 | 2.693 | 2.695 ± 0.001 |
| 3 | 3 | 163.9 | 164.2 ± 0.2 | 4.569 | 4.570 ± 0.001 |

Behind a sheath \(f\) jumps at the edge of the loss cone, and its Legendre series converges only as \(1/l_{max}\): \(\tau\hat\nu=4.407\), 4.459 and
4.483 for \(l_{max}=23\), 47 and 95 at \(\nu_*=0.3\), \(\phi=1\). The rows with a sheath extrapolate 23 and 47 with this order, on 18 elements
in \(x\) and 40 cells along the line that become narrower towards the walls. At \(l_{max}=23\) alone the time is 2 to 3 % too short.
Twice as many cells change it by 0.05 %, three elements instead of two between the edges by 0.02 %. The step of the Monte Carlo is of
first order too, 0.7 % of the time at \(c=0.04\) there and 2.8 % at \(\phi=3\), and its values are extrapolated to zero from three to six steps
with 0.4 to 4 million markers each. Both methods agree within 0.2 % in the time and 0.1 % in the energy.

## Use on the mesh

`mesh_line` in `milca_line_heat` follows the line through a node of the mesh to both walls and returns \(B,n,T\), the ion flux into the walls and
the heat flux of the fluid. `line_float` solves (1) to (3). One line takes 0.1 to 0.4 s.

## Limits of validity

- The solution is linear in \(h\). A layer whose \(T\) falls by a factor over one mean free path needs the full equation.
- Next to a cold target the hot tail exceeds the local Maxwellian, and \(\gamma_e\) at \(\lambda/L=0.006\) depends on the cell of 2 m in front of
  the wall.
- Ions flow at the speed of sound in front of the wall, which is not a small deviation from a Maxwellian at rest. Their heat flux stays that of
  the fluid.
- \(T(s)\) is the solution of the fluid. A change of \(L_c\) changes it, and the case is then solved again.

## Sources

- NRL Plasma Formulary (2019), p. 37, conductivity of electrons.
