# Kinetic ions along open field lines

Ions between two walls for any mean free path: density, potential, flux and energy at the plates. The
[fluid](transport-3d.md) drops \(p_\parallel-p_\perp\) and assumes a Maxwellian, which fails where ions reach the wall
without a collision. Roadmap item [F11](prediction-roadmap.md).

## Model

\(s\) is the length along the line, \(v\) the velocity along the field in \(c=\sqrt{T_e/m_i}\), \(\mu B\) and \(\phi\) in units of \(T_e\) and
\(T_e/e\):

$$\partial_s(vf)+\partial_v(af)=S+C,\qquad a=-\mu\,\frac{dB}{ds}-\frac{d\phi}{ds},\qquad n=B\int f\,dv\,d\mu, \tag{1}$$

with \(f=0\) for ions that enter from a wall. The tube of the line has the area \(1/B\), which cancels the \(B\) of the velocity space, so that (1)
conserves ions exactly. Electrons with one temperature in a Boltzmann distribution give

$$\phi=\ln n+\mathrm{const}. \tag{2}$$

| Dropped | Size |
|---|---|
| gradient of \(T_e\) along the line, tail of electrons that the wall absorbs | \(\Delta T_e/T_e\), \(\sqrt{m_e/m_i}\) |
| drifts | width of the orbit over the width of the layer |

`force` replaces (2) by a given \(-d\phi/ds\).

## Discretisation

Finite volumes in \(s\) and \(v\) with the value at a face from the two cells upstream, second order. Where \(a\) is small both sides are
weighted with a smooth function of \(a\), because a jump makes Newton switch sides in every step. Nothing leaves at the ends of the grid in \(v\).
The unknowns are \(f\) and \(\ln n\), so that the matrix stays sparse, and Newton uses its exact derivatives. \(f\) can become negative
beside a beam. The potential has a slope without bound at the wall, \(\phi-\phi_w\sim\sqrt{x}\), which lowers the order there.

## Checks

| Check | Result |
|---|---|
| ions born at rest at a uniform rate, exact solution (4), 40, 80, 160 cells: flux at the wall over \(n_0c\), 0.4871 | \(-2.4\), \(-1.0\), \(-0.4\) % |
| the same, potential up to 0.9 of the way to the wall, in \(T_e/e\) | 0.034, 0.014, 0.006 |
| ions on both walls against the source | \(<10^{-9}\) |
| beam over a hill of \(\mu B+\phi\), energy at the wall, 20, 40, 80 cells | \(-3.4\), \(-0.26\), 0.03 % |
| beam below the top of the hill | returns to its side |

Ions born at rest where the potential has dropped by \(\eta'\) from the middle have \(v=\sqrt{2(\eta-\eta')}\) at the drop \(\eta\). With the flux
\(\Gamma(\eta)=Ss\) at the distance \(s\) from the middle, whatever \(S\) depends on, (2) is an Abel equation,

$$\int_0^\eta\frac{\Gamma'(\eta')\,d\eta'}{\sqrt{2(\eta-\eta')}}=n_0ce^{-\eta}\quad\Longrightarrow\quad
\Gamma(\eta)=\frac{\sqrt2\,n_0c}\pi\int_0^\eta\frac{e^{-t}\,dt}{\sqrt{\eta-t}}=\sqrt2\,\frac2\pi\,n_0c\,D(\sqrt\eta),\qquad
D(y)=e^{-y^2}\int_0^ye^{t^2}dt. \tag{3}$$

The flux grows to the wall, which therefore lies at the maximum of \(D\):

$$\eta_w=0.8540,\qquad\Gamma_w=0.4871\,n_0c,\qquad\frac s{s_w}=\frac{D(\sqrt\eta)}{D(\sqrt{\eta_w})}. \tag{4}$$

A fluid of cold ions gives \(\Gamma_w=n_0c/2\) with \(\eta_w=\ln2\).

## Collisions

With `rate` the ions collide with ions of the same mass in a given Maxwellian \(F\) of the temperature \(T_b\) and the flow \(u_b\). In the
velocity \(\mathbf w\) relative to \(u_b\)

$$C=\nabla_w\cdot\Bigl(F\,\mathsf D\cdot\nabla_w\frac fF\Bigr),\qquad
\mathsf D=D_l\,\hat w\hat w+D_t\,(\mathsf I-\hat w\hat w),\qquad
D_l=\frac{\gamma}{v_b}\frac{G(x)}x,\quad D_t=\frac\gamma{v_b}\frac{\mathrm{erf}\,x-G(x)}{2x}, \tag{5}$$

with \(x=w/v_b\), \(v_b=\sqrt{2T_b/m}\), the Chandrasekhar function \(G\) and
\(\gamma=n_b\ln\Lambda\,e^4/(4\pi\varepsilon_0^2m^2)\). These are the rates of the [particles](wall-loads.md). The weak form

$$-\int\psi\,C\,d^3w=\int F\,\nabla_w\psi\cdot\mathsf D\cdot\nabla_w\frac fF\,d^3w \tag{6}$$

on bilinear elements between the centres in \(v\) and \(\mu\) conserves the ions and leaves \(F\) alone, both to rounding. It gives momentum and
energy to the background.

`dougherty` replaces both coefficients by \(\nu T_b/m\) with one frequency \(\nu\) for all velocities.

With `own` the ions collide with each other. \(u_b\) and \(T_b\) are iterated until (6) with \(\psi=v\) and \(\psi=v^2/2+\mu B\) vanishes in every
cell, so that the discrete collisions keep momentum and energy. \(u_b\) and \(T_b\) from the moments of \(f\) lost 28 % of the energy in the case of
high recycling below on 12 nodes in \(\mu\). \(F\) stays a Maxwellian.

### Nonlinear collisions

With `nonlinear` the ions collide with their own distribution. With \(\mathbf g=\mathbf v-\mathbf v'\) and \(\gamma_1=\gamma/n_b\)

$$C=\frac{\gamma_1}2\nabla\cdot\int\mathsf U\cdot(f'\nabla f-f\nabla'f')\,d^3v',\qquad\mathsf U=\frac{\mathsf I-\hat g\hat g}{g}. \tag{7}$$

\(M=e^{-w^2/2T}\) with flow and temperature of \(f\), \(f=Mh\) and \(\mathsf U\cdot\mathbf g=0\) give

$$f'\nabla f-f\nabla'f'\;\to\;MM'\,(h'\nabla h-h\nabla'h'), \tag{8}$$

which vanishes for a Maxwellian on any grid. The weak form of (7) takes one point in \(v\) and two in \(\mu\) per element. There the gradients of
\(v\) and \(v^2/2+\mu B\) are exact, so that momentum and energy of each pair cancel. The integral of \(\mathsf U\) over the angle of \(\mathbf v'\)
around the field consists of complete elliptic integrals (`gen_landau_ring`). A point does not act on itself, where (8) is 0. The integrals
over \(f'\) are iterated with Newton's step for \(f\).

Relaxation of a Maxwellian with \(T_\parallel=1\) and \(T_\perp=1+A\) against the exact rate [2]

$$\frac{dT_\perp}{dt}=-\nu_A(T_\perp-T_\parallel),\qquad
\nu_A=\frac{\gamma}{2\sqrt\pi\,T_\parallel^{3/2}A^2}\Bigl[-3+(A+3)\frac{\arctan\sqrt A}{\sqrt A}\Bigr]: \tag{9}$$

| cells in \(v\), nodes in \(\mu\) | \(A=1\) | \(A=-0.5\) |
|---|---|---|
| 20, 12 | \(-1.1\) % | 5.4 % |
| 40, 24 | \(-0.33\) % | 1.2 % |
| 80, 48 | \(-0.08\) % | 0.30 % |

Number, momentum and energy change by less than \(10^{-15}\).

## Particles

The [Monte Carlo of the device](wall-loads.md) follows guiding centres through the potential of the finite volumes. With (2) both agree only if
the particles return the density that made the potential. Ions are born with a Maxwellian of \(T_i=T_e\), uniformly in a field that falls by 40 %
to both plates, 40 cells, 320000 particles:

| | Finite volumes | Particles |
|---|---|---|
| \(n/B\) in the middle, 0 to 0.1 of the way to the plate, over that of one ion per \(1\,\mathrm m/c\) | 0.4970 | \(0.5011\pm0.0018\) |
| the same, 0.4 to 0.5 | 0.4899 | \(0.4892\pm0.0016\) |
| the same, 0.9 to 1 | 0.3971 | \(0.3958\pm0.0004\) |
| energy per ion at the plate over \(T_e\) | 2.118 | \(2.127\pm0.002\) |

Half the cells change the finite volumes by at most 1.4 % in the density and 2.4 % in the energy, twice as many by 0.3 % and 1.1 %.

Ions with \(\mu\,\Delta B>v^2/2+e\,\Delta\phi/m_i\) stay in a field that rises to the walls. Without collisions their number grows without
limit, and (1) has no steady state. With \(\gamma=4\,c^4/L\), a mean free path \(v_b^4/\gamma\) of the length \(L\) between the middle and a
plate, and a field that rises by 50 %, 80000 particles:

| | 40 cells | 60 cells | Particles |
|---|---|---|---|
| \(n/B\), 0 to 0.1 of the way to the plate | 1.280 | 1.281 | \(1.306\pm0.006\), \(1.291\pm0.007\) |
| the same, 0.4 to 0.5 | 1.100 | 1.096 | \(1.118\pm0.007\), \(1.106\pm0.006\) |
| the same, 0.9 to 1 | 0.549 | 0.539 | \(0.548\pm0.002\), \(0.537\pm0.002\) |
| energy per ion at the plate over \(T_e\) | 2.10 | 2.17 | \(2.176\pm0.003\), \(2.211\pm0.004\) |

The particles move in the potential of 40 and 60 cells. They also collide with electrons, which (5) leaves out.

## LTX-β against Gkeyll

Maan et al. [1] calculate the scrape-off layer of LTX-β between two limiters with Gkeyll, here their case with Boltzmann electrons: hydrogen,
length 6.28 m, \(B\) at the limiter 2.8 times that at the outer midplane, Dougherty collisions of the ions with each other. Source and collision
frequency are those of the [input files](https://github.com/ammarhakim/gkyl-paper-inp) `gr30` and `gt30`.

| | low recycling, here | Gkeyll | high recycling, here | Gkeyll |
|---|---|---|---|---|
| \(T_e\) in eV, \(\nu\) in 1/s | 178, \(2.2\cdot10^3\) | the same | 30, \(3.3\cdot10^4\) | the same |
| density in the middle, \(10^{18}\) m⁻³ | 1.57 | 1.51 | 2.23 | 2.18 |
| density at the limiter | 0.89 | 0.86 | 1.45 | 1.45 |
| \(T_i\) in the middle, eV | 69.7 | 71 | 8.03 | 8.04 |
| \(T_i\) at the limiter, eV | 71.2 | 72 | 8.70 | 8.65 |
| energy on the limiters over that of source and electric field | 1.002 | | 1.002 | |

40 cells along the line, 40 in \(v\), 24 nodes in \(\mu\). Gkeyll is read from figure 6 of [1] to 2 %. Gkeyll at commit b57c81630 with these input
files, run here and averaged from 0.8 to 1 ms, returns the published values. Largest difference along the line over the largest value:

| | density | flow | \(T_i\) |
|---|---|---|---|
| low recycling | 4.2 % | 1.3 % | 1.8 % |
| high recycling | 2.8 % | 1.6 % | 1.6 % |

The operator matters where collisions are rare. 40 × 30 cells, Landau with the friction frequency \(\nu\) at \(1.78\cdot10^{18}\) m⁻³:

| \(T_i\) in the middle, at the limiter | low recycling | high recycling |
|---|---|---|
| Dougherty | 69.2, 71.4 eV | 8.03, 8.71 eV |
| Landau, Maxwellian background | 71.3, 79.8 eV | 7.97, 8.02 eV |
| Landau, nonlinear | 85.7, 81.0 eV | 8.47, 8.93 eV |

20 instead of 40 cells along the line change the 85.7 eV to 81.8 eV.

## Open

Electrons with their own distribution, collisions between ions and electrons in the finite volumes.

## Sources

1. A. Maan et al. (2026), [arXiv:2610.35455](https://arxiv.org/abs/2610.35455), Sec. 4.1, figure 6, CC BY 4.0.
   Input files: ammarhakim/gkyl-paper-inp, commit ae40ef7, `2026_NF_LTX_1x2v`.
2. A. Beresnyak, [NRL Plasma Formulary 2023](https://www.nrl.navy.mil/Portals/38/PDF%20Files/NRL_Plasma_Formulary_2023.pdf), temperature isotropization.
