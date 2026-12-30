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

Finite volumes in \(s\) and \(v\) with the value at a face from the two cells upstream, second order. Nothing leaves at the ends of the grid in \(v\).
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

## Open

Background from the moments of \(f\), electrons with their own distribution, the scrape-off layer of LTX-β against Gkeyll.
