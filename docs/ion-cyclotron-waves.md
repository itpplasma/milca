# Ion cyclotron waves

Which waves does an antenna near the gyrofrequencies of the ions excite, and which species takes their power? MILCA solves the wave equation with the
response of a hot plasma at any Larmor radius, in the poloidal plane of a torus or on a line across it. No order of the Larmor radius is dropped, so the fast
wave, its tunnelling and the Bernstein wave behind the hybrid resonance come from one equation.

## Response of the plasma

Waves vary as $\exp(i\mathbf k\cdot\mathbf x-i\omega t)$, $\mathbf N=\mathbf kc/\omega$. A species has $X=(\omega_p/\omega)^2$, $Y=\omega_c/\omega$ with the sign of its charge,
$g=\sqrt{2T_\parallel/m}/c$ and $t=T_\perp/T_\parallel$. With $\lambda=N_\perp^2tg^2/(2Y^2)$, $\Gamma_n=e^{-\lambda}I_n(\lambda)$, $\Delta_n=e^{-\lambda}(I_n-I_n')$,

$$\zeta_n=\frac{1-nY}{|N_\parallel|g},\qquad q_n=(1-nY)t+nY, \tag{1}$$

$$A_n=t-1+\frac{q_n}{|N_\parallel|g}Z(\zeta_n),\qquad B_n=\frac{q_n}{N_\parallel}\big[1+\zeta_nZ(\zeta_n)\big], \tag{2}$$

the susceptibility in the frame with $\mathbf N=(N_\perp,0,N_\parallel)$ and the field along $z$ is [1]

$$\chi_{xx}=X\sum_n\frac{n^2\Gamma_n}{\lambda}A_n,\quad \chi_{xy}=-iX\sum_nn\Delta_nA_n,\quad
\chi_{yy}=X\sum_n\Big(\frac{n^2\Gamma_n}{\lambda}+2\lambda\Delta_n\Big)A_n, \tag{3}$$

$$\chi_{xz}=\frac{XN_\perp}{Y}\sum_n\frac{n\Gamma_n}{\lambda}B_n,\quad \chi_{yz}=\frac{iXN_\perp}{Y}\sum_n\Delta_nB_n,\quad
\chi_{zz}=X\sum_n\frac{2(1-nY)}{N_\parallel tg^2}\Gamma_nB_n, \tag{4}$$

with $\chi_{yx}=-\chi_{xy}$, $\chi_{zx}=\chi_{xz}$, $\chi_{zy}=-\chi_{yz}$. FortSym generates the terms. A wave across the field has a resonance without width. It gets
the width of a mesh cell, $|N_\parallel|g\ge w$.

## Wave equation

For one toroidal mode $e^{in\varphi}$ and an antenna with the current density $\mathbf J$

$$\nabla\times\nabla\times\mathbf E-\frac{\omega^2}{c^2}(1+\hat\chi)\mathbf E=i\mu_0\omega\mathbf J. \tag{5}$$

**Components.** $\mathbf E=E_1\mathbf e_1+E_2\mathbf e_2+E_\parallel\mathbf b$ with $\mathbf e_1$ next to $\mathbf e_R$. $E_\parallel$ is smaller than the others by about $m_e/m_i$. In fixed
directions the error of the large components hides it, and the damping by electrons comes out wrong, even negative.

**Discrete form.** The components are Fourier sums in $R$ and $Z$ over the box. Multiplied by $R\mathbf E'^*$ and integrated,

$$\int R\Big[\frac{c^2}{\omega^2}(\nabla\times\mathbf E')^*\cdot(\nabla\times\mathbf E)-\mathbf E'^*\cdot(1+\hat\chi)\mathbf E\Big]dR\,dZ
=\frac{i}{\varepsilon_0\omega}\int R\,\mathbf E'^*\cdot\mathbf J\,dR\,dZ. \tag{6}$$

**Nonuniform plasma.** The local tensor (3), (4) belongs to a wave number and a place. The current is its Weyl transform: between the waves $\mathbf k'$ and $\mathbf k$ acts

$$\big(R\chi\big)_{\mathbf k'\mathbf k}=\int R\,\chi\Big(\mathbf x,\frac{\mathbf k+\mathbf k'}2\Big)e^{-i(\mathbf k'-\mathbf k)\cdot\mathbf x}\,\frac{dR\,dZ}{\text{area}}. \tag{7}$$

A Hermitian tensor gives a Hermitian operator. A plasma without resonance therefore absorbs nothing, to rounding, which an evaluation at $\mathbf k$ alone does not guarantee.
(7) neglects terms of second order in the Larmor radius over the length of the gradients.

**Power.** The species $s$ absorbs

$$P_s=\frac{\omega\varepsilon_0}2\,\mathrm{Im}\int\mathbf E^*\cdot\hat\chi_s\mathbf E\,dV,\qquad \sum_sP_s=-\frac12\mathrm{Re}\int\mathbf E^*\cdot\mathbf J\,dV. \tag{8}$$

The second equation is the check of every run. The integrand $p_s(\mathbf x)$ is the power density only after an average over a wavelength and a Larmor radius, and may be
negative in a point.

**Wall and loss.** Outside of the plasma is vacuum. A metal has $\varepsilon=-10^7$, where the field decays within $10^{-4}$ of a wavelength. A real loss added to $\varepsilon$ absorbs waves that should leave.

With one wave along $Z$ the same equation holds on a line across the plasma, with the index $N_Z$ as input.

## Checks

| Test `ic_waves_*` | Independent solution | Difference |
|---|---|---|
| `tensor` | (3), (4) from orbits: integral over the past time, without harmonics and Bessel functions. Ions near three harmonics, electrons, $t=0.4$ to 7, $\lambda$ up to 0.9. Largest relative difference of a component, ions and electrons | 8e-11, 2e-7 |
| `budden` | cold D with 1, 2, 4 % H and a hybrid resonance, transmission against $e^{-\pi\eta}$ of the exact solution without collisions [2] | 0.6, 1.0, 2.9 % |
| `budden` | the same with the collisions of the run: scalar equation by Runge-Kutta. Transmission, loss | 0.7 %, 1.0 % |
| `oblique` | wave oblique to $R$, $\varphi$, $Z$ in a hot uniform plasma with an oblique field, $\lambda=3.4$: the field obeys the algebraic equation with the tensor from the orbits | 7e-7 |
| `torus` | a given field close to the axis of the torus, its current from $\nabla(\nabla\cdot\mathbf E)-\nabla^2\mathbf E$ in Cartesian differences: the equations return the field | 1e-6 |
| `axes` | field lines that turn by up to 43° in lossy vacuum do not change the wave | 2e-6 |
| all | (8) | 1e-13 |

The scalar equation leaves out the field of the electrons along $B$ and the finite mass ratio, and the difference to it grows with $\eta$.

## Cost

Dense complex equations with three unknowns per mode:

| Modes | Memory | 32 cores |
|---|---|---|
| 512 on a line | 0.1 GB | 0.5 s |
| 48 × 48 | 0.8 GB | 21 s |
| 64 × 64 | 2.4 GB | 60 s |

## Derivatives

The field is a smooth function of density, temperature, field and frequency outside of the cells where the resonance gets its width. A derivative of a power needs one
more solution with the same factors. It is not implemented.

## Open points

- One toroidal mode in an axisymmetric plasma. In a stellarator only the line across the plasma is available.
- Maxwellians with two temperatures. The response to another distribution is not included.
- Landau damping uses the $N_\parallel$ of each pair of waves. The change of $N_\parallel$ along the orbit within one transit is not included.
- The sheath and the structure of the antenna: the current is given.

## Sources

1. T. H. Stix, Waves in Plasmas, AIP 1992, chapter 10. Written here for $e^{-i\omega t}$ and checked against the orbits by `tensor`
2. K. G. Budden, Radio Waves in the Ionosphere, Cambridge 1961. $\pi\eta=2\int|k|\,dx$ between cut-off and resonance
