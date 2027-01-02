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

**Collisions.** A rate $\nu\omega$ replaces $1-nY$ by $1+i\nu-nY$ in (1), (2) and (4), which widens every resonance. This is the response to a loss without conservation of the
number of particles, the form that other codes use. The electric conductivity at $\omega\to0$ is not right with it.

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

The option `centred=.false.` takes the tensor at $\mathbf k$, the wave number of the field, as AORSA does [3]. It neglects terms of first order, and no symmetry is left.
The difference of the two is an estimate of this error of the local response.

**Power.** The species $s$ absorbs

$$P_s=\frac{\omega\varepsilon_0}2\,\mathrm{Im}\int\mathbf E^*\cdot\hat\chi_s\mathbf E\,dV,\qquad \sum_sP_s=-\frac12\mathrm{Re}\int\mathbf E^*\cdot\mathbf J\,dV. \tag{8}$$

The second equation is the check of every run. The integrand $p_s(\mathbf x)$ is the power density only after an average over a wavelength and a Larmor radius, and may be
negative in a point.

**Wall and loss.** Outside of the plasma is vacuum. A metal has $\varepsilon=-10^7$, where the field decays within $10^{-4}$ of a wavelength. A real loss added to $\varepsilon$ absorbs waves that should leave.

**Plasma in the plane.** `ic_fill` sets field, densities and temperatures from the label $\rho$ of the surface. The equilibrium is that of Solov'ev,
$\psi\propto(RZ/R_0\kappa)^2+(R^2-R_0^2)^2/4R_0^2$ with $\rho=\sqrt{\psi/\psi_a}$, or a VMEC or G-EQDSK file with $\rho$ from the toroidal flux. The antenna is a layer of current along
the surface $\rho_A$ on the side of large $R$. `ic_shares` sorts the power into shells.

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
| `section` | volumes of the surfaces of Solov'ev from sums over the plane. Safety factor of a small surface from its definition | 3e-5, 8e-4 |
| `ion_cyclotron_chart` | field, edge and volume of the same equilibrium read from a G-EQDSK file | 8e-6 T, 2e-8, 3e-6 |
| `ion_cyclotron_program` | shares of the power in a tokamak from AORSA | see below |
| all | (8) | 1e-13 |

The scalar equation leaves out the field of the electrons along $B$ and the finite mass ratio, and the difference to it grows with $\eta$.

## Comparison with another code

AORSA [3], open source, solves the same equation. Tokamak with $R_0$ = 1.67 m, 2.5 T, all settings equal, resonances widened by $\nu$ = 0.02 for the ions, 96 × 96 modes. Share of the power
that the heated species takes ([settings, all species, programs](../benchmarks/ion-cyclotron/README.md)):

| Case | Heated | AORSA | MILCA, response at the wave number of the field as in AORSA | MILCA, (7) | Last step of the modes |
|---|---|---|---|---|---|
| gyrofrequency of 5 % H in D | H | 0.6470 | 0.6488 | 0.6360 | 0.002 |
| second harmonic of 10 % H in D | H | 0.4756 | 0.4781 | 0.4688 | 0.001 |
| gyrofrequency of 3 % ³He in D | ³He | 0.3724 | 0.3790 | 0.3762 | 0.008 |
| three ions, 0.5 % ³He in H and D | ³He | 0.3200 | 0.3297 | 0.3268 | 0.012 |

With the same response the codes agree within 0.3 % of the power where both are converged. The choice of the wave number moves up to 1.3 % of the power. This is larger than the numerical
errors and a property of every local response. In the case with three ions neither code is converged at 96 modes: with the
antenna next to the wall the result of AORSA depends on where the metal falls between its points. With the antenna at $\rho$ = 0.75 the three-ion shares agree within 0.6 % of the power at
64 modes, where MILCA still moves by 0.15 % and AORSA by 1.5 %.

In the first two cases the power inside of every surface from $\rho$ = 0.2 outwards agrees within 0.9 % of the power, and within 1.9 % further in, where AORSA has few surfaces.

Without $\nu$ the resonance of waves across the field has no width, and AORSA does not converge in these cases.

## Cost

Dense complex equations with three unknowns per mode:

| Modes | Memory | 32 cores |
|---|---|---|
| 512 on a line | 0.1 GB | 0.5 s |
| 48 × 48 | 0.8 GB | 21 s |
| 64 × 64 | 2.4 GB | 45 s |
| 96 × 96 | 12 GB | 4 min |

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
3. E. F. Jaeger et al., Phys. Plasmas 8 (2001) 1573. AORSA: [ORNL-Fusion/aorsa](https://github.com/ORNL-Fusion/aorsa), commit 8cd6e41e, MIT licence, run for the comparison
