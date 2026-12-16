# Gyrofluid layer response at one rational surface (LG)

A seven-moment gyrofluid model of the layer around one rational surface,
linear and nonlinear, driven by a resonant magnetic perturbation. It is the
sheared-slab step 2a of [drift-turbulence.md](drift-turbulence.md) with
gyrofluid ions and electrons, parallel electron temperature and heat flux,
and it is the nonlinear continuation of the linear fluid response of
[response-cylinder.md](response-cylinder.md). Its linear limit is compared
with the kinetic layer of
[kinetic-layer-response.md](kinetic-layer-response.md).

Questions it answers at one surface: how the shielding current and the
shielding factor depend on the \(E\times B\) rotation, whether the minimum
of the shielding current at the ion resonance survives finite island width,
classical perpendicular collisions and anomalous transport, and how the
mean profiles and the mean flow change.

Status: stages LG0 to LG6 are implemented and tested.

## Conventions

SI. Slab at the rational surface \(r_s\): \(x=r-r_s\), \(y\) the helical
angle direction with wave number \(k_s=m/r_s\), \(B_0\) along \(z\).
\([f,g]=\partial_xf\,\partial_yg-\partial_yf\,\partial_xg\). Single
helicity: all fields depend on \(x\), \(y\) and \(t\). Fields are totals,
equilibrium included. \(A\) is the parallel vector potential,
\(\nabla_\parallel f=-[A,f]/B_0\), and the equilibrium \(A_0(x)\) carries
the magnetic shear, \(k_\parallel=k_\parallel'x\). The rotation is varied by
\(\lambda\), the \(E\times B\) frequency in units of a reference value.

## Model

Ions (charge \(e\), temperature \(T_{i0}\)): gyrocentre density \(N\) and
perpendicular temperature \(\Theta\). Electrons: gyrocentre density
\(N_e\), parallel velocity \(u\), parallel temperature \(T\), parallel heat
flux \(q\), perpendicular temperature \(\Theta_e\). With
\(b=-\rho_i^2\nabla^2\), \(b_e=-\rho_e^2\nabla^2\),
\(\phi_G=\Gamma_1\phi\), \(\Omega_G=\Gamma_2\phi\),
\(\phi_e=\Gamma_{1e}\phi\), \(\Omega_e=\Gamma_{2e}\phi\) and
\(d_s/dt=\partial_t+[\phi_s,\cdot]/B_0\),

\[
\begin{aligned}
d_GN/dt+(n_0/T_{i0})[\Omega_G,\Theta]/B_0&=0,\\
d_G\Theta/dt+(T_{i0}/n_0)[\Omega_G,N]/B_0+c\,[\Omega_G,\Theta]/B_0&=0,\\
d_eN_e/dt+(n_0/T_{e0})[\Omega_e,\Theta_e]/B_0+n_0\nabla_\parallel u&=0,\\
d_e\Theta_e/dt+(T_{e0}/n_0)[\Omega_e,N_e]/B_0+c_e[\Omega_e,\Theta_e]/B_0&=0,\\
m_en_0\,d_eu/dt&=en_0(\nabla_\parallel\phi_e+\partial_tA)
-\nabla_\parallel(T_{e0}N_e+n_0T)-m_en_0\nu u,\\
n_0\,d_eT/dt+2n_0T_{e0}\nabla_\parallel u+\nabla_\parallel q&=0,\\
d_eq/dt&=-3(n_0T_{e0}/m_e)\nabla_\parallel T-3\nu q .
\end{aligned}
\]

Quasi-neutrality and Ampère's law:

\[
\Gamma_1N+\frac{n_0}{T_{i0}}\Gamma_2\Theta-\frac{en_0}{T_{i0}}(1-\Gamma_0)\phi
+\frac{\varepsilon_0}{e}\nabla^2\phi
=\Gamma_{1e}N_e+\frac{n_0}{T_{e0}}\Gamma_{2e}\Theta_e
+\frac{en_0}{T_{e0}}(1-\Gamma_{0e})\phi,
\qquad \nabla^2A=\mu_0en_0u .
\]

The form follows S10: the potential enters each species only through
\(\phi_s\) paired with the density and \(\Omega_s\) paired with the
perpendicular temperature, which gives an energy theorem for any Hermitian
\(\Gamma_0,\Gamma_1,\Gamma_2\). \(A\) is not gyro-averaged (as in W09).
The parallel electron moments are those of the closure F3 of
[response-cylinder.md](response-cylinder.md), to which the electron
equations reduce for \(b_e\to0\) in the linear limit.

**Electron operators.** \(\Gamma_{0e}=(1+b_e)^{-1}\),
\(\Gamma_{1e}=(1+b_e/2)^{-1}\),
\(\Gamma_{2e}=-(b_e/2)(1+b_e/2)^{-2}\), \(c_e=2\).

**Ion closure.** \(c=1\). \(\Gamma_0,\Gamma_1,\Gamma_2\) are sums
\(\sum_ja_j/(1+b/p_j)\) on one shared set of real positive poles, so that
they are applied in real space by Helmholtz solves. \(\Gamma_1,\Gamma_2\)
are fitted to the solution of

\[
\Gamma_1^2+\Gamma_2^2=\Gamma_0^{\rm kin}(b),\qquad
-\Gamma_2(2\Gamma_1+c\,\Gamma_2)=b\,(\Gamma_0^{\rm kin}-\Gamma_1^{\rm kin})(b),
\]

on the branch through \(\Gamma_1=1,\Gamma_2=0\) at \(b=0\), with
\(\Gamma_n^{\rm kin}=e^{-b}I_n(b)\). The left-hand sides are the functions
\(f_n\) and \(f_T\) that multiply the density-gradient and
temperature-gradient drift frequencies in the ion charge response at
\(k_\parallel=0\); the closure therefore has the kinetic ion response there
at any \(b\). Real solutions need
\(f_T/f_n\le(1+c^2/4)^{1/2}-c/2\); the kinetic ratio peaks at 0.609, which
excludes \(c=2\) (bound 0.414) and admits \(c=1\) (0.618). The Padé pair of
S10 loses both functions at \(b\gg1\), where the ion resonance of the
target cases lies (\(b\) about 60 at the layer scale).

**Not included.** Parallel ion flow and ion sound, perpendicular
resistivity, cylinder curvature within the layer, equilibrium current
gradient beyond \(A_0(x)\), parallel coupling and collisional relaxation of
\(\Theta_e\) to \(T\), ion--ion collisions, trapped particles.

## Energy

For constant \(n_0,T_{e0},T_{i0}\):

\[
\begin{aligned}
E=\int\Big[&\frac{T_{e0}N_e^2}{2n_0}+\frac{n_0\Theta_e^2}{2T_{e0}}
+\frac{n_0T^2}{4T_{e0}}+\frac{m_en_0u^2}{2}+\frac{m_eq^2}{12n_0T_{e0}^2}
+\frac{T_{i0}N^2}{2n_0}+\frac{n_0\Theta^2}{2T_{i0}}\\
&+\frac{e^2n_0}{2T_{i0}}\phi(1-\Gamma_0)\phi
+\frac{e^2n_0}{2T_{e0}}\phi(1-\Gamma_{0e})\phi
+\frac{\varepsilon_0}{2}|\nabla\phi|^2+\frac{|\nabla A|^2}{2\mu_0}\Big]dV,
\end{aligned}
\]

\[
\frac{dE}{dt}=-\int\Big[m_en_0\nu u^2+\frac{m_e\nu q^2}{2n_0T_{e0}^2}\Big]dV
+G+W ,
\]

with \(G\) the gradient drive for perturbations about background gradients
and \(W\) the work of the imposed field. Every added term below states its
contribution to this ledger.

## Collisional and transport terms

Each is a separate, default-off option with its own ledger term.

- **Classical perpendicular collisions.** The rates \(\nu\) on \(u\) and
  \(3\nu\) on \(q\) belong to an operator that scatters the parallel
  velocity only. A Lenard--Bernstein operator in all velocity components
  (LB58, D64), gyro-averaged at fixed gyrocentre, adds
  \(-\nu k_\perp^2\rho_e^2\) on the non-adiabatic part of each electron
  moment: with \(D_e=\rho_e^2\nu\),
  \(\partial_tN_e\ni D_e\nabla^2(N_e-(en_0/T_{e0})\phi_e)\),
  \(\partial_t\Theta_e\ni D_e\nabla^2(\Theta_e-e\Omega_e)\),
  \(\partial_t(u,T,q)\ni D_e\nabla^2(u,T,q)\). The energy rate is negative
  definite. The value of \(\nu\) in \(D_e\) is an input; the friction rate
  of B65 is 0.22 of the sum \(\nu_{ee}+\nu_{ei}\) used in the parallel
  moments of the target cases.
- **Anomalous diffusion of the mean.** \(D_a\,\partial_x^2\) on the
  \(y\)-average of all seven moments, with an optional separate viscosity
  \(\mu\) on the \(y\)-averaged polarization charge. Against fixed mean
  gradients it is the profile source. It does not enter the linear
  response.
- **Gradient-driven diffusion of the mean.** Optional replacement of the
  constant \(D_a\) by \(D(x)=D_a\,\varphi(x)\),
  \(\varphi=f+(1-f)\,(g^2/g_0^2)^{s/2}\), with \(g(x)\) the gradient of the
  \(y\)-averaged electron density including the background \(g_0\), the
  stiffness \(s\ge0\) and the floor \(0\le f<1\). The source of each
  moment stays the unperturbed flux \(D_a A_0'\), so the term on the
  \(y\)-average \(\bar a\) of a moment with background gradient \(A_0'\) is
  \(\partial_x[D(x)(A_0'+\partial_x\bar a)]\); the parallel moments use
  \(\varphi\) on their own coefficient. \(s=0\) is the constant \(D_a\).
  Where a flux \(\Gamma\) of the density is carried by the perturbation, the
  balance \(D(x)\,g=D_ag_0-\Gamma\) gives, for \(f=0\),
  \((g/g_0)^{1+s}=1-\Gamma/(D_ag_0)\): the gradient changes by the factor
  \(1/(1+s)\) of its change at constant \(D_a\) when that change is small.
  It needs \(g_0\ne0\) and does not enter the linear response. Ledger: the
  term is the divergence of a flux and \(D\ge fD_a\ge0\); against the
  fixed source its energy rate is not sign-definite, as for constant
  \(D_a\).
- **Diffusion of the perturbation.** \(-D_\perp k^2\) on the harmonics
  \(k_y\ne0\) of a declared set of moments. It abandons the split in which
  anomalous transport acts on the background only; its use on scales below
  the turbulence correlation length is an assumption that the output names.

## Stages

| Stage | Content | Geometry |
|---|---|---|
| LG0 | ion closure: shared-pole \(\Gamma_0,\Gamma_1,\Gamma_2\), electron operators | functions of \(b\) |
| LG1 | linear layer response: current per unit \(B_r\) against \(\lambda\) | slab, constant \(B_r\), periodised \(k_\parallel\) |
| LG2 | linear shielding factor with matching to an outer solution, classical and \(D_\perp\) terms | slab with \(\Delta'_0\) |
| LG3 | nonlinear state that is static in the laboratory frame, at a prescribed field \(B_s\): Newton's method with the full Jacobian | \(x\) periodised, \(y\) harmonics of \(k_s\) |
| LG4 | the same matched to an outer solution; growth rates of perturbations of the state | as LG3 |
| LG5 | parallel ion flow: three ion moments beside the seven, an option of LG3 and LG4 | as LG3 |
| LG6 | static state at a prescribed field with the frequency \(\tilde\omega\) as an unknown that follows the force on the layer | as LG3 |

Each stage is specified in detail in this document before its code.
There is no time integration: the equations have growing free modes at
the resonant surface in every setting that was examined, so that a time
integration settles only with an added damping of the time-dependent
part, which selects the static state without showing that it is stable.
LG3 solves for the static state directly; its stability is a separate
output (LG4). No diffusion of \(\Theta_e\) is added (the classical term
acts on it), the absorbing region is a declared numerical option of LG3,
and the inertia factor of the mean flow is an input of LG3 with default 1.

## Gates

All numbers are for the reference surface of stage LG1. Stored regression
numbers in the tests are anchors, not independent oracles. The independent
oracles are the analytic limits, the kinetic layer and the agreement of
each stage with the previous one in its limit.

| Gate | Statement | Reference |
|---|---|---|
| LG-G1 | shared-pole operators against \(\Gamma_n^{\rm kin}\): \(1-\Gamma_0\), \(f_n\), \(f_T\) for \(b\le100\) | 1.04 %, 1.79 %, 3.50 % |
| LG-G2 | small-\(b\) limits \(\Gamma_0=1-b\), \(\Gamma_1=1-b/2\), \(\Gamma_2=-b/2\); no sign change for \(b\le10^4\) | exact to round-off at \(b=0\) |
| LG-G3 | energy identity for random states, with and without \(\nu\) and gradients | residual \(10^{-15}\) of the largest term |
| LG-G4 | reduction \(b_e\to0\): closed form against a direct solve of the moment equations | \(4\times10^{-11}\) |
| LG-G5 | electron charge response at \(k_\parallel=0\) to first order in \(b_e\): \((en_0/T_{e0})\phi\,[\omega_{*n,e}/\tilde\omega+b_e(\tilde\omega-\omega_{de})/\tilde\omega]\) | analytic |
| LG-G6 | linear current against the kinetic layer (KL) on the reference surface | ion side within 1.2 % (complex); electron side within 20 % |
| LG-G7 | classical terms: gyro-average of the operator equals \(C_0[h]-\nu k^2\rho^2h\); energy rate negative | \(10^{-11}\); \(10^{-16}\) |
| LG-G8 | \(D_\perp\): mean untouched, rate \(-D_\perp k^2f\), energy rate negative | \(10^{-16}\) |
| LG-G9 | static state at small amplitude: first harmonic equals the linear response of LG2, second harmonic and mean change scale with \(B_s^2\) | \(10^{-10}\) at \(n=256\); 1 % |
| LG-G10 | static finite-amplitude state independent of radial resolution and number of harmonics | \(10^{-3}\) |

Known limits of the reference: the electron-side minimum is 7 to 10 %
shallower than the kinetic one and not converged with the box; for
\(-1\le\lambda\le0.5\) the current changes by 30 to 60 % with the box.

## Stage LG0: closure functions

Module `milca_layer_gyrofluid_closure`, leaves
`milca_layer_gyrofluid_leaves` (generator `gen/gen_layer_gyrofluid.f90`).

**Leaves.** One pole term \(a\,p/(p+b)\); the ion functions
\(P=1-\Gamma_0\), \(f_n=\Gamma_1^2+\Gamma_2^2\),
\(f_T=-\Gamma_2(2\Gamma_1+c\,\Gamma_2)\); the electron operators
\(\Gamma_{0e},\Gamma_{1e},\Gamma_{2e}\) of \(b_e\). Each with JVP and VJP.

**Table.** Eleven poles: \(p_j=0.2\cdot2.2^{\,j}\), \(j=0,\dots,7\), and
\(p_7\cdot5^{\,k}\), \(k=1,2,3\) (0.2 to 6236). The residues of each
operator are the solution of a linear least-squares problem on the grid
\(b=0.01,\dots,0.05\) (5 points) and 600 points logarithmic from 0.06 to
3000:

- targets \(\Gamma_0^{\rm kin}\) and the exact pair
  \(\Gamma_1^{\rm ex},\Gamma_2^{\rm ex}\) of the Model section, in polar
  form \(\Gamma_1^{\rm ex}=r\cos\theta\), \(\Gamma_2^{\rm ex}=r\sin\theta\),
  \(r^2=f_n\),
  \(\cos(2\theta+\delta)=(f_T/f_n+c/2)/(1+c^2/4)^{1/2}\),
  \(\tan\delta=2/c\);
- weights \(1/\Gamma_0^{\rm kin}\), \(1/\Gamma_1^{\rm ex}\),
  \(1/\max(|\Gamma_2^{\rm ex}|,0.01)\);
- Tikhonov term \(10^{-3}\sum_ja_j^2\);
- the value and slope at \(b=0\), \(\sum_ja_j\) and \(-\sum_ja_j/p_j\),
  as rows of weight \(10^4\), then imposed exactly by the correction of
  smallest norm (largest change of a residue \(3\times10^{-8}\)).

The table is stored in the module with 17 digits. It is model data: a
change of the table is a change of the model and of every reference number
below. The largest \(\sum_j|a_j|\) is 17.6 (\(\Gamma_2\)), which bounds
the loss of digits in the sum.

**Tests** (`test_layer_gyrofluid_closure`, oracle
\(e^{-b}I_n(b)\) from `fortnum_special_bessel`):

| Check | Bound |
|---|---|
| \(P\), \(f_n\), \(f_T\) against the kinetic functions, 4000 points \(10^{-3}\le b\le100\) | 1.1 %, 1.8 %, 3.6 %; each above half its bound (the table is the fitted one) |
| the same for \(100<b\le1000\) | 0.02 %, 0.9 %, 0.9 % |
| \(\Gamma_0(0)=1\), \(\Gamma_1(0)=1\), \(\Gamma_2(0)=0\); \(P/b\), \(2(1-\Gamma_1)/b\), \(-2\Gamma_2/b\) at \(b=10^{-6}\) | \(10^{-14}\); \(3\times10^{-6}\) |
| \(P>0\), \(f_n>0\), \(f_T>0\), \(\Gamma_1>0\), \(\Gamma_2<0\) for \(10^{-6}\le b\le10^4\) | sign |
| kinetic \(f_T/f_n\) below \((1+c^2/4)^{1/2}-c/2\) for \(c=1\), above it for \(c=2\) | 0.609 against 0.618 and 0.414 |
| the exact pair reproduces \(f_n\), \(f_T\) up to \(b=10^4\) (test of the oracle formula; the oracle loses \(2b\varepsilon\)) | \(10^{-12}\) |
| electron operators: closed forms, \(b_e\to0\) limits | \(10^{-15}\) |
| JVP against central differences; VJP against JVP (dot-product identity) | \(10^{-7}\); \(10^{-13}\) |
| leaves regenerate from the pinned FortSym build | byte-identical |

## Stage LG1: linear layer response

Module `milca_layer_gyrofluid_linear`. Input: the surface values \(n_0\),
\(T_{e0}\), \(T_{i0}\), their radial derivatives, \(B_0\), \(\nu\), \(k_s\),
\(k_\parallel'\), the masses, the frequency \(\tilde\omega\) of the
perturbation in the frame of the equilibrium \(E\times B\) flow, and a
radially constant \(B_r\) (\(\beta_r=B_r/B_0\)). Output: \(\Phi(x)\) and
\(J_\parallel(x)\) per unit \(B_r\) and the layer current
\(I_\parallel=\int_{|x|\le w}J_\parallel\,dx\).

**Window.** \(x_j=(j-n/2)\,2L/n\), \(j=0,\dots,n-1\), periodic with period
\(2L\); \(k_\parallel(x)=k_\parallel'(L/\pi)\sin(\pi x/L)\); profiles frozen
at the surface. Radial wave numbers \(k_l=\pi l/L\), \(-n/2\le l<n/2\),
\(k_\perp^2=k_l^2+k_s^2\), \(b=k_\perp^2T_{i0}m_i/(eB_0)^2\),
\(b_e=k_\perp^2T_{e0}m_e/(eB_0)^2\).

**Electrons.** With \(\exp(ik_sy-i\tilde\omega t)\), \(v_r=-ik_s/B_0\)
(radial \(E\times B\) velocity per unit potential),
\(\phi_e=\Gamma_{1e}\Phi\), \(\Omega_e=\Gamma_{2e}\Phi\), at each \(x\)

\[
\begin{aligned}
-i\tilde\omega N_e+ik_\parallel n_0u&=-v_rn_0'\phi_e-(n_0/T_{e0})v_rT_{e0}'\Omega_e,\\
ik_\parallel T_{e0}N_e+m_en_0(\nu-i\tilde\omega)u+ik_\parallel n_0T
&=ik_\parallel en_0\phi_e-\beta_r\,(en_0\tilde\omega B_0/k_s+n_0'T_{e0}+n_0T_{e0}'),\\
2ik_\parallel n_0T_{e0}u-i\tilde\omega n_0T+ik_\parallel q&=-n_0v_rT_{e0}'\phi_e,\\
3ik_\parallel(n_0T_{e0}/m_e)T+(3\nu-i\tilde\omega)q&=-3\beta_r n_0T_{e0}T_{e0}'/m_e,
\end{aligned}
\]

\(J_\parallel=-en_0u\), and
\(\Theta_e=v_r[T_{e0}'\Gamma_{1e}+(T_{e0}n_0'/n_0+c_eT_{e0}')\Gamma_{2e}]\Phi/(i\tilde\omega)\).
The coefficients of this \(4\times4\) system are a generated leaf; it is
scaled to frequencies (units \(n_0\), \(v_{Te}\), \(T_{e0}\), \(n_0T_{e0}v_{Te}\)) and
solved at each \(x\) for the four sources \(\beta_r\), \(\phi_e\) in the
force, \(\phi_e\) in the convection, \(\Omega_e\).

**Ions.** \(k_\parallel\) does not enter:
\(\Gamma_1N+(n_0/T_{i0})\Gamma_2\Theta-(en_0/T_{i0})(1-\Gamma_0)\Phi
=-(en_0/T_{i0})[P+(f_n\omega_{*n}-f_T\omega_{*T})/\tilde\omega]\Phi\),
\(\omega_{*n}=k_sT_{i0}n_0'/(en_0B_0)\), \(\omega_{*T}=k_sT_{i0}'/(eB_0)\).

**Solve.** Quasi-neutrality in the Fourier basis \(\exp(ik_lx)\): products
with functions of \(x\) are convolutions with their discrete Fourier
coefficients, the operators are diagonal. One dense complex system of
order \(n\) (LAPACK). Status: bad input (\(\tilde\omega=0\), \(n\) odd or
below 4, non-positive \(L\), densities, temperatures, masses, \(B_0\),
\(k_s=0\)), singular system.

**Reference surface** (synthetic, deuterium): \(n_0=2.5\times10^{19}\)
m\(^{-3}\), \(T_{e0}=T_{i0}=750\) eV, \(B_0=1.8\) T,
\(\nu=2.5\times10^5\) s\(^{-1}\), \(k_s=-12\) m\(^{-1}\),
\(k_\parallel'=-5\) m\(^{-2}\), gradient lengths 0.15 m (\(n\)), 0.08 m
(\(T_e\)), 0.30 m (\(T_i\)), all decreasing outward; \(L=20\) mm,
\(w=5\) mm. Then \(\omega_{*n}=3.33\times10^4\) s\(^{-1}\) and
\(\lambda=\tilde\omega/\omega_{*n}\).

**Tests** (`test_layer_gyrofluid_linear`):

| Check | Bound |
|---|---|
| pointwise electron response against the closed-form elimination of \(T\), \(q\), \(N_e\) (written in the test), 5 values of \(k_\parallel\) and 2 of \(\tilde\omega\) | \(10^{-10}\) |
| \(k_\parallel=0\): \(N_e=v_r[n_0'\phi_e+(n_0/T_{e0})T_{e0}'\Omega_e]/(i\tilde\omega)\) and \(J_\parallel\) from Ohm's law alone | \(10^{-13}\) |
| residual of quasi-neutrality with the solution, operators applied by an independent discrete Fourier sum | \(10^{-9}\) of the largest term |
| \(\Phi\) odd and \(J_\parallel\) even in \(x\) | \(10^{-8}\) |
| conjugate symmetry: \(\tilde\omega\to-\tilde\omega\), \(k_s\to-k_s\), \(k_\parallel'\to-k_\parallel'\) conjugates \(\Phi\) and \(J_\parallel\) | \(10^{-10}\) |
| regression: \(I_\parallel\) and \(\Phi(2.5\ \mathrm{mm})\) at \(n=512\), \(\lambda=0.5,\,0.95,\,1.5,\,-2.4\) | \(10^{-6}\) |
| \(n=512\) against \(n=1024\) at \(\lambda=0.95\) | \(10^{-5}\) |
| \(|I_\parallel|\) has a minimum for \(0.8<\lambda<1.1\), below 0.4 of its value at \(\lambda=0.6\) | location, depth |
| bad input and \(\tilde\omega=0\) return their status | status |

**Kinetic comparison** (`test_layer_gyrofluid_kinetic`, gate LG-G6). The
same window for `milca_kinetic_layer_cylinder` (Gaussian units,
\(\omega_E=-\tilde\omega\), \(E_r=-\omega_EB_0/(k_sc)\), energy-conserving
collision model, 512 points, 257 radial harmonics, ion collision frequency
\(3\times10^3\) s\(^{-1}\)). \(I_\parallel\) of the two models is compared
as a complex number:

| Rotation | \(|I_\parallel^{\rm gf}/I_\parallel^{\rm kin}-1|\) | Bound in the test |
|---|---|---|
| \(0.5\le\lambda\le3\) (ion side) | 0.1 to 0.8 %, phase within \(0.5^\circ\) | 1.2 % at \(\lambda=0.5,\,0.95,\,1.5\) |
| \(0.3\le\lambda<0.5\) | up to 1.5 % | none |
| \(-3\le\lambda\le-0.5\) (electron side) | 5 to 21 %, phase up to \(8^\circ\) | 20 % at \(\lambda=-2.4\) (found 15 %) |

Both models have the minimum of \(|I_\parallel|\) at \(\lambda=0.95\) (steps
of 0.05) with the same value within 0.1 %. The kinetic current at
\(\lambda=0.95\) changes by 1.2 % from 129 to 257 harmonics and by
\(2\times10^{-5}\) to 513, and by 0.2 % for ion collision frequencies from
\(3\times10^2\) to \(10^4\) s\(^{-1}\) (the gyrofluid ions have neither
collisions nor parallel motion). The electron-side difference does not
change with the radial resolution (\(\lambda=-2.4\) and \(-0.75\) at 513
harmonics). On a window twice as wide (\(L=40\) mm) the ion side is
unchanged (0.4 % at \(\lambda=0.95\), 0.2 % at 1.5) and the difference at
\(\lambda=-2.4\) stays (6 %, \(9^\circ\)); at \(\lambda=-0.75\) the
gyrofluid current itself changes by 40 % and the kinetic one by 6 %, so
neither is a window-independent value there. The origin of the
electron-side difference is open.

## Stage LG2: transport terms and matching

Module `milca_layer_gyrofluid_shielding`.

**Transport terms in the linear response.** With the classical term
(\(D_e\)) and the diffusion of the perturbation (\(D_\perp\) on a declared
subset of the seven moments), the rates
\(\delta_f=(D_e[f\ \text{electron}]+D_\perp[f\ \text{declared}])\,k_\perp^2\)
are added to \(-i\tilde\omega\) in the equation of each moment \(f\); the
classical term acts on \(N_e-(en_0/T_{e0})\phi_e\) and
\(\Theta_e-e\Omega_e\), which adds the sources
\(D_ek_\perp^2(en_0/T_{e0})\phi_e\) and \(D_ek_\perp^2e\Omega_e\). The
electron moments are then no longer local in \(x\).

**Fourier form.** In the basis \(\exp(ik_lx)\) the rates and operators
are diagonal and, on the window of LG1,
\(ik_\parallel f\to(\kappa/2)(\hat f_{l-1}-\hat f_{l+1})\),
\(\kappa=k_\parallel'L/\pi\), with \(l\pm1\) taken modulo \(n\). The
moments without parallel coupling are eliminated mode by mode:

\[
\begin{aligned}
\Theta_e&=\frac{-v_r[T_{e0}'\Gamma_{1e}+(T_{e0}n_0'/n_0+c_eT_{e0}')\Gamma_{2e}]+D_ek_\perp^2e\Gamma_{2e}}{-i\tilde\omega+\delta_{\Theta_e}}\,\Phi,\\
N&=\frac{-v_r[n_0'\Gamma_1+(n_0/T_{i0})T_{i0}'\Gamma_2]}{-i\tilde\omega+\delta_N}\,\Phi,\qquad
\Theta=\frac{-v_r[T_{i0}'\Gamma_1+(T_{i0}n_0'/n_0+c\,T_{i0}')\Gamma_2]}{-i\tilde\omega+\delta_\Theta}\,\Phi ,
\end{aligned}
\]

and quasi-neutrality gives \(\hat\Phi_l=\chi_l\hat N_{e,l}\) mode by mode.
What remains is one linear system for \((N_e,u,T,q)_l\) with \(4\times4\)
blocks that couple \(l\) to \(l\pm1\) only (block tridiagonal with the
cyclic corner). The constant \(B_r\) drives \(l=0\). The system is
assembled in the scaled units of LG1 and solved densely; the banded
solve is an optimisation that is not part of this stage. For
\(\delta_f=0\) the result equals LG1, which eliminates the electron
moments point by point in \(x\) instead.

**Classical diffusivity.** \(D_e=\rho_e^2\nu=T_{e0}m_e\nu/(eB_0)^2\) with
the \(\nu\) of the surface is provided as a function; the value is an
input of the response.

**Matching.** Constant-\(\psi\): with \(B_x=ik_s\psi\) and
\(\nabla^2A=-\mu_0J_\parallel\), the layer has
\(\Delta_{\rm layer}=[\psi']/\psi_s=-i\mu_0k_sI_c/B_s\) with
\(I_c=\int_{|x|\le L/2}J_\parallel dx\) (the second resonance of the
periodised \(k_\parallel\) at \(|x|=L\) is outside). The outer solution
is represented by one number \(\Delta'_0<0\) and the field \(B_{\rm
full}\) it would give at the surface without a layer current:
\(\Delta'_0(\psi_s-\psi_{\rm full})=\Delta_{\rm layer}\psi_s\), so

\[
S=\frac{B_s}{B_{\rm full}}=\frac{\Delta'_0}{\Delta'_0-\Delta_{\rm layer}} .
\]

\(\Delta_{\rm layer}\) and \(S\) are a generated leaf. \(n\) is a multiple
of 4 so that \(|x|=L/2\) is a grid point. The source of \(\Delta'_0\) (an
outer solution of the response lane) is not part of this stage.

**Tests** (`test_layer_gyrofluid_shielding`, reference surface):

| Check | Bound |
|---|---|
| no transport terms: \(\Phi\), \(J_\parallel\) equal LG1 (\(n=256\), \(\lambda=0.95\) and \(-2.4\)) | \(10^{-9}\) |
| no shear (\(k_\parallel'=0\)): \(J_\parallel=-en_0u_0\) constant, \(u_0\) from Ohm's law with \(\nu-i\tilde\omega+(D_e+D_\perp)k_s^2\); \(\Phi=0\) | \(10^{-13}\) |
| residual of the four moment equations and of quasi-neutrality in real space, operators by an independent Fourier sum, \(k_\parallel(x)\) as a product, with \(D_e\) and \(D_\perp\) on all moments | \(10^{-9}\) |
| the same with \(D_\perp\) on a subset (ions only; \(N_e\) only) | \(10^{-9}\) |
| \(D_e\) of the reference surface | \(3.2903\times10^{-4}\) m\(^2\)/s |
| matching: \(I_c=0\) gives \(S=1\); \(B_s(\Delta'_0-\Delta_{\rm layer})=\Delta'_0B_{\rm full}\); tangent against differences | \(10^{-14}\); \(10^{-7}\) |
| regression (\(\Delta'_0=-2|k_s|\), \(\lambda=0.95\) and 0.5): \(I_c\) and \(S\) for \(D_e\); \(D_\perp=10^{-3}\), \(10^{-2}\) on all; both; \(D_\perp=10^{-2}\) on \(N_e\) only | \(10^{-5}\) (\(n=256\)) |
| the same without transport terms and with \(D_\perp=10^{-2}\) on the ions only | \(10^{-4}\) (\(n=512\)) |
| depth \(|I_c|(0.95)/|I_c|(0.5)\): below 0.45 without transport, 0.5 to 0.7 with \(D_e\), above 1 with \(D_\perp=10^{-2}\) m\(^2\)/s on all | value |
| negative diffusivity, \(n\) not a multiple of 4 in the matching, \(\Delta'_0=0\) | status |

## Stage LG3: static nonlinear state at a prescribed field

Module `milca_layer_gyrofluid_steady`.

**Problem.** Fields \(f(x,y)=\sum_{h=-H}^{H}F_h(x)e^{ihk_sy}\),
\(F_{-h}=F_h^*\), for the seven moments, each \(F_h\) on the window of LG1
in the basis \(\exp(ik_lx)\), \(|l|\le K\), \(3K\le n-1\). The equilibrium
potential \(\phi_0'=-\tilde\omega B_0/k_s\) carries the rotation, the
background gradients are those of the surface, \(A_0'(x)\) is the
periodised shear of LG1 and the perturbation field is
\(B_x=\mathrm{Re}(B_se^{ik_sy})\) with a prescribed complex \(B_s\). The
state is static in this frame: the model equations with \(\partial_t=0\)
and the terms below, projected on the retained \((l,h)\). The quadratic
terms are evaluated on \(n\times(3H+1)\) points, which makes the
projection exact.

**Terms beyond the model section.** Classical term (\(D_e\)) on all
harmonics and \(D_\perp\) on \(h\ne0\) as in LG2. On the \(y\)-average
(\(h=0\)): \(D_a\partial_x^2\) on \(N_e,T,\Theta_e,N,\Theta\) and
\(D_{a\parallel}\partial_x^2\) on \(u,q\); the separate viscosity is not
part of this stage. Inertia factor \(M\ge1\): for \(h=0\) the term
\((M-1)(en_0/T_{i0})b\) is added to the quasi-neutrality operator (fluid
polarization of a flow that is \(M\) times heavier than the \(E\times B\)
flow; \(M=(B/B_\theta)^2\) corresponds to the QL-Balance code of KAMEL
for the balance equations of H14, where the change of the radial electric
field is carried by toroidal rotation; this was checked in that code, not
in the paper). Default \(M=1\).

**Absorbing region (numerical option).** \(-\sigma(x)f\) on all moments
and harmonics, \(\sigma=0\) for \(|x|\le x_0\) rising as
\(v^3(10-15v+6v^2)\), \(v=(|x|-x_0)/(L-x_0)\), to \(\sigma_{\max}\) at
the second resonance \(|x|=L\). It removes the mirror layer of the
periodised shear. Default off. Without it the \(y\)-average at \(l=0\)
has no equation of its own (the moments are conserved) and is set to
zero.

**Solution.** Unknowns: the real and imaginary parts of the retained
coefficients (\(h=0\): \(l\ge0\) only), in the units of LG1. Newton's
method with the full Jacobian, solved densely; the step is halved until
the residual norm falls. The Jacobian is exact: its columns are the
tangent of the residual, with the pointwise quadratic terms as a
generated leaf (`gyrofluid_static_rates`, primal and JVP). Convergence:
\(|\delta x|\le\) tolerance \(\times|x|\) for the full Newton step. Size: \(7(2K+1)(2H+1)\)
real unknowns, e.g. 20 000 for \(n=256\), \(H=8\) (3 GB). The solve is
direct (dense LU).

**Outputs.** The harmonics \(A_h(x)\) with
\(f=\mathrm{Re}\sum_{h\ge0}A_he^{ihk_sy}\); the layer current
\(-en_0\int A_1[u]\,dx\) over a width; the gradient of the \(y\)-average
of a moment.

**Tests** (`test_layer_gyrofluid_steady`, reference surface, \(L=20\)
mm):

| Check | Bound |
|---|---|
| residual is quadratic: \(R(a+v)-R(a)-J(a)v=R(v)-R(0)-J(0)v\) for random \(a,v\) | \(10^{-12}\) |
| \(J(a)v\) against central differences of \(R\) | \(10^{-7}\) |
| \(B_s=0\): the unperturbed state is a solution | exact |
| small amplitude (\(|B_s|=10^{-12}\) T, \(n=256\), \(H=1\), \(D_\perp=10^{-2}\) m\(^2\)/s): \(N_e\), \(u\), \(T\), \(q\) of the first harmonic and the layer current equal LG2. LG2 retains all \(n\) radial modes, LG3 those up to \(n/3\); the difference is \(2\times10^{-2}\) at \(n=64\), \(10^{-6}\) at \(n=128\) and round-off at \(n=256\) | \(10^{-10}\) |
| second harmonic and mean gradient scale with \(B_s^2\) between \(B_s=10^{-9}\) and \(2\times10^{-9}\) T | 1 % |
| the solution has residual below \(10^{-9}\) of \(|R(0)|\); second solve from the solution takes one step | status |
| regression (\(\lambda=0.95\), \(n=64\), \(D_e\), \(D_a=D_{a\parallel}=1\) m\(^2\)/s): layer currents over 5 mm and \(L/2\), mean gradients, harmonics 1 and 2 of \(u\) at \(B_s=10^{-6}\) T (\(H=2\)) and \(2\times10^{-6}\) T (\(H=4\)) | \(10^{-7}\) |
| the same with absorbing region, \(M=98.5\) and \(D_\perp=10^{-3}\); and at \(\lambda=0.5\) with \(D_a=0.3\), \(D_{a\parallel}=0.1\) | \(10^{-7}\) |
| translation in \(y\): \(B_se^{i\alpha}\) gives \(A_he^{ih\alpha}\) (relative to the largest harmonic of each moment) | \(10^{-8}\) |
| invalid input; iteration limit reached | status |

The independent oracle is the linear limit against LG2.

## Stage LG4: matching and growth rates

Module `milca_layer_gyrofluid_steady`.

**Matched state.** The outer solution is represented as in LG2 by
\(\Delta'_0<0\) and \(B_{\rm full}\). \(B_s\) becomes an unknown with the
equation

\[
B_s=B_{\rm full}+\frac{i\mu_0k_sen_0}{\Delta'_0}\int_{|x|\le L/2}A_1[u]\,dx ,
\]

which is the constant-\(\psi\) relation of LG2 for the first harmonic of
the nonlinear current (trapezoid on the grid, \(n\) a multiple of 4).
Newton's method on the state and \(B_s\) together; the two added columns
of the Jacobian are the tangent of the residual with respect to \(B_s\),
the two added rows the relation above. Output \(B_s\); the shielding
factor is \(S=B_s/B_{\rm full}\).

**Growth rates.** For perturbations \(\propto e^{\gamma t}\) of a static
state at fixed \(B_s\), \(\gamma\) are the eigenvalues of the Jacobian of
LG3 (the moment equations are \(\partial_tf=R(f)\)). Output: the largest
\(\mathrm{Re}\,\gamma\), the \(|\mathrm{Im}\,\gamma|\) of that eigenvalue
and the number of growing eigenvalues. A perturbation of harmonic \(h\) of
the unperturbed state with eigenvalue \(\gamma\) has the frequency
\(\mathrm{Im}\,\gamma+h\tilde\omega\) in the frame of the \(E\times B\)
flow, so \(\mathrm{Re}\,\gamma\) does not depend on \(\lambda\) there. The
growth rates are a property of the model on the given grid; they are not
converged with the radial resolution in the cases examined, and with
matching the inductive response of \(B_s\) is not included.

**Not in this stage.** The energy ledger of the static state and the
separate viscosity of the mean.

**Tests** (`test_layer_gyrofluid_steady`, reference surface,
\(\Delta'_0=-2|k_s|\)):

| Check | Bound |
|---|---|
| small amplitude (\(n=256\), \(H=1\), \(D_\perp=10^{-2}\) m\(^2\)/s): \(B_s/B_{\rm full}\) equals \(S\) of LG2 | \(10^{-10}\) |
| the matched state satisfies the relation above with the layer current of the state; a solve at fixed \(B_s\) from zero gives the same state | \(10^{-12}\); \(10^{-8}\) |
| regression: \(S\) at \(\lambda=0.95\), \(B_{\rm full}=1.5\times10^{-5}\) T (\(H=2\)) and \(3\times10^{-5}\) T (\(H=4\)), and at \(\lambda=0.5\), \(2\times10^{-5}\) T | \(10^{-7}\) |
| growth rates of the unperturbed state at \(\lambda=0.95\) and 1.5: equal; frequency differs by \(h\,\Delta\tilde\omega\) with integer \(h\) | \(10^{-8}\) |
| regression: largest growth rate and its frequency at \(B_s=0\), \(10^{-6}\) T (\(H=2\)) and \(2\times10^{-6}\) T (\(H=4\)) | \(10^{-6}\) |
| tangent of the residual with respect to \(B_s\) against a difference of full size (the residual is linear in \(B_s\)) | \(10^{-10}\) |
| \(\Delta'_0=0\), \(n\) not a multiple of 4 | status |

## Stage LG5: parallel ion flow

Option `ion_flow` of LG3 and LG4, default off; without it the state and
all results of LG3 and LG4 are unchanged.

**Moments.** Parallel ion velocity \(U\), parallel ion temperature
\(T_\parallel\) and parallel ion heat flux \(Q\), advected as \(N\) by the
gyro-averaged potential \(\phi_G\), with \(d_G/dt=\partial_t+[\phi_G,\cdot]/B_0\):

\[
\begin{aligned}
\frac{d_GN}{dt}&=\dots-n_0\nabla_\parallel U,\\
m_i\frac{d_GU}{dt}&=-\nabla_\parallel\Big(e\phi_G+\frac{T_{i0}N+n_0T_\parallel}{n_0}\Big)+m_e\nu(u-U),\\
\frac{d_GT_\parallel}{dt}&=-2T_{i0}\nabla_\parallel U-\frac{\nabla_\parallel Q}{n_0},\\
\frac{d_GQ}{dt}&=-\frac{3n_0T_{i0}}{m_i}\nabla_\parallel T_\parallel-\nu_QQ.
\end{aligned}
\]

The dots are the terms of the model section. \(N\) and \(T_\parallel\)
carry the background gradients \(n_0'\) and \(T_{i0}'\), \(\phi_G\) the
equilibrium potential. The electron momentum equation has \(-m_e\nu(u-U)\)
in place of \(-m_e\nu u\), so that the friction conserves the parallel
momentum of the two species. The current is \(-en_0(u-U)\), in the
matching of LG4 and in the layer current.

**Closure.** \(\nu_Q=3\nu_i+4\alpha|k_\parallel(x)|v_{Ti}\) with
\(v_{Ti}^2=T_{i0}/m_i\), \(\alpha=0.445\) (inputs `ion_collision_rate`,
`ion_landau`) and the periodised \(k_\parallel(x)\) of LG1. This is the
Landau-fluid form of HP90 with the wave number of the
unperturbed field. Inside an island the field lines are not the
unperturbed ones; there the damping rate is an assumption of this stage.

**Transport terms.** \(h=0\): \(D_a\) on \(T_\parallel\),
\(D_{a\parallel}\) on \(U\) and \(Q\), with the gradient-driven factor of
LG3 when it is on. \(h\ne0\): \(D_\perp\) on the three moments when it
acts on \(N\). No classical term.

**Not in this stage.** The coupling of \(T_\parallel\) to \(\Theta\), the
energy identity with the ion flow, ion-ion collisions other than
\(3\nu_i\) on \(Q\), and the linear stages LG1 and LG2 with ion flow (the
linear response with ion flow is the small-amplitude state).

**Implementation.** The pointwise terms are the generated leaf
`gyrofluid_static_ion_rates` (primal and JVP); the damping of \(Q\) is
applied on the grid, the friction in the Fourier basis. State:
`c(l, h, 8:10)` in units \(v_{Ti}\), \(T_{i0}\), \(n_0T_{i0}v_{Ti}\).

**Tests** (`test_layer_gyrofluid_ion_flow`, reference surface):

| Check | Bound |
|---|---|
| without shear, \(y\)-average of one ion moment with one radial mode: every added term of the residual against its formula; force and heat-flux drive of the background | \(10^{-12}\) |
| damping of \(Q\) with shear against the sum over the grid; none for \(\alpha=0\) | \(10^{-12}\) |
| residual quadratic; tangent against central differences; tangent in \(B_s\) (with absorbing region) | \(10^{-12}\); \(10^{-7}\); \(10^{-10}\) |
| the same flow as \(U\) and as \(u\) gives opposite layer currents | \(10^{-14}\) |
| Newton solution: residual; ion flow linear in \(B_s\); matched state satisfies the relation of LG4 with the current of both species | \(10^{-9}\); \(10^{-4}\); \(10^{-12}\) |
| 7 moments without the option; negative rate or coefficient | status |

The linear effect of the ion flow on \(S\) is not gated here: it is a
result, not a property of the implementation.

## Stage LG6: frequency from a force balance

`lg_steady_solve_balanced`. At a prescribed \(B_s\) the state and the
frequency solve the equations of LG3 together with

\[
\tilde\omega=\tilde\omega_0+c\,F,\qquad
F=\tfrac12\mathrm{Re}\,(B_s^*I_c)\ \ [\mathrm{N/m^2}],
\]

with \(I_c\) the layer current over \(|x|\le L/2\) as in LG4 and the
coefficient \(c\) an input. \(F\) is the force per area of the field on
the layer in the \(y\) direction; how a static momentum balance outside
the layer turns it into \(c\) is the caller's model. \(\tilde\omega\)
enters the residual through the equilibrium potential only, and the
derivative is exact (the residual is linear in it). Newton's method as in
LG3 with one more unknown; \(n\) a multiple of 4. The drive that belongs
to the state follows from the relation of LG4. A state with a prescribed
drive and this balance is not part of the stage.

**Tests** (`test_layer_gyrofluid_balance`):

| Check | Bound |
|---|---|
| derivative of the residual with respect to \(\tilde\omega\) against a difference, with and without absorbing region | \(10^{-10}\) |
| \(c=0\): frequency unchanged, state of LG3 | \(10^{-14}\); \(10^{-9}\) |
| \(c\) for a 10 % change: the result satisfies the relation and the residual of LG3 at the new frequency vanishes | \(10^{-12}\); \(10^{-9}\) |
| \(n\) not a multiple of 4 | status |

## Derivatives and certification

Local leaves (closure functions, moment coupling, ledger terms) are
FortSym-generated with primal, JVP and VJP. The linear response carries its
residual. Settled nonlinear states carry the residual of the steady
equations; no deterministic
enclosure is claimed.

## Model limits

Parallel ion flow only with the option of LG5; no ion Landau damping
beyond its closure.

One rational surface, slab, single helicity. Constant-\(\psi\) matching to
an outer solution. Islands wider than \(\rho_i\) have no kinetic reference
yet. Results at island widths comparable to the box are not accepted.

## Sources

- **H14:** Heyn et al., Nucl. Fusion 54, 064005 (2014),
  [10.1088/0029-5515/54/6/064005](https://doi.org/10.1088/0029-5515/54/6/064005).
  Quasilinear balance equations.
- **S10:** Scott, Phys. Plasmas 17, 102306 (2010),
  [10.1063/1.3484219](https://doi.org/10.1063/1.3484219). Energy-conserving
  gyrofluid form, pairing of potentials and moments.
- **W09:** Waelbroeck, Hazeltine and Morrison, Phys. Plasmas 16, 032109
  (2009), [10.1063/1.3087972](https://doi.org/10.1063/1.3087972).
  Electromagnetic gyrofluid model, \(A\) not gyro-averaged.
- **LB58:** Lenard and Bernstein, Phys. Rev. 112, 1456 (1958),
  [10.1103/PhysRev.112.1456](https://doi.org/10.1103/PhysRev.112.1456).
- **D64:** Dougherty, Phys. Fluids 7, 1788 (1964),
  [10.1063/1.2746779](https://doi.org/10.1063/1.2746779).
- **B65:** Braginskii, Transport processes in a plasma, in Reviews of
  Plasma Physics 1, ed. Leontovich (Consultants Bureau, New York, 1965), 205.
- **M23:** Markl, Ulbl, Albert et al., Nucl. Fusion 63, 126007 (2023),
  [10.1088/1741-4326/acf20c](https://doi.org/10.1088/1741-4326/acf20c).
- **M26:** Markl, Kasilov and Albert, J. Plasma Phys. (2026),
  [10.1017/S0022377826102591](https://doi.org/10.1017/S0022377826102591).
- **HP90:** Hammett and Perkins, Phys. Rev. Lett. 64, 3019 (1990),
  [10.1103/PhysRevLett.64.3019](https://doi.org/10.1103/PhysRevLett.64.3019).
  Landau-fluid closure of the heat flux (stage LG5).
- KAMEL, [itpplasma/KAMEL](https://github.com/itpplasma/KAMEL) commit
  07c5e05f, MIT licence: collision frequencies and the collision operator
  of KIM (parallel velocity only), comparator for the linear limit.
