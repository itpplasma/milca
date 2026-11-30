# S0 physical-mass spectrum: plasma-volume slice

`milca_s0_volume` assembles the fixed-pressure (`gamma=0`)
[displacement Hessian](ideal-xi.md) and physical kinetic inertia in a supplied
Galerkin space. `milca_s0_spectrum` uses
[FortNum](https://github.com/lazy-fortran/fortnum) eigen iterations and
[FortSparse](https://github.com/lazy-fortran/fortsparse) factors. Results are
candidates without bounds. For exp(-i omega t),

\[
K_{ij}=\int L_4(\nabla\xi_j,\nabla\xi_i^*)\,dV,\qquad
M_{ij}=\int\rho\,\xi_j\cdot\xi_i^*\,dV,\qquad Kx=\omega^2Mx.
\]

K is the Hessian, twice the complex modal delta-W quadratic form. Inertia uses
the same physical-volume and Fourier convention, so their common factor
cancels. Negative omega-squared corresponds to gamma=sqrt(-omega-squared).
Density is physical input, not a Euclidean coefficient norm.

`s0_assemble_volume` takes connectivity `dof(nb,ne)`, physical weights
`weight(nq,ne)`, fields `b(3,nq,ne)`, `p(nq,ne),rho(nq,ne)`, basis values
`value(3,nb,nq,ne)` and physical gradients `gradient(3,3,nb,nq,ne)`, all in
the same physical orthonormal frame. Cylindrical callers can use
`xi_gradient_n`, including its basis-rotation terms. DOF zero means a
homogeneous essential constraint and other indices are 1..ndof. Weights include
the physical Jacobian and integration period. Density, weights and
permeability must be positive and finite. Vacuum requires a separate operator.

One Hermitian element triangle is evaluated and reflected, with real quadratic
diagonals as the LDLH factorization requires. Storage/work are O(ne nb^2) /
O(ne nq nb^2) plus caller-owned basis tables, and no dense global matrix is
formed. Returned full CSC matrices share one pattern, including stored zeros.
The caller owns boundary conditions, gauge elimination and an admissible
basis. Mass has generated FP64/FP32 primal/JVP/VJP leaves and stiffness uses
KS3's leaves.

`s0_prepare(pencil,K,M,sigma,report)` requires full Hermitian matrices with
the same pattern and positive-definite M. It retains factors of M and
K-sigma M. Sigma has units of omega-squared, so omega_target**2 targets a
complex frequency. Real shifts use LDL^H and expose below/at/above counts.
By Sylvester's law of inertia the negative pivots count eigenvalues below
sigma when M is positive definite. Floating-point counts are not interval
certificates. A singular shift cannot be factorized. Complex shifts use
general supernodal LU and leave inertia
unavailable.

`s0_solve` uses Lanczos for real and Krylov-Schur for complex shifts.
Eigenvectors are in the supplied DOF basis with M normalization. Residuals
are norms of the original equation Kx-omega-squared Mx, and stopping uses
Hermitian column-sum bounds:
||r|| <= tol (||K||_1+|omega-squared| ||M||_1) ||x||.

`gen/gen_s0.f90` holds exact inertia/force and rigid-cylinder identities.
Reference spectra are the exact P1 generalized sine spectrum, the continuous
shear-Alfven limit with second-order eigenvalue convergence, the local
multiplication operator omega_A^2=k_parallel^2 v_A^2, and a torsional
cylindrical annulus with Bz=1+r, p+Bz^2/(2mu)=constant. Its cross term is a
boundary term that vanishes under essential constraints. Discrete eigenvalue
tolerances follow the residual and M >= rho h/3 I. Cell spectra approximate
the continuum. The rigid long-wavelength uniform-current cylinder oracle
gamma^2=2q(1-q)/rho (unit radius, mu=1) needs boundary terms that the volume
assembler does not supply.

## Solved GS state to a fixed-wall m=1 kink

`milca_s0_gs_space` supplies a radial-P1 displacement space for a circular
meridional disk revolved about the symmetry axis. `s0_gs_tables` samples the
core GS state's field evaluator in one batch, never analytic fields, and
reorders its `(R,Z,phi)` field to S0's `(R,phi,Z)` frame. `s0_gs_assemble`
passes these tables to the volume assembler. A disk reaching R=0, n=0 and
nonpositive density are rejected.

The displacement is

\[
\xi=e^{i\theta+in\phi}
 [u(r)e_r+i v(r)e_\theta+i w(r)e_\phi],\qquad
R=R_0+r\cos\theta,\quad Z=r\sin\theta.
\tag{S2.1-1}
\]

Here `e_theta` lies in the meridional plane. Three continuous radial P1
amplitudes are independent away from the axis. At r=0 one combined basis
enforces **u(0)=v(0), w(0)=0**, a regular transverse translation, and removes
the duplicate axis coefficient. All three
amplitudes vanish at the wall r=a. This is a conforming trial space for a
fixed conducting wall, with no plasma/vacuum interface, vacuum inertia or
external-kink surface term. There is no vector-potential gauge variable:
parallel displacements retain their kinetic mass and approach the gamma=0
neutral subspace. The mass matrix is positive definite.

`gen/gen_s0_gs_space.f90` emits the physical values, R/Z derivatives and polar
volume Jacobian, with JVP/VJP leaves. The adapter reuses `xi_gradient_n` for
the toroidal derivative and frame rotation and FortFEM's line basis for radial
P1. Quadrature uses four Gauss points per radial cell and a periodic angular
trapezoidal rule. A composed GS-to-mode parameter sensitivity is not provided.

### Matched cylinder and independent oracle

The GS solver solves a torus: `initialize_gs` requires R>0 and its operator is
Delta-star. The synthetic family solves the forward GS equation from a zero
seed with psi=0 on r=a=2 and

\[
\mu_0=\rho=1,\quad p'=-3/R_0,\quad FF'=R_0,\quad
F_{\rm edge}=R_0\sqrt{a^2+1/4}.
\tag{S2.1-2}
\]

Its large-aspect-ratio cylinder limit is

\[
B_r=0,\quad B_\theta=r,\quad B_z=\sqrt{1/4+r^2},\quad
p=\tfrac32(a^2-r^2),\quad k=n/R_0=-0.4,
\tag{S2.1-3}
\]

with exact radial force balance
`p_r + Btheta*(Btheta_r+Btheta/r) + Bz*Bz_r = 0` and the
**gamma_adiabatic=0** perturbation pressure law. With
`tau_A=a*sqrt(mu0*rho)/Btheta(a)=1`, the independent reference gives
`omega^2=-0.1949752661` and `gamma*tau_A=0.4415600368`. This is a fixed-wall,
pressure-carrying ideal m=1 kink, not the uniform-current vacuum external kink.

`test/support/s0_cylinder_oracle.f90` assembles the Eulerian force form
independently of S0, with Q=curl(xi cross B), the analytic current and the
pressure gradient. Following [Bernstein et al. (1958)](https://doi.org/10.1098/rspa.1958.0023),
Eqs. (2.24), (2.30), (3.8) and (3.13), without gravity and with gamma=0,

\[
2\delta W=\int [|Q|^2/\mu_0-\xi^*\cdot(J\times Q)
                 +(\nabla\cdot\xi^*)(\xi\cdot\nabla p)]\,dV.
\tag{S2.1-4}
\]

It uses continuous P2 u and a discontinuous P2 amplitude along the unit
perpendicular `(Bz*e_theta-Btheta*e_z)/|B|`, eliminating the parallel neutral
motion by `w=-Btheta*v/Bz`, with the physical inertia of all three components.
The unit direction keeps the mass well scaled as Bz tends to zero. In the
cylindrical energy form only u has radial derivatives, so tangential wall
traces have no independent meaning. The all-zero-wall H1 spaces of S0 approach
this normal-wall problem through a tangential boundary layer. This gives
first-order eigenvalue and half-order profile convergence instead of the P1
second-order eigenvalue rate.

Two analytic limits check the oracle. Btheta=0 and constant Bz give
`omega^2=k^2*Bz^2/(mu0*rho)=0.04` on divergence-free transverse displacements,
directly from (S2.1-4). The P2 pair represents `v=(r*u)'` exactly. The second,
unstable limit sets Btheta=r, Bz -> 0 and |k| -> infinity with |k Bz| -> 0.
For Bz=0, m=1 and gamma=0, integrating (S2.1-4) by parts with u(a)=0 gives

\[
K=\int_0^a r[(krw-ru'+u)^2+w^2-3u^2]dr,\qquad
M=\int_0^a r(u^2+w^2)dr.
\tag{S2.1-5}
\]

Thus K+3M is nonnegative. Smooth u supported away from axis and wall with
`w=(r*u'-u)/(k*r)` shows that the lowest omega-squared tends to -3, so
**gamma -> sqrt(3)**. Bz stays small but positive to retain the regular-axis
perpendicular frame, and |k Bz| is a separate limit parameter. The finite-k
reference (S2.1-3) has no analytic growth value.

### Scope

The fixed-wall kink case is the cylinder limit of a single-m admissible Ritz
space. It does not resolve toroidal coupling to other poloidal harmonics or
count instabilities in other m sectors. No device stability conclusion,
free-boundary threshold, continuous spectral certificate or eigenvalue
sensitivity follows.

## AE1 local toroidal continuum

`s0_toroidal_continuum_gap` treats the cold, large-aspect-ratio circular
field-line model

\[
-D_\parallel^2\Phi=\frac{\omega^2}{v_A^2}
 (1+2\epsilon\cos\theta)\Phi,\qquad
D_\parallel=R^{-1}(\partial_\zeta+q^{-1}\partial_\theta).
\]

Retaining adjacent harmonics exp[i(m theta - n zeta)] gives
K = rho v_A^2 diag(k_m^2,k_{m+1}^2),
M = rho [[1,epsilon],[epsilon,1]], with
k_m=(m/q-n)/R. At q=(m+1/2)/n the cylindrical frequencies cross at
omega0=v_A/(2qR). Toroidicity opens the local gap
omega_minus^2=omega0^2/(1+epsilon),
omega_plus^2=omega0^2/(1-epsilon),
from the characteristic determinant
(omega0^2-lambda)^2-epsilon^2 lambda^2.
`gen_s0` derives the blocks from the energy and inertia Hessians and proves
the angular Laurent constant, line bending, both edge roots and the
characteristic polynomial exactly.

The reference case is a flat-q annulus (q=3/2, m=1,2, n=1, R=10, r=0.5..1.5,
rho=1.3, v_A^2=2.1). P0 radial cells average epsilon=r/R exactly. Shifts
inside the gap target each edge, and inertia counts one lower branch per cell.
Discrete eigenvalue tolerances follow the residual and
M >= rho h (1-r_outer/R) I. Refinement converges the sampled continuum support
edges at first order to the inner-surface analytic edges. This is not
convergence of an isolated eigenfunction.

This reduced local continuum model is not the complete toroidal ideal-MHD
operator. It neglects pressure/acoustic coupling, Shafranov shift, other
harmonics and second-order aspect-ratio terms, and supplies no radial envelope
or discrete global TAE mode. The leading-order gap width is
O(epsilon omega0). Higher-order accuracy of the edge expressions holds only
within the retained model.

## Rigid external-kink growth

`s0_external_kink_rigid_growth` projects the free-boundary Schur energy onto
the two degenerate real phases of the rigid helical trial. It integrates
rho*dV on the curved plasma mesh, not the free-boundary solver's coefficient
metric, and solves that physical-mass pencil with S0. The cylinder oracle is

lambda=[q^2-1+f(ka)(q-1)^2]/rho, f=K1(ka)/(K1(ka)+ka K0(ka)), ka=0.1.

The seven exact kink identities fix its equilibrium, vacuum/surface split and
ka->0 Shafranov limit. Increasing toroidal aspect ratio approaches the
cylinder at fixed mesh and ka. The result is a rigid-subspace growth
estimate, not the full external-kink eigenmode or an internal-kink result.
