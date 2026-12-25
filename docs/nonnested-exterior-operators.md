# Frozen exterior operator composition

`nonnested_exterior.f90` couples the NN2 closure and matrix-free actions to a
frozen exterior vacuum response. It does not cover full BEM assembly, general
interface geometry or a finite-beta free plasma boundary.

`nn_attach_exterior` builds the swept-meridian interface and coils with
[FortFEM](https://github.com/lazy-fortran/fortfem). The vacuum pilot
`nonnested_exterior_3d_vacuum_pilot` compares it with direct Biot-Savart at
interior points. Virtual casing over the swept boundary uses trapezoidal quadrature with the
kernel 1/(4 pi r) and must reproduce the interior field and vanish outside the
boundary. A geometrically displaced seed needs a finite-pressure case, because
the vacuum problem is linear.

`nn_attach_exterior_operators` factors only the frozen algebra. The caller
supplies a positive symmetric exterior energy matrix S, the physical
normal-moment map T, the coil normal moments g and the interior coil volume
load. The routine checks finiteness, dimensions, symmetry and the restriction
to boundary columns. It does not check positive definiteness, quadrature
accuracy or the physical construction of T.

## Orientation and measure

The consumer uses B_response = -grad(u), with

    S u = T a - g.

The exterior plus-gradient potential is Phi_ext = -u. Neither potential is the
ohmic potential of the NN2 electrical closure. The normal points out of the
computational interior. S is the positive exterior energy map, whose sign
differs from an exterior-domain outward derivative. No sign multiplier enters
comparisons.

S, T and g share one scalar trace basis. With dimensionless trace functions,
u has units T m, T a and g have units T m^2, and S has units m. The exterior
magnetic energy is

    (T a - g)^T S^(-1) (T a - g) / (2 mu0).

NN2 uses the toroidal mean, so the energy and both its derivatives carry one
factor 1/(2 pi):

    H = T^T S^(-1) T / (2 pi),
    d = T^T S^(-1) g / (2 pi).

The residual gains `(H a - d - volume_drive)/mu0`. Its Jacobian and JVP gain
`H/mu0`, and the VJP gains the transpose. Fixed-row masking and the reverse of
row reduction follow the NN2 coefficient pairing. The composition is linear and
adds no constitutive expression.

The response is a single-valued scalar gradient with zero periods. The
consumer therefore requires zero net toroidal current I_phi and rejects floating
internal conductors. A nonzero plasma current requires an explicit topological
harmonic response. The known coil field is kept separate.

## Sphere oracle

`nonnested_exterior_frozen_sphere_oracle` supplies synthetic boundary-column
maps in the trace basis n_x, n_y, n_z of a unit sphere. The exact exterior
potential is u = (c dot x)/r^3 with field

    B_response = [3 (c dot n) n - c] / r^3.

Thus S = 2 M with M = (4 pi/3) I. Six-axis angular integration is exact for the
degree-two energy integrands, and the radial integral is
`integral_1^infinity r^(-4) dr = 1/3`. The test compares this energy with the
Schur energy and checks its derivative, the normal and tangential signs, zero
net flux and a closed-loop gradient period. T is synthetic, so the oracle does
not test a toroidal FEEC trace construction.

The P2/P3 `nonnested_actions_exterior` cases compare the JVP with the assembled
Jacobian and central differences, and the VJP with the assembled transpose and
Euclidean pairing, at nonstationary states. They are operator checks, not
equilibrium solutions or error bounds.

## Fitted current and the vacuum reduction

An allocated frozen fit keeps the ohmic potential and loop voltage live even
when its scalar and weak pressure loads vanish, because a fit can carry signed
current at zero load (`island_fitted_exterior`). The harmonic regression uses
B_phi = F/R and d_seed = 0.37. Zero net toroidal current then requires

    V = -2 pi F d_seed / g_par,

so the test checks cancellation of the frozen drive by the ohmic current. At
the exactly harmonic state the D3 perturbation scale is zero and the normalized
force is undefined.

The pressure row is R_p(B,p) = A_p(B) p - F_p, where F_p contains the scalar and
frozen weak-flux drive on free rows. If F_p and all pressure seed and boundary
coefficients are exactly zero, p = 0 is invariant for every admitted nonnull B
and its derivative with respect to the other fields vanishes. The reduced
Newton system then holds the pressure increments at zero, which avoids roundoff
leakage from mixed LU. The reduction uses exact zero tests and keeps all
residual and merit gates. Electric potential, loop voltage and signed-current
equations stay live. Nonzero frozen pressure drive excludes the reduction. It is
an algebraic subspace of the model, not a vacuum-collar support law.

## Mapped wall of field period P

The wall $\Gamma$ is the image of the outer ring of the reference mesh under
the discrete map $X$. On a boundary edge the V0 trace of the map is a
polynomial of degree $k_0$ in the edge parameter $s$, so

$$X(s,\varphi) = x_\mathrm{ref}(s) + \sum_{i=0}^{k_0} L_i(s)\sum_b d_{ib}\,t_b(P\varphi) \tag{X1}$$

is exact with $L_i$ the Lagrange basis on $s_i = i/k_0$ and $t_b$ the real
Fourier blocks of the map. The flux of a reference 2-form through a
reference surface equals that of its physical image, so the normal moments
are taken on the reference wall:

$$T_{d,(b,j)} = \int_{\Gamma_\mathrm{ref}} \psi_d\, t_b(P\varphi)\, n\cdot v_j \, dS . \tag{X2}$$

$S$ is block circulant over the $P$ sectors, $S_{rs} = B_{s-r}$. A
$P$-periodic trace has equal sector values $u_r = u_0$, on which $S$ acts as
$S_0 = \sum_s B_s$. With $T_1$ the moments of one sector (the full-turn
moments accumulated on the sector-zero dofs, divided by $P$),

$$E_\mathrm{ext} = \tfrac12 (Ta)^T S^{-1} (Ta) = \tfrac{P}{2} (T_1a)^T S_0^{-1} (T_1 a),\qquad
H = \frac{P\,T_1^T S_0^{-1} T_1}{2\pi} . \tag{X3}$$

With the coil field as a background (curl free inside and outside $\Gamma$),
it cancels from $n\cdot B$ and $n\times H$ on $\Gamma$, so the exterior
carries no coil drive. `nn_attach_exterior_mapped` builds (X1) to (X3).

## Nystrom exterior of the smooth wall

`nn_attach_exterior_nystrom` replaces the panel map (X3) by the high-order
Nystrom discretisation of FortFEM (`fortfem_toroidal_nystrom`, after Malhotra
et al., J. Comput. Phys. 397 (2019) 108791) on the smooth wall $X(\theta,
\varphi)$, sampled on the uniform grid $\theta_i = 2\pi(i-1)/n_t$,
$\varphi_j = 2\pi(j-1)/(n_p P)$ of one period. $\theta$ is the polar angle of
the outer ring of the mesh, which the box map keeps on the wall. For the
decaying exterior potential with $\partial_n u = g$ ($n$ out of the plasma),
$(\tfrac12 - K)u = -Sg$, so $u = -Ag$ with $A = (\tfrac12-K)^{-1}S$ and

$$\int_\mathrm{ext}|\nabla u|^2\,dV = -\oint u\,\partial_n u\,dS = \oint g\,Ag\,dS . \tag{N1}$$

With $f = J g$ the normal flux of $\mathrm{curl}\,A$ per $d\theta\,d\varphi$
($J$ the area element) and the trapezoidal rule of the $P$ periods,

$$\oint g\,Ag\,dS = P h_\theta h_\varphi\, f^T A J^{-1} f,\qquad
H = \frac{P h_\theta h_\varphi}{2\pi}\,\mathrm{sym}\left(F^T A J^{-1} F\right). \tag{N2}$$

A quadratic form equals that of its symmetric part, so (N2) is the exact
energy of the discretisation and $H$ its exact Hessian. $f$ is the pullback of
the reference 2-form on the reference ring, a piecewise polynomial in
$\theta$ whose point values are only first-order accurate. $F$ therefore holds
its $L^2$ projection onto the trigonometric polynomials of degree below
$n_t/2$,

$$f(\theta_i) = \int_0^{2\pi} f(\theta)\,D(\theta_i-\theta)\,d\theta,\qquad
D(x) = \frac{1}{2\pi}\Big(1 + 2\sum_{m=1}^{\lfloor (n_t-1)/2\rfloor}\cos mx\Big), \tag{N3}$$

integrated exactly per ring edge. In $\varphi$ the trace is a trigonometric
polynomial of degree modes $P$, sampled exactly for $n_p > 2\,$modes. The
Nystrom rule converges fast only for a grid about isotropic in arc length,
$n_p P \approx 2\pi R_0 n_t/L_\theta$ with $L_\theta$ the wall perimeter.

### Net toroidal current

A net plasma current $I$ gives the exterior field a circulation about the torus, which no single-valued $u$ has:

$$B = -\nabla u + c\,h,\qquad \nabla\times h = \nabla\cdot h = 0,\quad n\cdot h|_\Gamma = 0,\quad \int_\mathrm{ext} h\cdot\nabla u\,dV = 0. \tag{N4}$$

$h$ is the field $h_0$ of a current along the mean line of the wall minus the gradient of the decaying $w$ with
$\partial_n w = n\cdot h_0$. On the wall it is the closed form $d\chi + \kappa\,d\theta$. With $B = \nabla\times A$ and (N4),

$$c\,L = \int_\mathrm{ext} B\cdot h\,dV = \Big|\oint A\wedge(d\chi + \kappa\,d\theta)\Big| = |d^T a|,\qquad L = \int_\mathrm{ext}|h|^2 dV, \tag{N5}$$

$$H \leftarrow H + \frac{d\,d^T}{2\pi L}. \tag{N6}$$

$d$ contains the mean toroidal component of $A$, so (N6) fixes this component, a gauge without net current. Ampere's law on $\Gamma$ then
holds for any $I$, prescribed or driven by the bootstrap current. For a current ring inside a circular and a rotating elliptic
wall the energy agrees with the exact one to $7\cdot10^{-5}$ and $6\cdot10^{-5}$ (`nonnested_exterior_nystrom`).
