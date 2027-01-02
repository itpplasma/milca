# Stability solver in flux coordinates

Equations and discretisation of the solver for ideal and resistive modes of
cylinders, tokamaks and stellarators. Results are in
[stability-benchmarks.md](stability-benchmarks.md), notation in
[stability.md](stability.md#notation), numbers in brackets are its
[sources](stability.md#sources).

## Flux-coordinate oracle

**Cylinder.** `milca_ideal_cylinder` assembles the stiffness (Eulerian
form) and mass of a periodic screw pinch for one pair exp(i(m theta +
kz z)). The unknowns are the contravariant densities X = r xi_r in the
B-spline space S_p (FortFEM `evaluate_bspline_basis`) and T = xi_theta,
Z = r xi_z in its derivative space S_(p-1). Interior knots of multiplicity p
make this the hybrid pair, continuous X and discontinuous T and Z. X vanishes
on the axis and wall, Z on the axis, T on the axis unless |m| = 1. The
physical components come from a generated leaf. In the limit Btheta = r,
Bz -> 0, |kz| -> infinity the fixed-wall m = 1 kink has omega^2 -> -3, an
analytic reference for the growth rate. The perpendicular kinetic
norm leaves the parallel displacement without inertia and needs
field-aligned components.

**General flux coordinates.** `milca_ideal_flux` takes any nested chart
x(rho, theta, zeta) with its first and second derivatives, the toroidal flux
per radian psi(rho), iota(rho), the jets of a stream function lambda and
p(rho), with

  B = grad psi x grad(theta + lambda) + iota grad zeta x grad psi,

so that VMEC, Boozer and PEST coordinates all fit. The unknowns are the
contravariant densities D^u = sqrt(g) xi^u of one mode family on the hybrid
radial pair. `gen/gen_ideal_flux.f90` emits B, grad B, grad p, the linear map
T from density jets J to (xi, grad xi) and the coefficient matrix C of the
Eulerian form, so that the stiffness integrand is J^H T^T C T J. Harmonics
couple through the angular Fourier coefficients of T^T C T on a uniform angle
grid. The identities div B = 0 and sqrt(g) div xi = d_u D^u are checked
numerically to rounding.

**Current of force balance.** The equilibrium current J in C and in the resistive
coupling takes only its parallel part from curl B,

\[
\mathbf J = \frac{(\mathbf J\cdot\mathbf B)\,\mathbf B + \mathbf B\times\nabla p}{B^2},\qquad
\mu_0\,\mathbf J\cdot\mathbf B = \mathbf B\cdot\nabla\times\mathbf B. \tag{S3.0}
\]

In exact force balance this is curl B/mu0. An imported state has a force error
f = curl B x B/mu0 - grad p. With J = curl B/mu0 a displacement alpha B, which
moves no flux (Q = 0), couples to any other displacement through alpha Q.f and
gives the energy spurious negative directions.

**Toroidal input.** `milca_ideal_flux_tokamak` turns a poloidal-flux grid
(G-EQDSK) into a chart, with rho = sqrt(psin/psin_wall) and the PEST or Hamada
straight-field-line angle of `milca_vacuum_surfaces`, or the geometric angle
with lambda = theta_PEST - theta. R, Z, the toroidal shift and lambda are
Fourier series whose coefficients, divided by rho^k with k = min(m, 2 - mod(m, 2))
(for lambda k = mod(m, 2)) to keep the parity of m, are fitted by quintic B-splines in s = rho^2. The
equilibrium error of EQDSK input is set by the spacing of the flux grid. The
near-marginal toroidal internal kink needs radial cells concentrated at the
q = 1 radius: on uniform meshes the eigenvalue keeps falling under
refinement. Its large-aspect-ratio reference is the Bussac growth rate as
printed in Bussac et al., Phys. Rev. Lett. 35, 1638 (1975), not twice it,
evaluated on the same q profile.

**Hard core.** With edges(0) > 0 the domain is an annulus around a rigid
conducting core: X vanishes on the core and T, Z are free there (hard-core
Z-pinch of [12], Sect. 11.4.4).

**Cylinder free boundary.** The edge density X(a) is free and the vacuum adds

  2 delta W_V = -(a/mu) F_a^2 G |xi_r(a)|^2

per unit 4 pi^2 R0, with G = phi/phi' at the edge from modified Bessel
functions (conducting wall at b, or decay to infinity). On the
uniform-current case with q = 0.5
(`ideal_cylinder_free`) the rigid m = 1 displacement is exactly representable
in the hybrid space and has the analytic plasma-plus-vacuum quotient
q^2 - 1 + f (q - 1)^2. The lowest eigenvalue lies below it (Ritz bound) and
tends to 2q(q - 1) as ka -> 0. A conducting wall stabilizes monotonically as
it approaches, with the analytic marginal wall at b/a = sqrt(2).

## Local criteria and energy diagnostics

On any flux-coordinate equilibrium of `milca_ideal_flux`:

- `flux_mercier` (`milca_ideal_mercier`) evaluates the finite-radius Mercier
  criterion D_Merc = D_shear + D_curr + D_well + D_geod > 0 in the form of
  [20], eqs. (4.16)-(4.20), with psi the toroidal flux per radian, and
  independently the equivalent form (4.1) of [20], which agrees with it only
  on an equilibrium because it uses |J|^2 instead of the force-balance split.
  It also returns the magnetic well d2V/dpsi2, stable for d2V/dpsi2 < 0, and
  dp/dpsi. Surface integrals use the generated metric leaf `flux_metric`.
- `flux_energy_terms` splits 2 delta W of a discrete displacement into the
  five terms of the intuitive form [12]: field-line bending |Q_perp|^2/mu0,
  magnetic compression B^2/mu0 |div xi_perp + 2 xi_perp.kappa|^2, sound
  gamma p |div xi|^2, parallel current -J_par (xi_perp x b).Q_perp and
  pressure-curvature -2 (xi_perp.grad p)(xi_perp.kappa), kappa = (b.grad) b,
  and returns the Eulerian value x^H K x beside them. The pointwise leaf is
  `dw_intuitive` of `gen_ideal_dw`.
- `flux_normal_spectrum` gives the Fourier power of delta psi = xi.grad psi
  on one surface in the straight-field-line angle theta* = theta + lambda,
  with lambda integrated spectrally from the chart's lambda_theta and
  lambda_zeta.

Each check compares against a derived limit or identity:

| Test | Reference |
|---|---|
| `ideal_dw_pinch_equivalence_and_derivatives` | sum of the intuitive terms equals the Eulerian form on a force-balanced pinch, and differs without force balance |
| `ideal_flux_energy` | the five terms of a cylinder kink eigenvector sum to x^H K x = omega^2 |
| `ideal_flux_mercier` | screw pinch against Suydam's criterion times the factor below, both Mercier forms; the same pinch in a non-straight angle |
| `ideal_flux_tokamak_mercier` | circular Solov'ev tori against the large-aspect-ratio criterion [21], deviation falling with a/R0 and the sign flip at q = 1 from the factor 1 - q^2 |
| `ideal_flux_spectrum` | D^rho = f(rho) exp(i theta) in an angle theta with theta* = theta + k rho^2 sin theta: power in m is J_(1-m)(m k rho^2)^2 sqrt(1 - k^2 rho^4) |
| `ideal_flux_family` | one field period with nfp = 2 against the full torus for odd n; zero coupling of n = 1 and 2 over the full torus; rejection of mixed families and aliased n |
| `nested_flux_well` | finite-radius d2V/dpsi2 on the sheared Landreman case against its near-axis expansion from the exact volume and flux densities, error falling as rho^2 |

The cylinder factor follows from the definitions of [20]. For a screw pinch
of length 2 pi R0 with psi = toroidal flux/(2 pi), dpsi/dr = r Bz,
dV/dpsi = 4 pi^2 R0/Bz, |grad psi| = r Bz and dS = 4 pi^2 r R0 per surface.
Force balance gives Xi.B = mu0 p' Btheta/Bz and |Xi|^2 = (mu0 p'/Bz)^2 with
Xi = mu0 J - I'(psi) B, so D_geod = 0 and

  D_Merc = mu0 R0^2 Btheta^2/(2 pi^2 r^5 Bz^6) [r Bz^2 (q'/q)^2/(8 mu0) + p'],
  d2V/dpsi2 = -4 pi^2 R0 Bz'/(r Bz^3),

with primes d/dr: Suydam's criterion times a positive factor. On the torus
the same factor with Btheta = r B0/(q R0) multiplies r B0^2 (q'/q)^2/(8 mu0)
+ p'(1 - q^2) [21]. The radius there is that of the toroidal flux,
psi = B0 r^2/2.

The flux space enforces the mode-family structure of M0: all n of one
space satisfy n = n0 mod nfp, and two n that coincide on the toroidal
angle grid are rejected, because the one-period quadrature would alias their
coupling. With nfp = 2 the even n are periodic and the odd n antiperiodic
over a field period. A stability statement needs every family n0 = 0, ...,
nfp/2 (n0 and -n0 are complex conjugates). The map lane carries only
n in nfp Z, the periodic family, so its Hessian cannot see an antiperiodic
mode.

## Anisotropic pressure

A species with the parallel pressure h(s, B) of a [nested equilibrium](spline-fourier-map.md#anisotropic-pressure) adds -h to the
energy density. With \(e=B^2/2\mu_0\) and \(\mathbf b=\mathbf B/B\)

\[
\tau=1-h_e,\qquad \sigma=\tau-2e\,h_{ee},\qquad \mathbf K=\frac1{\mu_0}\nabla\times(\tau\mathbf B),\qquad
\mathbf K\times\mathbf B=(p'+h_s)\nabla s. \tag{S3.55}
\]

The flow of the displacement carries s and freezes the flux: \(\delta_1s=-\boldsymbol\xi\cdot\nabla s=-X\),
\(\delta_2s=\tfrac12\boldsymbol\xi\cdot\nabla X\), \(\delta_1\mathbf B=\mathbf Q=\nabla\times(\boldsymbol\xi\times\mathbf B)\),
\(\delta_2\mathbf B=\tfrac12\nabla\times(\boldsymbol\xi\times\mathbf Q)\). The second variation of \(\int(e-p-h)\,dV\), with
\(\int(p'+h_s)\,\boldsymbol\xi\cdot\nabla X\,dV\) integrated by parts, is

\[
2\delta W=\int\Big[\frac{\tau}{\mu_0}Q_\perp^2+\frac{\sigma}{\mu_0}Q_\parallel^2+\mathbf K\cdot(\boldsymbol\xi\times\mathbf Q)
+(p'+h_s)X\,\nabla\cdot\boldsymbol\xi+h_{es}X\Big(\frac{2\mathbf B\cdot\mathbf Q}{\mu_0}+\boldsymbol\xi\cdot\nabla e\Big)\Big]dV. \tag{S3.56}
\]

For h = 0 this is the isotropic form at adiabatic index 0. As in (S3.0) K takes only its parallel part from curl B,
\(\mu_0\mathbf K\cdot\mathbf B=\tau\,\mathbf B\cdot\nabla\times\mathbf B\). In a resistive plasma the field
\(\mathbf B_1=\nabla\times\mathbf a\) is added to Q, and s still moves with the plasma. Its work on the test displacement is

\[
\int\Big[\frac{\tau}{\mu_0}\mathbf Q'_\perp\cdot\mathbf B_{1\perp}+\frac{\sigma}{\mu_0}Q'_\parallel B_{1\parallel}
-\boldsymbol\xi'\cdot(\mathbf K\times\mathbf B_1)+\frac{h_{es}}{\mu_0}X'\,\mathbf B\cdot\mathbf B_1\Big]dV. \tag{S3.57}
\]

- Ohm's law keeps \(\mu_0\mathbf J=\nabla\times\mathbf B\).
- The leaf `flux_hot_form` emits the difference to the isotropic matrices at the pressure gradient \((p'+h_s)\nabla s\).
- A free edge needs h = 0 there. The vacuum energy is then that of the isotropic plasma.
- The kinetic response of the species is left out, which overestimates the growth rate where its distribution falls with the energy.
- Boozer and Hamada angles need \(\mathbf J\cdot\nabla s=0\) and do not exist here. Local ballooning and Mercier criteria are not extended.

`map_spectrum_pinch` compares ideal, resistive and free-edge rates with a [straight pinch](stability-benchmarks.md#hessian-of-the-map-energy).

## Local ballooning limit

A pressure-driven mode with a large toroidal mode number n is narrow across the
field and long along it. For n to infinity every field line has its own growth
rate, and the largest one over all lines is the strictest ideal limit of the
surface. With alpha = theta + lambda - iota zeta,
B = grad psi x grad alpha and the wave vector n k, X(zeta) maximises

\[
\mu_0\rho\gamma^2 = \frac{-\int\big[k^2(\mathbf B\cdot\nabla X)^2/B^2 + D X^2\big]\,dl/B}
{\int k^2X^2/B^2\,dl/B},\qquad
\mathbf k = \nabla\alpha + \iota'\zeta_0\nabla\psi, \tag{S3.31}
\]
\[
D = \frac{2\mu_0p'(\psi)}{B^2}\,\boldsymbol\kappa\cdot(\mathbf B\times\mathbf k),\qquad
\boldsymbol\kappa = (\mathbf b\cdot\nabla)\mathbf b. \tag{S3.32}
\]

- X = 0 at both ends of the line. A longer line can only raise gamma^2.
- Sound waves and the displacement along B are left out. They lower gamma and do
  not move the limit gamma = 0.
- `surface_ballooning` (`milca_local_ballooning`) searches over alpha and
  zeta_0. The leaf `flux_ballooning` of `gen/gen_ideal_flux.f90` emits k^2, D and
  B^2 at one point.
- In exact force balance D is the same with
  B^2 kappa_perp = grad_perp(mu_0 p + B^2/2). The difference of the two growth
  rates is an estimate for the error of the equilibrium.

**Fields without global surfaces.** Inside an island, `field_line_ballooning` needs only B and
grad B in Cartesian coordinates, and mu_0 grad p and k at the start of the line. From
B.grad alpha = 0 and div B = 0

\[
\frac{d\mathbf x}{dt}=\mathbf B,\qquad \frac{d\mathbf k}{dt}=-(\nabla\mathbf B)\cdot\mathbf k,\qquad
p'(\psi)=\frac{\mathbf B\cdot(\nabla p\times\mathbf k)}{B^2}=\text{const},\qquad dt=\frac{dl}{B}.
\]

- Sheared screw pinch: equal to the flux-coordinate solver to 1e-9.
- Island chain psi = ln(cosh x + 0.3 cos y), mu_0 p = 0.455 exp(-2 psi), B_z = 1, an exact equilibrium.
  gamma^2 mu_0 rho is 0.072, 0.159, 0.102 and 0.013 at 0.1, 0.3, 0.4 and 0.6 of the distance from the
  O-point to the X-point, and negative from 0.8 to the separatrix. Lines started
  at two places of one surface agree to 1e-6 (at 0.1).
- NN1 and NN2 states (`nn_gradient`): B is averaged at the nodes and the continuous
  interpolant is differentiated. On the Solov'ev equilibrium (P3, 8, 16 and 32 rings)
  B converges with order 2.9 and grad B with 2.4, and gamma^2 is within 2e-4 of the
  exact field.
- States in a mapped box: the nodes hold the physical components of the field, the map gives the derivatives. In a turning
  ellipse (P3, 3 and 6 rings) B is within 3e-4 and 8e-5, grad B within 2 % and 1 % and grad p within 5e-4 and 2e-4
  (`nonnested_mapped_derivatives`). `coil_box_equilibrium` adds the closed-form field of the coils and its gradient.
- Next to a 2/1 island of a tokamak with R_0/a = 10, lines through the O phase are
  unstable where those through the X phase are stable
  ([benchmark](../benchmarks/island-ballooning/README.md)).

**Finite n.** With the wave number w = n/iota, resistivity eta and kinematic
viscosity nu, the local equation becomes

\[
\mathbf B\cdot\nabla\Big[\frac{k^2}{B^2(1 + \eta w^2k^2/(\mu_0\gamma))}\mathbf B\cdot\nabla X\Big] - DX
= \mu_0\rho\frac{k^2}{B^2}\,\gamma(\gamma + \nu w^2k^2)X. \tag{S3.33}
\]

Resistivity weakens the bending of field lines, viscosity damps short waves, so
gamma(n) has a maximum. `resistive_ballooning` finds gamma by bisection, since the
largest eigenvalue of the left side minus the right side falls with gamma. Compression
and the radial width of the mode are neglected, so the result is an upper estimate
that shows where gamma(n) peaks. On precise QA at 1 % beta with eta = 9.3e-5 and
nu = 9.3e-4 (units of the [benchmark](stability-benchmarks.md#quasi-axisymmetric-resistive-modes))
it peaks at n = 4 with Gamma = 0.057 at s = 0.5. The global solver with |n| <= 6 finds
its fastest mode at n = 4 as well, with 0.0086, and 0.0166 without compression.

| Test | Reference |
|---|---|
| `ideal_flux_ballooning` | screw pinch without shear, B_theta = c r B_z, line of half length L R_0: gamma^2 = 4 c^4 r^2/B^2 - (pi/(2 L R_0))^2 and the cubic equation of (S3.33) for gamma, to 1e-9. A sheared pinch in a twisted 3D chart gives the same gamma^2 to 1e-9 |
| `nonnested_ballooning_solovev` | gamma^2 on the exact Solov'ev field against the field solved by NN1, to 1e-3 |
| `stellarator_lhd_cobravmec_*` | COBRAVMEC on LHD, three surfaces, to 0.5 % |

## Mode families and VMEC input (stage S3)

**Families.** The chart of an equilibrium with N_P field periods is periodic
in zeta with period 2 pi/N_P, so the angular Fourier coefficient of
T^T C T at a harmonic difference (dm, dn) vanishes unless dn is a multiple
of N_P. In the phase exp(i(m theta + n zeta)), n counted over the full
torus, one family is

\[
n = n_0 + k N_P,\qquad k\in\mathbb Z. \tag{S3.1}
\]

Complex conjugation maps family n_0 to -n_0, so

\[
n_0 = 0, 1, \ldots, \lfloor N_P/2\rfloor \tag{S3.2}
\]

covers the spectrum, 1 + floor(N_P/2) families ([1], Sec. III, [39],
Sec. II, [40], p. 2510). For 0 < n_0 < N_P/2 the complex spectrum of family
n_0 is the spectrum of each stellarator-symmetric parity of the real family
N = n_0 ([1], Eqs. 34-37). For n_0 = 0 and N_P/2 it is the union of both
parities.

**Harmonic windows.** `family_harmonics` (`milca_ideal_families`) takes for
n = n_0 every m resonant somewhere in [iota_min, iota_max], widened by
m_pad on both sides,

\[
m \in \big[\lfloor \min(-n/\iota)\rfloor - m_{pad},\
\lceil \max(-n/\iota)\rceil + m_{pad}\big]. \tag{S3.3}
\]

Sideband k takes its own resonant window or the main window shifted by
k m_step. The shift collects the harmonics that a helical modulation of
poloidal number -m_step per field period couples to the main ones, m ± 2k
for l = 2 torsatrons ([7], p. 1405).

<a id="family-spectrum"></a>**Family spectrum.** `family_lowest` assembles one family on the space of
the [flux-coordinate oracle](#flux-coordinate-oracle), counts the eigenvalues
below -delta by the LDL^H inertia of A + delta M (O1), lowers a shift until
the inertia counts none below it and takes the eigenvalue nearest to it by
shift-invert Lanczos. The continuum at zero
spreads by round-off to about 1e-7 v_A^2/R0^2 on 256 packed cells and four times as far for half the
cell width, and a smaller delta counts it as unstable. A lowest eigenvalue that grows like this with the
cells is round-off and no mode. `family_identify` gives the share of each harmonic in
the radial integral of |D^rho|^2, the dominant harmonic and the radius where
m iota + n = 0.

<a id="real-matrices"></a>**Real matrices.** Stellarator symmetry maps (theta, zeta) to (-theta, -zeta) and turns D^rho against the other two components, so in the
harmonics e^(i(m theta + n zeta)) every entry of A and M that couples D^rho to another component is imaginary and the rest is real. With
D = i for one kind of unknown and 1 for the other

    conj(D) A D x = lambda conj(D) M D x

is real. `s0_prepare` finds D from the entries and keeps the complex form if there is none. The forbidden parts are rounding,
4e-11 of the diagonal on precise QA and W7-X, and are set to zero, up to a limit of 1e-8. The real LDL^T has a quarter of the entries of
the real embedding of a complex matrix. Precise QA with a well, 109 harmonics on 24 cells: 26 s and 5.1 GB instead of 83 s and 10.8 GB, eigenvalue equal to
five digits. The factor of M is kept for all shifts.

**Rigid core.** With edges(0) = rho_c > 0 the space is an annulus around a
rigid conducting core: D^rho vanishes at rho_c, D^theta and D^zeta are free.

**VMEC input.** `milca_ideal_flux_vmec` presents a wout state of
`milca_vmec_state` as a flux-coordinate equilibrium with rho = sqrt(s),
theta the VMEC angle, zeta the cylindrical angle phi and
x = (R cos phi, R sin phi, Z) through the leaf `flux_toroidal_chart`. VMEC's
field is

\[
B^\theta = \frac{\Phi_s(\iota-\lambda_\zeta)}{\sqrt{g_s}},\qquad
B^\zeta = \frac{\Phi_s(1+\lambda_\theta)}{\sqrt{g_s}},\qquad
\Phi_s = \frac{\mathrm{signgs}\,\Phi_{edge}}{2\pi}. \tag{S3.4}
\]

With sqrt(g_rho) = 2 rho sqrt(g_s) this is the field of milca_ideal_flux for

\[
\psi'(\rho) = 2\rho\,\Phi_s,\qquad \psi'' = 2\Phi_s. \tag{S3.5}
\]

A state without stellarator symmetry (`lasym` files, GVEC's `_sincos_`, native states with `rbs` or `zbc`)
repeats its modes with the phase pi/2:

\[
R=\sum_k R_k\cos\alpha_k,\quad (Z,\lambda)=\sum_k (Z_k,\lambda_k)\sin\alpha_k,\quad
\alpha_k=m_k\theta-n_k\zeta-o_k\pi/2,\quad o_k\in\{0,1\}. \tag{S3.5a}
\]

iota and p are cubic splines in s. B is in units of B_0 = |F|/R_0, F the
edge value of the poloidal-current function bvco and R_0 a declared major
radius, the pressure enters as mu_0 p/B_0^2 and the density is 1, so

\[
\Lambda \equiv \frac{\omega^2\mu_0\rho R_0^2}{B_0^2} = \lambda R_0^2. \tag{S3.6}
\]

**Straight-field-line angle.** With `straight` the chart uses
theta* = theta + lambda and has lambda = 0. The angle Theta(rho, theta*, zeta)
solves Theta + lambda(rho, Theta, zeta) = theta* by Newton's method at each
point. With D = 1 + lambda_theta and J the Jacobian of (rho, Theta, zeta)
with respect to (rho, theta*, zeta),

\[
\Theta_\rho = -\frac{\lambda_\rho}{D},\qquad
\Theta_{\theta^*} = \frac1D,\qquad
\Theta_\zeta = -\frac{\lambda_\zeta}{D}, \tag{S3.7}
\]
\[
\Theta_{ab} + \lambda_{ij}J_{ia}J_{jb} + \lambda_\theta\Theta_{ab} = 0
\ \Rightarrow\
\Theta_{ab} = -\frac{\lambda_{ij}J_{ia}J_{jb}}{D}, \tag{S3.8}
\]
\[
f_a = f_iJ_{ia}, \tag{S3.9}
\]
\[
f_{ab} = f_{ij}J_{ia}J_{jb} + f_\theta\Theta_{ab} \tag{S3.10}
\]

for f = R, Z. (S3.8) is the second derivative of the identity, with
lambda_theta Theta_ab from the derivative of J. The FortSym leaf
`flux_straight_angle` of `gen/gen_ideal_flux.f90` emits (S3.9) and (S3.10).
The leaf `flux_force` emits the force residual (curl B) x B/mu - grad p from
B and its gradient, the pointwise equilibrium error of an imported state.

**Compressibility.** The stiffness is affine in the adiabatic index,

\[
K(\gamma) = K(0) + \gamma K_p,\qquad
x^HK_px = \int p\,|\nabla\!\cdot\xi|^2\,dV \ge 0, \tag{S3.11}
\]

and the mass does not depend on gamma, so by the min-max principle every
eigenvalue at gamma > 0 lies at or above the one at gamma = 0
(`ideal_families_gamma_bound`, affine to 4e-14 on the twisted cylinder, lowest
-1.058 at gamma = 0 and -0.579 at 5/3, 17 and 13 negative). The marginal
point of an n /= 0 family does not depend on gamma only where the parallel
displacement alpha B can cancel the compression of the perpendicular one,
B.grad alpha = -div xi_perp. With the densities D^u = sqrt(g) xi^u,

\[
\sqrt g\,\nabla\!\cdot(\alpha B) = \partial_\theta(\alpha\sqrt g B^\theta)
+ \partial_\zeta(\alpha\sqrt g B^\zeta), \tag{S3.12}
\]
\[
\sqrt g B^\theta = \psi'(\iota-\lambda_\zeta),\qquad
\sqrt g B^\zeta = \psi'(1+\lambda_\theta). \tag{S3.13}
\]

In a straight-field-line angle (lambda = 0) the factors in (S3.13) are
constant on a surface, so (S3.12) is diagonal in the harmonics,
i psi' (m iota + n) alpha_mn, and alpha_mn = -(sqrt(g) div xi_perp)_mn /
(i psi'(m iota + n)) lies in the window of xi_perp except at the resonance.
In the VMEC angle the factors carry the spectrum of lambda, (S3.12) couples
the harmonics, and the cancelling alpha needs harmonics outside the window.
On the LHD state at beta_0 = 4.72 % in the VMEC angle the gamma = 0 mode has
int p |div xi|^2 = 9.4e-2 in Lambda units against Lambda = -4.7e-5, and the
lowest eigenvalue follows Lambda(0) + gamma S: -3.8e-5 at gamma = 1e-4,
+4.5e-5 at 1e-3, +6.7e-4 at 1e-2.

**Chart providers.** `milca_flux_chart` holds the chart interface,
`flux_equilibrium_t`, whose `evaluate` returns the jets of x, psi, iota,
lambda and p at (rho, theta, zeta). Providers are the VMEC angle and its
straight angle (`milca_ideal_flux_vmec`), the EQDSK charts
(`milca_ideal_flux_tokamak`), and `milca_flux_sfl`, which puts the PEST,
Boozer or Hamada angle over any provider. Every flux-coordinate change that
keeps rho and the straightness of the field lines has the form
([44], (6.1.28) and (6.6.9))

\[
\theta' = \theta + \lambda + \iota\,\nu(\rho,\theta,\zeta),\qquad
\zeta' = \zeta + \nu(\rho,\theta,\zeta), \tag{S3.14}
\]

with the generating function nu, and the stream function vanishes in the new
angles because grad iota is parallel to grad psi. PEST has nu = 0. The
generating function follows from the source chart on each surface:

1. Covariant components of the source chart, with sqrt(g) B^theta =
   psi'(iota - lambda_zeta) and sqrt(g) B^zeta = psi'(1 + lambda_theta),
\[
B_\theta = \mathbf B\cdot\partial_\theta\mathbf x,\qquad
B_\zeta = \mathbf B\cdot\partial_\zeta\mathbf x. \tag{S3.15}
\]
2. Boozer angles have B = beta grad rho + I grad theta_B + G grad zeta_B
   ([44], Sect. 6.6). With I and G the surface averages of B_theta and
   B_zeta, (S3.14) gives B_theta = I(1 + lambda_theta + iota nu_theta) +
   G nu_theta, and the same for zeta, so
\[
\partial_\theta\nu = \frac{B_\theta - I(1+\lambda_\theta)}{G+\iota I},\qquad
\partial_\zeta\nu = \frac{B_\zeta - G - I\lambda_\zeta}{G+\iota I}. \tag{S3.16}
\]
   The two right-hand sides are the gradient of one function only when
   J . grad rho = 0, that is in equilibrium.
3. With a_mn, b_mn the Fourier coefficients of the two right-hand sides in
   exp(i(m theta + n zeta)), n counted over the torus, the least-squares
   gradient fit is
\[
\nu_{mn} = -i\,\frac{m\,a_{mn} + n\,b_{mn}}{m^2+n^2}. \tag{S3.17}
\]
4. Hamada angles have a Jacobian constant on the surface ([44], Sect. 6.8),
   sqrt(g') = <sqrt(g)>, the average over theta and zeta. The angular
   Jacobian of (S3.14) is linear in nu,
\[
\det\frac{\partial(\theta',\zeta')}{\partial(\theta,\zeta)}
= (1+\lambda_\theta)(1+\nu_\zeta) + (\iota-\lambda_\zeta)\,\nu_\theta
= \frac{\sqrt g}{\langle\sqrt g\rangle}. \tag{S3.18}
\]
5. In the PEST angle theta* = theta + lambda, (S3.18) becomes the magnetic
   differential equation
\[
(\iota\,\partial_{\theta^*} + \partial_\zeta)\,\nu = f,\qquad
f = \frac{\sqrt g}{\langle\sqrt g\rangle(1+\lambda_\theta)} - 1. \tag{S3.19}
\]
6. Since d theta* = (1 + lambda_theta) d theta, the PEST coefficients are
   integrals on the source grid,
\[
f_{mn} = \frac1{4\pi^2}\oint\!\!\oint\Big(\frac{\sqrt g}{\langle\sqrt g\rangle}
- 1 - \lambda_\theta\Big)e^{-i(m\theta^*+n\zeta)}\,d\theta\,d\zeta,\qquad
\nu_{mn} = \frac{f_{mn}}{i(m\iota+n)}. \tag{S3.20}
\]
   nu is not band-limited in theta*, so every harmonic the grid resolves is
   kept, and nu is projected back onto the source angles. Hamada angles
   exist only where f_mn vanishes at m iota + n = 0. A grid surface with
   |m iota + n| < 1e-10 m drops that harmonic and takes nu from its four
   regular neighbours, and the number of dropped harmonics and their
   largest f_mn are reported.
7. nu and iota nu are Fourier series on surfaces uniform in s, their
   coefficients over rho^mod(m, 2) cubic splines in s. A point (rho, theta',
   zeta') goes back to (theta, zeta) by Newton's method on (S3.14). With F
   the Jacobian of (rho, theta', zeta') with respect to (rho, theta, zeta),
   J = F^-1, S^2 = d^2(lambda + iota nu), S^3 = d^2 nu and f each Cartesian
   component of x,
\[
u^i_{ab} = -J_{ic}S^c_{jk}J_{ja}J_{kb},\qquad f_a = f_iJ_{ia},\qquad
f_{ab} = f_{ij}J_{ia}J_{jb} + f_i u^i_{ab}, \tag{S3.21}
\]
   which the FortSym leaf `flux_angle_change` of `gen/gen_ideal_flux.f90`
   emits. The leaf `flux_covariant` emits sqrt(g) and (S3.15).

The transform was derived from [44] and implemented without reference to
other transform codes. booz_xform [R5] and GVEC [R6] serve as independent
references (`stellarator_lhd_booz_xform`, `stellarator_lhd_gvec`, which run
`boozer_compare.py` and `gvec_compare.py` when the Python package imports).
On the LHD state at beta_0 = 3.86 % (301 surfaces, nu with m <= 36,
|n| <= 80, 96 x 40 points per period, 101 surfaces in s), on 32 x 32 Boozer
points per period:

| s | \|B\| against booz_xform | phi against booz_xform (rad) | Jacobian ratio spread, booz_xform | \|B\| against GVEC | phi against GVEC (rad) | Jacobian ratio spread, GVEC |
|---|---|---|---|---|---|---|
| 0.25 | 4.1e-6 | 6.6e-7 | 1.7e-5 | 1.6e-5 | 7.5e-7 | 5.1e-5 |
| 0.50 | 3.5e-6 | 5.6e-7 | 1.5e-5 | 3.7e-5 | 3.1e-6 | 1.3e-4 |
| 0.75 | 6.4e-6 | 1.2e-6 | 4.2e-5 | 3.0e-5 | 2.7e-6 | 9.1e-5 |

|B| differences are relative to the mean |B|. The mean of the booz_xform
Jacobian ratio is 2 pi/Phi_edge to 2e-6. In MILCA's Boozer chart B_theta and
B_zeta vary over a surface by 1e-5 to 3e-5 of G, unchanged from m <= 36 to
m <= 48 and from 101 to 201 surfaces in s, the integrability defect of
(S3.16) in the VMEC state. The converted GVEC state runs its toroidal angle
against phi, so GVEC is evaluated at -zeta_B.

| Test | Reference |
|---|---|
| `ideal_families_count` | 1 + floor(N_P/2) families for N_P = 1, 2, 3, 4, 5, 10 ([1, 39, 40, 41]) |
| `ideal_families_harmonics` | the windows (S3.3) of family 2 of N_P = 10 and their acceptance as one family |
| `ideal_families_cylinder` | straight cylinder read as a 3-period chart: lowest eigenvalue and inertia of a family equal the minimum and the sum over its uncoupled single harmonics, the resonant radius the analytic one to 1e-4 |
| `ideal_families_hard_core` | rigid core at rho_c = 0.3: the five lowest eigenvalues of (m, n) = (1, -1) and (2, -1) equal those of the independent hard-core space of `milca_ideal_cylinder` to 1e-8 of the lowest |
| `ideal_families_vmec_chart` | analytic 3D chart written as a wout file, reproduced to 1e-14, with both angle origins moved and written with `lasym` to 3e-13, and in the straight-field-line angle B at one physical point to 1e-12 and the Mercier terms to 4e-14 |
| `ideal_families_gamma_bound` | K(5/3) - K(0) = 5/3 (K(1) - K(0)) to 4e-14 and every eigenvalue at gamma = 5/3 at or above the one at gamma = 0 (S3.11) |
| `ideal_families_twisted` | cylinder in a helically twisted angle (two field periods, lambda depending on theta - 2 zeta): Mercier terms of the straight chart to 2e-13 |
| `ideal_families_sfl_chart` | generic PEST angle over the wout chart against the VMEC adapter's straight angle to 4e-16; Mercier terms of the slid cylinder (`slid_t`, zeta_geometric = zeta + 0.2 rho sin(theta - 2 zeta)) in its Boozer and Hamada angles to 3e-13; Boozer B_theta, B_zeta and Hamada sqrt(g) constant on a surface to 4e-8 |
| `ideal_families_chart_invariance` | family 1 of the cylinder of `ideal_families_cylinder` slid with six periods: Boozer and Hamada charts give the cylinder eigenvalue on every set to 2e-9, the source and PEST charts converge to it (6, 14, 22 harmonics: -1.2227, -1.32573, -1.325771 against -1.325771) |
| `stellarator_lhd_field` | VMEC++ LHD state at beta_0 = 3.86 %: \|B\| and B^zeta against VMEC++'s Nyquist spectra on the half grid, 1e-3 measured, 2e-3 accepted |
| `stellarator_lhd_mercier` | the same state: D_Merc of `flux_mercier` against VMEC++'s DMerc for 0.1 <= s <= 0.9, 2.5 % of max \|D_Merc\| measured, 3 % accepted |
| `stellarator_lhd_vacuum_family` | vacuum field of the same boundary: no eigenvalue of family 2 below -1e-4 omega_A^2 with the rigid core at s = 0.03 |
| `stellarator_lhd_terpsichore` | the 3.86 % state on 99 surfaces, Boozer angles, aligned unknowns: lowest Lambda of family 2 against TERPSICHORE's -1.864e-3 on the same file, 5 % measured, 6 % accepted; the densities as unknowns give -3.7e-4 |

The `stellarator_lhd_*` tests (label slow) run when CMake finds VMEC++'s
`vmec_standalone` and Python with h5py and netCDF4
([benchmarks/stellarator-stability](../benchmarks/stellarator-stability/README.md)).

**Near-axis current of VMEC states.** The field reconstructed between VMEC's
first surfaces carries a current: on the LHD vacuum field (ns = 99,
mpol = 10, ntor = 6), |curl B|/|B| is 0.33 m^-1 at rho = 0.07 and
2e-4 m^-1 at rho = 0.7. Without a core, family 2 of that vacuum field has
17 eigenvalues below -1e-4 omega_A^2 (lowest -0.42), localised in the first
radial cells and growing in number under refinement, if J is curl B/mu0. With
the current of force balance (S3.0) it has none, neither without a core nor with one at
s = 0.001. The LHD results below use a core at s = 0.03.

## Radial current

Force balance $J\times B=\nabla p$ has no current through the surfaces,

\[
\mu_0\sqrt g\,J^\rho=\partial_\theta B_\zeta-\partial_\zeta B_\theta=0. \tag{S3.58}
\]

At fixed R, Z, $\iota$ this is the stationary point of $\int B^2\,dV$ in $\lambda$, with $B$ linear in $\lambda$. VMEC, and the
spline-Fourier map, solve it only for the harmonics that R and Z have. The harmonics above them stay in $J^\rho$. In the
drift of a particle along $\rho$ they add to the gradient of the field,

\[
\sqrt g\,B\,\dot\rho\propto v_\parallel^2\,(\partial_\theta B_\zeta-\partial_\zeta B_\theta)
+\Big(v_\parallel^2+\tfrac12v_\perp^2\Big)\frac{B_\theta\partial_\zeta|B|-B_\zeta\partial_\theta|B|}{|B|}. \tag{S3.59}
\]

`flux_residual` gives the ratio of the root mean squares of the first bracket and the last fraction on a surface, from the jets of
the chart at every point and not from the truncated `bsubumnc` and `bsubvmnc`. It splits the force error into

\[
\mathbf J\times\mathbf B-\nabla p=F_\rho\nabla\rho-\sqrt g\,J^\rho\,(B^\zeta\nabla\theta-B^\theta\nabla\zeta), \tag{S3.60}
\]

each part relative to $|\nabla(B^2/2\mu_0)|$. The second part falls with $J^\rho$ by construction, so only $F_\rho$ is a check. It contains radial
derivatives and with them the noise of the radial grid.

If the drift ratio exceeds 1 % on one of s = 0.1, 0.3, ..., 0.9, `vmec_flux_complete_lambda` solves (S3.58) for $\lambda$ with twice the modes in $\theta$ and
$\zeta$ on every surface of the half grid. It keeps the result if the root mean square of $F_\rho$ falls. `vmec_flux_read` does this with a warning,
`nested_equilibrium` for the `wout` file, the bootstrap current from drift kinetics and the output `radial_current_drift`. A species with $T_\perp\ne T_\parallel$ is left out, because its
current is the curl of $\tau B$.

| Equilibrium | Modes | Drift ratio | with twice the modes | $F_\rho$, five surfaces |
|---|---|---|---|---|
| W7-X, beta 4 %, VMEC++, 99 surfaces | 11, 12 | 6.3 % | 0.01 % | 0.67 -> 0.19 % |
| same, 201 surfaces | 11, 12 | 6.5 % | 0.01 % | 0.79 -> 0.24 % |
| Landreman-Paul QA, VMEC | 4, 5 | 3.8 % | 0.04 % | 0.66 -> 0.16 % |
| `precise-qa-bootstrap.nml` | 6, 6 | 5.4 % | 0.05 % | 3.0 -> 1.1 % |
| `spline-fourier-w7x-standard.nml` | 6, 6 | 5.3 % | 0.14 % | 3.4 -> 3.0 % |
| `helical-core.nml` | 8, 4 | 2.4 % | 0.02 % | 19 -> 4.7 % |

Largest drift ratio and root mean square of $F_\rho$ over $|\nabla(B^2/2\mu_0)|$ on the five surfaces. The radial grid of W7-X changes $F_\rho$ by a quarter, the new $\lambda$ by a factor of 3.
In the W7-X deck $F_\rho$ is the error of R and Z, and on s = 0.9 alone it rises from 4.3 to 5.0 %.

$|B|$ on the fixed boundary of W7-X, where R and Z agree in all runs, needs no second derivative. Its root mean square error over that of its ripple, against $m,n\le16$ with (S3.58):

| $m,n\le$ | 6 | 8 | 10 | 12 |
|---|---|---|---|---|
| $\lambda$ of the solver | 1.12 % | 0.25 % | 0.14 % | 0.11 % |
| $\lambda$ with twice the modes | 0.92 % | 0.16 % | 0.04 % | 0.01 % |

A new solve of R and Z with this $\lambda$ gives 0.68 % and 0.13 % in the first two columns. Two more harmonics in R and Z gain more, so R and Z keep the solution with the shorter $\lambda$.

## Unknowns aligned with the field

A flute-like interchange has a normal displacement constant along the field,
B.grad xi^rho = 0. In Boozer angles that is one harmonic at m iota + n = 0. The
densities of (P1e.3) carry the Jacobian,

\[
D^\rho = \sqrt g\,\xi^\rho,\qquad
\sqrt g = \frac{F(\rho)}{B^2(\rho,\theta,\zeta)}, \tag{S3.22}
\]

F a flux function, so one harmonic of xi^rho spreads over the harmonics of
1/B^2. A truncated set of D^rho then holds no displacement with
B.grad xi^rho = 0. Its smallest field-line bending on a surface is

\[
k_{\min}^2 = \min_{D^\rho}
\frac{\langle |(\iota\partial_\theta+\partial_\zeta)\,B^2D^\rho|^2/B^2\rangle}
{\langle |B^2D^\rho|^2/B^2\rangle}. \tag{S3.23}
\]

On the iota = 2/3 surface of the LHD state at beta_0 = 3.86 % (|B| from 0.78 to
1.28 of B_0):

| Unknown | harmonics | k_min^2 |
|---|---|---|
| B^2 D^rho | 36 | 5e-14 |
| D^rho | 36 | 0.22 |
| D^rho | 57 | 1.4e-2 |
| D^rho | 141 | 6e-4 |
| D^rho | 261 | 3e-5 |

The instability has |Lambda| = 1.8e-3. With `aligned` the unknowns are
(E, mu, eta),

\[
\boldsymbol\xi = \mu\,\mathbf B + \frac{\eta\,\mathbf B\times\nabla\rho}{B^2}
+ \ldots,\qquad
D^\rho = \frac{E}{B^2},\qquad
D^\theta = \sqrt g\,\mu B^\theta + \frac{\eta B_\zeta}{B^2},\qquad
D^\zeta = \sqrt g\,\mu B^\zeta - \frac{\eta B_\theta}{B^2}, \tag{S3.24}
\]

the dots the part of xi^rho along the radial coordinate line. They need a rigid
core and Boozer angles.

## Derivatives of the growth rate

For an eigenpair K x = lambda M x of the Hermitian ideal problem with
x^H M x = 1 and lambda a simple eigenvalue,

\[
\delta\lambda=x^H(\delta K-\lambda\,\delta M)x
=\sum_q w_q\Big[\frac{\partial e}{\partial E}\Big]_q\cdot\delta E_q,\qquad
e=|\sqrt g|\,\big(\mathcal W(\xi,\xi)-\lambda\rho|\xi|^2\big).
\]

q runs over the quadrature points of the assembly with weights w_q. E holds
the data of the equilibrium at a point: the first and second derivatives of
the chart, psi', psi'', iota, iota', the derivatives of lambda, p, p' and rho.
W is the energy density of the assembly. The change of x drops out, since
the quotient is stationary there.

- `flux_eigenvalue_gradient` (`milca_ideal_flux_gradient`) returns the
  derivatives at all points in one pass, and `flux_eigenvalue_jvp` their product
  with the change of an equilibrium at fixed (rho, theta, zeta). The cost does not
  grow with the number of parameters.
- The leaf `flux_energy_gradient` of `gen/gen_ideal_flux.f90` emits e and its
  derivatives.
- Anisotropic pressure h(s, e) adds e_h, the energy density of (S3.56) without its isotropic part and, in a resistive plasma, its
  work (S3.57) on the resistive field, with the coefficients
  \(c=(\tau,\sigma,h_\rho,h_{\rho e})\) at \(e_0=B^2/2\mu_0\). The leaf `flux_hot_gradient` differentiates e_h with
  \(c+c_e\,(B^2/2\mu_0-e_0)\) in their place, whose derivative in the field at \(e_0\) is the exact one. It needs \(h_{eee}\), which grows
  like \((B_c-B)^{-1/2}\) next to the critical field. The derivatives in \(T_\perp/T_\parallel\) and \(B_c\) are open.
- A `vmec_flux_t` is linear in its data in the VMEC angle. The change of a state is
  therefore a `vmec_flux_t` of the changed coefficients at zero density, and
  `vmec_flux_pullback` (`milca_vmec_flux_gradient`) turns one gradient into the
  derivatives in R_mn, Z_mn, lambda_mn, iota, p on every surface and in the edge flux.
- A [free edge](#free-plasma-edge) without a wall or with an ideal wall at rest adds the change of its vacuum energy.
- A closed wall displaced by d changes the energy by the magnetic stress on its sides and, if it is resistive with the
  conductance s_w, by the metric in the dissipation at the rate gamma,

  \[
  \delta Q=\frac1{\mu_0}\sum_{\text{sides}}\int\big[2\,\mathrm{Re}(B_1\cdot n)^*(B_1\cdot d)-|B_1|^2\,d\cdot n\big]dS
  +\frac{\gamma s_w}{\mu_0}\,\delta\!\int|A_t|^2dS,\qquad |A_t|=\frac{|n\times[B_1]|}{\gamma s_w},
  \]

  n out of the region on each side, with the covariant components of A_t held. On an ideal wall B_1 . n = 0 and the second
  term is absent. `wall` of the gradient holds the derivatives in the points of the wall.
- A closed [resistive wall](#free-plasma-edge) at rest and an ideal plasma: with the energy (S3.39) at the wall currents y,
  \(Q(x,\gamma)=0\) and \(x^HMx=1\),

  \[
  \delta\gamma=-\frac{\delta Q|_{x,\gamma}}{2\gamma+\sum_j|y_j|^2},\qquad
  \frac{\partial Q}{\partial\ln s_w}=\gamma\sum_j|y_j|^2.
  \]

  Q is stationary in y too, so (S3.50) holds with the field of the wall currents in H. The gradient is that of \(-\gamma^2\).
- A [resistive plasma](#resistive-modes) with \(P(\gamma)=K+\gamma N+\gamma^2M\), \(P\mathbf x=0\) and the left vector
  \(\mathbf y^HP=0\):

  \[
  \delta\gamma=-\frac{\mathbf y^H\,\delta P\,\mathbf x}{\mathbf y^H(N+2\gamma M)\,\mathbf x},\qquad
  \frac{\partial\gamma}{\partial\ln\eta}=\frac{\gamma\,\mathbf y_a^HN\mathbf x_a}{\mathbf y^H(N+2\gamma M)\,\mathbf x},
  \]

  the index a for the vector potential. `resistive_growth_gradient` returns the derivatives of the growth rate or of the
  frequency, with viscosity, flow and ion drift. The left vector needs one more factorization, and the leaf
  `flux_resistive_gradient` emits \(\mathbf y^H\delta P\,\mathbf x\) at a point. A flow adds the derivatives in the angular
  velocity and its first two derivatives in rho.
- With a free edge P contains the matrix W of the vacuum and of the currents in walls and coils. (S3.50) holds with a left and
  a right field: every product \({\rm Re}\,u^*v\) of one mode becomes \(\tfrac12{\rm Re}\,(u_y^*v_x+v_y^*u_x)\), H_y the field of
  the edge values y next to conductors at the rate \(\gamma^*\). The tangential potential on the edge adds
  its flux (S3.29b) to H. Its covariant components are unknowns, which stay fixed. `vacuum_energy_gradient`
  (`milca_vacuum_gradient`) serves the ideal and the resistive gradient.
- Harmonics in Boozer, Hamada or PEST angles: the change of angles stays that of the solved
  equilibrium, so they are a fixed basis and the quotient is stationary in it. With
  \(\theta'=\theta+\lambda+\iota\nu\), \(\zeta'=\zeta+\nu\) held, a change of the equilibrium has
  the stream function

  \[
  \delta\lambda'=\delta\lambda+\nu\,\delta\iota .
  \]

  `sfl_flux_pullback` (`milca_flux_sfl`) transposes the chain rule of the angles and this
  relation, and returns the derivatives at the source angles.
- A wall with openings and coils at rest: the energy (S3.42) is stationary in all their currents, so (S3.50) holds with the
  field of the currents \(-\big(L_p+R_w/\gamma\big)^{-1}Px\) in H. No inductance is differentiated.
- Shorted coils moved by \(\mathbf d\): at fixed currents the flux of a closed line changes by
  \(\oint\mathbf d\cdot(d\mathbf l\times\mathbf B)\) and its length by \(\oint d\mathbf l\cdot\mathbf d'/|\mathbf l'|\). With the coil
  currents y, x of the left and right mode and the resistance r per length, the energy per period changes by

  \[
  -\frac1{N_P}{\rm Re}\sum_{\rm coils}\oint\Big(y^*\,\mathbf d\cdot(d\mathbf l\times\mathbf B_x)
  +x\,\mathbf d\cdot(d\mathbf l\times\mathbf B_y^*)+\frac{r}{\gamma}y^*x\,d(\delta l)\Big).
  \]

  B is the field of plasma, wall and all coils. That of the plasma follows from the total field H on its edge, as the field of
  the charge \(\mathbf n\cdot\mathbf H\) and the current \(\mathbf n\times\mathbf H\), to which currents outside add nothing.
  `gradient%coils` holds the derivatives in the points of each coil moved alone (`coil_family_gradient`).
- A wall with openings moved by d, its stream function \(\kappa\) fixed at the grid points: the flux from plasma and coils changes by
  \(\int\mathbf d\cdot(\mathbf K\times\mathbf B)\,dS\). For the flux of the wall itself the product of area and \(\mathbf K\) of a triangle is
  linear in its corners, and the integrals of \(1/(4\pi r)\) between triangles are differentiated in closed form
  (`thin_wall_family_gradient`). `gradient%wall` holds the derivatives in the points of the wall.
- Open: the unknowns aligned with the field, whose basis changes with B, and marginal points.
- `sf_flux_pullback` continues to the edge, the profiles and the flux of a
  [native equilibrium](spline-fourier-map.md#derivatives-in-the-data).

The ballooning limit gamma^2 on one field line is a quotient too. With its
eigenvector X at fixed rho, alpha and zeta_0,

\[
\delta\gamma^2=\frac{-\int\big[\delta b\,X'^2+\delta d\,X^2+\gamma^2\,\delta m\,X^2\big]d\zeta}
{\int m\,X^2 d\zeta},\qquad
b=\frac{k^2B^\zeta}{B^2},\quad d=\frac{D}{B^\zeta},\quad m=\frac{\mu\rho k^2}{B^2B^\zeta}.
\]

The line theta + lambda - iota zeta = alpha moves with the equilibrium,

\[
\delta\theta=\frac{\zeta\,\delta\iota-\delta\lambda}{1+\lambda_\theta},
\]

which adds the change of b, d and m along theta. At the maximum over alpha and
zeta_0 the result is the derivative of the maximum. `ballooning_gradient`
(`milca_local_ballooning`) returns it in the same form as the growth rate, so
the product with a change and the VMEC coefficients follow from the same routines.

| Test | Content |
|---|---|
| `ideal_flux_gradient` | kink of a screw pinch in a twisted chart with two field periods: lambda scales as 1/rho, B^2 and 1/L^2 to 1e-13. The derivatives in radius, length and twist of the chart agree with differences of re-solved eigenvalues to 5e-10. The ballooning limit on one line passes the same checks to 3e-10. With the harmonics in the Boozer angles of a chart whose toroidal angle is off the geometric one, the derivatives in radius and length agree to 7e-9 |
| `ideal_flux_vmec_gradient` | derivatives in the coefficients of a VMEC state with two field periods and both angle origins off the symmetry planes, which changes the eigenvalue by 2e-8: the sum over the coefficients equals the derivative along the changed state to 1e-13. Differences of re-solved eigenvalues approach it to 2e-8 at order 6. For the ballooning limit both agree to 1e-9. With a free edge the displacement of an ideal wall agrees to 2e-5. With a resistive wall the growth rate agrees to 2e-5 on 28 x 20 points, its derivative in the conductance to 5e-11, in the position of the wall to 4e-6. For n = 0, where the wall carries net currents, the energy agrees to 1e-4. With a coil per period and an opening in the wall the change by all data agrees to 7e-4 for an ideal and 6e-5 for a resistive wall, 8e-5 and 7e-6 on 40 x 28 points. The vacuum energy agrees in the position of the coils to 5e-3 and 5e-5 on these grids, in that of the wall with an opening to 1.5e-2 and 1.3e-3, also for different left and right modes at a complex rate |
| `resistive_modes_gradient` | the same state with resistivity and viscosity: growth rate and frequency of a damped wave in all data agree with differences of re-solved modes to 1e-8, in the resistivity to 2.5e-8. With flow, ion drift and viscosity along the field they agree to 4e-9, in the speed of the flow to 1.3e-7. With a free edge, without a wall, with an ideal and with a resistive one, and for n = 0 to 6.5e-5 on 28 x 20 points of the edge and 6e-6 on 40 x 28, in the position of the wall to 1.1e-4 and 2.3e-5, in its conductance to 4e-8 |

## Deviation from quasi-symmetry

A field is quasi-symmetric with the helicity N if |B| on a surface depends on theta_B - N zeta_B only, with the Boozer
angles theta_B and zeta_B. There B_theta = I and B_zeta = G are constant on the surface, hence

\[
\frac{\mathbf B\times\nabla|B|\cdot\nabla\psi}{|B|^3}=\mp t_1,\quad
t_1=\frac{\psi'(B_\theta\partial_\zeta-B_\zeta\partial_\theta)|B|}{\sqrt g\,|B|^3},\qquad
t_2=\frac{\mathbf B\cdot\nabla|B|}{|B|^3}
=\frac{\psi'(\iota\partial_\theta+\partial_\zeta)|B|}{\sqrt g\,|B|^3},
\]

and with d_zeta |B| = -N d_theta |B| the sum

\[
f=(\iota-N)\,t_1+(G+NI)\,t_2
\]

vanishes. t_1, t_2 and the averages G and I of B_zeta and B_theta do not depend on the angles as long as no current crosses the
surface, so f is taken in the angles of the equilibrium. `flux_symmetry_error` (`milca_flux_symmetry`) gives

\[
Q=\Big(\frac1K\sum_{k=1}^{K}\frac{\sum\sqrt g f^2}{\sum\sqrt g}\Big|_{\rho_k}\Big)^{1/2}
\]

over the surfaces rho_k and its derivatives at all points, from the leaves `flux_symmetry` and `flux_symmetry_gradient`. `coil_symmetry`
(`milca_coil_growth`) takes them to the coils like those of a [growth rate](spline-fourier-map.md#derivatives-in-the-data).

- `ideal_flux_symmetry`: a circular torus with constant B_zeta has f = 2 N psi'/B_zeta sin(theta), which Q meets to rounding.
- `spline_fourier_current_sensitivity_kink`: the derivatives in currents and points of the coils agree with re-solved free-boundary
  equilibria to 1e-6. Q in Boozer angles differs by 2.5e-5 for every resolution of these angles, through the force error of the equilibrium.

## Free plasma edge

At a fixed edge D^rho vanishes at rho = 1. At a free edge its boundary value is
an unknown and the field outside the plasma adds its energy. The edge carries no
surface current and no pressure jump, and B is continuous at the edge. Outside is
vacuum, to infinity or to an ideal wall.

**Vacuum energy.** The perturbed vacuum field is grad Phi. It decays at infinity,
or its normal component vanishes on the wall. At the edge it has the normal component of the displaced edge,

\[
\sqrt g\,\nabla\Phi\cdot\nabla\rho
= \sqrt g\,(\mathbf B\cdot\nabla)\xi^\rho
= \psi'\left[(\iota-\lambda_\zeta)\,\partial_\theta
+(1+\lambda_\theta)\,\partial_\zeta\right]\xi^\rho. \tag{S3.34}
\]

With div grad Phi = 0 and the normal n out of the plasma its energy is a
surface integral,

\[
2\,\delta W_V = \frac1\mu\int_{\rm vacuum}|\nabla\Phi|^2\,dV
= -\frac1\mu\oint \Phi^*\,\partial_n\Phi\,dS. \tag{S3.35}
\]

**One field period.** In a family Phi of the period p is Phi of the first period
times exp(2 pi i n_0 p/N_P). The Nystrom operators of FortFEM sum the periods
with this factor and give Phi on nt x np points of one period from its normal
derivative. (S3.35) is then a Hermitian matrix in the edge harmonics of the
unknown. Its deviation from Hermitian measures the quadrature error.

**Ideal wall.** The wall is the edge with the harmonics m > 0 of R and Z multiplied
by a factor b > 1, or a surface from a file of harmonics that encloses the edge. With G = 1/(4 pi |x - x'|), n out of the plasma on the edge P
and out of the vacuum on the wall W, Green's identity in the vacuum with
dPhi/dn = 0 on W reads

\[
\tfrac12\Phi(\mathbf x) =
\int_P\left(\Phi\,\partial_{n'}G - G\,\partial_{n'}\Phi\right)dS'
-\int_W\Phi\,\partial_{n'}G\,dS',
\qquad \mathbf x\in P\cup W. \tag{S3.36}
\]

It is one linear system for Phi on both surfaces. (S3.35) holds unchanged,
because the wall adds no surface term. The integrals between the two surfaces use
a refined source grid. A wall closer than a twentieth of the grid spacing is
rejected.

**Family n_0 = 0.** Its vacuum field can link the torus and is grad Phi plus a sum of
fields h_i without current and without normal component on the edge and the wall. h_1
belongs to a net toroidal current in the plasma. Within a wall there is also h_2, of a
net poloidal current. An ideal plasma has \(\mathbf n\times\mathbf A_1
=-(\mathbf n\cdot\boldsymbol\xi)\,\mathbf B\) on the edge and an ideal wall
\(\mathbf n\times\mathbf A_1=0\). With n out of the vacuum and curl a_j = h_j plus a gradient,

\[
c_i=\int\mathbf B_1\cdot\mathbf h_i\,dV
=-\oint(\mathbf n\cdot\boldsymbol\xi)\,\mathbf B\cdot\mathbf h_i\,dS,\qquad
G_{ij}=\int\mathbf h_i\cdot\mathbf h_j\,dV=\oint(\mathbf n\times\mathbf a_j)\cdot\mathbf h_i\,dS.
\]

grad Phi is orthogonal to every h_i, so the two energies add,

\[
2\,\delta W_V=-\frac1\mu\oint\Phi^*\,\partial_n\Phi\,dS+\frac1\mu\,c^HG^{-1}c. \tag{S3.41}
\]

**Change with the equilibrium.** With the edge displacement \(\xi=\xi^\rho\), \(\beta^i=\sqrt g\,B^i\) for \(i=\theta,\zeta\) and
\(s\) the sign of \(\sqrt g\), the energy is a maximum over all fields H in the vacuum with curl H = 0 and no normal component on the wall,

\[
2\mu\,\delta W_V=\max_{\mathbf H}\Big[-\int_{\rm vacuum}|\mathbf H|^2dV
+2s\,{\rm Re}\oint\xi\,\beta^i\,\mathbf x_i\cdot\mathbf H^*\,d\theta\,d\zeta\Big],
\]

reached by the perturbed field H = B_1. Its change is therefore the change of the bracket at fixed H. The edge moves by
\(\delta\mathbf x\), and \(\delta(\mathbf x_i\cdot\mathbf H)=\partial_i(\delta\mathbf x\cdot\mathbf H)\) at fixed H without curl. With the area
normal \(\mathbf N=s\,\mathbf x_\theta\times\mathbf x_\zeta\) out of the plasma and
\(s\,\beta^i\partial_i\xi=\mathbf N\cdot\mathbf H\) of (S3.34):

\[
2\mu\,\delta(\delta W_V)=\oint\Big[|\mathbf H|^2\,\mathbf N\cdot\delta\mathbf x
-2\,{\rm Re}\,(\mathbf N\cdot\mathbf H)^*\,\mathbf H\cdot\delta\mathbf x
+2s\,{\rm Re}\,\delta(\xi\beta^i)\,\mathbf x_i\cdot\mathbf H^*\Big]d\theta\,d\zeta. \tag{S3.50}
\]

The unknown D^rho stays fixed, so \(\delta\xi=-\xi\,\delta\sqrt g/\sqrt g\). No operator of the vacuum is differentiated, and one
vacuum solution serves every parameter. (S3.50) is the derivative before discretisation. `ideal_flux_vmec_gradient` compares it
with re-solved states with two field periods in the families n_0 = 0 and 1, without a wall and with an ideal wall. The largest
relative difference is

| points in theta x zeta | 28 x 20 | 40 x 28 | 56 x 40 |
|---|---|---|---|
| eigenvalue, n_0 = 1 | 2e-5 | 4e-6 | 7e-7 |
| vacuum energy of one displacement, n_0 = 0 and 1 | 3e-5 | 3e-6 | |

h_1 starts from the field of a unit current along the magnetic axis, h_2 from grad phi with
the potential -ln R e_z. A solution of the Neumann problem removes the normal components.

**Resistive wall.** The wall is thin with the conductance s_w, its conductivity times
its thickness, and has vacuum on both sides. The normal field
\(\beta=\partial_n\Phi\) is continuous across it. The jump of Phi is the current
function kappa, and Ohm's law with Faraday's law gives for fields growing as
exp(gamma t)

\[
\mu_0\kappa=\Phi_{\rm out}-\Phi_{\rm in},\qquad
\gamma\beta=-\nabla_s\cdot\left(\frac{1}{s_w}\nabla_s\kappa\right). \tag{S3.37}
\]

grad_s is the gradient along the wall. The flux through the wall per angle is a sum of
harmonics with amplitudes b, and x are the edge values of the plasma unknown. (S3.36)
with dPhi/dn = beta on W, and the exterior problem of the wall, give Phi for b and x.
A is the area of a period in the angles, R the matrix of
\(\oint\nabla_s\kappa'^*\cdot\nabla_s\kappa\,dS\), N that of
\(\oint\beta'^*(\Phi_{\rm in}-\Phi_{\rm out})\,dS\) for x = 0, and C_0 that of
\(\oint\partial_n\Phi'^*\,\Phi\,dS\) on the edge for b. (S3.37) becomes

\[
\left(\gamma\,\mu_0s_wA^2R^{-1}+N\right)b=C_0^Hx. \tag{S3.38}
\]

The eigenvectors of N against \(\mu_0s_wA^2R^{-1}\) are the wall currents around an
immobile ideal plasma, with the decay rates d_j. In their amplitudes y the energy is

\[
2\,\delta W_V=x^HWx-2\,{\rm Re}\,y^HC^Hx+\sum_j(d_j+\gamma)|y_j|^2,\qquad
y_j=\frac{(C^Hx)_j}{d_j+\gamma}, \tag{S3.39}
\]

W the matrix for the ideal wall and C the coupling C_0 in the amplitudes y.
gamma = 0 gives the energy without a wall and gamma to infinity that of the ideal wall.

- Resistive plasma: y are further unknowns of (S3.30), d in K and 1 in N.
- Ideal plasma: above the growth rate with the ideal wall, x follows from y, and
  gamma is the root of

\[
\min{\rm eig}\left[\gamma+d-C^H(K+\gamma^2M)^{-1}C\right]=0. \tag{S3.40}
\]

`milca_resistive_wall` takes x at one gamma. The next gamma is the root of
\(x^H(K+\gamma^2M)x=\sum_j|(C^Hx)_j|^2/(d_j+\gamma)\).
By the min-max principle these values rise to the growth rate of the fastest mode, and
the error is squared in each step.

**Net currents of the wall.** In the family n_0 = 0 a wall also carries a net toroidal and a net poloidal current. Their
unknowns are the constant tangential vector potentials \(A_\zeta\) and \(A_\theta\) of the wall, the loop voltages, next to
the fluxes b. They replace the flux with m = n = 0, which vanishes. The linking fields h_i of (S3.41) then see the edge
and the wall,

\[
c_i=\oint_{\rm edge}(\mathbf n\times\mathbf A_1)\cdot\mathbf h_i\,dS
+\oint_W(\mathbf n\times\mathbf A_1)\cdot\mathbf h_i\,dS, \tag{S3.47}
\]

n out of the vacuum, and outside the wall there is one more, that of a net toroidal current. \(c^HG^{-1}c/\mu\) of both
regions adds to N, C_0 and W. The resistance matrix R takes the current functions \(\kappa=\theta\) and \(\zeta\) for
the net currents. A resistive plasma has \(\mathbf A_1=\boldsymbol\xi\times\mathbf B+\mathbf a\) on its edge, with the
loop parts of a as unknowns.

**Wall with openings.** The current is \(\mathbf K=\mathbf n\times\nabla_s\kappa\) with a stream function
\(\kappa\) on the triangles of the wall cells that carry metal (`milca_thin_wall`). \(\kappa\) is constant on each rim,
with one free constant per rim but the last of each part, and has two jumps on a closed torus. These are the net currents around the openings
and handles. In the family n_0 = 0 a wall that closes round the torus has both jumps as unknowns, the net currents. With the vacuum field without a wall, \(P x\) the flux of the plasma field \(x\) through the current
functions, \(L\) their inductance and \(R_w\) their resistance,

\[
2\,\delta W_V=x^HW_0x+x^HP^H\left(L_p+R_w/\gamma\right)^{-1}Px, \qquad L_p=L-L_x, \tag{S3.42}
\]

\(L_x\) the reduction of the inductance by the plasma edge as an ideal conductor. \(\mathbf T_j\) is the field of a unit
current j next to this conductor, \(\mathbf A_j\) the potential of the current alone, n out of the vacuum. \(\mathbf T_j\) has
\(\mathbf n\times\mathbf A=0\) on the edge, hence

\[
(Px)_j=-\frac1\mu\oint(\mathbf n\times\mathbf A_1)\cdot\mathbf T_j^*\,dS,\qquad
(L_x)_{ij}=-\frac1\mu\oint(\mathbf n\times\mathbf A_j)\cdot\mathbf T_i^*\,dS. \tag{S3.48}
\]
\(\gamma\to\infty\) gives the ideal wall with
openings, \(W=W_0+P^HL_p^{-1}P\). The eigenvectors of \(R_w\) against \(L_p\) with rates d give (S3.39) with
\(C=P^HV\,{\rm diag}\sqrt{d}\), \(V^HL_pV=1\).

**Shorted coils.** Each coil is a closed filament with one unknown current in the same vector \(\kappa\) (`milca_coil_circuits`).
Coils that map to each other from period to period carry \(I\,e^{2\pi in_0q/N_p}\) in period q. The self-inductance of a round wire of
radius \(a_c\) is that of filaments at the distance \(a_ce^{-1/4}\), the geometric mean distance of a uniform current.

**Feedback.** Sensor k is a loop without current with the flux \(\Psi_k\), and the voltage \(V_k=-G\Psi_k\) drives coil k, G the
complex gain. (S3.48) with the field \(\mathbf T_k\) of a unit current in the loop gives \(\Psi=S\kappa+P_sx\). In the
amplitudes \(\kappa=Vu_0\) of (S3.39), \(V^HR_wV=1\), and with \(u=D^{-1}(u_0+C^Hx)\), \(D={\rm diag}(d)\),

\[
\left[\gamma+D-C^HEC+GF\left(SV(D-C^HEC)+P_sEC\right)\right]u=0,\qquad E=(K+\gamma^2M)^{-1}, \tag{S3.49}
\]

F the amplitudes that unit voltages drive, the rows of the driven coils in \(V^H\). G = 0 is (S3.40). The matrix has no
symmetry. \(\gamma\) is its rightmost eigenvalue, found by secant steps in \(E(\gamma)\). The eigenvectors lie in the span of
\((\sigma+D)^{-1}[C^H,F]\). `feedback_growth` takes three \(\sigma\) per decade across the decay rates and reports the residual of
the full matrix. The plasma must be stable with ideal conductors.

**Static response to an external field.** Currents outside the plasma add a small field \(\mathbf b\) that breaks the symmetry of
the periods. With \(\Phi_b\) the potential in the vacuum that cancels its normal component on the edge, n out of the plasma and
\(\Phi_h\) the potential (S3.36) of the unknown h, the displacement x of a stable ideal plasma follows from

\[
Kx=-f,\qquad
f_h=\frac1\mu\oint(\mathbf n\cdot\boldsymbol\xi_h)^*\,\mathbf B\cdot(\mathbf b+\nabla\Phi_b)\,dS
=\frac1\mu\oint\left[(\mathbf n\cdot\boldsymbol\xi_h)^*\,\mathbf B\cdot\mathbf b+\Phi_h^*\,\mathbf n\cdot\mathbf b\right]dS.
\tag{S3.51}
\]

A displacement along B costs no energy at \(\Gamma=0\), so \(K+\delta M\) replaces K, M the inertia and \(\delta\) small.

The field \(\mathbf b_1=\mathbf b+\nabla\Phi_b+\sum_hx_h\nabla\Phi_h\) follows on the original edge. On the edge that moves by
\(\boldsymbol\xi_n=(\mathbf n\cdot\boldsymbol\xi)\,\mathbf n\) the field changes by

\[
\delta\mathbf B=\mathbf b_1+(\mathbf n\cdot\boldsymbol\xi)\,\partial_n\mathbf B,\qquad
\partial_n\mathbf B=\sum_{i=\theta,\zeta}\left[\mathbf e^i(\mathbf n\cdot\partial_i\mathbf B)
-\mathbf n\,(\mathbf e^i\cdot\partial_i\mathbf B)\right]. \tag{S3.52}
\]

\(\mathbf e^i\) are the dual vectors in the edge, and the second equation is curl B = 0 and div B = 0. `error_field_response` returns
\(\boldsymbol\xi_n\) and \(\delta\mathbf B\) around the torus for any number of fields at once. They are linear in the
fields, so these columns are also the derivatives. The edge must carry no current sheet.

**Derivative of the response in the equilibrium.** A sensor s has the field \(\mathbf b_s\) of a unit current, for a probe that of a
dipole along its axis. The flux of the plasma response to \(\mathbf b\) through it is, by reciprocity, minus the energy that both
fields share in the presence of the plasma,

\[
\mu_0\Psi_s=-\mu E(\mathbf b_s,\mathbf b),\qquad
E(\mathbf b_s,\mathbf b)=x_s^HKx+x_s^Hf+f_s^Hx+E_0(\mathbf b_s,\mathbf b),
\]

x and x_s the displacements by both fields and E_0 the energy they share next to a plasma at rest. E is stationary in x and
x_s, so a change of the equilibrium with coils and sensors at rest changes only the coefficients of the energy density and the edge,

\[
\mu_0\,\delta\Psi_s=-\mu\,\delta E\big|_{x,\,x_s,\,\mathbf b_1,\,\mathbf b_{1,s}},
\]

the terms of the growth rate with two different modes. One solution per sensor gives the derivative in all parameters.
`error_field_gradient` returns it for `flux_eigenvalue_jvp` and `sf_flux_pullback`.

**Field of a mode.** `mode_edge` returns the same two quantities for an eigenmode of a plasma in vacuum without a wall, now
and a quarter of a cycle later. The virtual casing of [TIAGO](mhd-roadmap.md#division-of-work-with-tiago) turns them into the signals of
magnetic sensors. Test `mode_edge_field`: for 24 harmonics that break the symmetry of three field periods, the field normal to
the moved edge vanishes to 1e-7, and the virtual casing gives a changed field inside the plasma of 2e-5 of its parts instead of zero.

**Checks** (`error_field`, `error_field_coil`) on a state with three field periods, window coils and pressure:

- If all coils move as a whole, so does the plasma, at any shape and pressure. Error relative to the norm over the edge:

  | motion | displacement | field |
  |---|---|---|
  | shift | 1.6e-3 | 9e-4 |
  | tilt | 1.5e-3 | 1.3e-3 |

- One window coil moved outward, against free-boundary equilibria without symmetry at +-2 cm. Displacement times area in
  units of m^2 per m, iota from 0.127 to 0.055:

  | m, n | re-solved, m <= 5 | re-solved, m <= 8 | response |
  |---|---|---|---|
  | 1, -1 | -7.707e-4 | -7.713e-4 | -7.712e-4 |
  | 2, -1 | -8.715e-4 | -8.761e-4 | -8.759e-4 |
  | 3, -1 | -5.631e-4 | -5.871e-4 | -5.867e-4 |
  | 4, -1 | -2.448e-4 | -3.225e-4 | -3.217e-4 |
  | 1, 1 | 7.281e-4 | 7.281e-4 | 7.281e-4 |
  | 2, 1 | 7.006e-4 | 7.005e-4 | 7.006e-4 |

  Over all harmonics the difference is 0.6 % in the displacement and 1.9 % in the field.
- Derivative of the field at two probes outside the plasma for one displaced window coil, against re-solved equilibria at +-1 % of the
  pressure or of the window currents (`error_field_gradient`). The largest difference is the discretisation error of the equilibrium:

  | radial cells of the equilibrium | 6 | 10 | 14 |
  |---|---|---|---|
  | difference | 2.3 % | 0.9 % | 0.4 % |

- **Limit:** where iota passes n/m of the external field, the ideal plasma shields it by a current sheet. With iota from
  0.375 to 0.163 the harmonics (4, -1) and (5, -1) then differ by more than their size between both solutions, the
  others agree to 1e-3. `error_field_range` gives the shielded and the open state and the
  [range between them](resonance-range.md#equilibria-of-any-shape).

| CTest | Reference |
|---|---|
| `ideal_flux_free` | external kink of the screw pinch with uniform current, exact Bessel vacuum energy: Lambda = -0.20748624 as in the cylinder solver, to 1e-9 for both sets of unknowns |
| `ideal_flux_vacuum` | vacuum energy of a slender torus against the cylinder: 6.3e-3 at R0/a = 20, 1.45e-3 at R0/a = 40, the curvature error of order (a/R0)^2. Twisted edge with three periods: asymmetry 1.2e-6 and 5.4e-8 on two grids. Wall at 1.5 a against the exact Bessel solution: 5.1e-3 and 1.19e-3 at the same R0/a. Wall at 8 a against no wall: 1.5e-7. Flux of a potential against that of a displacement in the same torus, error of order a/R0 |
| `ideal_flux_linked` | family n_0 = 0. Poloidal current between concentric circles at R0/a = 3 against its closed form, 1e-6. Expansion of a slender torus against the inductance of a ring, 2.1e-2, 6.0e-3 and 1.7e-3 at R0/a = 20, 40 and 80, and with a wall against two cylinders, 1.5e-3, 3.7e-4 and 9.3e-5. Twisted torus with three periods, taken as one period or three: 2e-15 |
| `ideal_flux_wall_file` | wall read from a file with a shifted poloidal angle against the enlarged edge: energy 1e-12, wall currents 2e-11. A wall beside the plasma is rejected |
| `resistive_wall_shell` | decay rate of the wall currents and energy at four growth rates, slender torus against the cylinder with Bessel functions: 3.4e-4 and 1.4e-3 at R0/a = 40, falling as (a/R0)^2. Energy at gamma = 0 against no wall: 4e-5 |
| `resistive_wall_kink` | external (2, 1) kink of a uniform current against the dispersion relation of large aspect ratio, see [resistive wall](stability-benchmarks.md#external-kink-with-a-resistive-wall) |
| `resistive_wall_distant` | the same kink with a wall at 2.5 a, unstable even if the wall is ideal. The excess over the rate with the ideal wall is proportional to 1/tau_w at tau_w/tau_A = 1e4 and 1e6 and agrees with the dispersion relation |
| `resistive_wall_plasma` | the kink in a resistive plasma: y as unknowns against the energy (S3.39) at the growth rate, 2e-9. Below the ideal rate by 2.35e-1, 2.6e-2 and 2.7e-3 at eta = 1e-5, 1e-6 and 1e-7, proportional to eta |
| `resistive_wall_panels` | families n = 3 and 0: triangles against the closed wall, second order in the grid, extrapolated difference 3.6e-5 and 3.1e-4. The energy with openings lies between closed wall and no wall. Matrix Hermitian to the last bit |
| `resistive_wall_coils` | decay time of a shorted ring against mu a (ln(8a/a_c) - 7/4)/(2 pi a R'), a the radius of the ring and R' the resistance per length: 2.4e-4. Four rings around a torus against narrow strips of the wall with the same geometric mean distance: 5.6e-2, 2.7e-2 at half the width. A strip beside a ring against two strips: 1.4e-2 |
| `resistive_wall_linked` | family n_0 = 0. Energy at gamma = 0 against no wall, twisted harmonics included: 2.3e-5 and 1.6e-7 on two grids. Decay rate of the net poloidal current between circles at R0/a = 3 against its closed form: 1e-14. Five decay rates of toroidal currents around an ideal conductor against coaxial filaments: 7e-6. Energy of a displacement against that of its vector potential: 4e-14. Decay rate of a shorted ring next to the edge against filaments: 2.7e-5 |
| `resistive_wall_feedback` | external kink between saddle coils, each with a sensor on its own wire. \((\gamma+G)\Psi=-R_w\kappa\) then shifts every rate by -G, for complex G and through the phase from period to period: 3e-4 of G |
| `vertical_stability_feedback` | [closed loop of the vertical instability](stability-benchmarks.md#feedback-coils) against filaments beside the straight ellipse |
| `vertical_stability` | [growth rate of the vertical instability](stability-benchmarks.md#vertical-instability) against the straight ellipse |
| `thin_wall` | decay times of a sphere against the closed form with order 1.95, a torus, number of net currents for rims, handles and parts |

[Precise QA](stability-benchmarks.md#free-edge-of-the-precise-quasi-axisymmetric-stellarator)
compares the stellarator case with TERPSICHORE.

## Bounds in the cylinder

`milca_cylinder_bounds` proves two bounds of the lowest eigenvalue \(\omega^2<0\) of a screw pinch,

\[
\mathbf B=r\,b(r^2)\,\mathbf e_\theta+B_z(r^2)\,\mathbf e_z,\qquad
\boldsymbol\xi=(x,\,i t,\,i\zeta)\,e^{i(m\theta+kz)},\qquad x(a)=0,
\]

with polynomials b and B_z, density 1 and the wall on the plasma, or a free edge (below). Growth at a rate g has the
energy per 2 pi of the length

\[
E(\xi)=2\,\delta W+g^2\!\int|\xi|^2=\int_0^a a_{ij}(r)\,z_iz_j\,r\,dr,\qquad
z=\big(rx',\;x,\;\nabla\!\cdot\xi,\;\zeta\big), \tag{S3.53}
\]

so \(\omega^2\ge-g^2\) if E > 0 for all displacements, and \(\omega^2<-g^2\) if E < 0 for one. The
leaf `dw_cylinder_form` emits \(a_{ij}\) and \(a_{ij}'\) for floating point and for intervals. For m = 0 the divergence does
not contain t. There \(z=(ru',u,\nabla\cdot\xi,t)\) with \(x=ru\) and \(k\zeta=ru'+2u-\nabla\cdot\xi\) (`dw_axisymmetric_form`), and u
takes the place of x below.

**Lower bound.** For any continuous w(r) the edge condition gives \(\int(r^2wx^2)'dr=0\) and

\[
E=\int_0^a\Big[a_{ij}z_iz_j+2w\,(rx')\,x+(2w+rw')\,x^2\Big]\,r\,dr. \tag{S3.54}
\]

E is positive if the matrix of the bracket is positive definite at every r. Interval elimination
decides that on each cell. The displacement \(x_0\) that solves the Euler equation at a slightly
smaller rate has no zero, and with its flux \(y_0=\tfrac12\partial a/\partial(rx')\) the choice
\(w=-y_0/x_0\) makes the matrix definite.

**Upper bound.** E of the displacement \(x_0\) with \(x_0(a)=0\). The quadrature error on a cell of
length h is at most \(\tfrac{h^2}{8}(\max f'-\min f')\).

**Free edge.** With p(a) = 0 and continuous B the vacuum adds \(v\,\psi(a)^2\), \(\psi=rb_r=rFx\), \(F=mb+kB_z\). The best
\(b_\theta,b_z\) at \(\nabla\cdot\mathbf b=0\) leave, for any W(r) and an end R of the vacuum,

\[
v\,\psi(a)^2=\min_\psi\int_a^R\Big[\frac{r\,\psi'^2}{m^2+k^2r^2}+\frac{\psi^2}{r}\Big]dr
=\min_\psi\Big\{\int_a^R\Big[\frac{r\,\psi'^2}{m^2+k^2r^2}+2W\psi\psi'+\Big(W'+\frac1r\Big)\psi^2\Big]dr
+W(a)\psi(a)^2-W(R)\psi(R)^2\Big\}.
\]

- A positive bracket proves \(v\ge W(a)\). An ideal wall at R has \(\psi(R)=0\). Without a wall \(W=1/(|k|r+\max(|m|,1))\) keeps the
  bracket positive for all r and bounds the energy beyond R.
- The integral of one \(\psi\) with \(\psi(R)=0\) bounds v from above.
- E > 0 needs in addition \(vF^2\ge w(a)\), and the upper bound of \(\omega^2\) adds \(vF^2a^2x_0(a)^2\) to E.

Floating point only proposes w and x_0. An error there widens the bounds or makes the proof
fail.

| Test `ideal_cylinder_bounds` | Value | (upper - lower)/\|omega^2\| |
|---|---|---|
| b = 1, B_z uniform, \(\nabla\cdot\xi=0\), m = 1, 2, -3, 0 | exact (Bessel functions), inside | 1e-6, 1e-6, 2e-6, 1e-6 |
| compressible, sheared field, m = 0, 1, -2, 1 | hybrid elements of degree 3 on 64 cells, inside | 1e-6 |
| the same with a free edge, wall at 1.3 and 2 or none, m = 0, 1, 2, -1 | the same elements with the vacuum in Bessel functions, inside | 1e-6 |

A request of 1e-6 takes 0.3 s on 12 threads.

## Bounds for coupled harmonics

`milca_family_bounds` bounds the eigenvalues of a mode family from below for a given table of harmonics, whatever the radial shape. With u the
vector of the radial unknowns \(D^\rho_h\), v that of \(D^\theta_h,D^\zeta_h\) and V the energy of the vacuum,

\[
E(u,v)=2\,\delta W+g^2\!\int\!\varrho|\xi|^2=\int_{\rho_0}^1 z^HS(\rho)\,z\,d\rho+u(1)^HV\,u(1),\qquad
z=(u',\,u,\,v),\qquad S=K+g^2M. \tag{S3.54a}
\]

No eigenvalue lies below \(-g^2\) if E > 0 for all (u, v). For an invertible matrix \(U(\rho)\), \(u=Uw\) and a Hermitian \(H(\rho)\), the
condition u = 0 on the core gives

\[
E=\int_{\rho_0}^1\Big[z^HSz+\frac{d}{d\rho}\big(w^HHw\big)\Big]d\rho+u(1)^H\big[V-U^{-H}HU^{-1}\big]_{\rho=1}u(1). \tag{S3.54b}
\]

E > 0 follows if the matrix of the bracket is positive definite in \((w',w,v)\) at every \(\rho\) and so is that of the edge. The second condition is
absent for a wall on the plasma. The choice is

\[
H=-\tfrac12\big(U^HP+P^HU\big),\qquad P=AU'+BU,\qquad P'=B^HU'+CU, \tag{S3.54c}
\]

with A, B, C the blocks of S after elimination of v, at a rate slightly below g. This solution of the Euler equation starts with U = 0
just inside the core. It stays invertible if no mode grows faster, which is Newcomb's criterion.

- S is a polynomial of degree 8 on each section of the radius, U and P are polynomials of degree 7 on each cell. The matrix G of (S3.54b) then is a
  polynomial \(\sum_kG_kT_k\) of degree 22. With \(G_0=LL^H\) it is positive definite if \(\sum_{k\ge1}\lVert L^{-1}G_kL^{-H}\rVert<1\). Otherwise the cell is halved.
- The last coefficient of S enters the sum once more in place of the remainder. A section is halved if this takes half of the margin.
- The remainder of S and rounding are estimated and not enclosed. The bound therefore is certified in the radius for the given harmonics and angular quadrature,
  up to these two estimates. The error of the table of harmonics is not part of it.
- The eigenvalue of the elements is the bound from the other side.

| Case | elements, \(\Lambda\) or rate | bound | distance |
|---|---|---|---|
| cylinder kink, m = 1, 48 cells of degree 3 | -0.0960213 | -0.0960309 | 1.0e-4 as requested |
| the same with \(B^2D^\rho\) as unknown | -0.0960213 | -0.0960309 | 1.0e-4 |
| the same in helically twisted angles, 5 coupled harmonics | -0.768238 | -0.768315 | 1.0e-4 |
| external kink of the cylinder, 3 harmonics with vacuum | -0.207486 | -0.207507 | 1.0e-4 |
| precise QA with free edge, 12 harmonics, 12 cells | 1.4339e5 1/s | 1.4346e5 1/s | 5e-4 of the rate |

The first four take less than half a second each (test `ideal_family_bounds`), the last one a minute on 10 threads, most of it for S. Started from 0.9 of the
eigenvalue, the search passes the wrong value and ends below the eigenvalue. The bound needs a core \(\rho_0>0\)
and does not cover a resistive wall.

## Resistive modes

The perturbed field is the ideal one plus the curl of a vector potential a, and
Ohm's law with resistivity eta sets the growth of a,

\[
\mathbf B_1 = \mathbf Q(\boldsymbol\xi) + \mathbf b,\qquad
\mathbf Q(\boldsymbol\xi) = \nabla\times(\boldsymbol\xi\times\mathbf B),\qquad
\mathbf b = \nabla\times\mathbf a, \tag{S3.26}
\]
\[
\gamma\,\mathbf B_1 = \nabla\times(\gamma\boldsymbol\xi\times\mathbf B)
- \nabla\times\frac{\eta}{\mu_0}\nabla\times\mathbf B_1
\ \Rightarrow\
\gamma\,\mathbf a = -\frac{\eta}{\mu_0}\nabla\times\mathbf B_1. \tag{S3.27}
\]

(S3.27) fixes the gauge of a. With the ideal bilinear form
W(xi', xi) = 2 delta W, a test displacement xi' and a test potential a' that has no
tangential component on the wall,

\[
\gamma^2\!\int\!\rho\,\boldsymbol\xi'\!\cdot\boldsymbol\xi\,dV + W(\boldsymbol\xi',\boldsymbol\xi)
+ \int\!\Big[\frac{\mathbf Q(\boldsymbol\xi')\cdot\mathbf b}{\mu_0}
- \boldsymbol\xi'\!\cdot(\mathbf J\times\mathbf b)\Big]dV
+ \gamma\nu\int\!\rho_0\,\nabla\boldsymbol\xi'\!:\!\big[\nabla\boldsymbol\xi
+ (\nabla\boldsymbol\xi)^{\mathsf T}\big]dV = 0, \tag{S3.28}
\]
\[
\gamma\int\!\frac{\mathbf a'\!\cdot\mathbf a}{\eta}\,dV
+ \int\!\frac{(\nabla\times\mathbf a')\cdot(\mathbf Q(\boldsymbol\xi) + \mathbf b)}{\mu_0}\,dV = 0.
\tag{S3.29}
\]

(S3.28) is the momentum balance times xi', integrated by parts. (S3.29) is
(S3.27) times a'/eta. The last term of (S3.28) is the work of the isotropic
viscous stress rho_0 nu [grad v + (grad v)^T], v = gamma xi, with nu the kinematic
viscosity and rho_0 the reference density of v_A. nu is uniform. A
viscous plasma sticks to the wall, xi = 0. For eta = 0 the ideal problem of the
sections above is solved, without a and without viscosity.

**Free edge.** The tangential components of a are unknowns at the edge. They carry
flux through the edge in addition to the displaced field of (S3.34),

\[
\sqrt g\,\nabla\Phi\cdot\nabla\rho
= \sqrt g\,(\mathbf B\cdot\nabla)\xi^\rho
+ \partial_\theta a_\zeta - \partial_\zeta a_\theta. \tag{S3.29b}
\]

(S3.35) with this flux adds to the sum of (S3.28) and (S3.29). Its variation with
a' makes the tangential perturbed field continuous across the edge, its variation
with xi' gives the vacuum force on the edge. A viscous plasma has no viscous stress
at a free edge.

**Resistivity profile.** (S3.29) contains only 1/eta, so the profile enters as the
conductivity relative to a reference resistivity eta_0, a power series in the
normalised toroidal flux s,

\[
\frac1{\eta(s)} = \frac{\hat\sigma(s)}{\eta_0},\qquad
\hat\sigma(s)=\sum_k\hat\sigma_k s^k>0. \tag{S3.29a}
\]

For the resistivity of Spitzer, eta ~ T^(-3/2) with the electron temperature T, it is
(T/T_0)^(3/2). The tearing mode (2, -1) of [W7-A](stability-benchmarks.md#w7-a-tearing-and-ballooning-modes)
at 1 Pa and eta = 1.938e-6 Ohm m grows 5.3 % faster with 1 - 0.9 s and the same resistivity
at iota = 1/2. The perturbation leaves eta unchanged. In a plasma whose temperature moves
with the field this omits the term eta_1 J of Ohm's law and with it rippling modes.

**Flow, ion drift and parallel viscosity.** The plasma rotates with
\(\mathbf V=\Omega(\rho)\,\mathbf x_\zeta\), the toroidal flow of a tokamak and, in the Boozer
angles, the flow along the symmetry of a quasi-axisymmetric field, where it keeps its flux
surfaces and \(\nabla\cdot\mathbf V=0\). The perturbed velocity is

\[
\mathbf v=(\gamma+\mathcal L)\boldsymbol\xi,\qquad
\mathcal L\boldsymbol\xi=\mathbf V\cdot\nabla\boldsymbol\xi-\boldsymbol\xi\cdot\nabla\mathbf V,\qquad
\sqrt g\,(\mathcal L\boldsymbol\xi)^u=\Omega\,\partial_\zeta D^u-\delta^u_\zeta\,\Omega' D^\rho. \tag{S3.43}
\]

The inertia in (S3.28) becomes

\[
\int\!\rho\,\boldsymbol\xi'\!\cdot(\gamma\mathbf v+\mathbf V\cdot\nabla\mathbf v
+\mathbf v\cdot\nabla\mathbf V)\,dV
+\int\!\rho\,\boldsymbol\xi'_\perp\!\cdot(\mathbf v_{*i}\cdot\nabla)\mathbf v_\perp dV,\qquad
\rho\,\mathbf v_{*i}=\frac{m_i}{Z_ie}\frac{\mathbf B\times\nabla p_i}{B^2}. \tag{S3.44}
\]

- The perturbed density times \(\mathbf V\cdot\nabla\mathbf V\), the centrifugal force, is dropped, as in
  the equilibrium. It is of order \((V/c_s)^2\), \(c_s\) the sound speed.
- The last term is what the ion drift \(\mathbf v_{*i}\) leaves after the cancellation with the
  gyroviscous stress. A uniform drift frequency \(\omega_{*i}\) gives
  \(\gamma^2=\gamma_I^2-\omega_{*i}^2/4\) [64]. The drift of the electrons in Ohm's law is dropped.
- Both transport terms are assembled as \(\tfrac12[\boldsymbol\xi'\cdot(\mathbf w\cdot\nabla)\mathbf v
  -(\mathbf w\cdot\nabla)\boldsymbol\xi'\cdot\mathbf v]\), w the transporting velocity, and do no work.

The viscous work acts on v and gains the stress along the unit vector b of B,

\[
3\int\!\rho_0\nu_\parallel\Big(\mathbf b\cdot\nabla\boldsymbol\xi'\cdot\mathbf b-\tfrac13\nabla\cdot\boldsymbol\xi'\Big)
\Big(\mathbf b\cdot\nabla\mathbf v\cdot\mathbf b-\tfrac13\nabla\cdot\mathbf v\Big)dV. \tag{S3.45}
\]

In Ohm's law the flow carries the one-form a, up to a gradient that changes no field:

\[
\gamma\,a_u+\Omega\,\partial_\zeta a_u+\delta_u^\rho\,\Omega' a_\zeta
=-\frac{\eta}{\mu_0}(\nabla\times\mathbf B_1)_u. \tag{S3.46}
\]

A rigid rotation shifts every \(\gamma\) by \(-in\Omega\) in a cylinder. In a torus the Coriolis force
\(2\rho\,\mathbf v\cdot\nabla\mathbf V\) acts in addition.

**Discretisation.** The unknowns are the covariant components a_rho, one spline
degree lower than a_theta and a_zeta, in the Fourier set of xi. a_theta and
a_zeta vanish at the wall and at the rigid core. The leaves `flux_potential`
and `flux_coupling` of `gen/gen_ideal_flux.f90` emit the curl and the coupling
terms. The viscous work contains the radial derivative of all three components of
xi. With nu > 0 the tangential densities are therefore continuous across the
cells, and without viscosity they may jump. With M the inertia of
xi and N the mass of a in (S3.29) plus the viscous work,

\[
(K + \gamma N + \gamma^2M)\,x = 0,\qquad x = (\boldsymbol\xi, \mathbf a). \tag{S3.30}
\]

**Search.** `resistive_modes` (`milca_resistive_families`) returns the growth
rates nearest to a given shift sigma. It factorises K + sigma N + sigma^2 M
once and finds the largest 1/(gamma - sigma) of the first-order form in
(x, gamma xi) by Krylov-Schur iteration. K is not Hermitian, so gamma may be
complex, and no count of unstable modes exists. A shift above the fastest
growth rate returns the fastest modes first.

**Resolution.** A tearing mode needs radial cells packed around m iota + n = 0
over the layer width, which scales as eta^(2/5), and cells graded toward the
core.

k and k_z are the radial and axial wave numbers, a the cylinder radius, Delta' the
tearing index, and mu_0 = 1:

| Test | Reference |
|---|---|
| `resistive_modes_waves` | damped torsional Alfven waves of a uniform field, gamma^2 + eta (k^2 + k_z^2) gamma + k_z^2 v_A^2 = 0 with J_0(k a) = 0, to 1e-7 |
| `resistive_modes_diffusion` | axial current in a uniform field with 1/eta = r^2/eta_0: a_z = J_0(j r^2), gamma = -4 j^2 eta_0 with J_0(j) = 0, to 8e-9 with sixth order in the cell size |
| `resistive_modes_viscous` | uniform axial field with nu > 0: damped fast wave, (gamma + 2 nu k^2)(gamma + eta k^2) + k^2 v_A^2 = 0 with J_1(k a) = 0, to 1e-6, and axial flow, gamma = -nu k^2 with J_0(k a) = 0, with fourth order in the cell size |
| `resistive_modes_motion` | screw pinch between two conductors with sheared axial flow, ion drift, parallel and isotropic viscosity, alone and together, against `rotating_pinch.py`: velocity, vector potential and pressure on Chebyshev points. Differences below 1e-5, with isotropic viscosity 4e-5 |
| `resistive_modes_rotation` | rigid rotation with all terms: frequency shifted by n Omega and the same growth rate, 1e-9 |
| `resistive_modes_drift` | gamma^2 = gamma_I^2 - omega^2/4 at omega = 1.6 gamma_I: 4.2e-3 at m = 2 and 8e-4 at m = 6 |
| `resistive_modes_ideal` | internal kink of a screw pinch: the distance to the ideal growth rate is proportional to eta, 1.8e-6 at eta = 1e-6 |
| `resistive_modes_tearing` | m = 1 tearing mode of a force-free cylinder with analytic Delta': growth rate of the layer dispersion relation to 3.5 %, 1.4 % and 0.6 % at eta = 1e-5, 1e-6 and 1e-7 |
| `resistive_modes_chart` | the tearing mode in a helically twisted angle with two field periods: the same growth rate, to 1.7e-5 |
| `resistive_modes_free` | free edge: current diffusion with a vacuum outside, a_z = J_m(k r) with J_(m-1)(k a) = 0, gamma = -eta k^2, to 2e-9. External kink of the uniform current: 3.1e-2, 1.0e-2 and 2.7e-3 below the ideal growth rate at eta = 1e-4, 1e-5 and 1e-6, an approach as eta^(1/2) from the skin layers |
