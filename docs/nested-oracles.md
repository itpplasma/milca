# Exact nested three-dimensional equilibrium references

`milca_nested_oracles` evaluates both families of
[Landreman, arXiv:2609.26742v1](https://arxiv.org/html/2609.26742v1) and their
extensions by [Issan et al., arXiv:2610.07304v1](https://arxiv.org/html/2610.07304v1).
The parameter `tau=0` selects Landreman and nonzero `tau` selects Issan.
The generator is `gen/gen_nested_oracles.f90` and its output is
`src/generated/milca_nested_oracle_leaves.f90`. All vectors and spatial
derivatives are Cartesian, with mu0=1. These are ideal-MHD references, not
kinetic equilibria.

The inputs in `examples/nested-oracles/` select genuinely 3D cases with two
field periods: eps=0.5 for the integer-transform family, eps=1.2 for the
sheared family and tau=0.4 for the Issan variants. The eps=0 axisymmetric
limit serves reduction checks.

## Domain and mathematical definition

For family 1, let a=sqrt(1+eps), b=sqrt(1-eps),
Omega²=1-tau², s=x²/a²+y²/b² and
F²=s(2-s)-4z²-4 tau s z. The domain requires 0<=eps<1, |tau|<1, F>0,
and 0<delta<(1-Omega² eps)²/4. The fields are

\[
 B=\left(\frac{(2z+\tau s)x-(a/b)Fy}{s},
         \frac{(2z+\tau s)y+(b/a)Fx}{s},1-s-2\tau z\right),
\]
\[
 Q=\frac{\Omega^2}{2}(x^2+y^2+4z^2)+2\tau z,\qquad
 \psi=\frac{\Omega^2}{2}\left(Q+\frac{|B|^2}{2}-1
       +\frac{\tau^2}{2\Omega^2}+\frac{\Omega^2\epsilon^2}{2}\right),
 \qquad p=p_a-2\psi/\Omega^2.
\]

The generator derives J=curl B, grad p and grad B. The surface map is
Issan (10), with u=-Omega² eps/2+rho cos(theta), v=rho sin(theta).
Thus psi=rho², and the positive volume density is
rho ab/Omega³. The axis pressure is p_a=p_boundary+2 delta/Omega².
The exact averages are

\[
 V=2\pi^2ab\delta/\Omega^3,\quad
 \langle p\rangle=p_a-\delta/\Omega^2,\quad
 \langle B^2\rangle=1-\Omega^2\epsilon^2/2+\delta/\Omega^2,
 \quad \beta=2\langle p\rangle/\langle B^2\rangle,\quad\iota=2.
\]

Family 2 requires eps>=0, lambda>0, delta<1/2 and
S>asin(sqrt(2 delta)). Its physical domain is the connected torus around
sigma=S, |lambda z|<pi/2, excluding the focal segment x=0,
|y|<=sqrt(eps). Define omega=x+i y,
K=conj(omega) sqrt(1+eps/conj(omega)²), with the square root having positive
real part, and Xi=omega K+pi/2-S+i tau. Then

\[
 W=\frac{i\sin\Xi}{2K},\quad B_x+iB_y=e^{-i\lambda z}W,\quad
 B_z=\lambda^{-1}\Re(e^{-i\lambda z}\cos\Xi),\quad
 \psi=\tfrac12(\sin^2(\lambda z)+\lambda^2B_z^2),\quad
 p=p_a-\psi/\lambda^2.
\]

The real implementation evaluates the same branch continuously around the
torus, including x=0 outside the focal segment. It takes the real square root
of 1+eps/conj(omega)² before multiplying by conj(omega), because the principal
square root of K² selects an inconsistent branch.

The inverse elliptic map uses X=-rho cos(theta), Y=rho sin(theta),
nu=eps sin(2t)/2+tau, and

\[
 \sigma=S+\arctan\frac{\sinh\nu\,Y}{\cosh\nu\sqrt{1-Y^2}}
            -\arcsin\frac{X}{\sqrt{\cosh^2\nu-Y^2}},\qquad
 h=\sqrt{4\sigma^2+\epsilon^2},\quad G=(h+\epsilon\cos2t)/2.
\]

The position is (sqrt((h-eps)/2) cos t,
sqrt((h+eps)/2) sin t, -asin(Y)/lambda), psi=rho²/2, and the positive
volume density is rho G/[lambda h sqrt((cosh²nu-rho²)(1-Y²))].
Volume averages use radial Gauss and periodic angular quadrature of the
generated fields and this density. They are E1 evaluations: doubled-resolution
differences are indicators, not error bounds.

## Exact symbolic proof

The family-1 proof is factored through the cylindrical field before its
constant horizontal stretch. FortSym proves the cylindrical divergence and
all three tension components exactly. They give
(B0·grad)B0=(-Omega² R,0,-4 Omega² z-2 tau). The constant stretch preserves
divergence and commutes with the horizontal part of this affine vector field.
Consequently (B·grad)B=-grad Q. Since p is a constant minus Q+|B|²/2,
J cross B=grad p follows from the vector identity for magnetic tension.

For family 2, use the Wirtinger derivatives K_omega=0 and
K_conj(omega)=conj(omega)/K. FortSym proves the four identities below,
with the integration constant allowed to be complex:

\[
 2W_\omega=i\cos\Xi,\qquad W_{\omega\omega}=-K^2W,\qquad
 W_{\omega\bar\omega}=-|\omega|^2W,\qquad
 WW_{\omega\omega}-(W_\omega)^2=1/4.
\]

The first identity cancels the horizontal divergence against partial_z Bz.
Using the remaining identities in B·grad gives horizontal tension
(grad_x+i grad_y)(|W|²/2) and vertical tension
-sin(lambda z) cos(lambda z)/lambda. Thus tension=-grad Q for
Q=-|W|²/2+sin²(lambda z)/(2 lambda²), and
Q+|B|²/2=psi/lambda² establishes force balance. The proof requires no
stellarator symmetry and therefore admits the Issan complex phase.

These are exact factored proofs. The generator refuses UNKNOWN and accepts no
randomized probe. FortSym does not reduce the full expanded Cartesian
residual. The independent test checks the emitted real fields against the
complex formulas, currents, pressure gradients and map Jacobian by five-point
spatial differences, and volumes by a distinct height-integral formula, for
both families, both coordinate-quadrant signs, and symmetric and broken
symmetry. It also checks generated parameter JVP/VJP pairings against
directional differences and interval containment.

## Paper-to-generator correspondence

The integer family follows Issan (4)--(7) and the sheared family Issan
(15)--(21). In the integer field the generated factors
`(1+eps)/sqrt(1-eps**2)` and `(1-eps)/sqrt(1-eps**2)` equal a/b and b/a on the
admitted domain. In the sheared field, replacing the symbolic phase by
Re(omega K)-S absorbs the pi/2 in Xi: sin(Xi)=cos(phase+i nu) and
cos(Xi)=-sin(phase+i nu). Expanding these two identities gives the real field.
Setting tau=0 gives the Landreman definitions. The surface inversion solves
Issan (19) on the principal branch, and the generated
`rhs=2 G sqrt((1-Y**2)/(cosh(nu)**2-rho**2))` is (21), since
`2 G=h+eps cos(2t)` and `rho**2=2 psi`.

## Error and derivative contracts

Floating field values come with strict outward interval leaves for psi, p, B,
J, grad p and grad B. `point_enclosure` encloses evaluation at the exact stored
Cartesian coordinates and parameters, including outward formation of the axis
pressure. It does not enclose the surface map's rounded coordinates, an
approximate Fourier boundary, a numerical equilibrium or parameter
uncertainty. `field_rows` identifies the units of every row.

Smooth field, surface and flux-density leaves expose generated JVP/VJP.
Integrated flux and profile sensitivities, validated quadrature bounds and a
continuous equilibrium existence or error certificate are unavailable. An
exact-reference comparison alone does not promote a numerical equilibrium.

The off-axis transform of family 2 is the ratio of poloidal and toroidal flux
derivatives, integrated by FortNum from generated densities. Six exact FortSym
identities verify the flux formulas. `rotation` keeps its transit-count
argument, but the result has no finite-transit bias. Off-axis iota is E1, not a
closed-form E0 scalar. An independent finite-transit ODE check uses
Landreman (54)/Issan (21) and separates its endpoint bias from quadrature
error. The on-axis reference is the published 2.28690 at eps=2, S=1.

## Boundary and profile interchange

For the integer-transform family the exporter writes
`output/input.nested_equilibrium` with the exact boundary, toroidal flux,
constant transform and pressure profile. The generated formula gives
Phi(psi)=pi ab psi/Omega², hence VMEC's normalized toroidal-flux coordinate is
s=psi/delta. The pressure coefficients are the generated axis and edge
pressures. `PRES_SCALE=1/(4 pi 10^-7)` converts the mu0=1 pressure to pascals
with B in tesla and lengths in metres. `NCURR=0` prescribes iota=2.

For either family `flux` supplies Phi(psi), and `profiles` supplies psi(s),
Phi(s), iota(s) and p(s), with s=Phi(psi)/Phi(delta). The sheared exporter
writes geometry only. `milca_nested_seed_input`
(`src/mhd/nested_seed_input.f90`) feeds MILCA's map seed:
`nested_seed_boundary` projects the exact boundary onto the seed's Fourier
convention and `nested_seed_profile` returns Phi(delta) with iota(s) and p(s)
as monomials in s. These are exact for the integer family. The sheared family
is fitted by least squares on Chebyshev nodes, and the fit is rejected when
its deviation on a staggered check set exceeds the requested tolerance.

`output/input.nested_oracle` is a geometry-only VMEC namelist with
RBC/RBS/ZBC/ZBS(n,m), NFP=2, and LASYM selected by tau. The convention is
cos(m theta-n NFP phi), positive geometric Cartesian phi and clockwise
poloidal theta. For the integer family the material poloidal angle is
2 phi-theta. This removes the two-turn winding and makes the eps=0 boundary
independent of phi. Without it the transform in the exported poloidal
coordinate is shifted by two. The material chart parameter t is converted to
geometric phi by a bracketed solve before projection. Truncation is a sampled
indicator on a denser staggered grid against 1% of the declared minor scale,
not a continuous bound.

The namelist is read by VMEC++, DESC's VMEC-input reader and GVEC
(`pygvec convert-params --vmec input.nested_oracle`, which also converts the
angle conventions). All four coefficient sets are needed for tau!=0. A matched
external equilibrium also needs the toroidal flux and the pressure and iota
profiles in that solver's flux coordinate. The exporter never substitutes
dummy profiles. `test/external/check_nested_boundary_consumers.py` checks the
installed `vmecpp`, `desc` or `gvec` readers, which are not MILCA runtime
dependencies.

## Use in the equilibrium and stability paths

`milca_nested_flux` presents the sheared family as a flux-coordinate
equilibrium of `milca_ideal_flux`
([stability.md](stability-benchmarks.md#landremans-sheared-exact-equilibrium)). The leaf
`nested_sheared_chart` supplies the first and second derivatives of the
surface map in (rho, theta, t). psi', iota and the stream-function jets follow
from the exact B on that chart. The leaf `nested_sheared_axis_well` supplies
the volume and toroidal-flux densities per unit label and their second
rho-derivatives, which give the near-axis magnetic well.

The oracles do not enter a solve. `ideal_seed_3d_init` and
`map_3d_equilibrium` ([ideal-seed-3d.md](ideal-seed-3d.md)) supply the 3D map
path. The integer family enters as the D8 cases `landreman_3d_nested` and
`issan_3d_nonsymmetric`. Only boundary, toroidal flux and profiles enter the
initializer, and the oracle fields enter diagnostics only. The sheared family
is not a D8 case. The axisymmetric `map_equilibrium` returns `EQ_UNAVAILABLE`
for `ntor/=0`.
