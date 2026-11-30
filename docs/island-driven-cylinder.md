# Driven cylindrical island reference

A boundary-driven (m,n)=(2,1) island in a large-aspect-ratio cylinder, used as
an outer-region reference for NN2. Pressure is zero, so this case cannot
verify pressure flattening.

## Reference and conventions

The reference assumes a circular, large-aspect-ratio cylinder, zero beta,
no flow, one (m,n)=(2,1) harmonic, a thin fully reconnected layer, constant-psi
matching and zero helical sheet current. Units are a=1 m, B_z=1 T and mu0=1.
For q=q0+c r^2, B_theta=r/(R0 q) and J=2q0/q^2, the outer equation is

    f'' + f'/r - m^2 f/r^2 - J' f/[r(1/q-n/m)] = 0.

This is Fitzpatrick's cylindrical tearing equation, Eq. (3.60) of the
[author's text](https://farside.ph.utexas.edu/teaching/plasma1/Fusionhtml/node55.html).
The matching convention is [f']_s=Delta' f_s+D f_b. Zero sheet current gives
f_s/f_b=-D/Delta', as in the static matching in
[Eq. (7.1)](https://farside.ph.utexas.edu/teaching/plasma1/Fusionhtml/node102.html).
The underlying paper is Fitzpatrick (1993), Nucl. Fusion,
[DOI 10.1088/0029-5515/33/7/I08](https://doi.org/10.1088/0029-5515/33/7/I08).

`island_outer_reference` integrates the axis-regular solution with FortNum
and transfers across r_s using equal finite Frobenius derivative parts. The
pole coefficient is A=2q0/r_s and
f=f_s(1+A x log|x|)+L x+O(x^2 log|x|). The cut is halved eight times, separately
from the ODE tolerance, and a zero-current-gradient reduction recovers r_s^m.
This is a numerical reference without a rigorous Frobenius remainder bound.

The optional radial samples are the signed edge-normalized solution f(r)/f_b,
with boundary value +1. The resonant scalar f_s/f_b is reported separately and
is not a radial profile. Samples strictly inside the unresolved Frobenius cut,
apart from r_s itself, and positive radii below the axis-regular seed cutoff
rmin=1e-4 return a failure status rather than an extrapolation. The exact axis
value is zero. The outer-reference tests check edge and resonant
normalization, the zero-current-gradient profile f(r)/f_b=r^2, and the signed
Fourier projection of the imposed potential's analytic curl for both
polarities.

The local helical flux is

    H = (B_theta,s q'_s/q_s) x^2/2 - |f_s| cos(2 theta-phi-alpha).

The O-to-X flux difference is 2|f_s|. Equating the separatrix flux to its
value at the X-point gives the full radial width

    W = 4 sqrt(|f_s| / |B_theta,s q'_s/q_s|).

This follows the constant-psi structure of
[Fitzpatrick, Eq. (8.55)](https://farside.ph.utexas.edu/teaching/plasma1/Fusionhtml/node113.html),
with the phase shifted to place the O-point at zero. The imposed toroidal
boundary datum is delta(R A_phi)=eps r^2 cos(2 theta-phi), so f_b=eps/R0.
Writing s_s=r_s q'_s/q_s gives

    W = 4 sqrt(2 |f_s/f_b|/s_s) sqrt(|eps|),

in the declared units. Positive response puts the O-point at helical phase
zero, negative response puts it at pi. The Fourier convention is
B=B_0+2 Re(B_n exp(i n phi)), and conversion to real blocks uses 2 Re(A_n) and
-2 Im(A_n). The boundary gauge is Lambda=i eps (R-R0-iZ)^2/2.

## Profiles

Stable profile: q0=0.5, c=2.5, hence r_s=sqrt(0.6) and s_s=1.5. The outer cut
ladder gives Delta'=-4.245974/m, D=4.361632/m and f_s/f_b=1.027240, so the
width prefactor is about 4.681 m in the declared eps units. Stability holds for
the 2/1 outer problem only. Other rational surfaces exist, so toroidal
sidebands and Fourier refinement need separate checks.

The stable NN2 case uses R0/a=20, g_perp/g_parallel=1e-8, g_parallel shape
(q0/q)^2 and fixed current -2 pi/[R0 q(a)]. The O(a/R0) toroidal correction to
W is an asymptotic scale, not a proven bound. The NN2 gates are the O/X
classification and phase, the exponent of W(eps) equal to 0.5 +/- 0.05 over the
amplitude ladder eps = 5e-4, 1.25e-4, 3.125e-5, and the prefactor against W/R0.
A prefactor claim needs the mesh and mode errors from nr=8/16 and N=1/2.

Original profile: q0=1.2, c=1.8, r_s=2/3. The reference gives Delta'=+4.524741/m
and response f_s/f_b=-0.4940385. The vacuum value is r_s^2=0.44444.

Tests: `island_driven_outer_reference`, `island_driven_stable_outer_reference`,
`island_zero_beta_ohmic`, and the study commands `test_island_driven stable`
and `test_island_driven driven`.

## Model mismatch between NN2 and the reference

NN2's current in `src/mhd/nonnested_coupled.f90` contains the perpendicular
potential current -g_perp grad_perp Phi and does not impose the reference's
zero-sheet-current matching. The outer reference has neither term. On the
original profile NN2 returns a resonant flux close to the vacuum value r_s^2,
with sign opposite to the reference, so its O/X roles are swapped. The
opposite O/X signs follow from opposite resonant fluxes, not from an
absolute-value or residue-sign convention. The O/X classification samples
the radial-field harmonic with the stated Fourier and gauge conventions before
classifying the period-2 roots.

Hypothesis: a broad regularised layer causes the vacuum-like response. The
leading balance gives a radial smoothing scale proportional to
(g_perp R0^2/s_s^2)^(1/4), about 0.5 m for the original parameters. Tearing
instability and unresolved mesh/modes are alternative causes.
A g_perp sweep on the original profile with converged mesh separates them.
