# Prescribed-q fixed-boundary equilibrium

`solve_gs_prescribed_q` solves fixed-boundary Grad-Shafranov on curved P2/P3
for a physical pressure source, a signed q(s_pol) table and signed total
toroidal flux Phi. The boundary gauge is psi=0. q and Phi have the same
nonzero sign. The supported branch has an interior minimum of psi and
nonnegative pressure. Reversing both q and Phi reverses F and Bphi and keeps
psi and FFprime. F_edge is an unknown, not an input constraint.

## Pressure source

The source is either the scalar `pprime` (constant law) or `pressure_law`, a
normalized piecewise-cubic `gs_profile_law_t` with knots spanning 0..1 whose
`pp` coefficients are dp/dpsi in Pa/(Wb/rad) as a function of s_pol (0 axis,
1 edge). Its knots, `pp` and `p_edge` are used and `pprime` is ignored. The
recovered law lives on the union of the FFprime spline breaks and the
pressure knots (exact Taylor re-expansion). A constant law on [0,1]
reproduces the scalar path bit for bit.

With psi_axis<0 and psi_edge=0 the pressure

    p(s) = p_edge + psi_axis * integral_s^1 pp ds'

must be nonnegative on a 32-point probe of every interval, evaluated with the
law's primitive (`gs_law_primitives`). For a constant law this is pprime<=0.
A variable p' may be positive on part of the interval. A discontinuous,
unnormalized or non-spanning law, or negative pressure, returns status 1. The
optional `forcing` adds a source for manufactured solutions.

## Outer equations

The cubic-profile forward engine supplies the weak GS equation. Continuous
cubic B-splines (FortNum basis) represent FFprime(s_pol). Their exact
polynomial primitive defines F^2, anchored at F_edge. The outer equations are

- the native area integral of F/R equals Phi,
- the weighted moments of (q_native/q_input - 1) vanish, with weights
  B_i(s) s (1-s).

The weights give axis Hessians and one-sided boundary values zero measure, so
pointwise Hessian error does not feed into the recovered law. The residual is
sampled uniformly in sqrt(s). The full q profile, endpoints included, is
checked separately after convergence.

The unknowns are the spline coefficients and log F_edge. The iteration is
Levenberg-Marquardt-damped Newton,

    (J^T J + mu max diag J^T J) dx = -J^T r,

where a rejected trial raises mu and mu returns to zero near the solution.

## Outer Jacobian

`jacobian='exact'` (namelist `inverse_jacobian`, default) differentiates the
discrete residual at each accepted iterate. Column k solves the converged
weak-equation Jacobian (source mass of the cubic profile load and the axis
rank-one term, as in the forward Newton step) for the load of the k-th basis
law at fixed flux. The load uses the flux-band cuts of the forward load and
skips cells whose flux range meets only intervals where the law vanishes. The
residual derivative is the central difference of the contour readback along
that field tangent and basis law, with the normalizing axis flux following
the field. Per coefficient this costs one load assembly, one linear solve and
two contour readbacks, and no nonlinear forward solve. The F_edge column
leaves the field unchanged.

Curved and P3 contours have no analytic coarea tangent. The readback
difference (relative flux step and coefficient step at most 1e-3, load
tolerance 1e-6) is therefore a numerical derivative of the discrete map. It
is tested against Richardson differences of converged solves.
`jacobian='secant'` uses FortNum's central-difference Jacobian of full forward
solves, 2(n+1) forward solves per iteration, and reaches the same solution.

The response solve is conjugate gradients on the profile-load operator,
preconditioned by the cached Cholesky factor of A (direct path of
`gs_apply_inverse`), with a mesh-independent iteration count. The factor is a
MUMPS instance, which is not reentrant. The Jacobian therefore runs in blocks
of 64 columns: loads on OpenMP threads, response solves in sequence,
readbacks on OpenMP threads. The forward profile load gathers cells in
element order, so results do not depend on the thread count.

The forward state's fixed-law tangent/adjoint is the equation-level cubic
Jacobian. Full inverse-input and curved/P3 contour sensitivities are not
available. No derivative of an iteration sequence is reported.

## Input

`gs_phase1` selects this mode with `q_file` and `phi_target`, with the
ordinary `pprime`, `mu0`, boundary and mesh options.

| Option | Meaning |
|---|---|
| `q_file` | row count, then at least four ascending `s_pol q` pairs spanning 0..1, interpolated by local four-point cubics |
| `pprime_law_file` | with `q_file` and `pprime=0`: normalized law file (format of `profile-law.dat`) whose `pp` rows give p'(s), `ff` rows and `f_edge` ignored |
| `inverse_intervals` | number of uniform cubic FFprime intervals (default 2, uncapped) |
| `inverse_knots_file` | row count, then strictly increasing break points from 0 to 1 |
| `inverse_pressure_knots` | reuse the break points of `pprime_law_file` |
| `nonlinear_tolerance` | outer residual (default 1e-9) |
| `q_tolerance` | independent relative q defect (default 1e-3) |
| `inverse_verbose` | per-iteration residual, Jacobian and forward-solve time |

`profile_file` and `q_file` are mutually exclusive. Knot files replace
`inverse_intervals`. Radial and angular budgets mean the same as in forward
readback.

Radial q sampling is uniform in sqrt(s) with `radial_points` levels, plus the
levels that give every spline interval at least two samples (at most 2049
levels), so every coefficient has a fitted q moment. The cubic pieces of
FFprime are joined exactly after the B-spline to power-basis conversion,
because the profile law demands continuity to 128 epsilon.

## Resolution of the profile

The q moments carry the discretization error of q. A spline interval finer
than a few elements leaves FFprime nearly undetermined: the pointwise FFprime
error is amplified while psi keeps its P3 order. FFprime and F_edge errors
fall with more knots only once the mesh resolves the knots. Strong grading on
a coarse mesh stalls Newton at the discretization-noise floor of the moments
(status 2).

On edge-graded knots the interior-weighted moments do not determine the edge
FF' coefficients. The weakest direction of the outer Jacobian is an
alternating edge FF' mode, and an exact-moment solve can stop at a nonzero
residual minimum with singular J.

## Pressure homotopy

The seed field uses the mean p'. For a strongly structured p'(s) (pedestal
law) the first forward solve stalls, or converges to a field with no readable
q near the axis. The solver then solves the inverse problem for p' blended
from the mean to the requested law, each stage warm-started from the previous
one with step halving (`test_gs_prescribed_q_pedestal`). Intermediate stages
are accepted at max|r| <= 1e-3. Only the full law must meet the tolerance.

## Regularized inverse

`regularization='discrepancy'` (namelist `inverse_regularization`,
`inverse_q_accuracy`). Exact moments ask the discrete model to reproduce q
below its own discretization error, and weakly seen FF' modes absorb that
error. The regularized form minimizes, by Levenberg-Marquardt-damped
Gauss-Newton,

    |q misfit|^2 + |flux residual|^2 + lambda^2 integral (d^2 FF'/ds^2)^2 ds,

with q samples weighted uniformly in sqrt(s) up to axis and edge, FF' in seed
units and F_edge free. lambda follows the Morozov discrepancy principle: the
rms q misfit equals `q_accuracy`, the accuracy of the q data relative to the
discrete model. lambda is re-chosen on each linearization with goal
max(q_accuracy, half the current misfit) and frozen once the goal is reached,
or once no smaller misfit is attainable and two choices agree within 25 %.
The result is the Tikhonov minimizer at that lambda, converged when a
Gauss-Newton step changes no residual or penalty component by more than the
tolerance. The L-curve corner and GCV are unusable here: on the square-like
moment problem the corner jumps by orders of magnitude between iterates and
GCV decreases monotonically. `test_gs_prescribed_q_edge_mode` compares
against a known truth (fine-mesh q data, coarse-mesh inverse, edge-graded
knots): exact moments return an FF' off by orders of magnitude (status 9),
while the regularized inverse recovers FF' to a few percent with q within
tolerance.

## Acceptance and output

After convergence, an interleaved radial grid and doubled angular budget
check q independently of the fitted moments. Status 9 retains the physical
candidate but rejects its q accuracy. Source, contour, boundary geometry and
profile truncation errors are numerical errors measured by refinement. Status
4 marks the nonlinear recovered-flux diagnostic: it controls the frozen
source defect without an inverse-equilibrium stability bound.

`profile-law.dat` holds the recovered pprime/FFprime law and signed F_edge,
read by the native field reader. `profiles.dat` holds q, p, F, pprime and
FFprime. NetCDF holds the literal and resolved namelist, q table, Phi
constraint, solved law and provenance.

## Reference solutions

`grad_shafranov_prescribed_q_variable_p` uses the manufactured circular
solution psi=psi_axis(1-rho^2) with cubic pp(s), ff(s) and analytic forcing,
against closed-form q(s) and Phi (concentric circles, Gauss-Legendre for
Phi). It checks psi, FFprime and F_edge convergence on curved P3, knot-union
invariance, scalar bit-compatibility and the pressure guard. Further
references: an independent Solovev q integral, P3 psi/field/source
convergence, constant-q zero- and finite-pressure self-convergence and signed
round trips.

## E1 continuous coupled linear estimate

A continuous linear estimate separates q-profile stability from the
frozen-source diagnostic. It applies to smooth solutions of the linearized
equations at one constructed forward state. It does not establish existence
of the prescribed-q/Phi target or change the status-4 diagnostic.

### Physical-disk state and hypotheses

Use the disk `(R-6.2)^2+Z^2<0.62^2`, zero boundary flux and zero pressure.
Put `X=(R-6.2)/0.62`, `Y=Z/0.62` and define the comparison polynomial
`p=(1-X^2-Y^2)Q`, where

```text
Q = -0.6790006140025554 - 0.0017770331708278058 Y^2
    - 0.000007398162010552908 Y^4 - 0.01696288407071555 X
    - 0.000028102526808112354 X Y^2 - 0.0009254066813575565 X^2
    - 0.000014918763351629 X^2 Y^2 - 0.0000816198051169326 X^3
    - 0.0000037684611922780744 X^4.
a_v = -0.67910666625417071,
g(t) = c0+c1 s+c2 s^2+c3 s^3,  s=1-t/a_v,
(c0,c1,c2,c3) = (-7.0559048663098558,-0.06500580748754814,
                 -0.00050826590225128143,-0.0000017952327766579401).
```

These decimals define exact rational comparison and profile data, taken from
an E1 constant-q inverse solution. Agreement with any finite-element state is
not used. Define the smooth forward state by `-Delta*psi=g(psi)` with zero
boundary flux in the neighborhood of p constructed below. Set
`H(t)=F_edge^2/2+integral_0^t g(z) dz`,
`F(t)=sqrt(2H(t))`, with `F_edge=32.704097175474018`.
The normalization a_v is part of g. The axis value `a=min psi` is a separate
quantity. This state need not have q=1.5 or the target Phi.

Let T be the disk Dirichlet inverse of `-Delta`. The construction uses
`psi=sqrt(R)u`, `P=-Delta+3/(4R^2)` and
`rho=(R*(p_RR+p_ZZ+g(p))-p_R)/R^(3/2)`. The disk Green inverse gives
`||P^-1 f||inf<=0.097||f||inf`, `||D P^-1 f||inf<=2.49||f||inf` and
`||D2 P^-1 f||inf<=0.66||f||inf+2.48 Lip(f)`.
Absolute polynomial coefficient sums, after clearing the R factor, give
`||rho||inf<0.0002`, `Lip(rho)<0.0015`,
`lambda_min(D2p)>3.09`, `||D2p||op<3.961` and `Lip(p)<4.6`.
On the flux ball `[-0.72,0.01]` the profile obeys
`|g|<7.13`, `|g'|<0.1`, `|g''|<0.003`, `|g'''|<0.00004`, with `g'<0`.
The map
`delta u=P^-1((g(p+sqrt(R)delta u)-g(p))/sqrt(R)+rho)`
has C0 contraction factor below 0.0097 and a self-mapped ball within that
flux range. Differentiating the same equation yields
`||psi-p||inf<0.000052`, `||D(psi-p)||inf<0.00132` and
`||D2(psi-p)||op<0.011`.

The smooth state is negative in the interior, strictly convex, with one
nondegenerate axis and regular nested contours. Conservative bounds are
`0.67<|a|<0.7`, `3I<D2psi<4.1I` and `32<F<34`.

### Coarea endpoint control

Derivatives use outward-increasing physical flux `t in [a,0]`. Define
`K(t)=integral_{psi=t} 1/(R|grad psi|) dl`, with endpoint values as smooth
limits. Let `d=0.62` be the disk radius. Tensor bounds use the full
multilinear operator norm. Higher disk-Green derivatives, after subtracting
linear and quadratic source Taylor polynomials, give

```text
||D3 Tf|| <= 0.75||Df||+4d||D2f||,
||D4 Tf|| <= 1.25||D2f||+4d||D3f||.
```

The polynomial loads supply the 0.75 and 1.25 terms. Applied to
`-Delta u=R^(-1/2)g(psi)-3u/(4R^2)` these give
`||D3psi||<5.3`, `||D4psi||<6.5`.
To retain the axis cancellation, use signed rays from the axis x0:

```text
J(r)=e^T D2psi(x0+r e)e,
B_ray(r)=integral_0^1 J(ur) du,
A_ray(r)=2 integral_0^1 (1-u)J(ur) du,
psi=a+r^2 A_ray/2,  v=sign(r)*sqrt(t-a),
C_ray(r)=1/(R(r)B_ray(r)),  K(v)=integral_0^(2pi) C_ray(r(v,theta)) dtheta.
```

Opposite rays make K(v) even, so `K_v(0)=0`. With
`lambda=3`, `Lambda=4.1`, `D3=5.3`, `D4=6.5`, `Rmin=5.58`, set

```text
C1=1/(Rmin^2 lambda)+D3/(2 Rmin lambda^2),
C2=2/(Rmin^3 lambda)+D3/(Rmin^2 lambda^2)
   +D3^2/(2 Rmin lambda^3)+D4/(3 Rmin lambda^2).
```

The ray derivatives satisfy
`r_v^2<=2Lambda/lambda^2` and
`|r_vv|<=4Lambda D3/(3lambda^3)`.
The endpoint-inclusive bound is
`||K'||inf<=pi*((2Lambda/lambda^2)*C2+(4Lambda D3/(3lambda^3))*C1)<0.7`.
The same state bounds give `0.2<K<0.4`.

### Linear a-priori bound with axis residual

Let `A=-div(grad/R)`, `B=A-H''(psi)/R`, `b=delta H`,
`w=K/F^2`, `c=2pi delta q/F`, and
`M_h(t)=integral_{psi=t} h/(R|grad psi|) dl`.
The derivative equations are

```text
B h-b'(psi)/R=r,
w b-M_h'=c,
h|boundary=0,  h(x0)=alpha.
```

Here r is a spatial residual functional, delta q the physical-flux q
variation and alpha the axis-value variation. Define
`||h||_a^2=integral |grad h|^2/R`,
`||h||_B^2=||h||_a^2-integral H''(psi)h^2/R`, and
`||b||_w^2=integral_a^0 w b^2 dt`.
The norm `||r||_{a,*}` is dual to `||h||_a` on zero-trace functions.
Since `H''=g'<0`, `||h||_B>=||h||_a`.

For alpha=0, smoothness gives `M_h(a)=M_h(0)=0`. Testing the spatial
equation by h and integrating by parts in physical flux gives

```text
||h||_B^2+||b||_w^2=r(h)+integral_a^0 b c dt.
```

Cauchy-Schwarz bounds its square root by
`sqrt(||r||_{a,*}^2+||c||_{1/w}^2)`.
For nonzero alpha, use `l=psi/a`, `h0=h-alpha l`,
`r0=r-alpha B l` and `c0=c+alpha M_l'`, where `M_l=tK/a`.
The constructed state supplies

```text
1/6000<w<1/2500,
||c||_{1/w} <= 15||delta q||L2(dt),
||l||_a<1.56,  ||B l||_{a,*}<1.6,
||M_l'||_{1/w}<40+70||K'||inf<89.
```

Every smooth solution of the linearized equations therefore obeys

```text
N0^2=(||r||_{a,*}+1.6|alpha|)^2
     +(15||delta q||L2(dt)+89|alpha|)^2,
||h-alpha l||_B^2+||b||_w^2 <= N0^2,
||M_(h-alpha l)'||_{1/w} <= 2N0,
||h||_a <= N0+1.56|alpha|,
||b||L2(dt) <= 78N0.
```

The Phi variation keeps its coupling,
`delta Phi=integral_disk (b(psi)/F(psi)+g(psi)h/F(psi))/R dA`.
It cannot be dropped by assuming that the base state already satisfies the
q/Phi constraints.

### Missing prerequisites

Inverse-equilibrium reliability additionally needs

1. a smooth coupled inverse estimate controlling profile curvature and
   axis-position derivatives, which requires bounds on `M_h''` and on
   higher derivatives for `b''` from differentiated GS/q data (K' alone
   gives none),
2. smooth linearized solvability and a nonlinear inverse remainder bound,
   which graph-space coercivity and profile L2 control do not give,
3. full-domain geometry transport or a proved extension for the
   finite-element-to-disk comparison.

## Affine-P2 constant-q entry point

This inverse solves fixed-boundary axisymmetric GS with zero pressure,
constant signed q and signed total toroidal flux. It uses the native affine
P2 state, contour coarea K and F=q 2pi/K. FF' is continuous piecewise linear
in normalized poloidal flux, and F^2 follows its exact integral. A coupled
profile Newton solve differentiates the converged weak GS equation and the
native cell-arc contour equation.

Zero-beta homogeneity with positive scaling leaves q unchanged. The
normalized-flux mean of FF' is fixed to -1 during the profile solve, then
Phi selects the positive amplitude. The exact piecewise-linear mean
eliminates the last coefficient, with primal/JVP/VJP from
`gen/gen_gs_inverse.f90`. Fixing one edge coefficient instead is poorly
conditioned on a refined profile. Finite pressure breaks this normalization.

The F^2 domain check covers the closed axis-to-edge interval, including every
quadratic minimum where linear FF' changes sign. Positive knot values alone
are insufficient. Signed q must be finite and nonzero, and the native q and
Phi signs must agree. Reversal changes F and toroidal flux and keeps the
poloidal state and FF'.

Acceptance requires a weak source residual, independent off-knot q probes,
coarea quadrature refinement and Phi quadrature refinement, with q gate
0.1 %. A converged source with a failed q gate returns status 9 with the
normalized candidate. Newton or contour failures return raw unnormalized
states. Finite pressure, variable q, full inverse-input JVP/VJP, shape
derivatives and rigorous contour or field/current/force bounds are not
available. The representation and contour restrictions of
[gs-coarea.md](gs-coarea.md) apply.

The FF' law is integrated on native quadratic flux cuts. The implicit
response caches the source-slope weak mass and the stationary-axis flux
response on the same cuts before GMRES, so matrix products repeat no adaptive
integration. Paired quadrature estimates and per-cell work limits fail
closed. They are error indicators, not rigorous bounds. The independently
integrated source residual is required before a candidate is accepted.

Each profile Jacobian prepares one immutable response context (numerical
state, weak operator, preconditioner, FF' knots), reused for all coefficient
directions and rejected on any changed input.

`gs_profile_response` is a primal Picard map with the affine fixed-Dirichlet
load. `gs_profile_implicit_response` differentiates coefficient forcing at
fixed boundary data, whose offset has zero tangent. The forcing follows the
native source JVP with zero state, knot, pressure and mu0 directions.

The response context integrates every nodal FF' derivative column in one
traversal of the fixed cuts, each with the original load tolerance and global
estimator check. A coefficient direction contracts those columns. If its
combined estimator exceeds the relative budget through cancellation, the
directional source JVP reintegrates it, with directional quadrature estimates
checked against the directional load norm. Cancellation can therefore fail
even with zero base profiles. The source JVP differentiates the same locally
shifted flux and knots as the primal, so a common gauge direction gives zero
source activity before quadrature. The hat basis and source composition use
the interpolation adjoint and the generated GS source definition.
