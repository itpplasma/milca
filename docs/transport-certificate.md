# Arbitrary-source damped transport certificate

A continuous residual certificate for damped transport with an arbitrary
source. The checker consumes the supplied source and candidate coefficients and
never an exact solution. The claims concern prescribed E=0 transport on a
finite velocity domain. Full VPFP stability, velocity tails and physical
nonnegativity are separate obligations.

## Continuous problem and input interpretation

Solve `L f = s`, `L=nu+v*d_x`, with constant nu>0, spatial period `2*pi` and
v in `[-1,1]`. Every supplied binary64 parameter, velocity node and coefficient
is interpreted as its exact real value. The strictly increasing grid has exact
endpoints -1 and 1. Source and candidate coefficients interpolate linearly
between velocity nodes and use a finite spatial Fourier expansion:

```
s(x,v) = s_0(v) + sum[k=1..K] (s_c,k(v)*cos(k*x)+s_s,k(v)*sin(k*x)),
fbar(x,v) = a_0(v) + sum[k=1..K] (a_k(v)*cos(k*x)+b_k(v)*sin(k*x)).
```

The mode-zero sine coefficients are exactly zero. Missing spatial modes are
zero by the declared source definition, not ignored source tails.
An analytic expression used to construct nodal values is only a constructor,
and the certificate describes the resulting P1/Fourier source. Certifying an
external analytic source additionally requires a validated difference bound
and its propagation through the inverse.
No velocity boundary condition is imposed because this operator has no
velocity derivative.

The source is continuous in velocity and smooth in x. The characteristic
resolvent

```
f(x,v) = integral[t=0..infinity] exp(-nu*t)*s(x-v*t,v) dt
```

exists absolutely, is periodic, and satisfies L f=s by integration by parts.
Spatial derivatives may be passed under the integral because the finite
Fourier source and its derivatives are uniformly bounded. This includes v=0,
where the equation is nu*f=s. The resolvent has continuous sup-norm bound
`||L^-1|| <= 1/nu`. A periodic differentiable homogeneous solution has zero
maximum and minimum by the damped maximum principle, giving uniqueness.
The certifier does not evaluate this formula.

## Whole-cell residual proof

Use residual `r=s-L*fbar`. For mode k its cosine and sine coefficients are

```
r_c = s_c - nu*a - k*v*b,
r_s = s_s - nu*b + k*v*a.
```

They are quadratic polynomials in each velocity cell. Write
`t=(v-v0)/(v1-v0)` and express each polynomial in the nonnegative Bernstein
basis `(1-t)^2, 2*t*(1-t), t^2`, whose sum is one. For r_c the three exact
coefficients are

```
B0 = s_c0 - nu*a0 - k*v0*b0,
B1 = (s_c0+s_c1-nu*(a0+a1)-k*(v0*b1+v1*b0))/2,
B2 = s_c1 - nu*a1 - k*v1*b1.
```

For r_s replace a with b in the damping term and replace the last product
term by `+k*v*a`. Each coefficient is rigorously enclosed by a FortSym-emitted
interval leaf. The maximum of their magnitudes bounds that harmonic over the
entire velocity cell. Summing the cosine magnitudes, the nonzero-mode sine
magnitudes and the mean with outward arithmetic gives a bound R_j valid for
all x in the cell. Taking `R=max_j R_j` proves

```
||f-fbar||_infinity <= R/nu.
```

This controls every spatial and velocity point of the declared problem,
including cell interiors and the continuous complement. Nodal inverse
accuracy, a small nodal residual or mesh agreement does not replace the
whole-cell argument. A claimed radius is checked against freshly evaluated raw
data.

## Workhorse and strict audit

The workhorse prepares compact rigorous Bernstein coefficients in one
cell/mode traversal with fixed scratch, without transcendental evaluation,
point sampling, exact-state comparison or global matrix construction. Both
paths use FortNum outward interval arithmetic.

`strict=.true.` selects a distinct direct interval expression evaluation over
each whole velocity cell. It encloses the P1 coefficient ranges and evaluates
`s_c-nu*a-k*v*b` and `s_s-nu*b+k*v*a` as interval expressions. Losing their
shared-velocity correlations can make this audit radius wider than the
Bernstein radius. Both paths guarantee containment. Nonfinite inputs,
nonpositive nu, invalid dimensions/grid, nonzero mode-zero sine data and
nonfinite certificate arithmetic fail explicitly.

## Continuous linear display bands

For a fixed velocity or declared velocity interval, let c(x,v) be the supplied
Fourier/P1 candidate. Its coefficients are outward interpolated over every
touched velocity cell. Twice differentiating in x gives the bound

```
|c_xx(x,v)| <= sum[k>=1] k^2 * (|a_k(v)| + |b_k(v)|) <= M.
```

The generated curvature accumulator and the maximum over touched velocity
cells produce a finite outward M. Mode zero contributes exactly zero. This is
a property of the candidate, independent of any derivative of the unknown
continuous solution.

On each displayed cell [x_i,x_(i+1)], with exact stored binary64 endpoints and
h=x_(i+1)-x_i>0, the C2 interpolation theorem gives

```
|c(x,v)-linear_interpolant(c(x_i,v),c(x_(i+1),v))| <= M*h^2/8 = E_i.
```

FortNum's `linear_interpolation_remainder` evaluates this budget outward.
At each vertex, rigorous point-x candidate evaluation is widened by its
uniform solution-error radius r and the maximum E from the adjacent displayed
cells. Both endpoints of each segment therefore include at least r+E_i.
Their exact straight-line lower/upper interpolation encloses the candidate's
chord plus/minus r+E_i, and hence the continuous solution at every interior x.
The same argument holds uniformly for all velocities in the requested box.
Source sets r=0. State and tangent use their separately certified radii and
separately evaluated curvature bounds.

The API requires finite ordered point-x geometry, a nonnegative finite radius,
valid immutable coefficient packets and exact captured basis geometry, and
fails explicitly otherwise. The low-level enclosure trusts the caller's
uniform radius. The state/tangent wrappers also validate the prepared
certificate layout. The claim concerns the continuous polygon through the
stored nodal endpoints on linear axes, drawn with straight segments.

## Tangents and observables

For a declared source direction ds and damping direction dnu on the fixed
domain, the continuous tangent obeys `L df=ds-dnu*f`. Its numerical candidate
has the same P1/Fourier representation. The checker bounds the whole-cell
residual `r_t=ds-dnu*fbar-L*dfbar` and includes primal uncertainty:

```
||df-dfbar||_infinity <= (||r_t||_infinity+abs(dnu)*r_f)/nu,
r_f = certified primal radius.
```

Source derivative coefficients also denote exact supplied P1/Fourier data.
This certifies the solution's declared direction, not differentiated
iterations. Parameter positivity is required at the evaluation point. Integer
mode choices and domain changes have no derivative here.
Generated nodal JVP/VJP checks remain distinct from a continuous physical
adjoint certificate. The continuous adjoint differential expression under
`integral dx dv` and periodic boundaries is `nu-v*d_x`.

For a bounded linear observable `Q(f)=integral q*f`, rigorously enclose
Q(fbar) and provide a verified upper enclosure of `||q||_L1`. The observable
helper widens the candidate interval by this norm times r_f. It validates
finite arithmetic, not the scientific correctness of a caller-supplied norm
or candidate integral. An example is

```
Q(f) = (1/(2*pi))*integral[-1,1] integral[0,2*pi] cos(x)*f(x,v) dx dv,
Q(fbar) = (1/2)*integral[-1,1] a_1(v) dv.
```

A norm bound of 2 follows from `abs(cos)<=1`, and the generated P1 cell
integral and outward sum enclose the candidate observable. The same
construction with tangent coefficients gives its directional derivative
interval. No L2-to-pointwise assumption is used. For the test source of
`general_transport_and_tangent_oracles` the weighted observable has the exact
values `Q=atan(1/nu)/4` and `dQ/dnu=-1/(4*(nu^2+1))`. The default 1%
per-quantity accuracy target and amplified arithmetic budgets are those of
[certification](certification.md), and the percentage never replaces a proved
rounding bound.

## Prepared packets

Certificate preparation encloses the supplied source/candidate/parameter
packet, and that packet, the tangent packet and the returned certificate must
stay immutable afterwards. The sampling wrappers check layout and touched data
but do not rescan every coefficient per plotted cell. Any change requires new
preparation. `transport_certificate_accepts` recomputes the global
certificate. A private cache captures only spatial factor geometry and checks
exact requested endpoints.

Whole-x-cell sample bands enclose the reconstructed candidate with generated
interval interpolation and Fourier accumulation, then widen by the prepared
uniform radius, giving full-cell step envelopes. Source ranges have their own
exact P1/Fourier interval evaluation and no solution-error radius.
