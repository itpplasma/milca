# Steady Poisson and FP laboratory

Three steady 1X1V/0X1V references, each with its own boundaries and proof
level: a self-consistent source-balanced Vlasov–Poisson–Fokker–Planck case, a
bounded homogeneous OU/FP steady state, and a formalized prescribed-field
Krook case. The proof package is [proof/](../proof/README.md). Source-driven
continuous state and tangent bounds are in
[general-transport.md](general-transport.md).

## Source-balanced self-consistent 1X1V case

Use dimensionless `q=m=epsilon0=1`, spatial period `2*pi`, a positive integer
mode `k`, and finite velocity interval `[-1,1]`. A fixed charge background
has density `-1`. The active distribution and induced electrostatic field are

```
B(v) = 3/4*(1-v²),  integral[-1,1] B(v) dv = 1,
f(x,v) = B(v)*(1+a*cos(k*x)),
rho(x) = a*cos(k*x),
phi(x) = a/k²*cos(k*x), E(x) = a/k*sin(k*x).
```

The direct solver takes the cosine moment of the prescribed source, `drive`.
For Krook rate `nu>=0`, FP rate `beta>=0`, and heat-bath temperature
`theta>0`, it solves

```
(nu+3*beta*theta)*a = drive,
v*d_x f + E*d_v f + nu*(f-B) - beta*d_v(v*f+theta*d_v f) = S.
```

The denominator must be positive and `|a|<1`. The source is generated from
the continuous profile and includes the nonlinear second spatial harmonic
from `E*d_v f`. The field is computed from the candidate density through
Poisson, with exact zero-mean charge compatibility and zero-mean potential
gauge. Incompatible net charge is rejected, including a nonzero charge too
small to change a floating-point sum near unity.

Both velocity endpoints have Dirichlet `f=0`. With FP diffusion these are
open particle boundaries. Integrating the FP action gives
`-3*beta*theta*(1+a*cos(k*x))`. The generated source supplies the matching
particle transfer. The case has a heat bath and optional Krook reservoir.
Closed-system particle, momentum and energy conservation are not its claims.

This solver resolves the specified finite Fourier/polynomial source family
directly. The explicit exact profile proves existence for that source and
boundary data. The interval checker independently encloses its amplitude
and Fourier field coefficients, then converts their discrepancies to
uniform pointwise bounds over the entire spatial/velocity domain using
`0<=B<=3/4` and `|sin|,|cos|<=1`. It also encloses the spatial mean electric
energy `(a²)/(4*k²)`. These are continuous bounds. General nonlinear branch
uniqueness and a coupled error theorem are not proved.

The tests retain independent rational distribution, collision and source
fixtures, including a nonzero second harmonic, analytical derivatives,
Poisson signs/scales, endpoint traces, pure FP and zero-FP limits, and
corrupted-state/certificate rejection. A small sampled residual is a
diagnostic, not the certificate. Plotted bands are whole-cell ranges expanded
by the checked pointwise radii, so they cover the trigonometric variation
between nodes, which error bars at the nodes do not.

## Bounded homogeneous OU/FP case

`fp_indicator(state,value,status)` exposes the last solve’s maximum flux
residual with status `indicator`. The reference enclosure is a separate
operation, and the cached diagnostic is not a certificate. See
[error-control-strategy.md](error-control-strategy.md).

On `v∈[-2,2]`, solve the stationary heat-bath equation
`d_v J=0`, `J=theta*d_v f+v*f`, with `J(-2)=J(2)=0` and prescribed positive
mass. The candidate comes from a centered zero-flux recurrence followed by
mass normalization. It requires positive recurrence coefficients and rejects
a grid too coarse for that condition. Work and storage grow linearly with
the number of velocity nodes. Two vectors hold the velocity and candidate.

Independently, zero boundary flux implies `J=0` everywhere, so
`f*=mass*exp(-v²/(2*theta))/Z`. The exact finite-domain Gaussian integral
`Z` fixes the unique equilibrium. The certifier encloses `Z` with interval
midpoint quadrature and the whole-cell bound
`|G''|<=V²/theta²+1/theta`, where `G=exp(-v²/(2*theta))` and `V` is the
largest velocity magnitude in that cell. Its integral remainder is
`h³*sup|G''|/24`, the linear-interpolation remainder is
`h²*mass*sup|G''|/(8*Z_lower)`.

The sum of the largest nodal discrepancy and largest interpolation remainder
encloses the reconstructed candidate at every velocity. Reference
normalization, arithmetic and interpolation uncertainties are included.
Independent high-precision erf fixtures check the normalized equilibrium and
normalizer, with parameter, derivative, symmetry and invalid-data cases. The
plotted mass interval integrates the linear candidate exactly
with interval arithmetic and widens it by `4*radius`, the domain length times
the uniform error bound.

This is a finite-domain 0X1V FP certificate at the continuous level. It
supplies neither whole-line tails nor a Lean FP theorem.

## Formal continuous reference

Lean proves a continuous maximum principle for periodic differentiable
solutions of `v*d_x f+nu*f=s`, with arbitrary real `v` and positive `nu`.
The theorem does not assume a discrete inverse or continuous stability
constant. At a periodic global extremum the spatial derivative vanishes, and
applying the argument to both signs bounds the error by the residual divided
by `nu`.

The concrete profile is `3/4*(1-v²)*(1+a*cos(x))`, prescribed `E=0`,
`nu=1`, and `v∈[-1,1]`. Lean discharges the source identity, regularity,
periodicity, existence, uniqueness, nonnegativity and continuous error bound.
Exact rational certificate fixtures include two approximate amplitudes and
independently justified rejection of corrupted residuals and radii.

`formal_krook_certificate` computes an amplitude with a generated direct-solve
leaf and writes its actual binary64 coefficient as an exact dyadic rational.
The writer checks the required IEEE representation before interpreting its
bits. Lean checks the emitted numerical premises and applies the continuous
theorem to the precisely declared polynomial reconstruction. The default
source amplitude `1/2` gives an exact candidate and zero error radius.

The formal certificate applies to that polynomial prescribed-field family.
The Gaussian sampled streaming state, FP interval arithmetic implementation
and self-consistent kinetic error bounds have separate proof status. Lean
also checks the unit Poisson Fourier equation, derivative signs, charge
neutrality, gauge and field-energy integral as component identities.
