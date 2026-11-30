# Finite-temperature ideal Fermi gas

The model is a homogeneous, nonrelativistic, three-dimensional ideal electron gas with spin
degeneracy two at given temperature and density. The solver finds the chemical
potential and the equation of state (EOS). The checker receives neither an
exact chemical potential nor an exact EOS. Its certified objects are momentum
integrals, the implicit density root, thermodynamic outputs and their equation
derivatives. Correlations, ion pressure, finite-wavelength Lindhard response
and physical-data uncertainty are outside the model. Relativity is the
extension below.

## Normalization and outputs

For density `n`, let `pF = hbar*(3*pi**2*n)**(1/3)`,
`EF = pF**2/(2*m)`, `theta = kB*T/EF`, `r = p/pF` and
`mu = chemical_potential/EF`. All constants are caller data, with no implied
species or constants release. The occupation is

```text
f(r;theta,mu) = 1/(1+exp((r*r-mu)/theta)), theta > 0,
I2 = integral_0^infinity r*r*f dr,
I4 = integral_0^infinity r**4*f dr,
3*I2 = 1.
```

This agrees with the normalized Fermi–Dirac integral after the substitution
`u=r*r/theta`, with the gamma normalization of
[NIST DLMF 25.12.14](https://dlmf.nist.gov/25.12.E14).

The six normalized outputs, in derivative-array order, are
`[mu, pressure, energy, susceptibility, screening_ratio, bulk_modulus]`:

| Field | Definition |
| --- | --- |
| pressure | `P/(n*EF) = 2*I4` |
| energy | `U/(n*EF) = 3*I4`, with `U` the energy density |
| susceptibility | `chi = (EF/n)*(dn/dchemical_potential)_T = 3*I2_mu` |
| screening_ratio | `ks/kTF0 = sqrt(2*chi/3)` |
| bulk_modulus | `B/(n*EF) = 1/chi` |

The isothermal compressibility is `kappa_T = chi/(n*EF)`, distinct from the
bulk modulus. Static screening uses
`ks**2 = charge_magnitude**2*n*chi/(epsilon0*EF)` for an infinitesimal
long-wavelength test charge. It does not cover a finite charge cloud or a
strongly coupled screening closure.

## Limits

The leading zero-temperature values are
`[mu,P/(nEF),U/(nEF),chi,ks/kTF0,B/(nEF)] = [1,.4,.6,1.5,1,2/3]`.
The Maxwell–Boltzmann limit has `P/(nEF)=theta`, `U/(nEF)=1.5*theta`,
`chi=1/theta` and `ks/kTF0=sqrt(2/(3*theta))`. These are limiting references
without a uniform asymptotic remainder at finite temperature.

## Candidate and strict certificate

`initialize_fermi_workspace(work,max_cells,ok)` preallocates velocity edges,
Gauss nodes and weights for at least 64 cells. The candidate uses FortNum
Gauss–Legendre quadrature and safeguarded Newton, starting with 128 nodes and
refining when the checker exposes inadequate accuracy. No Gauss-quadrature
estimate is used as a certified error.

The FortSym generator proves the differential identities of the Fermi
occupation and emits their primal, JVP, VJP and interval expressions. For
positive exponent `z` it evaluates `exp(-z)/(1+exp(-z))`, for negative `z`
`1/(1+exp(z))`. Both charts and their derivatives agree at zero. The interval
occupation uses monotonic endpoint evaluation and intersection with `[0,1]`.
Overflow or unsupported arithmetic fails closed.

At fixed positive temperature, density is continuous and strictly increasing
in `mu`, since `I2_mu = integral r*r*f*(1-f)/theta dr > 0`, and tends to zero
and infinity at the two limits of `mu`, so the root exists and is unique. A
candidate bracket is `[-theta*(4+2*log(1+theta)), 4+4*theta]`. At the lower
endpoint the density is below one by the Maxwell–Boltzmann upper bound and
`theta**(3/2)/(1+theta)**2 <= 1`. At the upper endpoint `f(r)>1/2` on
`0<=r<=2`, so the normalized density exceeds four. The final bracket still
needs strict sign tests.

The checker integrates on the stored binary64 edges from zero to
`R=sqrt(4+36*theta)` with FortNum's `composite_midpoint_batch`: on each cell it
outwardly encloses the midpoint value and adds the midpoint remainder bound
`width**3*M2/24`. The callback bounds the second momentum derivative on the
whole cell. FortSym obtains these bounds by applying
`D_r = partial_r + f_r*partial_f` twice, with `f_r = -2*r*f*(1-f)/theta`, to each
of the eight moment integrands. Interval dependency can widen but not
invalidate them.

For `r>=R>0`, `f <= exp((mu-r*r)/theta)`. With `a=exp((mu-R*R)/theta)`,
integration by parts and the Gaussian Mills bound give

```text
T2 = a*(theta*R/2 + theta**2/(4*R)),
T4 = a*(theta*R**3/2 + 3*theta**2*R/4 + 3*theta**3/(8*R)),
T6 = a*(theta*R**5/2 + 5*theta**2*R**3/4
        + 15*theta**3*R/8 + 15*theta**4/(16*R)),
```

upper bounds on the missing second, fourth and sixth occupation moments, from
the recurrence `Gm = theta*R**(m-1)*exp(-R*R/theta)/2 + theta*(m-1)*G(m-2)/2`
with `G0 <= theta*exp(-R*R/theta)/(2*R)`. Since `|1-2*f|<=1` and
`0<=f*(1-f)<=f`, the absolute tail bounds for
`[I2,I4,I2_mu,I2_theta,I4_mu,I4_theta,I2_mumu,I2_mutheta]` are

```text
[T2, T4, T2/theta, (T4+abs(mu)*T2)/theta**2,
 T4/theta, (T6+abs(mu)*T4)/theta**2,
 T2/theta**2, (T4+abs(mu)*T2)/theta**3+T2/theta**2].
```

Positive moments receive `[0,T]`, signed derivatives `[-T,T]`. Tail arithmetic
is evaluated outwardly and does not rely on the bracket making the tail small.

The final chemical-potential halfwidth is `0.005*theta`. Outward density
integrals must prove a strictly negative residual at its lower and a strictly
positive residual at its upper endpoint. The EOS is then evaluated over that
interval, and each of the six output intervals must lie within
`0.01*max(1,abs(candidate))` of the candidate. Exported intervals include the
candidate centres by a hull. The occupation amplification bound is
`1/(4*theta)`, so the chemical-potential budget contributes at most 0.00125 to
an occupation radius. A larger quadrature budget cannot turn an unresolved
root or an inaccurate candidate into a certificate, and exhausted budgets
return `ok=false`.

Strict arithmetic assumes FortNum's outward interval runtime, finite endpoints,
and builds without reassociation or contraction. Every callback bounds its
derivative on the whole supplied cell.

## Derivatives and SI inputs

At fixed density the implicit function theorem gives
`mu_theta = -I2_theta/I2_mu`, which requires a strictly positive interval lower
bound on `I2_mu`. The other five derivatives follow from the same EOS graph and
the integrated moment derivatives. `fermi_gas_jvp` and `fermi_gas_vjp` expose
these equation derivatives with Euclidean pairing on the six outputs. They do
not differentiate the adaptive quadrature schedule or the Newton map. Their
intervals are rigorous without a width gate, so consumers check widths after
their observable amplification. No second temperature derivative
is certified. Zero temperature is a distinct limiting model.

`solve_fermi_gas(work,theta,state,ok,certify,theta_interval)` accepts a
positive finite temperature interval, and its sign and moment tests hold over
the whole interval. `solve_fermi_gas_si` computes that interval from the
binary64 inputs `n,T,m,hbar,kB,charge_magnitude,epsilon0`, certifies the
normalized EOS over it and applies the generated SI conversion, so
normalization rounding is propagated. Uncertainty of physical constants or of
measured `n,T` is not included.

Certificates seal their input, output and derivative packets. Altered centres
or bounds, fabricated flags and candidate-only packets are rejected by the
occupation and derivative queries. `certify=.false.` returns a candidate for
solve-only measurements, which queries requiring an enclosure reject.

`test_fermi_gas` checks against an independent binary128 composite-Simpson
integrator and bisection root at cold, crossover and classical theta, without
calling the production moment leaves. It also checks the VJP by an independent
dual contraction, exact half occupation and chart derivatives, large-exponent
stability, thermodynamic identities and corrupted packets.
`test_fermi_gas_cold` checks the degenerate limit against a binary128
Sommerfeld expansion.

## Relativistic extension

`solve_fermi_gas(..., relativity=x, relativity_interval=X)` uses the
relativistic kinetic energy with `x = pF/(m*c)` and the normalization above
(`r = p/pF`, `theta = kB*T/EF`, `mu` in units of `EF = pF**2/(2m)`):

```text
eps(r) = E/EF = 2r**2/(s+1),   s = sqrt(1 + x**2 r**2),
P/(n EF) = integral r**3 eps'(r) f dr,
U/(n EF) = 3 integral r**2 eps f dr,
3 integral r**2 f dr = 1.
```

The six outputs keep their meaning. `chi = 3*I2_mu` and `B = 1/chi` follow from
Gibbs–Duhem at fixed T. `U = 1.5P` holds only nonrelativistically. In general
`1.5P <= U < 3P`, because the ratio of kinetic energy to `p*v` is `s/(s+1)`.
For `x` absent or zero the nonrelativistic leaves run bit for bit.
`solve_fermi_gas_si(..., speed=c)` derives `x` and its interval from SI inputs.

FortSym generates the leaves in `gen/gen_relativistic_fermi.f90`
(`milca_relativistic_fermi_leaves`) with `s` as a chart variable,
`ds/dr = x**2 r/s`. The chart identities, the occupation derivatives and
`d eps/dr = 2r/s` are proved on `s**2 = 1 + x**2 r**2`. There are 11 moments:
density, pressure, energy, their `mu` and `theta` derivatives, `I2_mumu` and
`I2_mutheta`. The whole-cell second r-derivatives are strict interval leaves.

**Tail bound.** `eps'' = 2/s**3 > 0`, so `eps` is convex. For `r >= R`,
`f <= a*exp(-kappa(r-R))` with `a = exp((mu - eps(R))/theta)` and
`kappa = eps'(R)/theta`, and

```text
integral_R^oo r**m f <= a * sum_j m!/(m-j)! R**(m-j) / kappa**(j+1).
```

Each moment integrand is bounded with `eps <= r**2`, `eps' <= 2r`,
`f(1-f) <= f` and `|1-2f| <= 1`.

**Radius.** `R` solves `eps(R) = 4 eps(1) + 36 theta` exactly through
`r(eps) = sqrt(eps(1 + x**2 eps/4))`.

**Candidate bracket.** The upper end is `eps(2) + 4 theta`. The lower end is
extended until the candidate density residual changes sign.

**Graded mesh.** Degenerate states, including `x = 0`, use a four-segment mesh
with equal cell counts on `[0, 1-w]`, `[1-w, 1]`, `[1, 1+w]` and `[1+w, R]`,
`w = 20 theta sqrt(1+x**2) < 1`, around the cold Fermi surface `r = 1`.
Candidate Gauss–Legendre nodes use the same split. A single Gauss rule across
the window puts the `f(1-f)/theta` peak at its sparse centre and gives a
theta-independent susceptibility error. The mesh only places cells, and the
midpoint/curvature certificate holds for any edges.

**References.** `test_relativistic_fermi_gas` uses binary128 composite Simpson,
in rapidity `r = sinh(t)/x` for nondegenerate states to avoid the `r = +-i/x`
branch points. Analytic references:

- `x -> 0`: the nonrelativistic certificate,
- cold ultrarelativistic limit `P = (hbar c/4)(3 pi**2)**(1/3) n**(4/3)`,
  normalized `1/(2x)`,
- cold Chandrasekhar curve `[x(2x**2-3)s + 3 asinh x]/(4x**5)`,
- classical limit `P = n*kB*T`,
- a centred finite difference of `dP/dtheta`,
- rejection of an altered relativity parameter.

**Scope.** Electrons only. Ion pressure, Coulomb and exchange-correlation
corrections, pair creation and hydrostatic structure are outside the model.
