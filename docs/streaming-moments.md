# Chapter 1: particles, distribution and moments

`streaming_moments_demo` uses the certified free-streaming model over
`t = 0..8` with prescribed zero electric field, position period `2*pi` and
velocity in `[-1,1]`. Its exact binary64 Fourier/P1 input represents

\[
f_0(x,v)=(1+\tfrac12\cos x)(1+\tfrac12v).
\]

The distribution is positive with minimum `1/4`. It is a bounded-velocity
teaching profile, not a Maxwellian, an unbounded velocity approximation or an
interacting plasma.
All plotted coordinates and moments are nondimensional.
For physical period `L`, velocity scale `v_ref` and density scale `n0`, the
plotted variables are `X=2*pi*x/L`, `V=v/v_ref`, `T=2*pi*v_ref*t/L` and
`F=2*v_ref*f/n0`, each with unit `[1]`. The plotted density and bulk velocity
are `n/n0` and `u/v_ref`. The equations below use these dimensionless
variables.

Weighted characteristic markers and the Eulerian coefficients evolve from the
same initial distribution. Marker weights are the fixed positive quadrature
weights. Moment profiles integrate the Eulerian reconstruction, not the marker
sample.

## Moment contract

The normalized moments are

\[
n=\tfrac12\int_{-1}^1 f\,dv,\qquad
j=\tfrac12\int_{-1}^1 vf\,dv,\qquad u=j/n.
\]

Density uses the strict free-streaming moment packet. For an affine
coefficient with endpoint values `a_l,a_r`, the generated current leaf integrates
it exactly in real arithmetic:

\[
\tfrac12\int_{v_l}^{v_r}v I(a)\,dv
=\frac{v_r-v_l}{12}
  [(2v_l+v_r)a_l+(v_l+2v_r)a_r].
\]

FortNum evaluates this identity outward on the enclosed nodal rotations. If
`r` bounds the continuous distribution's velocity interpolation error uniformly,
then the current remainder is at most
`(r/2)*integral[-1,1]|v|dv = r/2`. Nodal rotation, moment accumulation and query
arithmetic errors are bounded in the strict coefficient packets, so `r/2` alone
is not the complete numerical error budget.

A bulk-velocity interval divides the current interval by the density interval
only when the latter has a strictly positive lower endpoint. Otherwise the
bulk query explicitly fails. Dependencies between these intervals can make the
quotient conservative, but cannot invalidate containment.

Every display x-cell is queried as an interval. Its full density/current/bulk
ranges widen both adjacent vertices. Connecting the resulting endpoints
linearly encloses the entire cell, because both lower vertices lie below its
minimum and both upper vertices above its maximum. This avoids assuming a
second-derivative bound for the true quotient. The wider band includes spatial
variation within the display cell as well as numerical error.

Strict distribution point queries give each displayed node pointwise lower and
upper bounds. Heatmap pixels are not a certified observable, and there is no
continuous sensitivity enclosure. The generated moment primal/JVP/VJP leaves
have Euclidean input/output pairings. A checked leaf derivative is not a
certified moment derivative through the complete evolution.

## Independent tests

The tests integrate the translated profile analytically in binary128 and check
density, current, bulk velocity and whole-cell containment. An exact Simpson
integral is an independent current-cell oracle, and its complex-step derivative
checks the generated JVP. The VJP has a separate transpose pairing check.
Invalid time, stale preparation and unproved positive density fail. The tests
do not prove the FortNum primitives.
