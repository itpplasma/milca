# Cold planar electron slab oscillation

## Model

A cold, unmagnetized, collisionless electron slab moves against fixed singly
charged ions in infinite planar transverse geometry. A small collective
displacement `xi` produces boundary sheet charges and a restoring field. With
`tau=omega_pe*t`, `q=xi/xi0` and `p=dq/dtau`, the reduced model is

```
q' = p,   p' = -q,   q(0)=q0, p(0)=p0   (finite, independently supplied).
```

Pressure, collisions, magnetic forces and the finite-amplitude correction to
the rigid-slab model are excluded. The model is neither a three-dimensional
periodic one-component plasma nor an N-body or PIC simulation. Position is
`x/a` with slab half-width `a` and `xi0/a=0.1`. Density is `n/n0`, field and
force are `E/E0` and `F/F0`, all dimensionless. The Eulerian box density is a
view of the rigid-slab state, not an integrated kinetic PDE.

## Candidate integrator

The untrusted candidate integrates the model with FortNum `cash_karp_step`
(Cash–Karp RK5(4)) on a fixed time mesh, with a FortSym-generated RHS. The
embedded RK error estimate is exposed by `slab_oscillation_indicator` as an
indicator only and is not a bound. The certificate below never uses the
analytical solution. FortSym generates the RHS, Hermite reconstruction,
residual, derivative and enclosure leaves.

## Continuous residual certificate

The certificate is FortNum `fortnum_ode_residual_certificate`. On each strictly
ordered cell `[tl,tr]`, `h=tr-tl`, cell variable `s`, each component is a cubic
Hermite:

- `q_h` with endpoint values `ql,qr` and slopes `pl,pr`,
- `p_h` with endpoint values `pl,pr` and slopes `-ql,-qr` (the RHS at the nodes).

The residual

```
r(s) = (q_h'/h - p_h, p_h'/h + q_h)
```

is a cubic vector polynomial. Its four Bernstein control vectors are enclosed
in outward interval arithmetic, and `sup_s ||r(s)||_2` is bounded by the
largest control norm. Bernstein basis functions are nonnegative and sum to one,
so the bound holds on the whole cell, not at samples. The interval action of
`J` is the generated interval RHS leaf.

The componentwise residual is `O(h^3)`. A second-order reconstruction with
`p_h=q_h'` and scalar residual `q_h''+q_h` is only `O(h^2)`, because `q_h''`
is affine per cell.

### Error bound

Both reconstructions are globally C1, hence absolutely continuous. The error
`e` against the exact reduced state satisfies

```
(1) e' = J e - r,   J = [[0,1],[-1,0]].
```

`J` is skew-symmetric, so its flow preserves the Euclidean norm, and Duhamel
gives

```
(2) ||e(t)||_2 <= ||e(0)||_2 + integral_0^t ||r(s)||_2 ds.
```

The initial discrepancy is bounded by `abs(qh0-q0)+abs(ph0-p0)`, an upper bound
on the Euclidean norm that avoids a square root of an interval whose rounded
lower endpoint may be negative. All cell products and the accumulated radius
use outward interval arithmetic, so displacement and velocity share one radius
that also covers evaluation rounding. Arbitrary finite candidate traces are
accepted, and corruption enlarges the radius.

Point queries use the radius at the right endpoint of the containing cell.
Interval queries split at the original cells, enclose each cubic and its
derivative and take the hull. Nonfinite inputs, nonmonotone meshes, nonfinite
enclosures and stale packets fail explicitly.

### Connected time bands

Bands between output times `ta<tb` widen the strict endpoint packets by the
final residual radius and the chord remainder

```
(3) M (tb-ta)^2 / 8,
```

with `M` a bound on the candidate's second derivative on every intersected
cell. `q_h''` may jump at a knot, but `q_h'` is continuous and Lipschitz, so
`q_h` is in `W^{2,infinity}` and (3) follows by integrating the bounded weak
second derivative across knots. For the analytical comparator the curvature
bound adds `abs(q0)+abs(p0)`.

## Density edges

The numerical density translates the box by the collective coordinate. The
displacement interval gives intervals for the two sharp edges, which share the
same correlated displacement. Inside either edge strip the density uncertainty
is the full `[0,n0]`. Outside the strips the density is fixed by the common
shift.

## Derivatives

RHS and Hermite primal, JVP and VJP leaves share one FortSym definition.

- Initial-state sensitivity is the linear variational IVP on the same mesh,
  and its own residual certificate encloses the continuous directional state.
- The terminal VJP is a continuous-adjoint candidate, the generated RHS VJP
  integrated by the same RK step on the reversed trace, with Euclidean
  pairings. For this constant linear RHS the stability polynomial satisfies the
  transpose identity in real arithmetic, not bitwise. No continuous VJP error
  bound is available.
- Mesh or step-count changes and density-edge crossings are not smooth.

## Verification

`slab_oscillation_oracles` checks against independent binary128
harmonic-oscillator evaluation: whole-time interval inclusion, radius
refinement, zero state, a hand-derived two-node Bernstein control bound and
sampled residual, corrupted traces, invalid meshes, generated rational derivative fixtures, the
continuous tangent, the adjoint against its analytical flow, a
tolerance-based pairing and connected bands across knots. The 128-step two-period case requires a final state radius
of at most 0.01, and the default animation requires every connected
displacement half-band, chord margin included, to be at most 0.01.
