# Sampled physical force diagnostic

The G6 physical reader ([sample format](g6-readback.md)) reports a force
residual on the external sample rows `i`:

    f_i = (mu0 J_i) cross B_i - mu0 grad(p)_i
    force_rms = sqrt(sum_i |f_i|^2 / number_of_rows)

All vectors are Cartesian at the same physical position. B is in T, mu0*J in
T/m, and mu0*grad(p) and f_i in T^2/m. The inputs already contain mu0, so no
second factor is applied. The divisor counts rows, not Cartesian components.
Samples have equal weight, so the result is neither a volume norm nor a
continuous bound.

The metric is absolute and diagnostic only, because no physical-force
normalization or tolerance is defined. It does not enter the B/p admission
gate. Failed force arithmetic (unsafe products or subtractions, nonfinite
inputs, empty accumulation, unrepresentable RMS) is reported by name with
value NaN, never as a finite partial result, and the B/p admission keeps its
own status.

## Validity

The parsed columns describe the external reference state. The KIN sampler
supplies only B and p, not J and grad(p), on those points. The diagnostic
therefore measures the consistency of the external samples, not a KIN/reference
force difference or a force-balance certificate. Cross-code interpretation
requires matched physical points, profiles, units, wall, flux and angle
conventions. The diagnostic lives in test support.

## Analytic references

- Solovev equilibrium: the independently differentiated flux and pressure give
  curl(B)=(0,p'R,0) and zero force.
- 3D control: B=(y,2z,3x), mu0*p=10+x+2y-3z in SI coordinates. Then
  curl(B)=(-2,-3,-1), and the force vectors at e_x, e_y, e_z are (-10,4,3),
  (-1,-3,6) and (1,-2,-1), so force_rms = sqrt(59) T^2/m.
- Scaling: B scaled by 2 and lengths by 2/3 scale the current by 3, the
  pressure by 4 and the force by 6. Component signs and invariance under a
  proper rotation hold.

Roundoff allowances in these analytic checks are not acceptance tolerances.
