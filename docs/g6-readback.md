# G6 physical sample readback

The `g6` mode of `test_nonnested_coupled` runs the Solovev analytic regression
and an optional comparison with physical samples:

```sh
./build/test_nonnested_coupled g6 3 1e6 16 0 samples.txt
./build/test_nonnested_coupled g6 3 1e6 16 0 samples.txt 1e-8
```

## Sample format

Each row holds exactly 14 finite values:

    s x y z Bx By Bz mu0*p mu0*Jx mu0*Jy mu0*Jz mu0*grad(p)x mu0*grad(p)y mu0*grad(p)z

At least three rows and a nonzero magnetic reference norm are required.
Malformed rows, nonfinite values, failed physical-domain samples and invalid
norm arithmetic are rejected. Sums of squares are scaled, and overflowing
field or pressure differences are guarded, so a NaN comparison cannot pass a
gate.

## Acceptance criteria

- Magnetic field: Cartesian vector relative RMS <= 1e-3.
- Nonzero reference pressure:
  sqrt(sum((p_KIN-p_ref)^2)/sum(p_ref^2)) <= 1e-3, independent of the last
  argument.
- Identically zero reference pressure: the last argument is a required
  positive finite absolute RMS tolerance on mu0*p in T^2, with no default.
  Rows are rejected without it, and a nonfinite, zero or negative value is
  rejected.

Output names the pressure error kind, value, units and applied tolerance. The
errors are equally weighted sample diagnostics, not volume errors or bounds.

## Scope

The comparison uses B and p only. Parsed J and grad(p) enter the
[force diagnostic](g6-sampled-force.md), not a common residual. The analytic
flux and rotational-transform check uses KIN labels u=0.30, 0.55, 0.80. A
matched reference evaluates iota at s=exact_flux(u)/exact_flux(1). The
zero-pressure path is a metric contract and does not make the Solovev caller a
quasi-axisymmetric (QA) solver.
