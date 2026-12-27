# Error field in a rotating cylinder

Reference for `reduced_tearing` with `rotation` and `error_field`
([results](../../docs/stability-benchmarks.md#penetration-of-an-error-field)).

`cylinder.py [CELLS]` evolves one helical harmonic exp(i (m theta - z/R0)) of flux and vorticity in reduced MHD, together with
the axisymmetric change of current and rotation that it drives. The normal field at the wall grows linearly in time. Finite volumes in
r, packed at the resonance, implicit Runge-Kutta steps of order 5. It shares nothing with MILCA.

Units: minor radius a, field B0 and a/v_A. m = 2, q = 1.2 (1 + (r/0.7)^2), resistivity and viscosity 1e-5 a v_A, rotation
4e-3 (1 - r^2)^2 v_A/a, R0 = 20, normal field 1e-3 B0 at t = 1e5.

- Growth rate of a tearing mode (q = 1.4 (1 + (r/0.7)^2), R0 = 40): 1.6112e-3 v_A/R0 with 300 cells against 1.6120e-3 from Chebyshev
  collocation.
- 100, 200 and 400 cells change the resonant field at t = 2e4 by 4e-4 and 1e-4.

```sh
uv run --no-project --with numpy --with scipy python cylinder.py 300
```

`range.py [CELLS]` gives the steady linear response over rotation, resistivity and viscosity against the
[range that needs no layer model](../../docs/resonance-range.md).
