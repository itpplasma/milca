# Phase 1 P2/P3 convergence and cost

Convergence and cost of the P2 and P3 Grad–Shafranov solve (`gs_phase1`) on
the exact Solov'ev cases A3 and Cerfon of the external common equilibrium
driver.

## Comparison quantities

The driver evaluates the exported finite-element fields at fixed samples inside
`s_pol <= 0.98`.

- psi, Bpol, Btor: R-weighted L2 errors, and maximum errors relative to the
  maximum reference magnitude.
- q: maximum pointwise relative error over `0.05 <= s_tor <= 0.98`.
- Axis position, volume and edge toroidal flux: relative errors.
- Force RMS: the common finite-difference diagnostic, reported but not a gate.
- Solve time: one mesh, assembly and solve measurement, separate from the full
  driver time (contours, export and readback, reference evaluation, force
  diagnostics).

| quantity | target |
|---|---|
| psi L2 | 1e-6 |
| Bpol, Btor L2 | 1e-5 |
| Bpol, Btor max | 1e-4 |
| q max | 1e-5 |
| axis, volume, edge toroidal flux | 1e-6 |

With degree p, psi converges in L2 at order p + 1 and B at order p. The
field rates use interior samples. The whole-domain CTest of the curved P3 A3
case checks both refinement pairs of n = 96, 192, 384 against psi order 4 and
B order 3, each within 0.3. The mesh sweep does not refine the radial
interpolation used for q, so the q error saturates under mesh refinement. P3 contour sensitivities, nonlinear profiles and the
P2 majorant are not supported. Fixed-source equation responses use the primal
operator.

## Commands

```sh
cmake --preset cpu && cmake --build --preset cpu --target gs_phase1
MILCA_BINARY=/path/to/milca/build/gs_phase1 uv run python -m equilibrium.phase1.driver \
  --case solovev_lcfs_A3 --code milca \
  --res '{"degree":3,"boundary_nodes":48,"max_area":0.036592167551878364}' \
  --workdir WORKDIR --output-dir RESULTS
```

The driver lives outside the repository and must include degree selection.
With n boundary nodes and minor radius a,

    max_area = (2 pi a / n)^2 / 2,

with a = R0/3 for A3 and a = eps R0 = 1.984 m for Cerfon. Defaults kept:
curved geometry, `radial_points=257`, `angular_points=128`.
