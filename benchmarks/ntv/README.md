# NTV torque and gradient kernel benchmark

Cost of the neoclassical toroidal viscosity (NTV) torque and its gradient on a
synthetic circular-field case. The inputs use the full magnetic-drift weight,
Boozer streaming and pitch-angle scattering. The case is a kernel benchmark,
not a full-collision or device validation.

## Inputs

`lorentz-spectrum1.in`, `lorentz-spectrum16.in` and `lorentz-spectrum64.in`
have 1, 16 and 64 perturbation harmonics. `lorentz-spectrum64.in` has 129
poloidal points and 128 Legendre polynomials.

On the resolution line, the third entry switches the angle and pitch
refinement solves (0 off, 1 on), and the final entry selects the local-stencil
discretisation (6) instead of the default (0).

## Output

The driver computes the torque and its sensitivities to all perturbation
amplitudes, the collision rate and the rotation. The amplitude gradient uses
one torque adjoint solve instead of one tangent solve per amplitude, and the
dense Schur products can use BLAS. It prints the torque kernel,
the angle and pitch refinement differences, and the collision-rate and
rotation derivatives. With refinement off the two refinement columns are zero,
which is not an error bound. The registered `dk_ntv_*` tests check the
operator and the derivatives independently. A time-to-accuracy statement for a
device also needs convergence in angle, pitch and energy and the full
collision model.

## Commands

```sh
cmake --preset cpu
cmake --build --preset cpu --target test_dk_ntv
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /usr/bin/time -v ./build/test_dk_ntv kernel benchmarks/ntv/lorentz-spectrum64.in
```
