# Host-staged FP64 CUDA fixed-source GS solve

The same host-assembled Grad–Shafranov system solved with the native CPU and
CUDA SPD factors of FortSparse. Geometry, source assembly, residuals,
equilibrated-flux reconstruction and the strict audit run on the CPU. Factors
stay on the GPU, and each solve stages its right-hand side and answer through
host memory. The case does not cover a resident GPU equilibrium or the
indefinite ideal-map Newton system.

## Cases

`test_gs_cuda_fixed_source CASE N DEVICE`:

- `a3`: the public Solov'ev fixture at P2 with N boundary nodes, 8 ≤ N ≤ 64,
- `affine`: a positive-R rectangular constant-profile problem.

Each call assembles one matrix and source, factors them once per backend and
records five sequential solves. The first solve and GPU setup are reported
apart from the later solves. Nonlinear profile laws are not covered.

## Acceptance criteria

Residuals use the independent CPU element action, not the CSR product of the
factor.

| quantity | tolerance |
|---|---|
| CPU and GPU relative residual | ≤ 1e-9 |
| CPU–GPU relative flux and discrete-energy difference | ≤ 1e-9 |
| tangent/adjoint pairing of the equation | 1e-10 |
| CPU-evaluated sampled energy estimates, relative | 1e-7 |

- The affine case passes the outward-arithmetic continuous energy audit.
- The curved A3 audit reports unavailable, and its sampled estimate is not a
  certificate. The A3 exact energy error is a high-order quadrature
  diagnostic that includes the represented-boundary defect.
- A GPU solve counts only when the reported active device and payload show
  that dispatch occurred. No test falls back to a CPU factor, and a GPU request
  for an indefinite matrix is rejected before dispatch.

## Cost quantities

- GPU setup includes transfers, runtime initialisation and the CSC copy built
  from the shared CSR with FortSparse `csc_from_triplet` (explicit row
  indices).
- Solve times include the right-hand-side and answer transfers, 16 bytes per
  degree of freedom per scalar FP64 solve.
- `*_first_checked_result_s` is the sum of the recorded host assembly,
  setup/factor, first solve, CPU residual, estimator and audit phases, not a
  stopwatch latency.
- The 1 GiB device limit covers the explicit backend payload, not driver,
  vendor-library or process memory.

Setup-inclusive and repeated-solve costs compare only at equal mesh, error and
estimator status.

## Public solver entry

`initialize_gs` accepts `device` and an optional positive
`device_memory_limit_bytes`. Device −1 is the CPU default. A nonnegative device
requests the native SPD accelerator factor with a 1 GiB default payload cap.
`gs_requested_device` reports the request, and the factor statistics report the
active device and payload. `solve_gs`, `gs_linear_response` and
`gs_apply_inverse` use the cached factor. State copies and factor resets keep
its device policy. A device failure or a failed strict linear residual returns
`GS_DEVICE_FAILURE` without falling back to CPU CG. GPU free-boundary and
cubic-profile Newton solves return `GS_FB_UNSUPPORTED_DEVICE` or
`GS_UNSUPPORTED_DEVICE`.

`grad_shafranov_cuda_public_fixed_source` tests the public A3 solve, the
independent element residual, CPU/GPU flux and energy agreement, implicit
inverse pairing, reuse with a second source, and reset.

## Commands

Configure the `cpu` preset with `MILCA_ENABLE_CUDA_GS_SOLVE=ON` (default OFF),
a CUDA compiler and `CMAKE_CUDA_ARCHITECTURES` of the device. Run with four
CPUs and one GPU, with `CUDA_VISIBLE_DEVICES` set so that logical device 0 is
that GPU.

```sh
cmake --preset cpu -DMILCA_ENABLE_CUDA_GS_SOLVE=ON -DCMAKE_CUDA_ARCHITECTURES=ARCH
cmake --build --preset cpu --target test_gs_cuda_fixed_source
ctest --preset cpu -R '^grad_shafranov_cuda_' --output-on-failure
```
