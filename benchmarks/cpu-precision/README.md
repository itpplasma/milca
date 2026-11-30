# CPU precision experiment

An opt-in benchmark of the Grad-Shafranov (GS) source/tangent leaves and the
ideal-map Hessian leaves emitted from the existing FortSym definitions. It
compares fp32 arithmetic, and portable fp16/bf16 storage with fp32 tile
arithmetic, against fp64. Production candidates, final residuals and
estimators are unchanged. The storage codec is the shared FortGen runtime,
pinned in `cmake/milca_cpu_precision.cmake`. The leaves are regenerated with
the pinned FortSym build and `gen_grad_shafranov` / `gen_ideal_map`.

## Fixtures and acceptance

The fixtures are well-conditioned tables near R = 3 and the identity map, not
quadrature tables of a solved equilibrium. Independent analytic checks cover
the GS source/tangents and three identity-map Hessian entries. The scaled
maximum output defect must be below 1 % for fp32 and 3 % for half storage.
These are empirical indicators without a continuous certificate or rounding
majorant. Half arithmetic is not tested: each timed tile includes the shared
codec's unpack and repack. Initial packing and casting are timed separately.
Trials alternate fp64/fp32 order, and times are minima over repetitions.

With GNU Fortran the benchmark raises the inlining limit so that the large
Hessian leaf enters the SIMD loop, which the compiler vectorisation report must
confirm on each architecture. A long-line option admits the generated batch
calls.

## Related drivers

- `benchmark_equilibrium_cpu NR NTOR REPEATS` profiles energy/gradient,
  Hessian assembly and the fp64 D3 residual on the initial candidate of the
  Solovev fixture. It does not solve the candidate or bound an equilibrium
  error.
- `gs_load_bench` profiles the 2D GS load. Its output arrays at a quadrature
  tolerance such as 1e-3 are compared with a tighter reference.
- `gs_mini_case_regression` is the native solved-state and estimator
  regression.
- `benchmark_cpu_solve NR REPEATS` solves the GS CSR matrix with the
  precision/GMRES-IR sources of the pinned FortNum and FortSparse, checks the
  result with the production exchange-form operator, compares the state with
  the native GS solution at a 1 % target and reports the final storage/compute
  policy, including any escalation.

## Reproduction

The ordinary MILCA tree builds these with
`-DMILCA_BUILD_CPU_PRECISION_BENCHMARK=ON`. The microkernels alone:

```sh
cmake -S benchmarks/cpu-precision -B build-cpu-precision -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_FLAGS_RELEASE='-O3 -g -march=native -fopt-info-vec-all'
cmake --build build-cpu-precision --target benchmark_cpu_precision -j 4
benchmarks/cpu-precision/run.sh build-cpu-precision /absolute/result/path
```

Apple ARM uses `-mcpu=native` instead of `-march=native`. `run.sh` takes
`BUILD OUT 'THREAD COUNTS' SIZE REPEATS`, records the binary identity, runs
the registered CTest comparisons and captures wall time and RSS.
