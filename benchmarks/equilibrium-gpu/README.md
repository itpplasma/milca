# Equilibrium CUDA precision prototype

Local Hessians and Hessian-vector products (HVPs) of the frozen-in MHD energy
defined in `gen/gen_ideal_map.f90`, evaluated on the GPU in FP64, FP32 and
mixed precision and compared with a strict FP64 Fortran reference. Production
assembly, Newton solves, residuals and estimators are not replaced. The result
is a candidate with no enclosure. Every deformation is a dimensionless,
well-conditioned sample, not a solved equilibrium.

## Generated kernels

[FortSym](https://github.com/lazy-fortran/fortsym), with scalar emission by
[FortGen](https://github.com/lazy-fortran/fortgen), emits CUDA FP64, FP32 and
mixed leaves from the production Hessian roots. `emit_cuda_batch_ir` produces
both the scalar leaves and the coalesced structure-of-arrays global kernels.

- The HVP is the symbolic JVP of the same gradient. The scalar Euclidean
  Hessian is symmetric, so its transpose action is the same HVP. The HVP
  emits 9 scalars instead of the 45 Hessian entries.
- Mixed means FP32 inputs and arithmetic with FP64 outputs, without FP64
  accumulation or refinement.
- Chart chains, constraints and coefficient-space pairings stay outside the
  leaves.
- Launch geometry, allocations and transfers stay in the consumer. The ABI is
  Fortran `ISO_C_BINDING` to a C CUDA wrapper, with Fortran layout
  `(sample, component)` and explicit dimensions, precision and status.
- OpenMP target and OpenACC are alternative Fortran decorations of the same
  leaves. The generators provide no launch schedule, transfers, sparse solver
  or mixed-precision iterative refinement.

## Error measure and tolerances

With reference output \(y\) and tested output \(\tilde y\) per sample,

\[
e = \max_{\text{samples}} \frac{\max_i |\tilde y_i - y_i|}{\max(1, \max_i |y_i|)} .
\]

The unit floor applies only to this dimensionless fixture. Every output must
be finite. The kernels use CUDA FMA. Tolerances are \(e < 2\times10^{-12}\)
for FP64 and \(e < 3\times10^{-5}\) for FP32 and mixed. Neither is an
enclosure. Independent
checks are the directional curvature of the scalar energy and, for the FP64
HVP, the production packed Hessian times the direction.

## Element work

The current element schedule forms dense local `nl` by `nl` matrices with
`nl = 3*nmode*nloc` and keeps per-cell reduced blocks. Its contraction work is
quadratic in `nmode*nloc` per quadrature point, and the scalar HVP alone does
not remove it. A complete matrix-free element action replaces these
contractions by gather, action and scatter work linear in the local
coefficient count, subject to chart chains and gauge constraints. The relevant routines are `local_derivatives` and
`ideal_map_hessian` in `src/mhd/ideal_map.f90`, the map Newton/KKT
factorisation `factor_masked` (native supernodal LU with AMD), and FortFEM's
`csr_assemble_blocks`. The GS source cell loop starts at
`src/equilibrium/gs_nonlinear.f90:799`.

The CPU map cost is dominated by the element Hessian loop,
`local_derivatives`, CSR block assembly and `point_jet`, not by the scalar
Hessian leaf. Removing a leaf with cycle fraction \(f\) bounds the speedup by
\(1/(1-f)\), so a faster leaf alone does not accelerate the solver. The GS
cost is likewise dominated by `source_products` and `triangle_basis_jet`, not
by `gs_source`. The gauge-constrained map Newton systems can be indefinite, so
an SPD factorisation does not cover them.

## Reproduction

From a MILCA CMake tree configured with the pinned FortSym build:

```sh
mkdir -p benchmarks/equilibrium-gpu/generated
cmake --build build-dev-fast --target gen_ideal_map
build-dev-fast/gen_ideal_map --gpu
cmake -S benchmarks/equilibrium-gpu -B /tmp/milca-gpu -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=120
cmake --build /tmp/milca-gpu -j 8
ctest --test-dir /tmp/milca-gpu -j 4 \
  -R '^gpu_equilibrium_leaf_oracles$' --output-on-failure
OMP_NUM_THREADS=8 OMP_WAIT_POLICY=passive \
  /tmp/milca-gpu/benchmark_equilibrium_gpu 32768 21 > gpu.log
benchmarks/equilibrium-gpu/analyze.sh gpu.log
```

The arguments of `benchmark_equilibrium_gpu` are the sample count and the
number of repetitions. All allocations occur outside the timed calls. The
top-level build offers `MILCA_BUILD_CUDA_PRECISION_BENCHMARK=ON` (default OFF),
and both builds need an explicit `CMAKE_CUDA_ARCHITECTURES`. The prototype
needs only CMake, Fortran/OpenMP, CUDA and the C++ runtime.

`run_slurm.sh` rebuilds a source snapshot on the allocated GPU and runs the
same CTest and two sizes at 1/2/4/8 CPU threads. Submit it from the snapshot
root, because Slurm copies the script to its spool directory.

The CPU map profile is the N = 0 ladder of
`test_ideal_map_axisymmetric solovev 2`. The larger ladder sets `base = 48`
instead of `base = 32` in that driver (boundary-node ladders 48/96/192 instead
of 32/64/128). Each thread count `N` = 1, 2, 4, 8 runs in a separate process:

```sh
OMP_NUM_THREADS=$N OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_PROC_BIND=close \
  OMP_PLACES=cores OMP_WAIT_POLICY=PASSIVE \
  "$build/test_ideal_map_axisymmetric" solovev 2
```
