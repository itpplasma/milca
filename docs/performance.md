# Performance engineering

Performance is designed and measured from the first executable.

## Objective

The metric is the total time to the requested result,

\[
T_{\rm result}(\epsilon_Q)
=
T_{\rm candidate}
+
T_{\rm certificate}
\]

subject to the requested observable uncertainty \(\epsilon_Q\) and available
memory, including all reported error bands and requested derivatives. The goal
is to beat the best matched codes in this total.

Requirements for a benchmark report:

- Setup, candidate, reconstruction and residual, stability check, bound
  evaluation, derivative solves and postprocessing are timed separately. Cold
  single-use and amortized repeated-use costs are both reported. Reused data
  carries checked validity keys.
- The baseline is the primal-only solve, and with derivatives the primal plus
  requested derivative solves. Against each baseline the report gives the
  certified total, the extra time (total minus baseline) and the multiplier
  (total divided by baseline). Certification is separate from band and
  observable postprocessing. Inputs, resolution, arithmetic, hardware and reuse
  conditions are matched. Raw trials and their variability are kept.
- Solve-only initialization is measured separately, and certificate-specific
  setup belongs only in the certified total. An unmeasured baseline is marked
  unavailable. An uncertified result with identical outputs is an additional
  baseline.
- The default observable radius is 1% of a declared physical scale with an
  absolute floor near zero. Bound-evaluation roundoff receives 1% of that radius
  after inverse or adjoint amplification. Achieved width is reported with time.
  A tighter reference run is not a matched 1% comparison.
- Every output keeps its bound and status. Tight goal bounds may guide
  refinement while other outputs keep valid wider enclosures. Dropping bands or
  relabelling norm errors as pointwise errors is not a speedup.
- Stochastic cases state their sampling and confidence target.

Overhead targets follow the [error-control strategy](error-control-strategy.md):
10–20% incremental overhead for always-on indicators and 2–5 times the
solve-only total for large-run deterministic checks. A factor 100 is acceptable
only on tiny strict reference cases. Very short solves need absolute timings as
well as ratios. Complete residual certification is deferred to final or
checkpoint outputs where its theorem permits. Loosened valid bounds are compared
by budget and efficiency index, with the approximate-bound epsilon_b reported
separately from loosening and probability. Estimator, certificate and total
stages are timed separately, including embedded diagnostics. Cheaper
probabilistic or approximate evaluation counts only if its named quantity,
width and assumptions meet the requested scientific claim.

A faster kernel that increases nonlinear iterations, memory pressure or
certificate width can be an end-to-end regression.

## Adaptive cost objective

For a candidate local refinement \(k\) with estimated observable benefit
\(\eta_k\) and incremental cost \(C_k\), the controller score is

\[
\eta_k/C_k.
\]

Candidate actions are mesh or time refinement, representation change,
MHD/GK/FK promotion, microscopic or quantum microproblems, higher correlation
order, richer radiation or chemistry, additional UQ samples and surrogate
refresh. The cost ledger includes promotion and demotion, state transfer,
microprovider launch latency, cache and surrogate hit rate, the space-time
fraction at each fidelity, multirate synchronization, event detection,
repartitioning, halo exchange and load imbalance. An adaptive method wins only
if its total time and memory to the error target beat the richer model
everywhere. Multifidelity UQ reports cost per achieved uncertainty target. See
[adaptive-multiscale-uq.md](adaptive-multiscale-uq.md).

## Optimization order

1. mathematical model and representation,
2. asymptotic algorithm,
3. data movement and state count,
4. parallel decomposition,
5. kernel schedule,
6. instruction-level microoptimization.

CUDA does not rescue an intrinsically expensive architecture. A hot feature
first fixes the mathematically necessary state, the lowest work complexity,
separable dimensions, transforms that make operators diagonal or sparse, bytes
per memory level, reuse across species, modes, time steps and Newton
iterations, and the number of full-state work vectors.

## Roofline bound

Each representative machine is calibrated by sustained DRAM/HBM bandwidth,
cache bandwidth, FP64/FMA throughput, small dense and banded solves, FFT at
actual sizes, host-device and inter-GPU transfer, and MPI latency, bandwidth
and allreduce. For a kernel with operation count \(F\) and unavoidable traffic
\(B_{\min}\),

\[
t_{\rm lower}
=
\max(F/P_{\rm sustained},B_{\min}/BW_{\rm sustained}),
\]

and efficiency is measured against \(t_{\rm lower}\).

## Benchmark levels

| Level | Content |
|---|---|
| microkernel | basis evaluation, 3x3 transforms, angular coupling, radial solve, deposition, PIF factor, reduction |
| operator | transport, collision, Maxwell block, Poisson solve, PIC deposit and gather |
| residual/JVP/VJP | one complete application with realistic channel counts |
| solve | nonlinear and Krylov iterations, preconditioner applications, work vectors, rebuild cost |
| scientific case | time and memory to a physical observable and certificate target |

A microkernel improvement is not an application improvement.

Hot operators carry a contract of input, output and scratch bytes, dynamic
allocations, operation count, unavoidable and estimated traffic,
synchronizations, communication volume, arithmetic intensity and primal, JVP
and VJP timings. Production hot paths have zero per-call allocation and zero
avoidable synchronization.

## Baselines

For fixed input, compiler and hardware, the best-known Pareto frontier

\[
(\text{time},\text{peak memory},\text{accuracy/certificate width})
\]

is the reference, not the parent commit. Percent-level regressions are gated
only on dedicated runners with warmup, repetitions, median and dispersion, and
alternating A/B order.

External comparisons fix model, boundaries, normalization, observables, error
type and width, precision, compiler, hardware and thread count. Candidate-only
and certified totals are shown side by side. A competitor without a comparable
certificate is reported with that gap and its independently validated
accuracy, never as a matched certified ranking. Optimization workloads include
the requested forward and adjoint results.

## Certification benchmarks

The bounded Ornstein-Uhlenbeck laboratory has a known Gaussian profile and is a
reference case, not the general checker. Its strict-certificate cost ratio does
not predict general residual-based certification cost. Two upstream fixtures
come first:

1. FortNum: strict reductions against floating-point centres with proved
   aggregate error bounds, including cancellation, gradual underflow and
   overflow failure, with exact independent value oracles.
2. FortSym: one definition emitted as primal, JVP, VJP and enclosure leaves,
   with independent value and derivative oracles and separately timed paths.

`scripts/benchmark.sh` sweeps the Fokker-Planck laboratory (`benchmark_fp`) and
the general damped-transport case over resolution and records requested and achieved
radius, solver, certificate and acceptance costs and state bytes, with
correctness validation outside the timed sections. The
[transport certificate](general-transport.md) uses arbitrary
represented-source residuals and the continuous inverse bound, including
implicit tangents, cell bands and goal intervals. Interval reconstruction
dominates its cost. Paired interval sine and cosine in FortNum, paired emission
in FortSym and a cached Fourier basis share this work across state and tangent
bands, and cache setup and owned bytes are reported with the cold and warm
pipeline times.
Strict exponential and reduction costs are profiled before optimization. Options
at the owning library are batched range-reduced evaluation, proved
approximation and rounding remainders, validated tables and controlled reduction
trees. A GPU schedule needs its own reduction and rounding theorem and hardware
measurements, since CPU speedups do not establish GPU support.

## Profiling

The application records a hierarchical time ledger: residual (spatial
transport, velocity transport, collisions, fields, reactions, boundaries),
JVP/VJP, preconditioner, Krylov, communication and reductions, certificate,
adaptive indicators and controller, state transfer, microprovider, surrogate and
UQ sampling, I/O. Memory is attributed as

\[
M_{\rm state}+M_{\rm residual}+M_{\rm Krylov}+M_{\rm geometry}
+M_{\rm preconditioner}+M_{\rm scratch}.
\]

External profiling escalates from the internal ledger to compiler
vectorization reports, perf and Nsight Systems, then counters and Nsight
Compute, then assembly, PTX and SASS of the top kernels.

## Kernel execution

- **CPU.** Caller-owned or fixed scratch, contiguous arrays, specialized common
  orders with a generic fallback, explicit small contractions, SIMD tiles,
  precomputed invariants when reuse beats traffic, no polymorphic dispatch in
  inner loops. Fortran array syntax that creates hidden temporaries is avoided.
  FortSym may emit several CSE and unrolling candidates because minimum FLOPs
  can raise register pressure.
- **Tensor and spline bases.** Span-local basis evaluation, precomputed 1D
  tables, sum factorization, partial assembly, many-RHS batching. No stored 3D
  basis matrix or global sparse operator where 1D factors and geometry
  coefficients suffice. Geometry is recomputed or stored by a roofline decision.
- **Fourier and angular.** Exact Fourier multipliers for derivatives.
  Nonlinear products switch between direct convolution and pseudospectral FFT
  at a measured crossover. Spherical-harmonic couplings use sparse Gaunt graphs
  or transforms and store only allowed coefficients.
- **Collisions.** Rosenbluth and radial operators that depend only on species,
  grid and \(\ell\) are factored once and reused over spatial and mode
  right-hand sides. Banded batched solves are benchmarked before generic sparse
  solvers. Moment and conservation reductions are fused only when this reduces
  traffic without register spill.
- **Reactions, fronts, radiation.** Sparse reaction graphs, batched generated
  rates and derivatives, reused local factorizations, cost per accepted macro
  step. Radiation diffusion and moment blocks reuse the generic tensor and
  sparse solvers. Shock and AMR workloads report cell-update throughput with refinement
  overhead and conserved-flux error. Photon Monte Carlo reports efficiency with
  its variance target.
- **Rarefied and MD.** DSMC and MCC track collision search, accepted events,
  migration and statistical efficiency. N-body references use pairwise, tree,
  mesh or tiled algorithms and never store the interaction matrix by default.
- **Particles.** SoA or AoSoA storage in large batches. PIC accounts for
  sorting, deposition contention, charge-conserving current, gather locality
  and migration buffers. PIF uses tiled particle-mode map/reduce, and direct
  \(N_pN_k\) is compared with NUFFT at real sizes. Blobs and remapping must pay
  for their reconstruction by lower particle count, noise or error. Monte Carlo
  reports statistical efficiency.
- **GPU.** State stays on device. HBM throughput, registers, spills,
  occupancy, achieved compute, launches, synchronizations and transfer volume
  are measured, and occupancy is never optimized in isolation. Shared memory
  and fusion are used only when measured reuse pays. CUDA Graphs or persistent
  kernels reduce launch overhead once the graph is stable, and asynchronous
  staged loads overlap data movement with compute.
- **Distributed.** Configuration-space decomposition with complete local
  velocity state. Halo exchange overlaps local collision and reaction work.
  Collectives are fused or pipelined. NUMA placement, first touch, binding and
  huge pages matter at production scale.

## Solver cost

Steady cost scales as

\[
T\sim N_{\rm Newton}N_{\rm Krylov}T_{\rm JVP}
\]

plus preconditioning and field work, so solver and preconditioner quality
outweigh small kernel speedups. Reduced physics enters the preconditioner,

\[
P_{\rm FK}^{-1}
\approx
\text{DK/GK transport}
+
\text{local collisions}
+
\text{reduced field solve},
\]

without changing the full-kinetic (FK) residual. Krylov memory is budgeted, and
GMRES restart dimensions that multiply a large kinetic state beyond memory are
excluded.

The candidate path may use lower precision, tensor cores or approximate
factors when convergence and the final strict residual hold. Certification
arithmetic follows its own rounding theorem. A faster low-precision
preconditioner that adds iterations is not a gain.

Derivative cost is tracked as

\[
T_{\rm JVP}/T_{\rm primal},\qquad
T_{\rm VJP}/T_{\rm primal}
\]

with derivative scratch and state overhead. Batched JVPs share primal data.
VJPs recompute cheap tile-local intermediates instead of keeping large tapes.
Optimization workloads schedule primal and adjoint together.

## I/O

Routine diagnostics reduce in situ. Full 6D distributions are deliberate
checkpoints. Chunk layouts follow the state tiles, writes are large, buffered
and asynchronous, and reconstructible caches are not checkpointed unless
restart time justifies it.

## Upstream ownership

A dependency that matters in the profile is optimized in its owning library:

| Library | Owns |
|---|---|
| FortFEM | tensor and matrix-free spatial actions |
| FortNum | FFT, special functions, banded and verified numerics |
| FortSparse | sparse, factorization and preconditioner kernels |
| FortSym | generated algebra and schedules |
| FortAD | derivative transformations |
| FortIO | I/O throughput |
| MILCA | state layout, physics composition, global scheduling |

Generic AMR, shock-capturing, DSMC/MD, radiation-transport and sparse reaction
kernels move to their owning library once their reusable interface is
demonstrated, with a focused reproducer and a recheck of the original MILCA
case.

## Benchmark tiers

1. fast sentinels: seconds, allocation, vectorization and gross regressions,
2. dedicated audits: pinned hardware, realistic operators and solves,
3. science benchmarks: physical device cases at their certificate target.
