# Tooling and kernel policy

## Stack

| Responsibility | Library or tool |
|---|---|
| Plasma application/model composition | MILCA, modern Fortran |
| Symbolic local mathematics | FortSym |
| Spatial FE/FEEC/IGA/DG/FCI/BEM mathematics | FortFEM |
| Generic shock/front FV/AMR, rarefied/DSMC/MD or radiation-transport primitives | existing generic library where suitable, otherwise a new upstream library once a concrete reusable implementation is required |
| Generic numerics and rigorous arithmetic | FortNum |
| Generic optimizers | FortOpt |
| Sparse algebra/factors | FortSparse |
| Independent/source AD tooling | FortAD |
| Scientific I/O and NetCDF-4/HDF5 subset | FortIO |
| Experimental reconstruction/inference | TIAGO (external consumer) |
| Plotting | FortPlot |
| Low-dimensional labeled analysis arrays | FortArray |
| Nonlinear/linear solver orchestration | PETSc initially, replaceable |
| Build/test | CMake/Ninja/CTest |
| Development feedback | Fo |
| Accelerator leaves | native CUDA behind thin C ABI |
| Optional formal theorem/checker layer | Lean |

The scientific executable and certifier need no Python runtime, generator,
plotting or postprocessing layer. Optional Python (notebook, web server) and
TypeScript (browser UI) sit above the Fortran-owned configuration/schema and
result contract. External Python tools may serve as comparison oracles.

## FortSym as source of project-owned leaves

Project-owned scalar/tensor numerical formulas are retained symbolically and
emitted by FortSym:

- primal local physics;
- JVP/VJP leaves;
- strict/reference arithmetic;
- CUDA leaves;
- interval/enclosure leaves where supported;
- generated constants and small contractions.

Handwritten Fortran owns state, schedules, solver composition, memory,
communication, I/O and calls to generic libraries. New numerical formulas do
not go into orchestration glue to bypass generation. Generated code is never
edited by hand. The generator, assumptions, target, dependency revision and an
independent behavioural oracle are retained.

BLAS, PETSc, FortNum, FortFEM and other generic algorithms are not rewritten
in FortSym. Missing generic capabilities belong upstream. Conservative
finite-volume/AMR, DSMC/MD or radiation-transport infrastructure lives in the
generic library that emerges from real reusable consumers, not in FortFEM by
default.

## Three layers of generated execution

1. **symbolic mathematical IR**: expressions, tensors, exact derivatives and
   identities;
2. **indexed operator IR**: map/reduce, gather/scatter, sparse interaction and
   tensor contraction structure;
3. **schedule**: tiling, SIMD/warp mapping, shared-memory staging, fusion,
   batching and data layout.

A GPU tile change does not change the mathematical definition. For

\[
y_i=\sum_jF(x_i,y_j,p),
\]

the indexed form is authoritative and the \(i,j\) matrix is virtual. CPU/CUDA
schedules consume tiles and reduce them in fast memory.

Ahead-of-time specialization comes first: generate a bounded family of
schedules/orders, benchmark on the target hardware and select the measured
winner. Runtime JIT is not required.

## Derivatives

Every continuous production operator provides primal/JVP/VJP from one
mathematical definition. HVP is added when a consumer exists.

FortAD is an independent source-transformation oracle/fallback. Finite
differences, complex step and analytical identities remain independent
checks. LLVM/Enzyme is optional and never a required production dependency.

Implicit operations are differentiated mathematically:

\[
R_U\,dU=-R_\theta\,d\theta,
\qquad
R_U^\dagger\lambda=Q_U^\dagger.
\]

Newton/Krylov iterations are not taped when the implicit derivative exists.
Reverse kernels recompute cheap tile-local intermediates instead of keeping a
global AD tape.

## Rigorous arithmetic and Lean

The rigorous production path is Fortran/FortNum verified arithmetic.
Workhorse evaluation uses ordinary centers with proved aggregate arithmetic
and approximation remainders where supported. Strict interval/ball evaluation
is the reference and fallback. Both require conservative containment under
their execution assumptions, not exact or last-bit-tight endpoints. A
certificate may be mathematically rigorous without Lean.

Lean is an optional final checker for reusable theorems and high-assurance
results. Ordinary solver builds and early continuous-certification milestones
do not depend on it.

Strict certifier compilation allows no unsafe reassociation or unaccounted
contraction. Fast candidate builds may use other flags because their results
are untrusted until checked.

Each fast certified primitive declares supported domains, schedule, rounding
mode, contraction/reassociation, subnormal handling and overflow disposition.
Ordinary libm accuracy or an empirical percentage inflation is not a proof.
Unsupported domains fall back or return explicit certification failure. The
arithmetic budget is checked after stability/adjoint amplification. Precision
can rise without changing the mathematical model or output claim.

Order of work: native FortNum reduction and FortSym generated
primal/derivative/enclosure fixtures with independent oracles and raw timing
samples come before schedule optimisation. Existing interfaces are used
rather than a universal ball compiler. Flux/reconstruction support enters
FortFEM only when the forced-FP certificate is its concrete consumer.

## FortFEM boundary

FortFEM owns generic mapped spaces, tensor B-splines/NURBS, FEEC, DG/HDG,
traces, mortars, FCI and boundary operators. MILCA supplies plasma
constitutive laws and model composition.

Production hot paths get generic matrix-free/sum-factorized/many-RHS actions
upstream when needed. Assembled sparse paths remain small reference,
coarse-solver and debugging/certification tools. Generic FortFEM kernels are
not forked or copied into MILCA.

## Particle-runtime boundary

PIC/PIF/blobs start as MILCA representation implementations so that the
abstraction is discovered from real physics cases. Generic primitives may
later move upstream:

- AoSoA particle storage;
- deterministic/QMC initialization;
- sorting/binning;
- migration;
- deposition/gather;
- particle-in-basis/NUFFT primitives;
- blob/remapping infrastructure;
- wall-intersection acceleration.

A separate particle package waits until several independent consumers need
the same contracts.

## CUDA boundary

The CPU path remains an executable reference. Native acceleration is

\[
{\rm Fortran}
\rightarrow
{\rm ISO\_C\_BINDING}
\rightarrow
{\rm thin\ extern\ C\ wrapper}
\rightarrow
{\rm generated\ CUDA/library}.
\]

P1i to P1k keep their state on the device from the first rung, and elsewhere
GPU code is added only for a measured hot path. CUDA-specific types do not
enter plasma physics modules. The interface
declares layout, dimensions, precision, ownership, residency, stream ordering
and error status. Candidate state stays on device across operator calls. cuFFT/cuBLAS/cuSPARSE, CUDA graphs,
asynchronous copies and CUDA-aware MPI are implementation tools, not
architectural requirements.

## PETSc boundary

PETSc may own SNES/KSP/PC/TS orchestration. MILCA owns

\[
R(U),\qquad Jv,\qquad J^\dagger v,\qquad P^{-1}v,\qquad U.
\]

Physics arrays and model definitions do not depend on PETSc internals, so a
bespoke solver can replace it.

## Build and verification

CMake/Ninja builds mixed Fortran/CUDA and CTest defines the registered tests.
Fo gives focused/resident development feedback without redefining the
scientific test contract.

The `cpu` and runtime-checked `debug` presets run the numerical gates without
Lean. The `formal` preset also checks the retained theorem package and the
Fortran-produced rational certificate. This changes dependency selection, not
the claimed strength of a numerical result.

## Sparse direct solves

All sparse factorizations use FortSparse's native CPU backend. SuperLU,
UMFPACK and MUMPS are disabled, and these solves need no MPI runtime. BLAS and
LAPACK come from FortNum, AMD ordering is a numerical dependency and METIS
nested dissection is optional. SPD, symmetric indefinite and general systems
keep their mathematical symmetry contracts. A factorization failure is
reported through the ordinary solver status. The `cpu` and `debug` presets
select this configuration, and the `native-sparse` test preset runs the
affected direct-solve and derivative regressions. FortFEM and FortSparse
revisions are pinned in `CMakeLists.txt` and recorded in result provenance.

Orderings and pivoting per system:

| System | Factorization | Ordering |
|---|---|---|
| unstructured reduced Jacobian, scalar Hessian | native | AMD |
| general reduced Jacobian | native LU, pivot threshold `0.1` | structural matching, then AMD on the matched graph |
| nonnested coupled reduced Jacobian | native unsymmetric LU, pivot threshold `0.1` | METIS ND on the original graph when available and no host payload cap or LOW policy is set, otherwise bounded AMD with structural matching |
| free-boundary KKT | native pivoted LU (native LDLT misses their runtime budget) | |
| symmetric variational Hessians, Ampere real SPD form | symmetric native factor of one canonical triangle | |

Matching only changes elimination choices. The equations, derivative checks
and nonlinear residual gates are unchanged. METIS's opaque ordering workspace
cannot satisfy a strict host payload cap. Ordering availability does not
certify that a matrix class or memory policy supports that ordering.

The symmetric factors require exact symmetry. After accumulation FortSparse
checks full canonical structure and a maximum discrepancy

\[
\max_{ij}|A_{ij}-A_{ji}| \le 10^{-12}\max_{ij}|A_{ij}|,
\]

rejects larger discrepancies before mutation and keeps one canonical
triangle. This is an assembly-roundoff policy, not a relaxed factorization
check. Factor/solve reports keep the maximum entry correction where
available. Derivative, original-operator and nonlinear residual checks are
unchanged, and Ampere residual checks use the original complex operator.
These equilibrium solves claim no rigorous continuous enclosure.

## Generated operator tests

Every generated/operator family keeps:

- an independent behaviour test;
- derivative pairing/directional tests;
- a strict/reference comparison;
- a performance case when hot;
- a certificate test where a rigorous path exists.

Regeneration equality is provenance evidence, not an independent correctness
test.

## Upstream repairs

A generic defect in a controlled dependency, found by profiling or a
correctness check, is repaired upstream:

1. keep a minimal consumer reproducer;
2. identify the owning library;
3. add the generic upstream test;
4. implement the smallest complete fix upstream;
5. verify and promote it under that repository's policy;
6. pin and recheck MILCA.

Permanent downstream workarounds and duplicated optimized kernels are not
kept.

## libneo boundary

MILCA uses libneo behind a narrow adapter/canonical-data boundary so that
historical module structure, global state and compiler-specific details do
not become MILCA architecture. The boundary is for replaceability and
containment. libneo itself is improved upstream.

The first production use of each libneo capability is an upstream hardening
gate. The exercised path is audited, and generic issues are fixed in libneo:

- convention/sign/unit and interpolation defects;
- global state that blocks reentrancy, threading, differentiability or
  independent checking;
- clean generic spatial derivatives/JVPs when several consumers need them;
- accuracy/residual/interpolation diagnostics and reusable error/enclosure
  support when the mathematics belongs to the imported representation;
- simple value-only compatibility for old consumers where practical;
- analytic/manufactured/cross-code oracles before historical behaviour is
  replaced.

Historical field implementations are not forced into one large interface.
Optional capability-specific derivative or enclosure interfaces are added
only for concrete consumers. If an old evaluator cannot be made
differentiable or rigorous at proportionate cost, libneo parses and
normalizes the external data and MILCA reconstructs a canonical basis/FEM/
spline representation, which it then differentiates and certifies. The old
evaluator is not copied into MILCA.

Split of responsibilities:

- libneo: generic file/convention transforms, reusable field/geometry
  evaluation, generic spatial derivatives and representation-level error
  diagnostics/enclosures;
- MILCA: physical-model residuals, implicit equilibrium/steady-state tangents
  and adjoints, validated solution existence/error and physical model error;
- TIAGO: diagnostic likelihood/posterior UQ.

SIMPLE, MEPHIT, NEO-2, TIAGO and other libneo consumers stay compatible and
gain the corrected generic behaviour when they update their pin.

## Configuration and user-facing contract

Fortran owns the typed configuration model, compatibility checks, defaults
and automatic numerical choices. Fortran namelist is the canonical editable
text format. Both the user's literal namelist and a fully resolved namelist
with all defaults and automatic choices are kept. Machine-readable schema
information is generated from the same definitions, not maintained as a
second Python/JavaScript schema.

The CLI is the reference operator interface and grows small orthogonal
commands such as validate, resolve, run, inspect, extract-input and doctor as
consumers appear. A browser UI may synchronize generated forms with a raw
namelist editor, submit jobs through local scheduler adapters and display
results/certificates. It acquires no independent scientific semantics.
Scheduler/resource configuration stays outside the physics namelist.

## Scientific result format

Production output uses NetCDF-4 semantics on the HDF5 subset supported by
FortIO, without HDF5 features that NetCDF tooling cannot read. Named
dimensions, coordinate variables, units and descriptive attributes are
preferred.

Every result embeds the literal input namelist, the fully resolved namelist,
MILCA/dependency revisions and build configuration, compiler
identity/version/flags and strict-vs-fast mode, hardware/runtime information,
and normalized metadata/hashes for external inputs. Large external
equilibria/databases are referenced by content hash plus convention/provenance
metadata. The effective MILCA configuration is always recoverable from the
result.

## Compiler portability

[ffc](https://github.com/lazy-fortran/ffc) is the default, also of the preset `cpu`. The preset
`gfortran` and CI check results and tests with an independent compiler.
Production runs take the faster of the two for the program in question. A wrong
result or a slow loop of ffc is reported and repaired in ffc, fortback, fortfront
or fortrt, not worked around here.

Supported production compilers are ffc, GNU gfortran, Intel LLVM ifx, NVIDIA
nvfortran and LLVM Flang. CMake selects or probes family-specific
warning/optimization/strict-FP flags. GNU-only flags are never global project
policy. Fast candidate and strict/reference/certifier targets may use
different flags.

Support for a compiler means the relevant tests compile and run with it.
FetchContent serves development. Release/offline cluster builds of a pinned
release need no outbound network access.

## Reproducibility

Results record exact source/generator/dependency revisions, compiler and
flags, hardware/driver, mathematical model, normalization and external-data
hashes. Fast and strict builds are separate named configurations. Result-file
provenance is the primary run record. Generated images, animations, run
products and large performance datasets are regenerated and stay out of
source history.
