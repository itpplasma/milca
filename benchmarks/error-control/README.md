# Error-control measurements

Fixed-input CPU drivers for the policy in
[error-control-strategy.md](../../docs/error-control-strategy.md). For each
solver path they measure claim strength, error-bar width and cost (solve,
estimator and certificate time) on unchanged mathematical inputs. Rendering is
excluded from the timings.

## Drivers and inputs

- `benchmark_error_continuum`, `benchmark_error_quantum` and
  `benchmark_error_microscopic`: the solver paths, including standalone Poisson
  and the streaming comparison, with the Q1 and Q7 stages instrumented.
- `benchmark_error_modes`: five claim tiers on identical frozen Q0 candidates
  with 125 and 343 modes. Audit and workhorse order alternate between trials.
- `inputs/`: namelists of the existing benchmark apps (Fermi, FP, slab,
  streaming, streaming comparison, transport). They use other times,
  temperatures and goals than the dedicated drivers, so their widths need not
  match. The transport goal and derivative targets fail on the coarse
  affine-source fixture.

## Reference and timing boundaries

The reference for the D/S/A radii and efficiency indices is a binary128
diagonal-exponential solution at three step sizes and seven fractions of the
interval. Containment and the error budget hold there, but the target
efficiency index of about 10 fails near the right endpoint of the interval.
On large fixtures the true error is unknown and is not replaced by the strict
radius.

- Q1 initialization splits into eigensolve/candidate, residual/orthogonality
  and reconstruction diagnostics.
- Q7 timers separate low-rule work (including the low outer inversion-node
  table), inner low-rule work at high nodes and the outward tail evaluation.
  The final inversion query, including the candidate observable and indicator
  propagation, counts as estimation. Probe overhead is not subtracted. A
  strict tail does not certify the full Q7 response.
- Paired-difference rows subtract separately measured candidate work.
  Embedded Runge-Kutta E indicators are paid for by the candidate, so their
  query overhead is not a standalone RK defect cost.
- The FP benchmark app evaluates the checker a second time for acceptance,
  which is reported separately. Reusing the check requires immutable data or a
  checked identity key, because the FP state has public mutable fields.

## Claim scope

- Q0 D/S radii enclose the finite supplied Hamiltonian, not the spatial
  continuum or assembly and model uncertainty.
- A uses epsilon_b = 5 % with a separately checked omission allowance and
  accepts at 1.05 times the displayed radius.
- P uses 24 samples, delta = 0.05, seed 27182 and an ideal iid coordinate law
  with a Threefry realization. It bounds one residual norm only, and its
  widths are far too large for the stated scale.
- E quantities cannot accept a certificate.
- H1 intervals retain batch-means and mixing assumptions.

The independent oracles in the tests cover the generated allowance
value/JVP/VJP, binary128 D/S containment, A's true-error ratio and failed
epsilon gate, and sampled norm coverage.

## Reproduction

Run the drivers sequentially without competing builds or tests. They are build
targets, not CTest performance gates.

```sh
cmake --preset cpu -DCMAKE_Fortran_COMPILER=gfortran -DMILCA_FORTSYM_BUILD=$fortsym_build
cmake --build build -j 10
ctest --preset cpu -j 8
build/benchmark_error_continuum > continuum.csv
build/benchmark_error_quantum > quantum.csv
build/benchmark_error_microscopic > microscopic.csv
build/benchmark_error_modes > modes.csv
```
