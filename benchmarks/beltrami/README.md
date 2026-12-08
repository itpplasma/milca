# Synthetic Taylor/SPEC comparison

A single fixed-boundary plasma volume with zero pressure, mu = 1.1, toroidal
flux 1, R0 = 6 and minor radius 1, solved as a Beltrami field by the FEEC
non-nested solver and by SPEC. `axis.sp` is axisymmetric. `helical.sp` has
nfp = 2 and

    R = 6 + cos(theta) + 0.1 cos(theta - 2 phi),
    Z =     sin(theta) - 0.1 sin(theta - 2 phi).

The FEEC map is the corresponding affine deformation of each reference
section. The magnetic 2-form is pushed forward with its contravariant Piola
map. The solve assumes no nested magnetic surfaces.

## Reference code

SPEC (github.com/PrincetonUniversity/SPEC at
b23a2408fc3f1dfbc14896e16d73a57f7d1d9e88), unmodified. GCC 16 needs
`-std=legacy` for its FORMAT descriptors. Each SPEC run uses one OpenMP thread.
The Python tools only run SPEC, extract its native grid and reduce sample
arrays. All FEEC solves, field evaluations and residuals are Fortran.

## Resolutions and samples

- SPEC ladder: `(Mpol, Lrad) = (4,8), (6,10), (8,12)`, Ntor = 0 for the
  axisymmetric case and Ntor = Mpol/2 for the helical case, Ndiscrete = 12/8/6
  (SPEC `src/preset.f90:1292`).
- FEEC ladder: P2 meshes with 2/4/8 radial rings, and for the helical case
  toroidal modes n = 0:2, 0:4 and 0:6 at four rings.
- Diagnostic grid: 192 poloidal and 96 toroidal points (one toroidal point for
  the axisymmetric case), radial indices 3/7/11 (r = 3/16, 7/16, 11/16), fixed
  across resolutions and away from FEEC facets (checked before assembly).
  This gives 24 axisymmetric and 192 helical sample points.
- `extract_spec_grid.py` multiplies the native grid's B^phi by R to obtain the
  physical B_phi (SPEC `src/sphdf5.f90:662-666`).

## Comparison quantities

- Component errors of B, each normalised by the RMS of the full vector, so
  that nearly zero components stay meaningful.
- The error of |B|.
- The sampled element-curl residual, by finite differences wholly inside each
  selected element, without facet jumps. SPEC's `Lcheck=1` residual uses
  curvilinear component norms and is not comparable to it.

`analyze.py` reports reference, mesh and mode refinement differences
separately. They are observed uncertainty diagnostics, not error bounds, and
do not establish P3 convergence on general geometry. The P2/P3 manufactured and
Lundquist order tests use an exact affine square section, specified in
[the closure contract](../../docs/equilibrium-beltrami.md).

## Reproduction

From the MILCA checkout, with `spec` the SPEC source and `out` an output
directory:

```sh
cmake -S "$spec" -B "$out/spec-build" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_FLAGS=-std=legacy
cmake --build "$out/spec-build" --target xspec -j 2
python3 benchmarks/beltrami/run_spec.py \
  "$out/spec-build/build/bin/xspec" "$out/spec-ladder"
cmake --preset cpu -B "$out/build" -DMILCA_BUILD_EXTRAS=OFF \
  -DMILCA_BELTRAMI_SPEC_SAMPLES="$out/spec-ladder"
cmake --build "$out/build" --target test_nonnested_beltrami_vs_spec \
  test_nonnested_beltrami test_nonnested_beltrami_pairing -j 4
ctest --test-dir "$out/build" -j 4 --output-on-failure \
  -R '^nonnested_beltrami_'
python3 benchmarks/beltrami/analyze.py "$out/spec-ladder"
```
