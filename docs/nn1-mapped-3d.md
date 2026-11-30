# NN1 on a phi-dependent domain (mapped 3D)

Module `milca_nonnested_mapped` (`src/mhd/nonnested_mapped.f90`), tests
`test/test_nonnested_mapped.f90`. NN1 is described in
[equilibrium-nonnested.md](equilibrium-nonnested.md).

## Purpose

NN1 solves the vacuum field `B = F grad(phi) + curl A` on an axisymmetric
reference domain with a meridian FEEC complex times a Fourier basis in `phi`.
The mapped variant lets the physical domain depend on `phi`, for example a
rotating ellipse, without changing the complex.

## Map

The physical point is `x = F(xi)` with reference `xi = (R, Z, phi)`. The map
keeps `phi` and displaces only `(R, Z)`:

    (R, Z)_phys = (R, Z)_ref + d(R, Z, phi).

`nn_map_t` stores `d` as Lagrange V0 coefficients times real Fourier blocks in
`phi` (the N1 `q1, q2` representation on the FEEC mesh). `nn_map_build`
interpolates an analytic map. `nn_map_jet` returns `DF` in orthonormal
cylindrical frames and `J = det DF`.

## Pulled-back metric

Magnetic 2-forms transform with the Piola map. The complex on the reference
domain is unchanged, so `div B = 0` holds algebraically for any map. Only the
Hodge (mass) tensor changes:

    K = DF^T DF / J.

`K` enters FortFEM's `meridian_fourier_curl_curl` as a
`meridian_fourier_tensor_t`. The field is `B = curl A` on the reference domain,
and the physical field is `DF B / J`.

## Solve

With the vacuum harmonic `h = F/R e_phi` the discrete problem is

    S A = -C^T M2(K) h,    S = C^T M2(K) C,

with the pulled-back potential `DF^T A + F ln R e_Z` as data (`nn_mapped_data`):
an L2 projection followed by the exact discrete gauge `R A_phi = 0` for `n > 0`
(`A - grad_F lambda`). `S` is singular on the gradient kernel, and the
preconditioner adds `eps M1` on the `n = 0` Nédélec block.

The solver is real FGMRES (FortNum) with a right preconditioner built from the
phi-averaged metric `Kbar`. That operator is diagonal in the Fourier mode `n`,
factored once (`nn_factor_t`) and applied per mode. The preconditioned operator
is spectrally equivalent with ratio `sup K / Kbar`, so the iteration count is
independent of `h` and `N`.

## Mode coupling

`K` is a rational function of the map, so in principle all `n, n'` couple. With
a map of Fourier degree `d` the coupling is dominated by `|n - n'| <= 2d`, and
with `nfp` field periods only `n = n' mod nfp` couples. The `phi` quadrature
needs `nphi >= 2N + 1` for polynomial integrands. The tests use `4N + 4`, which
is not exact for rational `K`, so the quadrature error must be separated from
the discretisation error when a ladder stalls. At small `N` the field order is
limited by mode truncation ([nn1-qa-benchmark.md](nn1-qa-benchmark.md)).
The assembled `M2(K)` is element-dense in modes, with `O((nl(2N+1))^2)`
entries per element.

## Consequences for NN2, NN3 and SPEC/SPECTRE

- The same `K` enters the NN2 mass and transport forms.
- NN3 takes `X` from the N4 shell or from an N1 map.
- In a fixed-boundary rotating-ellipse comparison with SPEC/SPECTRE the
  boundary is the image of the reference disk under the map, and this vacuum
  field is the reference for the vacuum region.

## Verification

Oracle: `B = F grad(phi) + B_v e_Z + sum_{m=1..3} grad(c_m R0 (R/R0)^m cos m phi)`
on the disk `R0 = 3, a = 1`, mapped to a rotating ellipse with semi-axes
1.25 / 0.8 (map degree 2). CTests (`ctest -R nonnested_mapped`):

1. `identity_regression`: the identity map reproduces NN1 to rounding.
2. `ellipse_h_ladder` (`hladder 10 4 8 16`), with the minimum observed order on
   the finest pair set by `MILCA_MAPPED_MIN_ORDER` (default 1.7).
3. `ellipse_mode_ladder` (`modes 2 1 3`).

## Fixed full Cartesian chart operators

`nn_map_set_chart(chart,map)` holds a copy of the `ideal_chart_t` contract
`H(q)`, with `q=(R,Z,phi)`. It is an alternative to the Fourier displacement,
not an admission certificate. At every evaluated point `nn_map_point` returns
the physical Cartesian position and covariant and contravariant Piola matrices
acting on reference orthonormal cylindrical components ordered `(R,phi,Z)`.
This order differs from the left-handed coordinate tuple `q`. For `R>0`,

    D = [H_R, H_phi/R, H_Z],  J = det(D) = -det(dH/dq)/R,
    P1 = D^(-T),  P2 = D/J,
    K1 = J P1^T P1,  K2 = J P2^T P2.

The generated FortFEM Piola implementation provides the inverse and local
mapping arithmetic. `map_metric_t%space=1` selects K1 and the default
`space=2` selects K2 through the phi-dependent tensor API. The cylindrical
chart has D equal to the Cartesian cylindrical rotation, J=1, and both Hodge
tensors equal to the identity. Nonfinite or nonpositive orientation is
rejected, including the provider's singularity guard, and no absolute
determinant repairs a wrongly oriented chart. Positivity at sampled points
does not prove global injectivity, embedding or regularity.

`nn_mapped_cartesian_data` takes physical Cartesian positions and returns
Cartesian potential components from its callback. `nn_mapped_cartesian_error`
uses the same convention for its exact-field callback. `nn_mapped_data` and
`nn_mapped_error` keep physical `(R,Z,phi)` samples and cylindrical components
and reject a full-chart map. The `equilibrium_state` sampling and export
contract is unchanged. Generic chart inversion and a mapped NN2 state are not
provided.

The data entry reuses the V1 projection and discrete gauge, with pullback
`D^T A` and the same reference harmonic compensation. `nn_mapped_solve` then
solves the metric vacuum equation with K2, including its harmonic/cohomology
load. A Piola pushforward of `F/R e_phi` without that solve is only a
transported cohomology representative, not a curl-free vacuum field.

Both error entries use the toroidal mean measure `J R dR dZ dphi/(2*pi)`,
without a full-turn or field-period multiplier. The error is the absolute
physical L2 norm, and the two energies are `mean_integral(|B|^2/(2*mu0))`.
Coordinates are in metres, field components in tesla and potential components
in tesla metres. J, P1 and P2 are dimensionless when H and the reference
lengths share a unit. These errors and quadrature comparisons carry no
rigorous remainder.

Field transforms are linear: tangents use the same P1/P2 and cotangents their
transposes. The modal storage of NN1 scales quadratically with the number of
Fourier blocks. Point mapping adds constant 3-by-3 scratch and no per-point
heap allocation.
