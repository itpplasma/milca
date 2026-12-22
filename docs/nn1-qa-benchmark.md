# NN1 mapped 3D: precise-QA vacuum benchmark

Program `test/test_nonnested_qa.f90`, data recipe and checks in `benchmarks/nn1_qa/`.
Solver: [nn1-mapped-3d.md](nn1-mapped-3d.md).

## Sources

- Boundary: `tests/test_files/input.LandremanPaul2021_QA` of simsopt
  (https://github.com/hiddenSymmetries/simsopt, release v1.11.1, MIT), a VMEC
  input with nfp 2 and 61 `RBC/ZBS` modes, m <= 5, |n| <= 5. Surface of
  Landreman and Paul, PRL 128, 035001 (2022), arXiv:2108.03711.
- Coils: `examples/1_Simple/inputs/biot_savart_opt.json` of the same release,
  16 coils (4 base Fourier curves of order 5, nfp 2, stellarator symmetry) at
  1e5 A each, written by `examples/2_Intermediate/stage_two_optimization.py` for
  this boundary. They are a stage-2 fit, not the coils of the PRL. `qa_data.py`
  converts both files to `qa_boundary.dat` and `qa_coils.dat` (192-point
  polygons).

## Oracle

Biot-Savart of the polygonal filaments gives `B` and the vector potential `A`
exactly per segment. The net flux is `F = mu0 I/(2 pi) = -0.32 T m`. The prescribed Neumann
data are the tangential traces of `A`, and the interior field is compared with
`B`. The published surface is not an exact vacuum surface of these coils, which
does not matter: the coil field is an exact vacuum field inside any surface that
excludes the coils.

## Wall map

The published boundary is represented exactly as the image of a disk (centre
R = 1, radius 0.2). With `z = ((R-1) + iZ)/0.2` and `w = z^m exp(-i nfp n phi)`,

    R = sum (RBC - b (1-|z|^2) m ZBS) Re w,   Z = sum (ZBS - b (1-|z|^2) m RBC) Im w.

For `b = 0` this is the harmonic polynomial extension of the VMEC
parametrisation, which folds at phi = 0, theta = pi (Jacobian
determinant down to -0.0085 at the inboard dent). The b term vanishes on the boundary and
rotates the interior normal derivative. `b = 0.1` gives a determinant in [0.0071, 0.0962]
(`qa_check.py`). An arclength reparametrisation also removes the fold but needs
more than 16 toroidal harmonics. The map degree in phi is 10.

## Acceptance rule

E = ||B_h - B||_L2 / ||B - F/R e_phi||_L2 over the mapped domain.

1. div B <= 1e-12 and FGMRES residual <= 1e-9 (hard stops).
2. Mode ladder at nr = 4: E(N = 12) <= 0.5 E(4) and |E(12) - E(10)| <= 0.2 E(10).
3. h ladder at N = 10, nr = 2, 4, 8, 16: observed order >= 1.2 for every pair and
   E(nr = 16) <= 0.05. The target order 2 is reported, not gated.

On coarse radial grids (nr <= 4) the spatial error dominates, so the mode
ladder there shows little gain and the observed order is pre-asymptotic. At
fixed low N, mode truncation caps the observed spatial order. Meeting the FGMRES residual check at
nr = 16 needs a solve tolerance of 1e-14, and 1e-15 stagnates.
