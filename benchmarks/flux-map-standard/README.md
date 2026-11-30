# Flux map on standard fixed-boundary decks

Solves of the 3D flux map ([docs/flux-map.md](../../docs/flux-map.md), "Section
meshes by harmonic maps") on public decks with the rotational transform
prescribed, compared with VMEC++.

## Inputs

Each deck is the public deck with only MPOL, NTOR and NITER changed. The
boundary coefficients are those of the linked source. `make_reference.py`
writes `input.<name>-iota` (transform prescribed from the VMEC++ state of the
deck as given) and the VMEC++ reference to `<case>/reference/` under
`MILCA_DATA_DIR`.

| case | deck (fixed commit) | content |
|---|---|---|
| `qa` | Landreman–Paul QA, [`input.LandremanPaul2021_QA` of SIMSOPT](https://github.com/hiddenSymmetries/simsopt/blob/424bc3756dbf443916a7f41ea417cc3ea0431430/tests/test_files/input.LandremanPaul2021_QA) (MIT) | vacuum, NFP 2, weak shear |
| `qh` | [`input.nfp4_QH_warm_start` of vmecpp](https://github.com/proximafusion/vmecpp/blob/994ead823a77d6bdecc381a81a378bdd53567f5d/examples/data/input.nfp4_QH_warm_start) (MIT) | vacuum, NFP 4 |
| `cth` | [`input.cth_like_fixed_bdy` of vmecpp](https://github.com/proximafusion/vmecpp/blob/994ead823a77d6bdecc381a81a378bdd53567f5d/examples/data/input.cth_like_fixed_bdy) (MIT) | pressure, current, strong shear, NFP 5 |
| `li383` | [`input.li383_low_res` of vmecpp](https://github.com/proximafusion/vmecpp/blob/994ead823a77d6bdecc381a81a378bdd53567f5d/src/vmecpp/cpp/vmecpp/test_data/input.li383_low_res) (MIT) | NCSX-like, pressure, current, NFP 3 |

## Comparison quantities

The reference holds the magnetic axis, the surfaces s = 0.25, 0.5, 1 with
|B|, and `summary.json`. `../label-qa/compare.py` compares axis, surfaces and
|B| as defined in [label-qa](../label-qa/README.md). The driver also reports
per stage:

- the mesh: wall samples, harmonic-map residual, wall distance, area error,
  certified Jacobian ratio, range of ∇φ·(∇x×∇y) over the quadrature points,
  winding of the wall angle, jump of B²/2 at the block interfaces,
- the solve: Newton steps, energy, number of negative Hessian eigenvalues,
- the force balance J×B − ∇p with J = ∇×B_h, relative to |∇(B²/2)| and
  |∇p|, over the volume, over s > 0.1 and per band of s.

Outputs are `axis.txt`, `surface_s*.txt`, `current.txt` (circulation of B
along flux surfaces, the enclosed toroidal current) and `summary.json`.

## Commands

A stage is `degree:cells:planes[:radial]`. The central block has `cells`
cells in each direction. Each outer block has `cells` along the wall and
`radial` across it (default `cells`). Each stage starts from the previous
solution. The standard stages are `2:2:9,3:4:21,4:6:21`, the finer 17-plane
configuration is `2:2:9,3:4:17,5:8:17:4`.

```sh
cmake --build build --target test_flux_map_qa
OMP_NUM_THREADS=8 build/test_flux_map_qa benchmarks/flux-map-standard/li383/input.li383-iota OUT 2:2:9,2:4:13
python benchmarks/label-qa/compare.py OUT "$MILCA_DATA_DIR/benchmarks/flux-map-standard/li383/reference"
```

`MILCA_FM3_VMEC=<wout>` prints the force balance of the VMEC state first, on
the same measure and without a mesh. The stages argument `vmec` stops after it:

```sh
MILCA_FM3_VMEC="$MILCA_DATA_DIR/benchmarks/flux-map-standard/li383/work/wout_li383_iota.nc" \
  build/test_flux_map_qa benchmarks/flux-map-standard/li383/input.li383-iota OUT vmec
```

The harmonic-disc boundary angles follow the poloidal sample spacing of the
deck by default. This fixes the poloidal angle origin across the toroidal
planes, so resampling the wall adds no toroidal harmonics.

| variable | effect |
|---|---|
| `MILCA_FM3_SAMPLE_ANGLE=0` | wall placed by arc length |
| `MILCA_FM3_GRADING=c` | curvature grading of the section meshes for c > 0, arc length for 0 |
| `MILCA_FM3_PSCALE` | pressure factor |
| `MILCA_FM3_FREE_AREA` | no area correction of the mesh wall |
| `MILCA_FM3_CORE` | core fraction of the disc O-grid |
| `MILCA_FM3_HESSIAN=prefix` | writes the Hessian of W (CSR) and the state to `prefix_<cells>_<degree>_<planes>.bin` |
| `MILCA_FM3_BANDS` | bands of s of the VMEC report |

## Independent checks

`checks/` holds `desc_axis.py` (axis from DESC), `vmec_iota_scale.py` (VMEC++
with a scaled transform), `hessian_toroidal_content.py` (lowest Hessian modes
and their toroidal harmonics), `harmonic_map_check.py` (the harmonic map in
numpy, independent of the Fortran code), and `desc_reference.py` and
`gvec_reference.py` (DESC 0.17.4 and GVEC 1.5.0 references of a
prescribed-iota deck as a resolution ladder, written through `refio.py` in the
layout of `make_reference.py`).
