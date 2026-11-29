# Free boundary of the spline-Fourier map

The GVEC mode of `nested_equilibrium` (`discretisation = 'spline_fourier'`)
with `free_boundary` ([docs/spline-fourier-map.md](../../docs/spline-fourier-map.md#free-boundary))
against VMEC++ in free boundary and the triangle mode on the public
free-boundary decks of VMEC++'s test data (github.com/proximafusion/vmecpp at
8ae32bc4387a9af5cfac22de05d5ca175847b127, MIT licence): `input.solovev_free_bdy`
with `mgrid_solovev.nc`, and `input.cth_like_free_bdy` with `mgrid_cth_like.nc`.
The CTH-like deck prescribes the toroidal current; `fb_vmecpp.py --iota-from`
replaces it by the iota of the reference wout in the same directory
(`wout_cth_like_free_bdy.nc`), a degree-7 power series in s (maximum
deviation 6.5e-4), and every code runs that deck (`input.cth_iota`).

| code | runs |
|---|---|
| `sf-L1` ... `sf-L4` | (elements, degree, m, n) = (8, 3, 6, n), (12, 4, 8, n), (16, 4, 10, n), (24, 5, 12, n) |
| `tri-24`, `tri-32`, `tri-48` | the triangle mode with 24, 32, 48 boundary nodes, degree 3 |
| `vmecpp-NS` | VMEC++ free boundary, multigrid to ns NS |

```bash
R=$HOME/runs/fb-sf; mkdir -p $R/cases $R/logs  # decks and mgrid files in cases/, build in build/
sbatch --export=ALL,R=$R -J sf-L2 run.sbatch solovev_free_bdy sf 12 4 8 0
sbatch --export=ALL,R=$R -J vmecpp-201 run.sbatch solovev_free_bdy vmecpp 201 16 0
python fb_compare.py $R/runs/solovev_free_bdy sf-L4   # distances in mm from a reference run
python fb_plot.py $R fb.png
```

Solov'ev deck (aCluster, 8 cores): maximum distance over 64 planes from
`sf-L4`, volume, magnetic axis and enclosed current.

| run | boundary / mm | s = 0.5 / mm | volume / m^3 | R_axis / m | I / A | wall / s |
|---|---:|---:|---:|---:|---:|---:|
| sf-L1 | 2.73 | 2.68 | 128.6608 | 4.09351 | 93990 | 10 |
| sf-L2 | 0.20 | 0.19 | 128.8137 | 4.09597 | 94269 | 30 |
| sf-L3 | 0.089 | 0.088 | 128.8201 | 4.09607 | 94282 | 60 |
| sf-L4 | 0 | 0 | 128.8256 | 4.09615 | 94292 | 110 |
| tri-24 | | | 128.4934 | 4.09096 | 93653 | 15 |
| tri-32 | | | 128.5867 | 4.09237 | | 20 |
| tri-48 | | | 128.7424 | 4.09485 | | 46 |
| VMEC++ ns 101, mpol 12 | 1.10 | 0.91 | 128.7881 | 4.09538 | 94272 | 5 |
| VMEC++ ns 201, mpol 16 | 0.71 | 0.57 | 128.8022 | 4.09572 | 94275 | 10 |
| VMEC++ ns 401, mpol 16 | 0.73 | 0.58 | 128.8018 | 4.09576 | 94272 | 11 |

- Moving the source surface from alpha = 0.6 to 0.45 moves the L3 boundary
  by 0.046 mm and the s = 0.5 surface by 0.007 mm.
- `mgrid_degree = 1` (bilinear field) instead of 5 moves the L3 boundary by
  0.41 mm.
- The triangle mode approaches the GVEC mode with its mesh (axis 5.2, 3.8,
  1.3 mm off at 24, 32, 48 nodes). VMEC++ is converged in ns and stays 0.7 mm
  away; the cause is open.

CTH-like deck: GVEC mode L1 (8 elements, degree 3, m, |n| <= 6) against
VMEC++ ns 301 (mpol 16, ntor 10): boundary 5.4 mm, s = 0.5 9.6 mm, axis
0.6 mm; VMEC++ ns 101 and 201 are 4.5 and 2.0 mm (boundary) from ns 301.
Enclosed current 42.7 kA (L1) against 42.9, 43.1, 43.4 kA (VMEC++ ns 101,
201, 301). The source fit leaves 9 % of the Neumann data at the default
sources.
