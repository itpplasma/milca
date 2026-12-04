# Free boundary of the spline-Fourier map

The spline-Fourier mode of `nested_equilibrium` (`discretisation =
'spline_fourier'`) with `free_boundary`
([docs/spline-fourier-map.md](../../docs/spline-fourier-map.md#free-boundary)),
compared with VMEC++ in free boundary and with the triangle-Fourier mode.

## Inputs

Public free-boundary decks of the VMEC++ test data
(github.com/proximafusion/vmecpp at 8ae32bc4387a9af5cfac22de05d5ca175847b127,
MIT licence):

- `input.solovev_free_bdy` with `mgrid_solovev.nc`,
- `input.cth_like_free_bdy` with `mgrid_cth_like.nc`.

The CTH-like deck prescribes the toroidal current. `fb_vmecpp.py --iota-from`
replaces it by the iota of the reference wout in the same directory
(`wout_cth_like_free_bdy.nc`), fitted by a degree-7 power series in s (maximum deviation 6.5e-4). Every
code runs that deck (`input.cth_iota`).

| run | discretisation |
|---|---|
| `sf-L1` ... `sf-L4` | (elements, degree, m, n) = (8, 3, 6, n), (12, 4, 8, n), (16, 4, 10, n), (24, 5, 12, n) |
| `tri-24`, `tri-32`, `tri-48` | triangle-Fourier mode with 24, 32, 48 boundary nodes, degree 3 |
| `vmecpp-NS` | VMEC++ free boundary, multigrid to ns NS |

## Comparison quantities

The maximum distance of the boundary and of the s = 0.5 surface over 64
toroidal planes from the finest spline-Fourier run (`sf-L4`), the plasma
volume, the magnetic axis R_axis and the enclosed toroidal current I.

## Numerical sensitivities

- The boundary depends on the interpolation degree of the mgrid field. A
  bilinear field (`mgrid_degree = 1`) is markedly less accurate than the
  default degree 5. Moving the source surface from alpha = 0.6 to 0.45 has an
  order of magnitude smaller effect.
- The triangle-Fourier mode approaches the spline-Fourier mode as its boundary mesh
  is refined.
- On the CTH-like deck the default sources leave about 9 % of the Neumann
  data unfitted.

## Commands

```bash
R=RUN_ROOT; mkdir -p $R/cases $R/logs  # decks and mgrid files in cases/, build in build/
sbatch --export=ALL,R=$R -J sf-L2 run.sbatch solovev_free_bdy sf 12 4 8 0
sbatch --export=ALL,R=$R -J vmecpp-201 run.sbatch solovev_free_bdy vmecpp 201 16 0
python fb_compare.py $R/runs/solovev_free_bdy sf-L4   # distances in mm from the reference run
python fb_plot.py $R fb.png
```
