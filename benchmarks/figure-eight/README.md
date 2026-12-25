# Figure-eight stellarator against GVEC

The axis of a figure-eight is no function of the toroidal angle, so the sections lie in the planes normal to a curve
([sections normal to a curve](../../docs/spline-fourier-map.md#sections-normal-to-a-curve)). MILCA and GVEC 1.5.1 solve the same
fixed-boundary equilibrium: two field periods, axis length 6.28 m, minor radius 0.18 m, iota = 0.7 and a pressure of 100 Pa on
the axis (beta = 0.15 %). Curve, frame and boundary come from GVEC's example `axisNB_N2-12`
([Plunk et al. 2025](https://doi.org/10.1088/1361-6587/adb64b) describes the family).

| | elements, modes (m, n) | energy (T^2 m^3) | field strength on the edge: largest difference from the finest MILCA state over the mean |
|---|---|---|---|
| GVEC | 2, (6, 12) | 0.029275442927 | 2.1e-4 |
| GVEC | 4, (8, 14) | 0.029275442889 | 3.0e-5 |
| MILCA | 4, (8, 14) | 0.029275442891 | 4.0e-5 |
| MILCA | 6, (10, 18) | 0.029275442888 | 4.5e-6 |
| MILCA | 8, (12, 24) | 0.029275442888 | 0 |

- The magnetic energies differ by 3e-11 and the volumes by 1e-14.
- The axes are at most 3.0e-6 m apart, at a distance of up to 11 mm from the curve. GVEC's axis moves by 6e-6 m between its two resolutions,
  MILCA's by 2e-7 m between the last two.
- MILCA takes 10 to 16 Newton steps, 6 s with 4 elements.

## Commands

```sh
python prepare.py GVEC/test-CI/examples/axisNB_N2-12 20
MILCA_NESTED_EXPORT=milca nested_equilibrium --config figure-eight.nml
mkdir gvec && cp fig8.nc parameter.ini gvec && (cd gvec && gvec parameter.ini)
python compare.py milca gvec
```

`prepare.py` needs numpy and netCDF4, `compare.py` the Python package `gvec`. The MILCA input is also
[`examples/nested-equilibrium/figure-eight.nml`](../../examples/nested-equilibrium/figure-eight.nml).
