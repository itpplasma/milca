# Exact vacuum free boundary of public coil sets

With zero pressure and zero plasma current, the free boundary of a VMEC-class
code is the flux surface of the coil field that encloses the prescribed
toroidal flux. `reference.py` traces it by RK4 in the toroidal angle (720
steps per turn; halving the step changes a point after 20 turns by 0.06 um),
fits it in straight-field-line angles, writes VMEC2000 and VMEC++ inputs for
it and measures the normal distance of a VMEC boundary from it, split into
Fourier modes in the traced angles. The coils come from
`benchmarks/configurations/fetch.py` ([list](../../docs/public-configurations.md)).

## Recipe

```sh
C=benchmarks/configurations/data
benchmarks/configurations/fetch.py precise-qa hsx
cd $C/hsx && unzip -j -o 2026_HSX_overview_paper_data_and_codes.zip '*/hsx_coils/hsx.coils' && cd -
R=benchmarks/free-boundary-reference/reference.py
# HSX: surfaces close up to about 0.040 Wb; the benchmark uses the surface
# through R = 1.50 m on phi = 0
python $R scan  $C/hsx/hsx.coils 4 scan.npz --r 1.44 1.56 25
python $R trace $C/hsx/hsx.coils 4 1.50 line.npz
python $R fit   line.npz 4 surface.npz --iota 1.0635
python $R flux  $C/hsx/hsx.coils surface.npz 1.445
python $R mgrid $C/hsx/hsx.coils 4 mgrid_hsx.nc --box 0.75 1.65 -0.40 0.40
python $R inputs surface.npz 4 0.02490333 8 8 m8n8 --mgrid mgrid_hsx.nc
(cd m8n8 && ln -s ../mgrid_hsx.nc && xvmec case)
python $R compare surface.npz m8n8/wout_case.nc
```

For precise QA use `$C/precise-qa/biot_savart_opt.json`, nfp 2, start
R = 1.30059 m (toroidal flux -0.0250761 Wb along +phi, the flux of the published boundary)
and the box 0.55 1.45 -0.45 0.45.

`trace`, `fit` and `mgrid` need simsopt and take minutes; `compare` needs
numpy and netCDF4 (h5py for VMEC++ output).

## Reference results

Exact surfaces: QA edge iota 0.415724, fit rms 6 um; HSX edge iota 1.063297,
fit rms 7 um. All VMEC runs converged to fsqr 1e-11 on a 401^2 (QA) or 201^2
(HSX) mgrid of the exact coil field, NESTOR vacuum, ns up to 101.

| Case | Code | mpol, ntor | max / rms distance (mm) | largest mode, m iota - n |
|---|---|---|---|---|
| QA | VMEC2000 | 8, 6 | 1.39 / 0.41 | (5,2) 0.38 mm, +0.079 |
| QA | VMEC2000 | 12, 6 | 2.37 / 0.64 | (5,2) 0.74 mm, +0.079 |
| QA | VMEC2000 | 16, 8 | 1.55 / 0.45 | (4,2) 0.52 mm, -0.337 |
| QA | VMEC++ | 8, 6 | 1.44 / 0.45 | (5,2) 0.53 mm, +0.079 |
| QA | published boundary | | 0.80 / 0.21 | |
| HSX | VMEC2000 | 8, 8 | 5.51 / 1.84 | (4,4) 2.34 mm, +0.253 |
| HSX | VMEC2000 | 16, 12 | 5.39 / 1.78 | (4,4) 2.27 mm, +0.253 |
| HSX | VMEC2000 | 8, 8, ns 401 | 5.24 / 1.76 | (4,4) 2.25 mm, +0.253 |
| HSX | VMEC++ | 8, 8 | 6.94 / 2.47 | (4,4) 3.17 mm, +0.253 |

VMEC++ with NESTOR stops with JACOBIAN_75_TIMES_BAD on QA at mpol 12 and 16,
where VMEC2000 converges from the same input.
[docs/resonant-boundary-certificate.md](../../docs/resonant-boundary-certificate.md)
explains the size of these errors by the amplification of the near-resonant
modes.
