# Monoenergetic 3D coefficients on published fields

Comparison of `mono_coefficients_3d`
([drift-kinetics.md](../../docs/drift-kinetics.md)) with MONKES and rabe.

## Inputs

The field files stay outside the repository: the Landreman–Paul (2022)
reactor-scale QH equilibrium
`wout_LandremanPaul2021_QH_reactorScale_lowres_reference.nc` and the golden
output `test/golden/expected/rabe.nc` of rabe at commit 3282d65.

## Comparison quantities

`mono_scan GRID N_LEG R D31_LC NU*...` prints D31 at nu = nu*/(pi R) and its
ratio to the Landreman–Catto value

    D31_LC = f_t iota / (3 (iota + 4))

in the normalisation of `dk_mono`, with f_t the trapped fraction and R the
major radius of rabe.

MONKES writes the modes it used, after its own truncation, to
`monkes_Magnetic_configuration.dat`. The grid is built from those modes with
B = sum B_mn cos(m theta + n N zeta), its iota, B_theta and B_zeta. With
a = G/(iota B00 psi') the coefficients compare as

    D11_M = 2 a^2 D11,  D31_M = -2 a D31,  D33_M = 2 D33.

## Commands

```sh
python boozer_surfaces.py WOUT qh.json 0.25510204,0.5 48 24  # booz_xform 0.1.0
python surface_grid.py qh.json 1 41 51 qh_41x51.txt          # b on theta x zeta
python trapped_fraction.py qh_41x51.txt                       # f_t of that surface
gfortran -O3 -fopenmp -I build/modules mono_scan.f90 -o mono_scan \
    build/libmilca_continuum.a build/libmilca_core.a build/libmilca_fft.a \
    <fortnum libraries> -lopenblas
./mono_scan qh_41x51.txt 240 13.635429024906703 -0.0735110806949427 1e-2 1e-3
```
