# Ambipolar E_r and monoenergetic D11 on W7-X

Recipes for the two benchmarks of
[ambipolar-electric-field.md](../../docs/ambipolar-electric-field.md).

## Inputs

The equilibrium stays outside the repository: `equilibria/w7x-sc1.bc` of
[SFINCS](https://github.com/landreman/sfincs) (BSD 2-Clause, commit
02e5f68a), the W7-X standard configuration whose header (R = 5.52666 m,
a = 0.51092 m) matches Table 1 of Beidler et al., Nucl. Fusion 51 (2011)
076001. Its surfaces list different harmonics, so it is rewritten with one
mode table:

```sh
python uniform_bc.py sfincs/equilibria/w7x-sc1.bc w7x-sc1-uniform.bc
```

## Published references

| Directory | Figure | Content |
|---|---|---|
| `icnts_fig17/` | Beidler et al. (2011), Fig. 17 | highest and lowest marker of all codes per collisionality, v_E = 0, 1e-4, 3e-4, 1e-3 |
| `kuczynski_fig1/` | Kuczyński et al., Nucl. Fusion 64 (2024) 046023, Fig. 1(b) | local ion and electron roots of Neotransp |

Each holds the `tools/figure_data` specification, the points and the
provenance record. The PDFs are not part of the repository, and the
specifications name them `icnts.pdf` and `kuczynski2024.pdf`.

## Commands

```sh
# D11* on r/a = 0.5 (s = 0.25008), here 41 x 41 points, 160 Legendre polynomials
gfortran -O3 -fopenmp -I build/modules icnts_scan.f90 -o icnts_scan <milca and fortnum libraries>
./icnts_scan w7x-sc1-uniform.bc 0.25008 41 41 160  6.38e-5 0  1.93e-4 1e-3

# Profiles of Kuczyński et al. (2024), Fig. 1(a), at rho = r/a
python profiles.py 0.51092 0.13 0.16 0.2 0.24 0.28 0.32 0.36 0.4 0.44 0.5 0.6 0.7 0.8 0.9 > w7x.txt
build/dk_ambipolar_profile w7x.nml
```

`w7x.nml`:

```fortran
&ambipolar_profile
  boozer_file = 'w7x-sc1-uniform.bc', profile_file = 'w7x.txt'
  n_theta = 25, n_zeta = 25, n_leg = 60, x_max = 5, nelem = 6, order = 5
  er_list = -20000, -18000, -16000, -14000, -12000, -10000, -8000, -6000, -4000,
            -2000, -1000, -500, -250, -100, -50, 0, 50, 100, 250, 500, 1000, 2000,
            4000, 6000, 8000, 10000, 12000, 14000, 16000, 18000, 20000
  tolerance = 1.0, lnlambda = 17, ion_mass = 1.67262192369e-27
/
```

The analytic profiles reproduce Fig. 1(a) of Kuczyński et al. (2024) at
r = 0.2 m and 0.3 m to the reading accuracy of the plot (T_i = 1.56 and
1.14 keV, T_e = 2.98 and 1.51 keV, n = 3.18e19 m^-3 at 0.3 m).
