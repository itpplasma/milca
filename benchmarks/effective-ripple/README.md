# Effective ripple against NEO

\(\epsilon_\mathrm{eff}^{3/2}\) for \(R_0=1\) m and \(B_0=1\) T from `wells_eps_eff` ([model](../../docs/alfven.md#1nu-transport-of-the-wells)) and
from NEO of [STELLOPT](https://github.com/PrincetonUniversity/STELLOPT) (MIT, commit f5692df7). Both use the definition of Nemov et al., Phys. Plasmas 6, 4622 (1999),
and the same file of harmonics in Boozer angles, with no code in common. NEO follows the field line with Runge-Kutta steps on splines over the surface,
`wells_eps_eff` integrates between the turning points of each well.

`run.sh STELLOPT FOLDER` builds NEO with `read_booz_in.f90` in place of its NetCDF reader and runs it on the files `NAME.bc` in `FOLDER`, 15 s per surface on one core.
`surface.py` refuses a file whose geometry, field and currents do not fit together. The results are in `effective_ripple.csv`:

| Column | |
|---|---|
| `neo`, `neo_coarse` | 300 angles, 400 levels of \(B\), 300 steps per field period, and 200, 200, 200 |
| `milca` | `wells_eps_eff NAME.bc 1 1 60 S`, 16 levels in each of 12 panels |
| `milca_error` | the error that it prints |
| `milca_64_levels` | the same with 64 levels |

With 64 levels `wells_eps_eff` is within 0.4 % of NEO on five surfaces. Two differ by more, and the cause is resolution on both sides:

- **074 (CSX), 1.5 %:** the value falls from 6.22e-6 over 6.15e-6 to 6.04e-6 with 16, 32 and 64 levels, 6.03e-6 with 240 turns. NEO rises to 5.97e-6 with 20000 field periods, which leaves 1.0 %.
- **010 (NCSX), 13 %:** the rotational transform 0.42866 is within 1e-4 of 3/7, so that 60 turns do not cover the surface. 240 turns with 64 levels give 1.183e-7, 2 % from NEO.

With the 16 levels of the program the difference reaches 4.6 % in CSX and 3.0 % in ARIES-CS, and 18 % in NCSX. The printed error covers the difference on six surfaces and is half of it in CSX.

The files are VMEC equilibria, scaled to the size of a reactor and transformed with booz_xform and 32 harmonics in both angles:

| Name | Source |
|---|---|
| 007 | `equilibria/wout_w7x_standardConfig.nc` of [SFINCS](https://github.com/landreman/sfincs) |
| 010 | `tests/test_files/wout_c09r00_fixedBoundary_0.5T_vacuum_ns201.nc` of [simsopt](https://github.com/hiddenSymmetries/simsopt), NCSX |
| 014, 026 | `BENCHMARKS/DIAGNO_TEST/wout_lhd.nc` and `wout_hsx.nc` of STELLOPT |
| 027 | `tests/test_files/wout_n3are_R7.75B5.7.nc` of [firm3d](https://github.com/ColumbiaStellaratorTheory/firm3d), ARIES-CS |
| 074, 108 | [10.5281/zenodo.13864609](https://doi.org/10.5281/zenodo.13864609), [10.5281/zenodo.7313702](https://doi.org/10.5281/zenodo.7313702) |
