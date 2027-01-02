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
| `milca` | `wells_eps_eff NAME.bc 1 1 60 S`, 256 levels in each of 12 panels |
| `milca_error` | the error that it prints |
| `milca_960_turns` | the same with 960 turns |

With 60 turns `wells_eps_eff` is within 0.03 % of NEO on four surfaces, 0.4 % in ARIES-CS and 0.6 % in CSX. With 960 turns all seven are within 0.5 %, CSX within 0.2 % of NEO at 20000 field
periods (5.97e-6).

- **010 (NCSX):** the rotational transform 0.42866 is within 1e-4 of 3/7, so that 60 turns do not cover the surface and the ripple is 13 % low. The program says so and gives the number
  of turns that do, here 660.
- **Printed error:** it covers the change from 60 to 960 turns in LHD, ARIES-CS and CSX. In W7-X and HSX that change is 0.03 to 0.08 % and 2 to 5 times the printed error, because 30 turns agree with 60 by chance.

**Time**, EPYC 9455, ripple and \(\Gamma_c\) of one surface with the errors of both: 0.9 to 2.1 s on 32 cores, 24 to 57 s on one. NEO takes 15 s on one core for the ripple alone. Before the harmonics were
summed once per line, W7-X took 639 s on 32 cores with a quarter of the levels.

The files are VMEC equilibria, scaled to the size of a reactor and transformed with booz_xform and 32 harmonics in both angles:

| Name | Source |
|---|---|
| 007 | `equilibria/wout_w7x_standardConfig.nc` of [SFINCS](https://github.com/landreman/sfincs) |
| 010 | `tests/test_files/wout_c09r00_fixedBoundary_0.5T_vacuum_ns201.nc` of [simsopt](https://github.com/hiddenSymmetries/simsopt), NCSX |
| 014, 026 | `BENCHMARKS/DIAGNO_TEST/wout_lhd.nc` and `wout_hsx.nc` of STELLOPT |
| 027 | `tests/test_files/wout_n3are_R7.75B5.7.nc` of [firm3d](https://github.com/ColumbiaStellaratorTheory/firm3d), ARIES-CS |
| 074, 108 | [10.5281/zenodo.13864609](https://doi.org/10.5281/zenodo.13864609), [10.5281/zenodo.7313702](https://doi.org/10.5281/zenodo.7313702) |
