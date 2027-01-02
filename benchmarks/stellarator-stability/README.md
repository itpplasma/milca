# Linear stability of stellarators: MILCA against other codes

Fixed-boundary modes on nested VMEC++ equilibria. Equations, cases and results are
in [stability.md](../../docs/stability-flux-coordinates.md#mode-families-and-vmec-input-stage-s3), a
the program for own equilibria in the [user guide](../../doc/user/mhd/stability.md),
the outputs of all runs in
[milca-benchmark-data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/stellarator-stability).

| Case | Equilibrium script | Compared with |
|---|---|---|
| LHD, inward shifted, Nakamura et al. (1995) | `lhd_vmecpp.py` | TERPSICHORE, published |
| W7-X low-iota high-mirror variant, Nührenberg (1996) | `w7x_vmecpp.py` | TERPSICHORE, published CAS3D |
| precise QA, Landreman and Paul (2022) | `qa_vmecpp.py` | TERPSICHORE, M3D-C1 |
| W7-A tearing and ballooning, Patil et al. (2026) | `w7a_vmecpp.py` | JOREK, published CASTOR3D and NIMSTELL |
| tearing mode of a rotating ellipse, Kocbay (2026) | `ellipse_vmecpp.py` | published CASTOR3D and JOREK |
| quasi-helical interchange, Patil et al. (2026) | `qh_vmecpp.py` | published CASTOR3D |
| Solov'ev torus, Fu et al. (1992) | `solovev_vmecpp.py` | published ERATO, MARS and TERPSICHORE |
| circular tokamak with a resistive wall | `tokamak_vmecpp.py` | M3D-C1 |
| the same with feedback coils | `saddle_loops.py` writes coils and flux loops | none |
| Solov'ev torus and tokamak, n = 1 | `dcon_compare.py` | DCON |

`rotating_pinch.py` solves the visco-resistive modes of a screw pinch with flow, ion drift and parallel viscosity on Chebyshev
points. Its rates are the reference of `resistive_modes_motion`.

`cylinder_tearing.py` solves the tearing mode of the circular tokamak straightened to a cylinder, with its axis, for the
error of MILCA and M3D-C1.

`cylinder_tearing_steps.py [NAME=VALUE ...]` solves the tearing mode of a cylinder with the time advances of M3D-C1. It shows the error of the
time step, for the [W7-A mode](../../docs/stability-benchmarks.md#w7-a-tearing-and-ballooning-modes).

`cylinder_wall_kink.py R0 TAU [THICKNESS ROUT]` solves the external kink of a cylinder of finite length with a resistive wall
of finite thickness, the reference for M3D-C1.

`cylinder_wall_kink_elements.py [NAME=VALUE ...]` solves the same kink with the profiles of the M3D-C1 runs, once in the elements of
M3D-C1 on its radial mesh and once with a vector potential. It shows the error of M3D-C1 at the faces of the wall. `VACUUM` and `HALO` are
`eta_vac` and `eta_max` of M3D-C1.

`anisotropic_pinch.py T_PERP_OVER_T_PAR RESISTIVITY|free [POINTS]` solves the m = 1 mode of a straight pinch with T_perp /= T_par. Its rates are the
reference of `map_spectrum_pinch`.

## Equilibria

The last six scripts use the [vmecpp](https://pypi.org/project/vmecpp/) package,
those for precise QA, W7-A and QH download their input. The first two need the program `vmec_standalone` of
[VMEC++](https://github.com/proximafusion/vmecpp), here `$vmec`, and `h5py` and
`netCDF4`. The variables `LHD_NS`, `W7X_NS`, `QA_NS`, `W7A_NS` and `QH_NS` set the
number of surfaces.

```bash
B=benchmarks/stellarator-stability
V="uv run --no-project --python 3.12 --with vmecpp python"
LHD_NS=301 python3 $B/lhd_vmecpp.py "$vmec" II 3.86 out   # profile, central beta in %
W7X_NS=301 python3 $B/w7x_vmecpp.py "$vmec" 1.0 out       # average beta in %
$V $B/qa_vmecpp.py 1 out                                  # average beta in %
W7A_NS=199 $V $B/w7a_vmecpp.py 1 0.01 out                 # tearing: pressure on axis and edge in Pa
W7A_NS=199 $V $B/w7a_vmecpp.py 5000 1 out                 # ballooning, the second state is 10000 100
ELLIPSE_NS=799 $V $B/ellipse_vmecpp.py 0.1305 1 out        # d in m, sense of the rotation
$V $B/qh_vmecpp.py 1.02 2.5 out                           # iota_0, average beta in %
$V $B/nested_deck.py out/wout_qh_1.02_2.5.nc 10 10 8 6,6 qh.nml       # MILCA deck with the same boundary and profiles
$V $B/solovev_vmecpp.py out                               # 1, 2 and 5 field periods
$V $B/tokamak_vmecpp.py out                               # also writes a geqdsk file
python3 $B/saddle_loops.py 5 1.5 8 10 40 34 > coils.txt   # 1 and 4 rows are 60 degrees wide
python3 $B/saddle_loops.py 5 1.2 8 10 40 30 > loops.txt   # 4 rows 60, 1 row 40 degrees
python3 $B/saddle_loops.py 5 1.5 8 10 40 34 0.225 2 > coils.txt  # around the rotating ellipse
python3 $B/saddle_loops.py 5 1.2 8 10 40 30 0.18 2 > loops.txt
```

## MILCA

`build/test_stellarator_benchmarks family WOUT SETTINGS`, with `"chart='boozer'" aligned=T`
in all cases and the settings of the table. The complete command lines of all runs are in
the column `settings` of `ledger.tsv` and `growth/milca.tsv` in the data repository.

| Case | Settings |
|---|---|
| LHD | `gam=0 delta=1.5e-5 cells=48 core=0.003 rows=2,0,15,-8,0,9,12,2,11 bm=36 bk=8 bnt=120 bnz=40 ntheta=96 nzeta=24` |
| W7-X | `r0=10 gam=0 delta=1e-5 cells=24 core=0.001 rows=-2,0,12,3,0,12,-7,0,12 bm=36 bk=14 bnt=144 bnz=80 ntheta=96 nzeta=48` |
| QA, n odd | `r0=1 gam=0 delta=1e-6 cells=24 rows=-1,0,14,1,1,14,-3,0,14,3,1,14,-5,0,14,5,1,14 bm=30 bk=14 bnt=120 bnz=80 ntheta=96 nzeta=48` |
| QA, n even | `r0=1 gam=0 delta=1e-6 cells=24 core=0.01 rows=0,1,14,-2,0,14,2,1,14,-4,0,14,4,1,14 bm=30 bk=14 bnt=120 bnz=80 ntheta=96 nzeta=48` |
| QA, resistive, n even | `r0=1 gam=1.6666667 eta=9.3e-7 viscosity=2.8e-5 growth=0.02 nmodes=6 rows=0,1,14,-2,0,14,2,1,14,-4,0,14,4,1,14,-6,0,18,6,1,8,-8,4,24,-10,8,30 cells=32 core=0.003 axis=1 bm=30 bk=14 bnt=120 bnz=80 ntheta=96 nzeta=48` |
| W7-A tearing | `r0=1.99 gam=1.6666667 rows=-1,-3,7,-6,-3,9,4,-6,5,9,-8,3,-11,-3,11 cells=64 core=0.003 axis=1 pack=60 pack_w=0.02 pack_iota=0.5 eta=2.118e-7 growth=5.67e-3 bm=30 bk=12 bnt=128 bnz=80 ntheta=48 nzeta=20` |
| W7-A ballooning | `r0=1.99 gam=1.6666667 rows=0,-8,8,-5,5,24,-10,12,40,-15,24,54 cells=32 core=0.04 eta=6.351e-8 growth=0.087 nmodes=4 bm=30 bk=12 bnt=128 bnz=80 ntheta=180 nzeta=24` |
| ellipse, 5e-5 Ohm m | `r0=10 gam=1.6666667 rows=-1,-4,8,1,-8,4,-3,-2,10,3,-10,2 cells=48 core=0.003 axis=1 pack=60 pack_w=0.02 pack_iota=0.5 eta=3.968e-6 growth=6.98e-3 nmodes=2 bm=24 bk=10 bnt=96 bnz=64 ntheta=48 nzeta=24`, with `free=T growth=0.0177` for the free edge |
| QH | `target=-3.9e-3 nmodes=4 cells=24 core=0.002 conjugates=T bm=40 bk=10 rows=0,0,9,4,-8,10,8,-7,11,12,-6,12,16,-5,13,20,-4,14` in `mhd_stability` |
| ellipse with feedback | `mass_density=3.344e-7 free=T conjugates=T rows=-1,0,5,-3,1,9 cells=24 wall=1.3 wall_conductance=1e6 nvz=60 coil_file='coils.txt' coil_radius=0.02 coil_resistance=1e-5 sensor_file='loops.txt' feedback_gain=1e2,3e2,1e3,1e4` in `mhd_stability` |

W7-A has the resistivity 1.938e-6 Ohm m (tearing) and 5.814e-7 Ohm m (ballooning, 5 kPa),
QH is the state iota_0 = 1.02 at 2.5 % beta, solved again with the deck of `nested_deck.py`. `ladder.sbatch` runs a radial and Fourier
ladder of MILCA and TERPSICHORE as a Slurm job.

## TERPSICHORE

[TERPSICHORE](https://gitlab.epfl.ch/spc/public/terpsichore) (Apache-2.0, tag 1.2 with
the repairs of [pull request 5](https://github.com/krystophny/terpsichore/pull/5)),
built as in `ladder.sbatch`, runs on files written by MILCA from the input file of
[`mhd_stability`](../../doc/user/mhd/stability.md). `$tpr` is the absolute path of its
program `srcs/tpr_ap.x`:

```bash
mkdir -p run
build/milca_terpsichore from-milca $B/lhd.nml run/deck run/fort.18
(cd run && "$tpr" < deck > out.txt && grep "NEGATIVE EIG\|FROM WP" fort.16)
(cd run && ../build/milca_terpsichore < deck)     # MILCA on the same files
```

| Edge | TERPSICHORE (T^2/m^2) | MILCA (T^2/m^2) |
|---|---|---|
| fixed | -1.213e-4 | -1.208e-4 |
| free, `free = T, wall = 1.3` | -1.953e-4 | -1.960e-4 |
| free, `free = T, wall = 2` | -2.447e-4 | -2.479e-4 |

The eigenvalue is w = omega^2 mu_0 rho. Multiplied by (R0^2/F)^2, F the edge
poloidal-current function in T m, it is Lambda.

The other cases use the settings of the table above in the input file, with `bm` and `bk`:

| Case | `bm`, `bk` |
|---|---|
| W7-X | 30, 10 |
| QA | 24, 12 |

- `target` is the shift AL0 of the deck in units of Lambda, slightly below the expected
  eigenvalue. TERPSICHORE returns the eigenvalue nearest to it and the number of eigenvalues
  below it. The nearest one is the lowest when that number is 0.
- `free = T` without `wall` becomes an ideal wall at 3 times the edge, because TERPSICHORE
  needs a wall.
- The deck has MODELK = 2, the physical kinetic energy, and DELTAJP = 1e-5.
  DELTAJP smooths the parallel current at the rational surfaces. The value 4e-2 of the
  examples of TERPSICHORE lowers the growth of a resonant interchange by about 30 %.

## Local ballooning against COBRAVMEC

```bash
build/milca_cobravmec from-milca $B/lhd_ballooning.nml run/in_cobra.lhd
(cd run && xcobravmec in_cobra.lhd F && mv cobra_grate.lhd cobra.txt)
(cd run && ../build/milca_cobravmec in_cobra.lhd F && paste cobra.txt cobra_grate.lhd)
```

Both list s and the growth rate g = gamma sqrt(mu_0 rho) r_0/b_0 of every line, negative when
stable, with r_0 the centre of the edge in R and b_0^2 = 2 mu_0 p(0)/`betaxis`. The table of
results has the largest g |g| b_0^2/r_0^2 of the 16 lines.

`xcobravmec` is the program of [STELLOPT](https://github.com/PrincetonUniversity/STELLOPT),
MIT licence. The [results](../../docs/stability-benchmarks.md#local-ballooning-limit) used
commit `7db5c70d`.

## Tests

CTest registers `stellarator_lhd_*` (label `slow`) when CMake finds
`vmec_standalone` (cache variable `MILCA_VMECPP`) and Python with `h5py` and
`netCDF4`. `lhd_equilibria.cmake` computes their equilibria.

## DCON and GPEC.jl

DCON is part of [GPEC](https://github.com/PrincetonUniversity/GPEC), here `$gpec`, and
[GPEC.jl](https://github.com/OpenFUSIONToolkit/GPEC) its successor, here `$gpecjl`. DCON runs in a copy of
`docs/examples/solovev_ideal_example`.

```bash
cmake --build build --target benchmark_vacuum_matrix
python3 $B/dcon_compare.py solovev 1.9 sol                # q_0, writes sol.nc
python3 $B/dcon_compare.py tokamak 3e4 tok                # p_0 in Pa, writes tok.nc and tok.fg
python3 $B/dcon_compare.py lopsided 2.7e4 lop             # without up-down symmetry
python3 $B/dcon_compare.py wall tokamak 0.3 wall.txt      # wall_file of mhd_stability
build/benchmark_vacuum_matrix sol.nc pest 1 -15 11 0 96 16 0 W.txt
julia -t 16 --project=$gpecjl $B/gpec_vacuum.jl edge.txt 96 64 0
build/benchmark_vacuum_matrix w7x.nc vmec 1 -6 6 1 72 48 0 W.txt
julia -t 8 --project=$gpecjl $B/gpec_vacuum_axisymmetric.jl edge.txt 96 64  # writes wall.txt
build/benchmark_vacuum_matrix tok.nc vmec 0 -6 6 0 144 24 wall.txt W.txt
```

- Solov'ev torus: `q0` in `sol.in`. Wall: `a` in `vac.in`, 20 for none.
- Tokamak: `eq_type="fluxgrid"`, `eq_filename="tok.fg"` and `mpsi=128` in `equil.in`.
- `benchmark_vacuum_matrix` takes a distance of the wall or a `wall_file`. The file of a tokamak needs `nfp` = 8 or
  more than 24 toroidal points.
- `w7x.nc` is the `wout_file` of `examples/nested-equilibrium/spline-fourier-w7x-standard.nml`.
- Set `OPENBLAS_NUM_THREADS=1`. The circular tokamak with a wall time of 1 takes 10 to 12 s with 8 to 32 threads on sCluster, and 53 s without it.
- `mhd_stability` needs `free = T`, `rows = -1,-4,16`, `gam = 0`, `delta = 1e-8`, `wall_file`, and for the
  tokamak `pack = 30, pack_w = 0.02, pack_iota = 0.5`. The limits without a wall need
  `rows = -1,-8,24`, `delta = 1e-6`, `cells = 256`, `pack = 100, pack_w = 0.01, pack_iota = 0.5`.
