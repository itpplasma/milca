# Linear stability of stellarators: MILCA against other codes

Fixed-boundary modes on nested VMEC++ equilibria. Equations, cases and results are
in [stability.md](../../docs/stability.md#mode-families-and-vmec-input-stage-s3), a
first example and the settings in the [user guide](../../doc/user/mhd/stability.md),
the outputs of all runs in
[milca-benchmark-data](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/stellarator-stability).

| Case | Equilibrium script | Compared with |
|---|---|---|
| LHD, inward shifted, Nakamura et al. (1995) | `lhd_vmecpp.py` | TERPSICHORE, published |
| W7-X low-iota high-mirror variant, Nührenberg (1996) | `w7x_vmecpp.py` | TERPSICHORE, published CAS3D |
| precise QA, Landreman and Paul (2022) | `qa_vmecpp.py` | TERPSICHORE, M3D-C1 |
| W7-A tearing and ballooning, Patil et al. (2026) | `w7a_vmecpp.py` | JOREK, published CASTOR3D and NIMSTELL |
| quasi-helical interchange, Patil et al. (2026) | `qh_vmecpp.py` | published CASTOR3D |

## Equilibria

The last three scripts use the [vmecpp](https://pypi.org/project/vmecpp/) package
and download their input. The first two need the program `vmec_standalone` of
[VMEC++](https://github.com/proximafusion/vmecpp), here `$vmec`, and `h5py` and
`netCDF4`. The variables `LHD_NS`, `W7X_NS`, `QA_NS`, `W7A_NS` and `QH_NS` set the
number of surfaces.

```bash
B=benchmarks/stellarator-stability
V="uv run --no-project --python 3.12 --with vmecpp python"
LHD_NS=301 python3 $B/lhd_vmecpp.py "$vmec" II 3.86 out   # profile, central beta in %
W7X_NS=301 python3 $B/w7x_vmecpp.py "$vmec" 1.0 out       # average beta in %
$V $B/qa_vmecpp.py 1 out                                  # average beta in %
W7A_NS=199 $V $B/w7a_vmecpp.py 1 0.01 out                 # pressure on axis and edge in Pa
$V $B/qh_vmecpp.py 1.03 2.5 out                           # iota_0, average beta in %
```

## MILCA

`test_stellarator_benchmarks family WOUT SETTINGS`, with these settings in all cases:
`"chart='boozer'" aligned=T`.

| Case | Settings |
|---|---|
| LHD | `gam=0 delta=1.5e-5 cells=48 rows=2,0,15,-8,0,9,12,2,11 bm=36 bk=8 bnt=120 bnz=40 ntheta=96 nzeta=24` |
| W7-X | `r0=10 gam=0 rows=-2,0,12,3,0,12,-7,0,12` |
| QA, n odd | `r0=1 gam=0 rows=-1,0,14,1,1,14,-3,0,14,3,1,14,-5,0,14,5,1,14` |
| QA, n even | `r0=1 gam=0 rows=0,1,14,-2,0,14,2,1,14,-4,0,14,4,1,14` |
| QA, resistive, n even | `r0=1 gam=1.6666667 eta=9.3e-7 viscosity=2.8e-5 growth=0.02 nmodes=6 rows=0,1,14,-2,0,14,2,1,14,-4,0,14,4,1,14,-6,0,18,6,1,8,-8,4,24,-10,8,30 cells=32 core=0.003 axis=1 bm=30 bk=14 bnt=120 bnz=80 ntheta=96 nzeta=48` |
| W7-A tearing | `r0=1.99 gam=1.6666667 rows=-1,-3,7,-6,-3,9,4,-6,5,9,-8,3,-11,-3,11 cells=64 core=0.003 axis=1 pack=60 pack_w=0.02 pack_iota=0.5` |
| W7-A ballooning | `r0=1.99 gam=1.6666667 rows=0,-8,8,-5,5,24,-10,12,40,-15,24,54 cells=32 core=0.04` |
| QH | `r0=11.08 gam=1.6666667 density=1,0,0,0,0,-0.90909090909 cells=32 core=0.01 axis=1 rows=-24,-33,-15,-20,-29,-11,-16,-25,-7,-12,-21,-3,-8,-17,1,-4,-13,5,0,-9,9,4,-5,13,8,-1,17,12,3,21,16,7,25,20,11,29,24,15,33` |

The full command lines are in the column `settings` of `ledger.tsv` and
`growth/milca.tsv` in the data repository. `ladder.sbatch` runs a radial and Fourier ladder of MILCA
and TERPSICHORE as a Slurm job.

## TERPSICHORE

[TERPSICHORE](https://gitlab.epfl.ch/spc/public/terpsichore) (Apache-2.0, tag 1.2 with
the repairs of [pull request 5](https://github.com/krystophny/terpsichore/pull/5)),
here `$tpr`, runs on the same `wout` file:

```bash
export WOUT=out/wout_lhd_II_3.86.nc TPR_MODELK=2 TPR_BOOZER_N=8
python3 $B/wout_to_terpsichore.py $WOUT run/fort.18
python3 $B/terpsichore_deck.py \
    10 2 12 15 96 48 -2e-4 "-2:0:15,8:0:9,-12:2:11" > run/deck
(cd run && "$tpr" < deck > out.txt && grep "NEGATIVE EIG\|FROM WP" fort.16)
```

It prints omega^2 mu_0 rho/B^2 = -1.197e-4 1/m^2. Multiplied by (R0^2/F)^2 = 14.84, F
the edge poloidal-current function in T m, it is Lambda = -1.777e-3. MILCA gives
-1.764e-3.

| Case | Arguments of `terpsichore_deck.py`, `TPR_BOOZER_M`, `TPR_BOOZER_N` |
|---|---|
| W7-X | `5 2 7 12 96 64 AL0 "2:0:12,-3:1:12,7:0:12"`, 30, 10 |
| QA, n odd | `2 1 5 14 96 64 AL0 "1:0:14,-1:1:14,3:0:14,-3:1:14,5:0:14,-5:1:14"`, 24, 12 |
| QA, n even | `2 0 5 14 96 64 AL0 "0:1:14,2:0:14,-2:1:14,4:0:14,-4:1:14"`, 24, 12 |

- The rows `n:mlo:mhi` use TERPSICHORE's phase m theta - n phi. MILCA's harmonic
  (m, n) has the phase m theta + n zeta and is the row -n.
- TERPSICHORE returns the eigenvalue nearest to the shift AL0 and the number of
  eigenvalues below it. The nearest one is the lowest when that number is 0.

## Tests

CTest registers `stellarator_lhd_*` (label `slow`) when CMake finds
`vmec_standalone` (cache variable `MILCA_VMECPP`) and Python with `h5py` and
`netCDF4`. `lhd_equilibria.cmake` computes their equilibria.
