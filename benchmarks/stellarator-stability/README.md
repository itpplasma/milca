# Fixed-boundary LHD, W7-X and QA: mode families against TERPSICHORE

The inward-shifted LHD case of Nakamura et al., PPPL-3092 (1995): boundary of
its Table I, zero net current on every surface, pressure profiles (3) and (4),
fixed boundary. MILCA's family spectrum
([stability.md](../../docs/stability.md#mode-families-and-vmec-input-stage-s3))
runs on [VMEC++](https://github.com/proximafusion/vmecpp) (MIT) equilibria of
this input, and [TERPSICHORE](https://gitlab.epfl.ch/spc/public/terpsichore)
(Apache-2.0, tag 1.2 with the repairs of
[pull request 5](https://github.com/krystophny/terpsichore/pull/5)) runs on the
same equilibria. The W7-X low-iota high-mirror variant of Nuehrenberg (1996) and
the precise quasi-axisymmetric boundary of Landreman and Paul (2022) follow the
same steps.

| File | Purpose |
|---|---|
| `lhd_vmecpp.py` | VMEC++ equilibrium at a given beta0, written as a netCDF wout file (`LHD_NS` surfaces, default 99) |
| `w7x_vmecpp.py` | VMEC++ equilibrium of the W7-X low-iota high-mirror variant at a given volume-averaged beta (`W7X_NS` surfaces, default 99) |
| `qa_vmecpp.py` | VMEC++ equilibrium of the precise QA boundary at a given volume-averaged beta (`QA_NS` surfaces, default 301), with the `vmecpp` Python package |
| `ladder.sbatch` | Slurm job: MILCA radial and Fourier ladder and TERPSICHORE Fourier ladder on given wout files |
| `lhd_equilibria.cmake` | fixture of the `stellarator_lhd_*` CTests (vacuum and beta0 = 3.86 %) |
| `wout_to_terpsichore.py` | wout file as TERPSICHORE equilibrium input (unit 18) |
| `terpsichore_deck.py` | TERPSICHORE input deck: fixed boundary, one family |

## Commands

With `build` the CMake build directory, `vmec` the `vmec_standalone` of
VMEC++ and `tpr` TERPSICHORE's `tpr_ap.x`:

```bash
B=benchmarks/stellarator-stability
LHD_NS=301 python3 $B/lhd_vmecpp.py "$vmec" II 3.86 out
W7X_NS=301 python3 $B/w7x_vmecpp.py "$vmec" 1.0 out
python3 $B/qa_vmecpp.py input.LandremanPaul2021_QA 1 out

"$build/test_stellarator_benchmarks" family out/wout_lhd_II_3.86.nc \
    gam=0 "chart='boozer'" aligned=T delta=1.5e-5 cells=48 \
    "rows=2,0,15,-8,0,9,12,2,11" bm=36 bk=8 bnt=120 bnz=40 ntheta=96 nzeta=24

export WOUT=out/wout_lhd_II_3.86.nc TPR_MODELK=2 TPR_BOOZER_N=8
python3 $B/wout_to_terpsichore.py $WOUT run/fort.18
python3 $B/terpsichore_deck.py \
    10 2 12 15 96 48 -2e-4 "-2:0:15,8:0:9,-12:2:11" > run/deck
(cd run && "$tpr" < deck > out.txt && grep "NEGATIVE EIG\|FROM WP" fort.16)
```

MILCA prints Lambda = -1.764e-3 and TERPSICHORE -1.197e-4, which is
Lambda = -1.777e-3 after multiplication by (R0^2/F)^2 = 14.84. R0 = 3.9 m is the
reference radius (setting `r0`, 10 for W7-X, 1 for QA) and F the edge
poloidal-current function.

| Case | MILCA `rows` | TERPSICHORE arguments, `TPR_BOOZER_M`, `TPR_BOOZER_N` |
|---|---|---|
| W7-X, N = 2 | `-2,0,12,3,0,12,-7,0,12` | `5 2 7 12 96 64 AL0 "2:0:12,-3:1:12,7:0:12"`, 30, 10 |
| QA, n odd | `-1,0,14,1,1,14,-3,0,14,3,1,14,-5,0,14,5,1,14` | `2 1 5 14 96 64 AL0 "1:0:14,-1:1:14,3:0:14,-3:1:14,5:0:14,-5:1:14"`, 24, 12 |
| QA, n even | `0,1,14,-2,0,14,2,1,14,-4,0,14,4,1,14` | `2 0 5 14 96 64 AL0 "0:1:14,2:0:14,-2:1:14,4:0:14,-4:1:14"`, 24, 12 |

TERPSICHORE returns the eigenvalue nearest the shift AL0 and the number of
eigenvalues below it. The nearest one is the lowest when that number is 0.

The `family` settings are the items of the namelist `&family` in
`test/test_stellarator_benchmarks.f90`. The TERPSICHORE rows `n:mlo:mhi`
use its phase m theta - n phi, so MILCA's complex harmonic (m, n) is the
row -n.

CTest registers `stellarator_lhd_*` (label `slow`) when CMake finds
`vmec_standalone` (cache variable `MILCA_VMECPP`) and Python with `h5py`
and `netCDF4`.
