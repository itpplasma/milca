# Fixed-boundary LHD: mode families against TERPSICHORE

The inward-shifted LHD case of Nakamura et al., PPPL-3092 (1995): boundary of
its Table I, zero net current on every surface, pressure profiles (3) and (4),
fixed boundary. MILCA's family spectrum
([stability.md](../../docs/stability.md#mode-families-and-vmec-input-stage-s3))
runs on [VMEC++](https://github.com/proximafusion/vmecpp) (MIT) equilibria of
this input, and [TERPSICHORE](https://gitlab.epfl.ch/spc/public/terpsichore)
(Apache-2.0, tag 1.2) runs on the same equilibria.

| File | Purpose |
|---|---|
| `lhd_vmecpp.py` | VMEC++ equilibrium at a given beta0, written as a netCDF wout file (`LHD_NS` surfaces, default 99) |
| `w7x_vmecpp.py` | VMEC++ equilibrium of the W7-X low-iota high-mirror variant at a given volume-averaged beta |
| `ladder.sbatch` | Slurm job: MILCA radial and Fourier ladder and TERPSICHORE Fourier ladder on given wout files |
| `lhd_equilibria.cmake` | fixture of the `stellarator_lhd_*` CTests (vacuum and beta0 = 3.86 %) |
| `wout_to_terpsichore.py` | wout file as TERPSICHORE equilibrium input (unit 18) |
| `terpsichore_deck.py` | TERPSICHORE input deck: fixed boundary, physical kinetic energy, one family |

## Commands

With `build` the CMake build directory, `vmec` the `vmec_standalone` of
VMEC++ and `tpr` TERPSICHORE's `tpr_ap.x`:

```bash
python3 benchmarks/stellarator-stability/lhd_vmecpp.py "$vmec" II 3.86 out
"$build/test_stellarator_benchmarks" field out/wout_lhd_II_3.86.nc
"$build/test_stellarator_benchmarks" mercier out/wout_lhd_II_3.86.nc
"$build/test_stellarator_benchmarks" family out/wout_lhd_II_3.86.nc \
    gam=0 "rows=2,0,15,-8,0,9,12,2,11"
python3 benchmarks/stellarator-stability/wout_to_terpsichore.py \
    out/wout_lhd_II_3.86.nc run/fort.18
python3 benchmarks/stellarator-stability/terpsichore_deck.py \
    10 2 12 15 64 32 -2e-1 "-2:0:15,8:0:9,-12:2:11" > run/deck
(cd run && "$tpr" < deck > out.txt)
```

The `family` settings are the items of the namelist `&family` in
`test/test_stellarator_benchmarks.f90`. The TERPSICHORE rows `n:mlo:mhi`
use its phase m theta - n phi, so MILCA's complex harmonic (m, n) is the
row -n.

CTest registers `stellarator_lhd_*` (label `slow`) when CMake finds
`vmec_standalone` (cache variable `MILCA_VMECPP`) and Python with `h5py`
and `netCDF4`.
