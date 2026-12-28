title: Height of the edge barrier
---

`examples/edge-barrier/height.py` gives the pressure at the top of the edge barrier (pedestal) of a tokamak: the lowest pressure at
which an ideal mode with toroidal number 5 to 30 grows faster than the threshold of EPED1, for the width
\(\Delta=0.076\,\beta_p^{1/2}\) ([equations and comparisons](https://github.com/itpplasma/milca/blob/main/docs/edge-barrier.md)). It
needs NumPy, `nested_equilibrium`, `barrier_current` and `mhd_stability`.

```sh
export MILCA_BUILD=$PWD/build
python examples/edge-barrier/height.py iter R=6.2 a=2 kappa=1.85 delta=0.485 B=5.3 I=15e6 n=7e19 p=92e3
```

One pressure takes 5 to 10 minutes on 12 cores and up to 30 GB of memory, a scan about an hour. The band needs 8 scans:

```sh
python examples/edge-barrier/height.py cases plasmas.csv > runs.txt          # one line of arguments per scan
python examples/edge-barrier/height.py band plasmas.csv *.log                # after all scans
```

The table `plasmas.csv` has the columns `name` and those of the arguments, as
[the published cases](https://github.com/itpplasma/milca/blob/main/benchmarks/edge-barrier/cases.csv).

| Argument | Meaning | Default |
|---|---|---|
| `R`, `a`, `kappa`, `delta` | major and minor radius in m, elongation, triangularity | ITER |
| `B`, `I` | vacuum field at `R` in T, plasma current in A | ITER |
| `n` | electron density at the top in 1/m^3 | 7e19 |
| `p` | scale of the scan in Pa, from `pmin` to `pmax` times this value | 92e3, 0.35, 4 |
| `betan`, `zeff` | normalised beta in per cent, effective charge | 1.8, 2 |
| `q95` | safety factor at 95 % of the poloidal flux. Sets `R`. 0: `R` is kept | 0 |
| `c`, `boot` | coefficient of the width law, factor on the bootstrap current | 0.076, 1 |
| `ns`, `Ts` | density at the edge over that at the top, temperature there in eV | 0.25, 75 |
| `vary=KEY:FACTOR` | multiplies one argument | |

| Line of the output | Meaning |
|---|---|
| `POINT` | pressure, width, safety factors, force error at the edge, largest growth rate over the threshold and its toroidal number |
| `VOID` | no equilibrium, or a force error above 0.1 of the largest pressure gradient |
| `HEIGHT` | highest stable and lowest unstable pressure in Pa, 0 if none was found |

The band varies the edge safety factor by 3 %, the bootstrap current and `betan` by 20 % and `c` from 0.076 to 0.094.
