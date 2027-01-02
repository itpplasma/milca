# Beam ions in MILCA and ASCOT5

Method and findings: [docs/fast-ions.md](../../docs/fast-ions.md#against-ascot5). Results: [data repository](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/fast-orbits).

| File | Content |
|---|---|
| `ascot5.py`, `run.sh` | tokamak of `examples/fast-orbits/wall.nml`: births of `neutral_beam` followed by `alpha_orbits` and by ASCOT5 until they are thermal or lost |
| `exchange.py` | the same tokamak with atoms: charge exchange, ionisation of the atoms on their way, ions and atoms on the wall, full gyration in ASCOT5 |
| `invariants.py` | the ions that only one code loses without collisions, followed as particles and as guiding centres from the same births |
| `ascot5_seed.c` | random numbers of their own for the pieces of a run of ASCOT5 that is split over processes |
| `w7x.py` | W7-X with the coils and the boundary of simsopt and a wall 10 cm outside of the plasma, full gyration in ASCOT5 |
| `w7x_field.py` | the same beam with guiding centres in both codes up to the edge of the plasma, in ASCOT5 with the field of the equilibrium file that MILCA takes, or with that of the coils. Its `table` takes the mean over repeated runs, also for the wall run of `w7x.py` |

ASCOT5 is [github.com/itpplasma/ascot5](https://github.com/itpplasma/ascot5) at `5d7ecde1`, version 5.6.4 with fixes that upstream does not have, LGPL-3.0, run outside of this repository. `a5py` and `ascot5_main` are needed.

```sh
cmake --build ../../build --target alpha_orbits neutral_beam test_fast_outside
python ascot5.py prepare ../../build work
cd work && sh ../run.sh ../../../build/alpha_orbits path/to/ascot5_main && cd ..
python ascot5.py free work > ascot5-free.csv
python ascot5.py table work > ascot5.csv
python ascot5.py profiles work > ascot5-profiles.csv
python invariants.py table work > invariants.csv
```

`exchange.py prepare`, `rates` and `table` go the same way with the cases `cx-free` and `cx`. One run of each code scatters by more than the codes differ, so repeat MILCA with other `control%seed`.

| | MILCA | ASCOT5 |
|---|---|---|
| births, plasma, wall | the same file, linear between the same knots of the root of the toroidal flux, no plasma outside of 0.99 of the poloidal flux | the same |
| field | Boozer chart of the G-EQDSK file inside, splines outside | splines of the file |
| field of W7-X | equilibrium file inside of the plasma, coils outside | coils everywhere, in `w7x_field.py plasma` the equilibrium file |
| orbit | guiding centre, last gyration before the wall as a particle | guiding centre, in `*-wall-gyration`, `wall-gyration-free`, `cx*` and W7-X the particle |
| steps | error 1e-6 of the orbit, collisions over 0.2 % of their time | 0.1 µs, without collisions an error of 1e-10, as a particle 1/40 of a gyration |
| classical diffusion of the guiding centre | none in `along`, `against` and W7-X, on in the others | none (`DISABLE_GCDIFF_CCOLL`) in `along` and `against`, on in `*-diffusion` |
| thermal | below 3/2 T at the guiding centre | below 3/2 T at the marker |
| Coulomb logarithm | each from its own routine | the same |

The steps of ASCOT5 matter. With its adaptive ones, 5 to 20 degrees long, its pressure and heat were 1 to 2 % off those with 0.1 µs.

ASCOT5 starts its random numbers from 0 in every process (`simulate.c`). One process with 32 threads and 32000 births gives independent runs all the same, as the threads draw in another order each time: 37.3 % of the ions have another fate in a second run, where the means of MILCA predict 37.3 ± 0.3 %. Pieces of 80 births on 4 threads are not independent: the variance over the 80 positions in a piece of the mean over 66 pieces is 5 to 9 times what it should be. Give them seeds with `ascot5_seed.c`.
