# Beam on the wall: BBNBI and convergence

Results: [docs/beam-loads.md](../../docs/beam-loads.md).

| File | Content |
|---|---|
| `bbnbi.py` | input of both codes for the beam of `examples/beam-loads` without and with plasma, and the comparison `bbnbi.csv` |
| `convergence.sh` | largest load against the number of lines and the size of the triangles, `convergence.csv` |
| `faults.sh` | the same beam in faults, `faults.csv` |

BBNBI is the program `bbnbi5` of ASCOT5 5.6.4, [itpplasma/ascot5](https://github.com/itpplasma/ascot5), commit `5d7ecde1`, licence LGPL-3.0. Its Python package `a5py` writes the input.

```sh
python bbnbi.py prepare BUILD WORK          # BUILD holds neutral_beam and test_fast_outside
cd WORK; neutral_beam CASE.nml; bbnbi5 --in=CASE --n=1000000      # CASE: plasma, empty
python bbnbi.py table WORK > bbnbi.csv
sh convergence.sh BUILD EXAMPLES > convergence.csv                # in WORK
```

A million lines take about 15 minutes in `neutral_beam` and 10 s in `bbnbi5` without plasma, both on 24 cores.

| Setting | BBNBI | MILCA |
|---|---|---|
| equilibrium, wall | the same G-EQDSK file and polygon | same |
| profiles | the same values, flux label converted by counting the area of the poloidal plane | same, edge of the plasma at 0.99 of the flux |
| stopping | Suzuki fit, D, \(Z_{\rm eff}=1\) | same |
| grid | 40 x 80 beamlets at the centres of equal parts | uniform |
| wall | reached only after the plasma, or without one | every surface in front of the plasma, too |
