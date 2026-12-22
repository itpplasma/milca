# Free-boundary tokamak equilibrium against FreeGS

The example `01-freeboundary.py` of [FreeGS](https://github.com/freegs-plasma/freegs)
0.8.2 (LGPL-3.0): test tokamak with four coils, plasma current 200 kA, axis pressure
1 kPa, $RB_\varphi=2$ T m. MILCA takes the coil currents and the profile
shapes of FreeGS and solves for the flux and both profile amplitudes at the same
axis pressure and plasma current
([comparison and results](../../docs/gs-free-boundary.md#freegs-comparison)).

| File | Content |
|---|---|
| `generate_reference.py` | runs FreeGS on 65, 129 and 257 grids and writes `reference.dat` |
| `requirements.txt` | Python environment of the reference |
| `coils.dat` | coil filaments with their weights. The currents are in `reference.dat` |

```sh
python3.12 -m venv env && env/bin/pip install -r benchmarks/freegs/requirements.txt
env/bin/python benchmarks/freegs/generate_reference.py --output DATA/benchmarks/freegs
cmake --preset cpu -DMILCA_DATA_DIR=DATA
cmake --build --preset cpu --target test_gs_freegs
ctest --test-dir build -R gs_free_boundary_freegs_public_parity
```

CMake registers the test when `DATA/benchmarks/freegs/reference.dat` exists.
