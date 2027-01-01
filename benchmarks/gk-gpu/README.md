# Two kernels of the nonlinear flux tube on one GPU

Design that rests on these times: [docs/gyrokinetics.md](../../docs/gyrokinetics.md#nonlinear-flux-tube-gpu).

| File | Content |
|---|---|
| `bracket.cu` | E x B bracket of spectra with cuFFT, error against the direct convolution in double precision |
| `orbit_sweep.cu` | implicit streaming of particles along chains of field-line segments, error against an analytic solution |
| `bracket_point.fgir`, `orbit_leg.fgir` | pointwise formulas for FortGen, `.cuh` is its output |
| `run.sbatch` | builds both on a node with a GPU and prints every time below |

```sh
fortgen-codegen cuda bracket_point.fgir > bracket_point.cuh   # only after a change of a formula
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp -o bracket bracket.cu -lcufft -lgomp
./bracket 192 64 6144 192 512 20            # grid in x and y, slabs, potentials, slabs per tile, repeats
nvcc -O3 -std=c++17 -arch=native -Xcompiler -fopenmp -o orbit_sweep orbit_sweep.cu -lgomp
./orbit_sweep 2793 24 256 0.3 20            # modes, points, orbits, time step, repeats
```

Single precision. 6144 slabs are 2 species, 16 Hermite functions, 8 magnetic moments and 24 points along the line.

**Bracket on 192 x 64 points and 6144 slabs, time in ms**

| Card | CUDA | 2D transforms, all slabs at once | 2D, best tile | Pruned lines, all at once | Pruned, best tile | Slabs per tile |
|---|---|---|---|---|---|---|
| RTX PRO 6000 Blackwell Max-Q | 13.1 | 4.20 | 2.55 | 3.44 | 1.57 | 512 |
| Tesla T4 | 11.8 | 31.6 | 26.2 | 22.7 | 18.9 | 32 |

- Root mean square error against the convolution: 3.5e-7 on the RTX PRO 6000, 4.8e-7 on the T4.
- Tiles that stay in the cache of the card and transforms of the kept `k_y` alone give a factor of 2.7 and 1.7.

**Bracket on other grids, RTX PRO 6000, 3072 slabs, best tile**

| Grid | 2D, ms | Pruned, ms | Pruned, ps per grid point and slab |
|---|---|---|---|
| 128 x 128 | 1.28 | 1.04 | 21 |
| 256 x 64 | 1.71 | 1.01 | 20 |
| 288 x 96 | 3.18 | 1.93 | 23 |
| 256 x 128 | 2.70 | 2.03 | 20 |

**Implicit streaming, 2793 modes, 24 points, 256 orbits, both directions**

| Card | Time, ms |
|---|---|
| RTX PRO 6000 Blackwell Max-Q | 0.46 |
| Tesla T4 | 3.1 |

| Points per segment | 16 | 32 | 64 | 128 |
|---|---|---|---|---|
| Root mean square error, passing | 1.99e-2 | 5.05e-3 | 1.27e-3 | 3.18e-4 |
| Root mean square error, trapped | 2.04e-2 | 5.15e-3 | 1.29e-3 | 3.24e-4 |

The error falls with the second power of the spacing.
