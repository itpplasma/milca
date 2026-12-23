# Thin conductors against ThinCurr

Decay times of the wall currents and the flux of a coil through a loop at 1 kHz, on the same
triangles. Results: [stability benchmarks](../../docs/stability-benchmarks.md#thin-conductors-against-thincurr).

```bash
cmake --build build --target benchmark_thin_wall
python3 benchmarks/thin-wall/meshes.py torus 32 torus-32.txt    # plate, cylinder, torus, port, parts
build/benchmark_thin_wall torus-32.txt torus-32.milca
python benchmarks/thin-wall/thincurr.py torus-32.txt torus-32.tc  # needs OpenFUSIONToolkit 26.12
python3 benchmarks/thin-wall/compare.py                          # all cases with 16, 32 and 48 cells
```
