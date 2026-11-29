# W7-X coil box from public coils

The coil-box apps (`coil_box_vacuum`, NN1; `coil_box_equilibrium`, NN2) on
W7-X with the MAKEGRID coils of VMEC++'s test data
(github.com/proximafusion/vmecpp at 8ae32bc4387a9af5cfac22de05d5ca175847b127,
MIT licence, `src/vmecpp/cpp/vmecpp_large_cpp_tests/test_data/coils.w7x`):
50 non-planar coils at -13.4 kA, planar coils off (standard configuration).
The wall is the boundary of simsopt's `input.W7-X_standard_configuration`
(github.com/itpplasma/simsopt at 631cbe7361927a4800691645b5cc86a9abeab95c, MIT
licence) offset by 0.20 m along its normal:

```bash
python make_wall.py input.W7-X_standard_configuration 0.20 wall.txt
sbatch --export=ALL,R=$R -J vac-m14 run.sbatch vac 14 0 0.55 0.90 500
sbatch --export=ALL,R=$R -J eq-m10 run.sbatch eq 10 8e5
python plot_poincare.py box.png input.W7-X_standard_configuration $R/out/vac-m14/poincare.txt:vac
python island_centre.py $R/out/vac-m14/poincare.txt box
```

`poincare.txt` holds the traced lines in the box field and, from the same
starts, in direct Biot-Savart. Results (29 November 2026, aCluster, 64 cores):

| run | field error (L2) vs Biot-Savart | 5/5 O-point R at phi = 0 | wall | memory |
|---|---:|---:|---:|---:|
| Biot-Savart | | 6.2371 m | | |
| NN1, 10 / 12 / 14 modes per period, 12 rings | 0.84 / 0.58 / 0.44 % | 6.2373 m (10, 14) | 113-210 s | 16-30 GB |
| NN2, 10 modes, p_max 17.1 kPa, beta 0.17 % | | 6.2386 m | 98 min | 83 GB |

The box field breaks the surfaces between the last closed surface and the
island chain into thin stochastic bands that Biot-Savart does not show; finer
rings and modes are open.
