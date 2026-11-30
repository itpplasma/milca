# W7-X coil box from public coils

The coil-box apps `coil_box_vacuum` (NN1) and `coil_box_equilibrium` (NN2) on
W7-X, compared with direct Biot-Savart field-line tracing of the same coils.

## Inputs

- Coils: MAKEGRID file `src/vmecpp/cpp/vmecpp_large_cpp_tests/test_data/coils.w7x`
  of VMEC++ (github.com/proximafusion/vmecpp at
  8ae32bc4387a9af5cfac22de05d5ca175847b127, MIT licence). The 50 non-planar
  coils carry -13.4 kA and the planar coils are off (standard configuration).
- Wall: the boundary of simsopt's `input.W7-X_standard_configuration`
  (github.com/itpplasma/simsopt at 631cbe7361927a4800691645b5cc86a9abeab95c,
  MIT licence) offset by 0.20 m along its normal.

## Comparison quantities

- Relative L2 error of the box field against Biot-Savart.
- Major radius of the 5/5 island O-point at phi = 0.
- Poincare sections: `poincare.txt` holds the traced lines in the box field
  and, from the same starts, in Biot-Savart.

## Reproduction

`R` is the run root holding `coils.w7x`, `wall.txt`, `build/` and
`mem_guard.sh`. `run.sbatch` takes `KIND(vac|eq) MODES [SOURCE U0 U1 PERIODS
RINGS ORDER]`.

```bash
python make_wall.py input.W7-X_standard_configuration 0.20 wall.txt
sbatch --export=ALL,R=$R -J vac-m14 run.sbatch vac 14 0 0.55 0.90 500
sbatch --export=ALL,R=$R -J eq-m10 run.sbatch eq 10 8e5
python plot_poincare.py box.png input.W7-X_standard_configuration $R/out/vac-m14/poincare.txt:vac
python island_centre.py $R/out/vac-m14/poincare.txt box
```

## Limitation

At the resolved mode and ring numbers the box field breaks the surfaces
between the last closed surface and the island chain into thin stochastic
bands that Biot-Savart does not show.
