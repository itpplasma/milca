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

## Ballooning modes in the edge island

NN2 state in the vacuum field above with 12 rings, a central pressure source and
$\chi_\parallel/\chi_\perp = 10^4$. `field_line_ballooning` gives the largest
$\gamma^2\mu_0\rho$ of the
[local ballooning equation](../../docs/stability-flux-coordinates.md#local-ballooning-limit)
on field lines of 10 and 20 turns through four rays from the axis to the edge:
$Z = 0$ at the outboard and inboard side of $\varphi = 0$ and $\pi/5$. The first
ray crosses the O phase of the 5/5 island at $R = 6.24$ m. Below, the largest
value on this ray between $R = 6.23$ and $6.26$ m:

| toroidal modes | peak pressure (kPa) | $\langle\beta\rangle$ (%) | $\gamma^2\mu_0\rho$, 10 turns ($10^{-5}$ T²/m²) | 20 turns | 20 turns, second form |
|---|---|---|---|---|---|
| 6 | 13.4 | 0.11 | -1.1 | 0.1 | 0.4 |
| 10 | 16.8 | 0.16 | -0.4 | 0.8 | 1.8 |
| 10 | 50.1 | 0.48 | 4.4 | 5.7 | 15.4 |

The two forms agree for $\mathbf J\times\mathbf B = \nabla p$, so their difference
measures the force error of the state. It is as large as $\gamma^2$ or larger in
all three rows. The sign is open at 13.4 and 16.8 kPa. At 50.1 kPa both forms and
both lengths are positive at the O phase, which indicates instability without
bounding it. On the second ray, through the X phase, all lines that stay in the box are
stable in both forms in all three states.

The states use $\sigma_\parallel/\sigma_\perp = 10^4$. With $10^6$ the pressures change by less than 0.5 % and the largest $\gamma^2$ of the last
row from 4.4, 5.7 and 15.4 to 4.6, 5.8 and 15.6.

Open: at $R = 6.246$ m the pressure rises from 0.88 to 1.44 kPa between 6 and 10
modes at the same source. With $\chi_\parallel/\chi_\perp = 10^4$ the pressure
still varies along the field lines of the island, which contributes to the force error.

The same state with 6 modes and $\chi_\parallel/\chi_\perp = 10^8$ has a peak pressure of
8.5 Pa instead of 13.4 kPa. Surfaces exist in the core, so $\chi_\perp$ alone should
limit the pressure there. The discretization error of the parallel conduction acts like a
cross-field conduction of $1.6\cdot10^{-5}\chi_\parallel$, which at $10^4$ is $0.16\,\chi_\perp$ and
of the size of the 25 % between 6 and 10 modes. Larger ratios need more modes and rings.
