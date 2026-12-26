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

## Pressure against the nested state

A nested equilibrium in the same coils (`nested_equilibrium` with a free boundary, 1.97 Wb, p = 50 kPa (1 - s), no net current) gives the
heat source of [equation (N1)](../../docs/equilibrium-nonnested-nn2.md#nested-equilibrium-as-input) for `coil_box_equilibrium`,
which allows islands. 12 rings of degree 3, toroidal modes n = 5k with k <= 10, free boundary, $\chi_\parallel/\chi_\perp = 10^4$, $\sigma_\parallel/\sigma_\perp = 10^6$. s is
the mean flux label of the nested state on a field line of the box, 300 periods long.

| s | 0.002 | 0.15 | 0.26 | 0.37 | 0.50 | 0.65 | 0.82 |
|---|---|---|---|---|---|---|---|
| transform, box | 0.8608 | 0.8676 | 0.8751 | 0.8844 | 0.8976 | 0.9159 | 0.9413 |
| nested | 0.8599 | 0.8662 | 0.8738 | 0.8828 | 0.8960 | 0.9142 | 0.9380 |
| coils alone, same start | 0.8556 | 0.8605 | 0.8781 | 0.8903 | 0.9067 | 0.9273 | 0.9539 |

- The transforms agree within 0.2 % up to s = 0.65 and within 0.35 % at s = 0.82, with k <= 8 within 0.15 % and 0.4 %. With 1 kPa instead of 50 kPa the box has the
  transform of the coils within 1e-4.
- Field lines from the island outside the nested edge have the transform 1.0000 in the box, as in the field of the coils: the 5/5 island
  persists at 0.47 % beta.
- The island keeps its phase and moves out by 7 mm. A field line started at R = 6.240 m, Z = 0 stays around the O-point, and the mean of its
  punctures there is R = 6.2434 m with k <= 8 and 6.2435 m with k <= 10, against 6.2367 m in the field of the coils. The mean differs from the O-point itself by less than
  1 mm (6.2371 m for the coils).
- The box loses pressure by the leakage of the parallel conduction of the discrete field, in proportion to $\chi_\parallel/\chi_\perp$:

| | k <= 8, ratio 1e4 | k <= 10, 1e4 | k <= 8, 1e3 | k <= 10, 1e3 | nested |
|---|---|---|---|---|---|
| pressure on the axis (kPa) | 43.8 | 48.6 | 49.3 | 49.9 | 50 |

- With k <= 10 and 1e3 the pressure differs by 0.11 kPa rms from the nested one for s < 0.5 and the transform by 0.2 % up to s = 0.65. At s > 0.9
  the box has up to 1 kPa in the island region, where the nested state ends.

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

## Growth rates of the box state

`&growth` of `coil_box_equilibrium` gives the rates of reduced MHD on the whole box, islands and edge included, for modes with the periods of
the device. 10 rings of degree 2, $3.34\cdot10^{-7}$ kg/m³, $10^{-6}$ Ω m, heat conduction 1 m²/s across and $10^4$ m²/s along the field, no
viscosity. Fastest mode found next to the shift:

| toroidal modes | peak pressure (kPa) | $\langle\beta\rangle$ (%) | rate (1/s) | frequency (rad/s) |
|---|---|---|---|---|
| 6 | 0.76 | 0.007 | 3.0e3 | 0 |
| 6 | 3.8 | 0.034 | 1.34e4 | 0 |
| 6 | 11.5 | 0.10 | 2.80e4 | 0 |
| 4 | 33.6 | 0.28 | 3.42e4 | 0 |
| 6 | 38.1 | 0.34 | 4.25e4 | 2.1e3 |
| 8 | 43.3 | 0.39 | 7.46e4 | 0 |

- Not converged: at the same source the rate rises by 25 % from 4 to 6 modes and by 75 % from 6 to 8, the pressure by 13 % each time. Every toroidal
  harmonic holds 2 to 27 % of the stream function. The table gives no stability limit of W7-X.
- Without viscosity interchange modes of short wavelength are the fastest, so more harmonics find faster modes.

Finer meshes at 49.3 kPa, 0.47 % and 8 toroidal modes, with a viscosity of 20 m²/s, `chi_ratio = 1e3`,
`resistivity = 1e-6`, `conduction = 1` and `mass_density = 3.34e-7`:

| mesh | rate (1/s) |
|---|---|
| 10 rings, degree 2 | 5.63e4 |
| 14 rings, degree 2 | 3.39e4 |
| 20 rings, degree 2 | 1.17e4, frequency 224 rad/s |
| 14 rings, degree 3 | 6.4e3 |

The mesh of the first table makes the rate at least nine times too large. The rate still falls by half on the finest mesh, so neither a rate
nor instability is established.
- The same program gives the decay of a current in a round box, $2.4048^2\eta/(\mu_0a^2)=28.76$ 1/s, within 0.2 % (`coil_box_equilibrium_diffusion`).
