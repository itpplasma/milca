# Growth rate and coil errors

Derivatives of an ideal growth rate and of a resonant field in every point of the coils, used for the spread from random coil
errors and for a coil optimization, against re-solved states.

**Case.** Precise quasi-axisymmetric coils scaled to 10.7 m
([`coils.qa`](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/stellarator-stability/device-qa),
16 coils) with free plasma edge, 0.9 % beta and bootstrap current. The mode family of odd n has no wall
and grows with 8.231e4 1/s for a mass density of 4.15e-7 kg/m^3. Its largest harmonic is (2, -1).

```
nested_equilibrium --config equilibrium.nml
python coil_tolerances.py spread RESULT 0.001 1
```

`RESULT` is the output file, `coils.qa` lies in the working directory. The run takes 6 to 7 minutes on 13 cores,
derivatives in all coil points included.

**Tolerances.** Each coil is displaced by independent Gaussian errors in x, y and z with a standard
deviation of 1 mm and a correlation length of 1 m along the coil. To first order the rate spreads by

| coil | from the errors (1/s) | rigid shift (1/s per mm) | current (1/s per %) |
|---|---|---|---|
| 1 | 12.7 | 9.7 | -41 |
| 2 | 11.8 | 9.6 | -14 |
| 3 | 9.5 | 8.0 | 36 |
| 4 | 6.8 | 4.1 | 89 |
| all 16 | 42 | | |

which is 5e-4 of the growth rate. Coils 5 to 16 repeat the first four. Errors that break the symmetry of the
coils do not contribute to first order for a mode that is not degenerate.

**Re-solved states.** `sample` and `descend` write displaced coils with the symmetry of the machine. Changes of the growth rate in 1/s:

| displacement | root mean square (mm) | derivative | re-solved | difference |
|---|---|---|---|---|
| random, seed 1 | 4.3 | -418.6 | -435.5 | -16.9 |
| the same, reversed | 4.3 | 418.6 | 422.3 | 3.7 |
| random, seed 1 | 8.6 | -837.3 | -883.5 | -46.2 |
| random, seed 2 | 8.6 | -67.1 | -70.3 | -3.2 |
| direction that lowers the rate most | 2.8 | -1943.3 | -2079.2 | -135.9 |

The central difference of the first two rows, -428.9, differs from the derivative by 2.4 %. Half their sum, -6.6, is the second-order change.
With four times this change and twice the error of the derivative, seed 1 at 8.6 mm should differ by -47.
Along the direction that lowers the rate most, the second-order change below (-99) and the error of the derivative there (1.8 %, -35) give -134 of
the -136 1/s.

**Second order.** `sample ... OUT REVERSED` writes a displacement and its opposite. With these files in `displaced_coils` one run of
`nested_equilibrium` gives the growth rate and its derivatives for all of them, and `second RESULT 0.005 1 OUT REVERSED ...` the curvature
d.Hd along each displacement d, with H the second derivative. H d is half the difference of the two derivatives. Errors of 5 mm that keep the
symmetry of the coils:

| displacement | first order (1/s) | central difference of the rates | d.Hd from the derivatives | from the rates |
|---|---|---|---|---|
| seed 1 | -418.6 | -428.9 | -13.14 | -13.24 |
| seed 2 | -33.6 | -34.9 | -0.04 | -0.27 |
| seed 3 | 244.4 | 250.8 | -6.83 | -6.96 |
| seed 4 | -62.0 | -62.6 | -1.32 | -2.00 |
| direction that lowers the rate most, 3.2 mm | -2196.0 | -2235.0 | -260.0 | -254.1 |

- The mean growth rate changes by -2.7 +- 1.5 1/s and the spread by the second order is 2.4 1/s, against 209 1/s to first order. Linear
  tolerances suffice for this mode up to 5 mm.
- The resonant field below is linear in the displacement to 0.2 %, so its first-order statistics are complete.

**Errors that break the symmetry.** `break` writes the part of a sample without the symmetry of the machine. With `displaced_nfp = 1, displaced_lasym = .true.`
the displaced states have all field periods and no stellarator symmetry. Two samples with a standard deviation of 1 mm, each with its
opposite:

| sample | first order (1/s) | difference of the two rates (1/s) | d.Hd from the derivatives (1/s) |
|---|---|---|---|
| 1 | -4e-12 | 6e-6 | -0.072 |
| 2 | 1e-12 | -3e-5 | -0.083 |

- The rate changes by d.Hd/2, about -0.04 1/s, against the spread of 42 1/s to first order. At 5 mm the quadratic law gives -1 1/s. Coil errors that
  break the symmetry do not limit this mode.
- The rate with all field periods is 8.265e4 1/s against 8.239e4 1/s, because the mode has 303 harmonics instead of 152.

The error of the derivative comes from the finite set of harmonics. The derivative holds the straight-field-line angles of the
mode, while the re-solved state has its own, and only a complete set makes the growth rate independent of them. With 68 harmonics
on 6 cells instead of 152 on 8, derivative and central difference are -397 and -437, an error of 9 %.

**Resonant field.** `resonant_field.py wout.nc coils.qa 3.324 2 1 0.001 1 40` gives the harmonic (2, 1) of the error field on the
surface iota = 1/2 (s = 0.10) for the same random errors, its derivative in every coil point and the island it opens. The plasma is not allowed to respond,
which would screen the field.

| | harmonic (Wb) |
|---|---|
| spread from the derivative, all 16 coils | 6.8e-5 |
| coils 1, 2, 3, 4 | 2.1e-5, 1.9e-5, 1.5e-5, 1.2e-5 |
| spread of 40 displaced sets of coils | 6.3e-5 |
| largest difference between derivative and displaced coils | 1.5e-7 |

- The median island is 0.018 wide in s, and 95 % of the islands are narrower than 0.025.
- For one set of errors the width of the traced island is 0.0162, the formula gives 0.0161.
- Errors that hardly change the growth rate (5e-4) open an island of 2 % of the flux, so the resonant field sets the tolerance.

**Optimization.** `optimize.sh STEPS RATE` moves the coils step by step to a lower growth rate. Each step takes the smallest
displacement from the first coils, in the norm of the errors above, that lowers the linear growth rate to the next goal. `SYMMETRY` limits the deviation from
quasi-symmetry and `DISTANCE` the distance of two coils:

| | first coils | 18 steps without limits | 20 steps, `SYMMETRY=1.5e-2 DISTANCE=1.0` |
|---|---|---|---|
| growth rate (1/s) | 8.23e4 | 4.77e4 | 3.35e4 |
| displacement, root mean square and largest (m) | 0 | 0.18, 0.48 | 0.24, 0.46 |
| rotational transform on the axis, edge | 0.453, 0.583 | 0.508, 0.606 | 0.498, 0.596 |
| volume (m^3) | 629 | 630 | 618 |
| smallest distance of two coils (m) | 1.02 | 0.78 | 1.00 |
| deviation from quasi-symmetry | 1.51e-2 | 2.1e-2 | 1.51e-2 |

- The deviation is the rms on the surfaces s = 0.25 and 0.95 of (iota B x grad B . grad psi - G B . grad B)/B^3 with the poloidal flux function G = R B_phi.
- Two modes limit the rate. (2, -1) is the fastest at first, (5, -3) after a step that lowers it alone. Steps from the
  gradient of the fastest mode alone therefore jump between 7.0e4 and 7.6e4 1/s without progress. `towards` keeps the linear rates of all
  earlier results at the goal and moves on from there.
- The deviation from quasi-symmetry needs the same treatment. With the linear deviation of the newest result alone, steps of 40 mm cross
  the valley back and forth and the deviation grows to 2.0e-2. With those of all results and steps of at most 25 mm it returns to the limit.
- A step takes 2 to 5 minutes on 44 cores. Step 21 changes the rate by 0.7 %. One step from the first coils predicted 6.17e4 and gave 6.95e4 1/s.
- Pressure and plasma current are held. Modes of the family of even n are not part of the goal,
  so this shows the use of the derivatives and is no design.
