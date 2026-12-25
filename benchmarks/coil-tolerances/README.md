# Growth rate and coil errors

Derivative of an ideal growth rate in every point of the coils, used for the spread from random coil
errors and for a step of a coil optimization, against re-solved states.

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
Along the direction that lowers the rate most, an error of 2.4 % explains 47 of the 136 1/s. The curvature there has not been measured.

The error of the derivative comes from the finite set of harmonics. The derivative holds the straight-field-line angles of the
mode, while the re-solved state has its own, and only a complete set makes the growth rate independent of them. With 68 harmonics
on 6 cells instead of 152 on 8, derivative and central difference are -397 and -437, an error of 9 %.

**Optimization.** `optimize.sh 18 4.1e4` moves the coils step by step to a lower growth rate. Each step takes the smallest
displacement from the first coils, in the norm of the errors above, that lowers the linear growth rate to the next goal. The result:

| | first coils | after 18 steps |
|---|---|---|
| growth rate (1/s) | 8.23e4 | 4.77e4 |
| displacement, root mean square and largest (m) | 0 | 0.18, 0.48 |
| rotational transform on the axis, edge | 0.453, 0.583 | 0.508, 0.606 |
| volume (m^3) | 629 | 630 |
| smallest distance of two coils (m) | 1.02 | 0.78 |
| deviation from quasi-axisymmetry (s = 0.25, 0.95) | 0.9e-2, 1.9e-2 | 1.8e-2, 2.4e-2 |

- The deviation is the rms on a surface of (iota B x grad B . grad psi - G B . grad B)/B^3 with the poloidal flux function G = R B_phi.
- Two modes limit the rate. (2, -1) is the fastest at first, (5, -3) after a step that lowers it alone. Steps from the
  gradient of the fastest mode alone therefore jump between 7.0e4 and 7.6e4 1/s without progress. `towards` keeps the linear rates of all
  earlier results at the goal and moves on from there.
- A step takes 8 to 10 minutes on 44 cores. One step from the first coils predicted 6.17e4 and gave 6.95e4 1/s.
- Pressure and plasma current are held. The quasi-symmetry, the distance of the coils and modes of the family of even n are not part of the goal,
  so this shows the use of the derivative and is no design.
