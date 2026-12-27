# Helical core of a tokamak against ANIMEC and VMEC++

A tokamak with an axisymmetric edge can have a core displaced like cos(theta - phi) when q is flat and close to 1. Cooper et al.,
[Phys. Rev. Lett. 105, 035003 (2010)](https://doi.org/10.1103/PhysRevLett.105.035003), found this state with ANIMEC, a variant of VMEC.
Same input here: R = 0.8 + 0.2 cos u + 0.06 cos 2u, Z = 0.48 sin u (m), iota = 0.9 + a s - (0.6 + a) s^6 with s the normalised toroidal
flux, pressure proportional to 1 - s with beta = 0.5 %. R01 and Z01 are the n = 1 harmonics of the magnetic axis, dW is the energy of the
helical minus that of the axisymmetric state, W the magnetic energy.

## Case a = 0.2, smallest safety factor 1.012

| | Elements or surfaces | Modes (m, n) | R01 (m) | Z01 (m) | dW/W |
|---|---|---|---|---|---|
| ANIMEC, published | not stated | not stated | 0.071 | 0.157 | -5.5e-6 |
| VMEC++ 0.9.5 | 101 | (12, 5) | 0.0712 | 0.1573 | -5.5e-6 |
| VMEC++ | 201 | (12, 5) | 0.0758 | 0.1677 | -7.1e-6 |
| VMEC++ | 401 | (12, 5) | 0.0755 | 0.1671 | -7.4e-6 |
| VMEC++ | 201 | (16, 8) | 0.0766 | 0.1697 | -7.4e-6 |
| MILCA, no reference angle | 16 | (12, 5) | 0.0543 | 0.1194 | -3.1e-6 |
| MILCA, no reference angle | 24 | (20, 8) | 0.0685 | 0.1513 | -5.4e-6 |
| MILCA | 16 | (12, 6) | 0.0779 | 0.1727 | -7.8e-6 |
| MILCA | 24 | (12, 6) | 0.0782 | 0.1733 | -8.0e-6 |
| MILCA | 32 | (12, 6) | 0.0781 | 0.1730 | -8.1e-6 |
| MILCA | 48 | (12, 6) | 0.0780 | 0.1730 | -8.2e-6 |
| MILCA | 24 | (16, 8) | 0.0785 | 0.1739 | -8.2e-6 |
| MILCA | 32 | (16, 8) | 0.0784 | 0.1737 | -8.3e-6 |

- VMEC++ gives the published numbers with 101 surfaces. Finer grids of both codes give a displacement 7 to 11 % larger, 0.170 and
  0.173 +- 0.001 m.
- MILCA takes the poloidal angle from a solve on 12 elements (`angle_elements = 12`,
  [reference angle](../../docs/spline-fourier-map.md#reference-angle)). Ten elements for the angle change Z01 by 0.3 %. The error band
  of the run with 24 elements and (12, 6) modes puts the flux surfaces within 3.4 mm (root mean square).
- Without the reference angle neither elements nor modes converge the state, and with 8 elements and (8, 4) modes Z01 is 3 mm.
  VMEC++ with 51 surfaces or fewer stops at 0 to 10 mm, depending on the start.
- 5 % more pressure changes Z01 by 0.3 %.

## Onset

![Displacement of the axis](onset.svg)

Published values read from the vector curves of Figs. 4 and 5 of the paper, MILCA with 24 elements and (12, 6) modes. The growth
rate of the n = 1 mode of the axisymmetric state comes from `mhd_stability`, an independent linear calculation, at a density of 1e-7 kg/m³.

| Smallest safety factor | Z01, published (m) | Z01, MILCA (m) | dW/W, published | dW/W, MILCA | Growth rate (1/s) |
|---|---|---|---|---|---|
| 1.064 | 0 | 0.000 | 0 | < 4e-9 | stable |
| 1.043 | 0 | 0.000 | 0 | < 4e-9 | stable |
| 1.033 | 0.003 | 0.084 | 0 | -4.0e-7 | 5.8e4 |
| 1.022 | 0.108 | 0.136 | -2.1e-6 | -3.0e-6 | 9.2e4 |
| 1.012 | 0.157 | 0.173 | -5.5e-6 | -8.0e-6 | 1.08e5 |
| 1.002 | 0.195 | 0.206 | -1.0e-5 | -1.5e-5 | |
| 0.991 | 0.206 | 0.214 | -1.1e-5 | -1.5e-5 | 1.16e5 |
| 0.981 | 0.195 | 0.209 | -7.4e-6 | -1.0e-5 | |
| 0.971 | 0.169 | 0.196 | -4.2e-6 | -6.9e-6 | 1.09e5 |
| 0.961 | 0.128 | 0.177 | -1.4e-6 | -4.4e-6 | |
| 0.952 | 0.031 | 0.158 | 0 | -2.9e-6 | 9.5e4 |

- The helical state appears where the n = 1 mode becomes unstable, between 1.043 and 1.033.
- At 1.033 starts with an axis displaced by 11 and by 172 mm reach the same state.
- Below 1 the surfaces with q = 1 carry current sheets that this grid does not resolve. At 0.952 the published displacement is small although
  the linear mode is unstable, so the published lower end of the range is not confirmed.

## Commands

```sh
python scan.py write runs 24 12 6
for d in runs/*; do (cd $d && nested_equilibrium --config in.nml); done   # 2 to 5 min each on 16 cores
python scan.py read runs
python vmecpp_state.py 101 12 5
```

One helical state: [`examples/nested-equilibrium/helical-core.nml`](../../examples/nested-equilibrium/helical-core.nml).
Python packages: netCDF4, vmecpp.
