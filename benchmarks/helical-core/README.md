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
| MILCA, spline lambda | 10 | (8, 4) | 0.0759 | 0.1680 | |
| MILCA, spline lambda | 12 | (8, 4) | 0.0776 | 0.1720 | |
| MILCA, spline lambda | 14 | (8, 4) | 0.0783 | 0.1735 | |
| MILCA, spline lambda | 16 | (8, 4) | 0.0777 | 0.1722 | -8.1e-6 |
| MILCA, spline lambda | 16 | (12, 5) | 0.0781 | 0.1732 | -8.2e-6 |
| MILCA, harmonic lambda | 16 | (12, 5) | 0.0543 | 0.1194 | -3.1e-6 |
| MILCA, harmonic lambda | 24 | (20, 8) | 0.0685 | 0.1513 | -5.4e-6 |

- VMEC++ gives the published numbers with 101 surfaces. Finer grids of both codes give a displacement 7 to 10 % larger, 0.170 and 0.173 m.
- Resolution decides about the existence of the state. With 51 surfaces or fewer VMEC++ stops at 0 to 10 mm, depending on the start, and
  MILCA with the harmonic lambda, 8 elements and (8, 4) modes at 3 mm.
- `lambda_form = 'spline'`, whose poloidal angle is free, needs 40 s on 16 cores with 12 elements. The harmonic form, which is the default, is
  not converged after 12 min.
- 5 % more pressure changes Z01 by 0.3 %.
- Limit: with the spline lambda and 18 or more elements the Newton iteration can stall. Above a tolerance of 1e-7 it stops too early,
  because the energy hardly depends on the displacement.

## Onset

![Displacement of the axis](onset.svg)

Published values read from the vector curves of Figs. 4 and 5 of the paper, MILCA with 16 elements, (8, 4) modes and the spline lambda. The growth
rate of the n = 1 mode of the axisymmetric state comes from `mhd_stability`, an independent linear calculation, at a density of 1e-7 kg/m³.

| Smallest safety factor | Z01, published (m) | Z01, MILCA (m) | dW/W, published | dW/W, MILCA | Growth rate (1/s) |
|---|---|---|---|---|---|
| 1.064 | 0 | 3e-5 | 0 | -2e-10 | stable |
| 1.043 | 0 | 6e-5 | 0 | -4e-10 | stable |
| 1.033 | 0.003 | 0.083 | 0 | -4.0e-7 | 5.8e4 |
| 1.022 | 0.108 | 0.136 | -2.1e-6 | -3.0e-6 | 9.2e4 |
| 1.012 | 0.157 | 0.172 | -5.5e-6 | -8.1e-6 | 1.08e5 |
| 1.002 | 0.195 | 0.203 | -1.0e-5 | -1.5e-5 | |
| 0.991 | 0.206 | 0.215 | -1.1e-5 | -1.5e-5 | 1.16e5 |
| 0.981 | 0.195 | 0.211 | -7.4e-6 | -1.0e-5 | |
| 0.971 | 0.169 | 0.191 | -4.2e-6 | -6.9e-6 | 1.09e5 |
| 0.961 | 0.128 | 0.172 | -1.4e-6 | -4.5e-6 | |
| 0.952 | 0.031 | 0.157 | 0 | -3.0e-6 | 9.5e4 |

- The helical state appears where the n = 1 mode becomes unstable, between 1.043 and 1.033.
- At 1.033 starts with an axis displaced by 11 and by 172 mm reach the same state.
- Below 1 the surfaces with q = 1 carry current sheets that no grid here resolves. At 0.952 the published displacement is small although
  the linear mode is unstable, so the published lower end of the range is not confirmed.

## Commands

```sh
python scan.py write runs 16 8 4
for d in runs/*; do (cd $d && nested_equilibrium --config in.nml); done   # at most 2 min each on 16 cores
python scan.py read runs
python vmecpp_state.py 101 12 5
```

One helical state: [`examples/nested-equilibrium/helical-core.nml`](../../examples/nested-equilibrium/helical-core.nml).
Python packages: netCDF4, vmecpp.
