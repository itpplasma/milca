---
title: Alfvén waves and fast ions
---

These programs compute the frequencies of shear Alfvén waves in an equilibrium, the global modes
in their gaps and the growth rate that fast ions give them.

## Programs

Every program is called as `program INPUT`. The input is a text file with
numbers in SI units, defined line by line in the header of each source file.

| Program | Problem | Equilibrium file | Output |
|---|---|---|---|
| [`alfven_continuum`](https://github.com/itpplasma/milca/blob/main/app/alfven_continuum.f90) | reduced continuum | Boozer `.bc` | s, f [kHz], dominant m, n |
| [`alfven_global`](https://github.com/itpplasma/milca/blob/main/app/alfven_global.f90) | reduced global modes | Boozer `.bc` | f [kHz], residual, m, n, peak s, optional profiles |
| [`ideal_continuum_vmec`](https://github.com/itpplasma/milca/blob/main/app/ideal_continuum_vmec.f90) | Alfvén and slow continua, full MHD | VMEC `wout` | s, f [kHz], share of binormal motion |
| [`ideal_alfven_vmec`](https://github.com/itpplasma/milca/blob/main/app/ideal_alfven_vmec.f90) | global modes, full MHD | VMEC `wout` | number of eigenvalues below the target, f [kHz], residual, harmonics |
| [`tae_drive`](https://github.com/itpplasma/milca/blob/main/app/tae_drive.f90) | growth rate from Maxwellian fast ions, axisymmetric | Boozer `.bc` | power per orbit class, growth rate [1/s] |
| [`orbit_spectrum`](https://github.com/itpplasma/milca/blob/main/app/orbit_spectrum.f90) | resonant torque of thin orbits, axisymmetric | Boozer `.bc` of the field and of the perturbation | torque per bounce harmonic [N m] |

## Continuum from a VMEC file

[`continuum.in`](https://github.com/itpplasma/milca/blob/main/examples/alfven/continuum.in) for the
[rotating ellipse](stability.html#preparation):

```text
wout_rotating_ellipse_cold.nc
10.0 3.34e-8 1.6667
-1 1 6 0 0
48 16
2 16 6
4
0.2
0.4
0.6
0.8
```

| Line | Content |
|---|---|
| 1 | `wout` file |
| 2 | major radius [m], mass density [kg/m³], adiabatic index |
| 3 | n, lowest m, highest m, lowest and highest k: harmonics n + k times the field periods |
| 4 | poloidal and toroidal integration points |
| 5 | angles: 0 VMEC, 1 straight field lines, `2 M K` Boozer with harmonics up to M and K per field period |
| 6 on | number of surfaces, then the normalised toroidal flux of each on its own line |

```sh
ideal_continuum_vmec continuum.in
```

prints flux, frequency in kHz and the share of the motion across the field in the surface: 1 is a shear Alfvén
wave, 0 a sound wave.

## Global modes from a VMEC file

[`modes.in`](https://github.com/itpplasma/milca/blob/main/examples/alfven/modes.in):

```text
wout_rotating_ellipse_cold.nc
10.0 3.34e-8 1.6667
48 3 0.03 1
-1 0 6 0 0
48 16
60 6
2 16 6
```

Line 3 holds the radial cells, the polynomial degree, the radius of the rigid core and 1 for Boozer
unknowns. Line 6 is the frequency to search next to in kHz and the number of modes. The others are as above.

```sh
ideal_alfven_vmec modes.in
```

prints per mode the frequency in kHz, the residual, the three largest harmonics as index and share and the
radius of the peak. A mode with a frequency inside the continuum is damped and strongly localised.
Look for frequencies in a gap of the continuum.

## Reduced continuum from a Boozer file

Input of `alfven_continuum`, which keeps the shear Alfvén wave only:

```text
tokamak.bc
3.34e-8 64 1 0
2
10 6
11 6
1
0.5
```

The lines hold the equilibrium file, then mass density [kg/m^3], number of
poloidal and toroidal angles over one field period and parity (0 for complex harmonics), then the
number of harmonics and their m and n, then the number of surfaces and their s.

Programs that read `.bc` files use the phase \(m\theta-n\varphi_B\) with n over
the whole torus. Programs that read `wout` files use \(m\theta+n\zeta\), so n
has the opposite sign.

[Comparisons with ALFVEX, STELLGAP and CAS3D](https://github.com/itpplasma/milca/tree/main/benchmarks/alfven)
are kept with the benchmarks.

## Model

The full model is \(Kx=\omega^2Mx\) of [linear stability](stability.html#model), with pressure, current and
compression. The reduced model keeps the shear Alfvén wave at low beta,

$$
\int\frac{\mu_0\rho\,\omega^2}{B^2}\nabla\tilde\Phi^*\cdot\nabla\Phi\,dV
=\int\nabla(b\cdot\nabla\tilde\Phi)^*\cdot\nabla(b\cdot\nabla\Phi)\,dV, \tag{1}
$$

with the electrostatic potential \(\Phi\) and \(b=B/|B|\)
([derivation](https://github.com/itpplasma/milca/blob/main/docs/alfven.md)).
