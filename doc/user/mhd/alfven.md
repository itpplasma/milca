---
title: Alfvén waves and fast ions
---

\(\Phi\) is the electrostatic potential, \(b=B/|B|\), \(s\) the normalised
toroidal flux, \(\theta,\varphi_B\) the Boozer angles and \(f=\omega/2\pi\)
the frequency. QA means quasi-axisymmetric, ITPA the International Tokamak
Physics Activity. The reduced model keeps the shear Alfvén wave at low beta:

$$
\int\frac{\mu_0\rho\,\omega^2}{B^2}\nabla\tilde\Phi^*\cdot\nabla\Phi\,dV
=\int\nabla(b\cdot\nabla\tilde\Phi)^*\cdot\nabla(b\cdot\nabla\Phi)\,dV. \tag{1}
$$

On one flux surface (1) reduces to the Alfvén continuum. The full model is
\(Kx=\omega^2Mx\) of [linear stability](stability.html), with pressure,
current and compression. Derivations, checks and resolution studies:
[specification](https://github.com/itpplasma/milca/blob/main/docs/alfven.md).

## Programs

Every program is called as `program INPUT`. The input is a text file with
numbers in SI units. The header of each source file defines it line by line.

| Program | Problem | Equilibrium file | Output |
|---|---|---|---|
| [`alfven_continuum`](https://github.com/itpplasma/milca/blob/main/app/alfven_continuum.f90) | reduced continuum | Boozer `.bc` | s, f [kHz], dominant m, n |
| [`alfven_global`](https://github.com/itpplasma/milca/blob/main/app/alfven_global.f90) | reduced global modes | Boozer `.bc` | f [kHz], residual, m, n, peak s, optional profiles |
| [`ideal_continuum_vmec`](https://github.com/itpplasma/milca/blob/main/app/ideal_continuum_vmec.f90) | Alfvén and slow continua, full MHD | VMEC `wout` | s, f [kHz], share of binormal motion |
| [`ideal_alfven_vmec`](https://github.com/itpplasma/milca/blob/main/app/ideal_alfven_vmec.f90) | global modes, full MHD | VMEC `wout` | number of eigenvalues below the target, f [kHz], residual, harmonics |
| [`tae_drive`](https://github.com/itpplasma/milca/blob/main/app/tae_drive.f90) | growth rate from Maxwellian fast ions, axisymmetric | Boozer `.bc` | power per orbit class, growth rate [1/s] |
| [`orbit_spectrum`](https://github.com/itpplasma/milca/blob/main/app/orbit_spectrum.f90) | resonant torque of thin orbits, axisymmetric | Boozer `.bc` of the field and of the perturbation | torque per bounce harmonic [N m] |

Input of `alfven_continuum`:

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

## Results

| Case | Quantity | Reference | Difference |
|---|---|---|---|
| CTOK tokamak | continuum | ALFVEX, STELLGAP | 9.3e-6 at most, 0.50 % on average |
| precise QA stellarator | continuum | ALFVEX, STELLGAP | 4.5e-5 at most, 0.23 % on average |
| W7-X, beta 4 % | continuum | ALFVEX, STELLGAP | 2.2e-4 at most, 0.18 % on average |
| finite-beta QA of Knyazev et al. | continuum | ALFVEX, archived STELLGAP | 1.6e-4 at most, 0.83 % on average |
| ITPA tokamak | toroidal Alfvén eigenmode (TAE), reduced model, 65.685 kHz | ALFVEX, 65.683 kHz | 2.7e-5 |
| ITPA tokamak | TAE, full model, 4.013e5 rad/s | CAS3D, published 4.01e5 rad/s | within the published digits |
| W7-X, beta 4 % | gap modes at 90.238, 100.731 and 231.098 kHz | ALFVEX | at most 1.1e-5, both extrapolated |

The W7-X modes peak near the edge and move by 1e-3 with the position of the outer
boundary, so MILCA's values are extrapolated to s = 1 and those of ALFVEX to
zero radial spacing.

The offset of STELLGAP comes from its angle grid. With a periodic grid it
differs from MILCA by 1.1e-6 (QA) and 4.3e-6 (W7-X) on average.

Input files and commands for MILCA, ALFVEX, STELLGAP and VMEC++:
[Alfvén benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/alfven).

## References

- D. A. Spong, E. D'Azevedo and Y. Todo, Phys. Plasmas 17, 022106 (2010),
  [doi:10.1063/1.3313818](https://doi.org/10.1063/1.3313818): AE3D.
- A. Könies et al., Nucl. Fusion 58, 126027 (2018),
  [doi:10.1088/1741-4326/aae4e6](https://doi.org/10.1088/1741-4326/aae4e6):
  ITPA case.
- S. Knyazev et al., [arXiv:2603.03118](https://arxiv.org/abs/2603.03118)
  (2026), data [doi:10.5281/zenodo.21299908](https://doi.org/10.5281/zenodo.21299908).
