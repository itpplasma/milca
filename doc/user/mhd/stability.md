---
title: Linear ideal stability
---

For a displacement \(\xi\,e^{i\omega t}\) of a static equilibrium, ideal MHD
gives the eigenvalue problem

$$
K x=\omega^2Mx,\qquad
\tfrac12x^HKx=\delta W(\xi),\qquad
\tfrac12x^HMx=\tfrac12\int\rho|\xi|^2dV, \tag{1}
$$

$$
\delta W=\frac12\int\Big[\frac{|Q|^2}{\mu_0}-\xi_\perp^*\cdot(J\times Q)
+\gamma p\,|\nabla\cdot\xi|^2+(\xi_\perp\cdot\nabla p)\,\nabla\cdot\xi_\perp^*\Big]dV
+\delta W_\mathrm{vacuum}, \tag{2}
$$

with the perturbed field \(Q=\nabla\times(\xi\times B)\).
\(\gamma\) is the adiabatic index. A mode is unstable for \(\omega^2<0\).
MILCA expands \(\xi\) in Fourier harmonics \(e^{i(m\theta+n\zeta)}\) times
finite elements in radius, counts the negative eigenvalues of \(K\) from the signs of
the pivots of its triangular factorisation and computes the lowest ones by a Lanczos iteration
([specification](https://github.com/itpplasma/milca/blob/main/docs/stability.md)).

## 1D: cylinder

| Model | Module | Verified against |
|---|---|---|
| full \(\delta W\), vacuum and ideal wall | `milca_ideal_cylinder` | Gruber and Rappaz (1985) cases A to F, except the maxima of two scans, Kruskal-Shafranov limit, step and flat current, Z-pinch, hard-core pinch |
| stellarator with averaged curvature | `milca_averaged_interchange` | Carreras et al. (2001), except the thresholds for a locally flattened pressure |
| tearing index \(\Delta'\) and kink | `cyl_tearing_delta_prime` | Wesson's uniform current channel |

Tests:

```sh
ctest --test-dir build -R 'cylinder_benchmark_|averaged_interchange_'
```

## 2D: axisymmetric torus

| Case | Reference | Result |
|---|---|---|
| three Solov'ev tori | Kerner et al. (1998), and ERATO, MARS and TERPSICHORE in Fu et al. (1992) | normalised growth rates 1.255, 0.284 and 0.05384 within 1 % |
| internal kink, \(R_0/a=10\) | marginal \(\beta_p\) of Kerner et al. (1998), Fig. 5 | within 0.02 at \(q_0=0.95\) and 0.975, open at \(q_0=0.99\) |
| local ballooning, shear s and pressure gradient alpha | first stability boundary near alpha = 0.6 at s = 1 | reproduced ([specification](https://github.com/itpplasma/milca/blob/main/docs/ballooning-beta.md)) |

```sh
ctest --test-dir build -R 'toroidal_benchmark_solovev|ballooning_s_alpha'
```

The boundary is fixed. DCON is not compared.

## Stellarators

Input is a VMEC `wout` file, for example from VMEC++. The driver is the test
program `test_stellarator_benchmarks`. An application does not exist yet.

```sh
B=benchmarks/stellarator-stability
LHD_NS=301 python3 $B/lhd_vmecpp.py "$vmec" II 3.86 out
build/test_stellarator_benchmarks field   out/wout_lhd_II_3.86.nc
build/test_stellarator_benchmarks mercier out/wout_lhd_II_3.86.nc
build/test_stellarator_benchmarks family  out/wout_lhd_II_3.86.nc \
    gam=0 "rows=2,0,15,-8,0,9,12,2,11" delta=1.5e-5 cells=48 \
    "chart='boozer'" aligned=T bm=36 bk=8 bnt=120 bnz=40 ntheta=96 nzeta=24
```

`$vmec` is the `vmec_standalone` program of VMEC++. Settings of `family`:

| Setting | Meaning |
|---|---|
| `rows` | triples n, lowest m, highest m of the Fourier set |
| `n0` | n of the family, which couples n and n plus multiples of the field periods, if `rows` is absent |
| `gam` | adiabatic index |
| `delta` | threshold: eigenvalues below `-delta` are counted, default 1e-4 |
| `cells`, `core` | radial elements, radius inside which the displacement is zero |
| `chart` | poloidal angle: default VMEC, or `'boozer'` |
| `aligned` | `T`: unknowns \(B^2\sqrt g\,\xi^\rho\), \(\mu\), \(\eta\) of equation (3) instead of the densities \(\sqrt g\,\xi^i\), needs `'boozer'` |
| `r0` | reference radius \(R_0\) in m, default 3.9 |
| `bm`, `bk` | highest m, highest n per field period of the Boozer transform |
| `bnt`, `bnz`, `ntheta`, `nzeta` | angle points per field period of the transform and of the energy integral |
| `expect_below` | fails unless this many eigenvalues lie below `-delta` |
| `expect_lambda`, `tol` | fails unless the lowest \(\Lambda\) has this value within the relative tolerance |

It prints the number of eigenvalues below the threshold and the lowest
eigenvalue with its dominant harmonic. The
[benchmark directory](https://github.com/itpplasma/milca/tree/main/benchmarks/stellarator-stability)
also writes the TERPSICHORE input for the same equilibrium and Fourier set.

### Aligned unknowns

A pressure-driven mode localised at a rational surface has a normal displacement
that is constant along the field. In Boozer angles
\(\sqrt g\propto1/B^2\), so that displacement is one harmonic of

$$
B^2\sqrt g\,\xi^\rho,\qquad
\xi=\mu B+\eta\,\frac{B\times\nabla\rho}{B^2}+\dots, \tag{3}
$$

but many harmonics of the density \(\sqrt g\,\xi^\rho\). A truncated set of
densities bends the field and hides the instability. For LHD the spurious
bending is \(k^2_{\min}=0.22\) with 36 harmonics, against
\(|\Lambda|=1.8\times10^{-3}\) of the mode. Use `aligned=T` with
`chart='boozer'` for pressure-driven modes.

### LHD, n = 2 family

Fixed boundary of Nakamura et al. (1995), zero net current, VMEC++ with 301
surfaces, incompressible limit \(\gamma=0\), Boozer angles and the same 36
harmonics in both codes. \(\beta_0\) is the central beta and
\(\Lambda=\omega^2\mu_0\rho R_0^2/B_0^2\). The dominant harmonic is
\(m=3\), \(n=2\) throughout.

| \(\beta_0\) | MILCA | TERPSICHORE, same problem | TERPSICHORE, settings of the paper | published |
|---|---|---|---|---|
| 0 | stable | stable | stable | |
| 2.97 % | -5.96e-4 | -6.11e-4 | -3.54e-4 | -4.30e-4 |
| 3.86 % | -1.764e-3 | -1.777e-3 | -1.30e-3 | -1.39e-3 |
| 4.72 % | -2.441e-3 | -2.432e-3 | -2.21e-3 | -2.19e-3 |
| 5.55 % | -2.204e-3 | -2.161e-3 | -2.58e-3 | -2.44e-3 |

- The codes agree within 2.4 %. MILCA's value at 3.86 % changes by 3e-4 of
  itself from 48 to 96 radial cells.
- The paper uses a reduced kinetic energy. The run with its settings also
  smooths the parallel current at rational surfaces (DELTAJP = 4e-2), which
  lowers \(|\Lambda|\) at 3.86 % by 26 %.
- TERPSICHORE prints \(\Lambda B_0^2/R_0^2\) in 1/m², here \(\Lambda/14.8\).
- The equilibria violate the Mercier criterion, so further unstable modes appear
  with more harmonics. The table follows one mode on one set.

### W7-X low-iota high-mirror variant, N = 2 family

Equilibrium of Nührenberg (1996) at 1 % average beta, 39 harmonics, dominant
harmonic \(m=3\), \(n=-2\). The mode reaches the axis, where MILCA sets the
displacement to zero inside the flux label `core`:

| | `core` | \(\Lambda\) |
|---|---|---|
| MILCA | 0.03 | -5.03e-4 |
| MILCA | 0.02 | -6.66e-4 |
| MILCA | 0.01 | -7.99e-4 |
| TERPSICHORE | no core | -7.94e-4 |

With 89 harmonics and `core=0.01` MILCA gives -9.92e-4 and TERPSICHORE
-1.051e-3. MILCA's value still grows at 0.01 and is not converged in `core`. Smaller cores
give spurious modes, because VMEC states carry a wrong current near the axis. The published CAS3D eigenvalue is
\(-5.3365\times10^{-4}\) for the same harmonic, with 139 harmonics and a
normalisation that is not established here.

### Precise quasi-axisymmetry

Boundary of Landreman and Paul (2022) at 1 % average beta, pressure linear in
the flux, zero net current. Modes with odd and even n do not couple.

| n | MILCA | TERPSICHORE | m, n |
|---|---|---|---|
| odd | -7.091e-3 | -7.096e-3 | 12, -5 |
| even | -2.65e-3 (`core=0.01`) | -2.85e-3 | 5, -2 |

Both codes find the vacuum field stable. The table has \(\lvert n\rvert\le5\) and
\(\gamma=0\). At \(\gamma=5/3\) MILCA gives for even n, with `core=0.01`:

| harmonics | \(\Lambda\) | m, n |
|---|---|---|
| \(\lvert n\rvert\le4\), \(m\le14\) | -8.064e-4 | 5, -2 |
| \(\lvert n\rvert\le4\), \(m\le26\) | -8.064e-4 | 5, -2 |
| \(\lvert n\rvert\le8\), \(m\le24\) | -7.452e-3 | 19, -8 |

The lowest eigenvalue is converged in m and not in n: the equilibrium violates
the Mercier criterion, and shorter wavelengths grow faster. Compare codes on the
same range of n. From 2 % beta neither code has a converged lowest eigenvalue on a
fixed range.

Use at least 301 VMEC surfaces: with 99 the QA vacuum field shows spurious
unstable modes.

### Exact sheared 3D equilibrium

Landreman's analytic equilibrium violates the Mercier criterion. MILCA finds
both mode families unstable, and the spectrum is not converged.

### JOREK and M3D-C1

No stellarator stability comparison with either code exists.

M3D-C1 has a linear mode (`linear = 1`). For a stellarator it reads the VMEC
file (`igeometry = 1`, `iread_vmec = 1`), needs the real 3D build and advances
the resistive, viscous equations in time, so one run gives the fastest-growing
mode of all families. With growth rate \(\gamma_g\) the comparison is
\(\Lambda=-\gamma_g^2\mu_0\rho R_0^2/B_0^2\) at \(\gamma=5/3\) in the limit of
vanishing resistivity and viscosity.

Published growth rates of NIMSTELL, JOREK and CASTOR3D exist for the W7-A, QA
and QH equilibria of Patil et al. (2026).

## References

- R. Gruber and J. Rappaz, *Finite Element Methods in Linear Ideal
  Magnetohydrodynamics*, Springer (1985).
- W. Kerner et al., J. Comput. Phys. 142, 271 (1998),
  [doi:10.1006/jcph.1998.5910](https://doi.org/10.1006/jcph.1998.5910).
- G. Y. Fu et al., Phys. Fluids B 4, 1401 (1992),
  [doi:10.1063/1.860100](https://doi.org/10.1063/1.860100).
- B. A. Carreras et al., Phys. Plasmas 8, 990 (2001),
  [doi:10.1063/1.1349877](https://doi.org/10.1063/1.1349877).
- Y. Nakamura et al., report PPPL-3092 (1995).
- C. Nührenberg, Phys. Plasmas 3, 2401 (1996),
  [doi:10.1063/1.871924](https://doi.org/10.1063/1.871924).
- M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022),
  [doi:10.1103/PhysRevLett.128.035001](https://doi.org/10.1103/PhysRevLett.128.035001).
- S. Patil et al., Phys. Plasmas 33, 113901 (2026),
  [doi:10.1063/5.0351043](https://doi.org/10.1063/5.0351043).
