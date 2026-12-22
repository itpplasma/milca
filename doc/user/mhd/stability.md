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
    gam=0 "rows=2,0,15,-8,0,9,12,2,11" delta=1e-6 \
    "chart='boozer'" bm=36 bk=8 bnt=152 bnz=40 ntheta=128 nzeta=24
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
| `bm`, `bk` | highest m, highest n per field period of the Boozer transform |
| `bnt`, `bnz`, `ntheta`, `nzeta` | angle points per field period of the transform and of the energy integral |
| `expect_below` | fails unless this many eigenvalues lie below `-delta` |

It prints the number of eigenvalues below the threshold and the lowest
eigenvalue with its dominant harmonic. The
[benchmark directory](https://github.com/itpplasma/milca/tree/main/benchmarks/stellarator-stability)
also writes the TERPSICHORE input for the same equilibrium and Fourier set.

### LHD, n = 2 family

Fixed boundary of Nakamura et al. (1995), zero net current, VMEC++ with 301
surfaces, incompressible limit \(\gamma=0\), the same m and n in both codes.
TERPSICHORE uses Boozer angles, MILCA the angle stated. \(\beta_0\) is the
central beta and \(\Lambda=\omega^2\mu_0\rho R_0^2/B_0^2\).

| \(\beta_0\) | TERPSICHORE: number of \(\Lambda<-10^{-6}\), lowest \(\Lambda\) | MILCA, number of \(\Lambda<-10^{-6}\) |
|---|---|---|
| 0 | 0 | 0 (VMEC angle) |
| 2.07 % | 2, -1.1e-6 | 0 (VMEC angle) |
| 2.97 % | 3, -2.4e-5 | 0 (VMEC angle) |
| 3.86 % | 3, -8.7e-5 | 0 (VMEC and Boozer angles) |
| 4.72 % | 3, -1.5e-4 | 0 (VMEC and Boozer angles) |

**The codes disagree.** MILCA's lowest value at 3.86 % in the VMEC angle is
+3.9e-4, +3.7e-4 and +3.6e-4 with 48, 96 and 192 radial cells.

- Excluded as cause: the poloidal angle, the radial resolution up to 96 cells
  packed at \(\iota=2/3\), and the kinetic energy, which does not affect the
  count.
- Open: a term of \(\delta W\) or the displacement model. The next check
  evaluates MILCA's \(\delta W\) on TERPSICHORE's eigenfunction.
- Separate discrepancy: the TERPSICHORE eigenvalue is about 15 times smaller in
  size than the published \(\Lambda=-1.39\times10^{-3}\) at 3.86 %. The paper
  does not state the resolution, the Fourier set or the model switches. A
  different kinetic-energy model gives the published order of magnitude, but
  another dominant harmonic.
- The equilibria violate the Mercier criterion at 3.86 %, so the number of
  unstable modes grows with the resolved mode numbers. In the n = 5 family
  MILCA finds \(\Lambda=-3.8\times10^{-5}\) there.

### W7-X low-iota high-mirror variant, N = 2 family

Equilibrium of Nührenberg (1996) at 1 % average beta. With the same 39
harmonics neither code finds \(\Lambda<-10^{-6}\). The published CAS3D
eigenvalue \(-5.3365\times10^{-4}\) uses 139 harmonics and is not reached.

### Exact sheared 3D equilibrium

Landreman's analytic equilibrium violates the Mercier criterion. MILCA finds
both mode families unstable, and the spectrum is not converged.

### JOREK and M3D-C1

No stellarator stability comparison with either code exists. The planned case
is the set of W7-A, QA and QH equilibria of Patil et al. (2026), with
published growth rates of NIMSTELL, JOREK and CASTOR3D.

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
- S. Patil et al., Phys. Plasmas 33, 113901 (2026),
  [doi:10.1063/5.0351043](https://doi.org/10.1063/5.0351043).
