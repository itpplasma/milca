---
title: Linear stability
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

The plasma edge is fixed or, for ideal modes, free, without a wall or with an ideal
wall. Resistive walls are [planned](https://github.com/itpplasma/milca/blob/main/docs/stability.md#realistic-stellarators).

Input is a VMEC `wout` file, for example from VMEC++. The solver is the test
program `build/test_stellarator_benchmarks` of a MILCA build with NetCDF
([Getting started](../getting-started.html)). An application does not exist yet. The two
examples below run from the repository root, need [uv](https://docs.astral.sh/uv/) and download their input.

### Ideal mode of a quasi-axisymmetric stellarator

```sh
B=benchmarks/stellarator-stability
QA_NS=99 uv run --no-project --python 3.12 --with vmecpp \
    python $B/qa_vmecpp.py 1 out
build/test_stellarator_benchmarks family out/wout_qa_1.nc \
    "chart='boozer'" aligned=T r0=1 gam=0 delta=1e-4 core=0.03 cells=24 \
    "rows=-5,4,20,-3,0,14,-7,8,24" bm=24 bk=8 bnt=96 bnz=64 ntheta=64 nzeta=24
```

Each step takes less than a minute on a current laptop. The equilibrium has
1 % average beta. The result is

```text
family: n0  2, eigenvalues below -delta   29
family: lowest Lambda -9.0698E-03, dominant (m, n)  12  -5, share 0.887, resonant rho 0.5273
```

29 eigenvalues lie below `-delta`, and the fastest mode has
\(\Lambda=-9.07\times10^{-3}\), mainly the harmonic \(m=12\), \(n=-5\) next to the
surface \(\rho=0.527\), where \(m\iota+n=0\). 301 surfaces and the smaller Fourier set of the
comparison below give \(-7.09\times10^{-3}\). \(\rho\) is the square root of the
normalised toroidal flux.

### Tearing mode of W7-A

```sh
W7A_NS=99 uv run --no-project --python 3.12 --with vmecpp \
    python $B/w7a_vmecpp.py 1 0.01 out
build/test_stellarator_benchmarks family out/wout_w7a_1.nc \
    "chart='boozer'" aligned=T r0=1.99 gam=1.6666667 eta=2.12e-7 growth=6e-3 \
    "rows=-1,-1,5,-6,-1,6,4,-4,3" core=0.003 cells=32 axis=1 \
    pack=60 pack_w=0.02 pack_iota=0.5 bm=24 bk=8 bnt=96 bnz=48 ntheta=32 nzeta=16
```

The result is

```text
family: Gamma  5.95008E-03 -2.60171E-12, residual 3.0E-07, dominant (m, n)   2  -1, share 1.000, resonant rho 0.7668
```

`Gamma` is the growth rate in units of \(v_A/R_0\), real and imaginary part. With
the Alfvén speed \(v_A=B_0/\sqrt{\mu_0\rho}=3.66\times10^6\) m/s it is
\(1.09\times10^4\) 1/s. The resistivity is \(1.938\times10^{-6}\) Ωm.
CASTOR3D gives \(1.075\times10^4\) 1/s for this case of Patil et al. (2026), and MILCA reaches
\(1.076\times10^4\) 1/s on a finer grid.

### Local ballooning limit

Ideal modes of very high toroidal mode number are tested surface by surface, on the
equilibrium of the first example:

```sh
build/test_stellarator_benchmarks ballooning out/wout_qa_1.nc r0=1 surfaces=0.1,0.5,0.9
```

`gamma^2` is \(\Gamma^2\), positive when unstable. `balance` is the same number with the
curvature taken from the pressure balance, so a large difference means that the
equilibrium is not accurate enough. With `eta` > 0 and `ntor=5,10,20` the program also prints
local growth rates at these toroidal mode numbers. They show where the growth rate
peaks and are several times too large at low n.

```text
ballooning: s, gamma^2, balance, error, alpha, zeta0 0.1000  2.27801498E-03  2.28009349E-03  6.44E-08   2.3562   1.5708
ballooning: s, gamma^2, balance, error, alpha, zeta0 0.5000  1.17920571E-02  1.17919559E-02  3.75E-07   1.1781   2.7489
ballooning: s, gamma^2, balance, error, alpha, zeta0 0.9000  1.89356804E-02  1.89382921E-02  6.39E-07   1.1781   2.7489
```

The state is unstable at high n. With the same settings MILCA agrees with
[COBRAVMEC](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#local-ballooning-limit)
within 0.7 % on LHD, W7-X, W7-A and precise QA.

### Units and settings

\(B_0=|F|/R_0\) with the edge poloidal-current function F, \(R_0\) = `r0`, and
\(\rho\) the mass density on the axis. Then

$$
\Lambda=\frac{\omega^2R_0^2}{v_A^2},\qquad
\Gamma=\frac{\gamma_gR_0}{v_A},\qquad
\texttt{eta}=\frac{\eta}{\mu_0v_AR_0}, \tag{3}
$$

for an ideal eigenvalue, a growth rate \(\gamma_g\) in 1/s and a resistivity
\(\eta\) in Ωm. An unstable ideal mode has \(\Gamma=\sqrt{-\Lambda}\).

| Setting | Meaning |
|---|---|
| `r0` | reference radius \(R_0\) in m, default 3.9 |
| `gam` | adiabatic index |
| `density` | mass density over its axis value as polynomial coefficients in the normalised toroidal flux s |
| `rows` | triples n, lowest m, highest m of the Fourier set |
| `n0` | n of the family, which couples n and n plus multiples of the field periods, if `rows` is absent |
| `eta` | resistivity. 0, the default, solves the ideal problem |
| `conductivity` | with `eta` > 0: profile, resistivity = `eta`/`conductivity`, as polynomial coefficients in s. Uniform by default |
| `viscosity` | kinematic viscosity over \(v_AR_0\), only with `eta` > 0. 0 by default |
| `growth`, `nmodes` | resistive: returns the `nmodes` growth rates nearest to `growth` |
| `target`, `nmodes` | ideal: returns the `nmodes` eigenvalues \(\Lambda\) nearest to `target` < 0 |
| `delta` | ideal, without `target`: counts the eigenvalues below `-delta` and returns the lowest |
| `free` | T: free plasma edge, ideal modes with `n0` ≠ 0. F, the default, fixes the edge |
| `wall` | with `free=T`: ideal wall, the edge with its harmonics m > 0 multiplied by `wall` > 1. 0, the default, is no wall |
| `nvt`, `nvz` | points of the plasma edge per field period, poloidal and toroidal, for the vacuum energy of `free=T` |
| `cells`, `core` | radial cells, s inside which the displacement is zero |
| `pack`, `pack_w`, `pack_iota`, `axis` | cell density in s proportional to \(1+\texttt{pack}\,e^{-(s-s_0)^2/\texttt{pack\_w}^2}+\texttt{axis}/\sqrt s\) with \(\iota(s_0)\) = `pack_iota`, uniform by default |
| `chart`, `aligned` | angles and unknowns, see below |
| `bm`, `bk`, `bnt`, `bnz` | highest m, highest n per field period and angle points of the Boozer transform |
| `ntheta`, `nzeta` | angle points per field period of the energy integral |
| `surfaces`, `ntor` | ballooning: surfaces s, toroidal mode numbers with `eta` > 0 |
| `nalpha`, `nzeta0`, `turns`, `points` | ballooning: field lines, wave-vector angles per field period, toroidal turns to each side, elements of a line |

Defaults: `gam` 5/3, `core` 0.03, `cells` 48, `delta` 1e-4, `growth` 0.01, `nmodes` 1,
`chart` 'vmec', `aligned` F, `bm` 24, `bk` 4, `bnt` 64, `bnz` 24, `ntheta` 96, `nzeta` 16,
`free` F, `wall` 0, `nvt` 48, `nvz` 24, `nalpha` 16, `nzeta0` 8, `turns` 10, `points` 1000.

### Choices that decide the result

- **Unknowns.** Use `"chart='boozer'" aligned=T`. A mode localised at a rational
  surface has a normal displacement that is constant along the field. In Boozer
  angles that is one harmonic of \(B^2\sqrt g\,\xi^\rho\), the unknown of
  `aligned=T`, but many harmonics of the default unknown \(\sqrt g\,\xi^\rho\). With
  36 harmonics the default misses the LHD instability
  ([derivation](https://github.com/itpplasma/milca/blob/main/docs/stability-flux-coordinates.md#unknowns-aligned-with-the-field)).
- **Edge.** A fixed edge hides modes that move the plasma surface. For a verdict on
  a device use `free=T`. For the precise QA stellarator at 1 % beta this doubles
  \(|\Lambda|\).
- **Equilibrium.** Use at least 301 VMEC surfaces for results. With 99 the vacuum
  field of a quasi-axisymmetric stellarator shows spurious unstable modes.
- **Core.** Vary `core`. Modes that reach the axis are stabilised by it, and below
  0.01 the ideal problem picks up spurious modes from the current that VMEC
  states carry near the axis.
- **Range of n.** Pressure-driven modes often grow faster at shorter wavelength.
  Compare codes on the same Fourier set or follow one mode with `target`.
- **Resistive layer.** Pack at least ten cells into the layer. Its width scales as
  \(\eta^{2/5}\) for a tearing mode.

### Comparison with other codes

Growth rates in 1/s of the cases of Patil et al. (2026), equilibria rebuilt from
public input:

| Mode | Case | MILCA | CASTOR3D | NIMSTELL | JOREK |
|---|---|---|---|---|---|
| W7-A tearing (2, -1) | \(\eta=1.938\times10^{-7}\) Ωm | 3.70e3 | 3.71e3 | 3.62e3 | 3.3e3, own run 2.8e3 |
| | \(1.938\times10^{-6}\) Ωm | 1.076e4 | 1.075e4 | | 1.05e4, own run 1.053e4 |
| | \(1.938\times10^{-5}\) Ωm | 1.617e4 | 1.625e4 | | own run 1.624e4 |
| W7-A ballooning, n = 10 | 0.11 % beta, \(5.8\times10^{-7}\) Ωm | 1.640e5 | 1.584e5 | 1.643e5 | 1.572e5 |
| | 0.23 % beta, \(5.8\times10^{-7}\) Ωm | 2.778e5 | 2.677e5 | 2.79e5 | 2.72e5 |
| quasi-helical (4, 4), ideal | 2.5 % beta, \(\iota_0=1.03\) | 4.32e4, 4.72e4 | 4.5e4 | | |
| | 5 % beta, \(\iota_0=1.03\) | 0.953e5, 0.986e5 | 1.005e5 | | |

Values without "own run" are published and read from figures. CASTOR3D and NIMSTELL
solve linear full MHD, JOREK reduced MHD. MILCA has two quasi-helical modes with this
harmonic.

For resistive modes of the precise quasi-axisymmetric stellarator at 1 % beta, MILCA
and M3D-C1 agree within 11 % for n = 4. For n = 6 and 8 MILCA grows 1.3 to 2.1
times faster, [not explained yet](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#quasi-axisymmetric-resistive-modes).

Lowest ideal eigenvalue \(\Lambda\), incompressible, against the ideal stability code
TERPSICHORE on the same equilibrium and Fourier set:

| Case | m, n | MILCA | TERPSICHORE |
|---|---|---|---|
| LHD, central beta 2.97 % | 3, 2 | -5.96e-4 | -6.11e-4 |
| LHD, 3.86 % | 3, 2 | -1.764e-3 | -1.777e-3 |
| LHD, 4.72 % | 3, 2 | -2.441e-3 | -2.432e-3 |
| LHD, 5.55 % | 3, 2 | -2.204e-3 | -2.161e-3 |
| precise QA, 1 % beta, odd n | 12, -5 | -7.091e-3 | -7.096e-3 |
| precise QA, 1 % beta, even n | 5, -2 | -2.65e-3 | -2.85e-3 |
| W7-X high-mirror, 1 % beta | 3, -2 | -7.99e-4 | -7.94e-4 |

The last two modes reach the axis, and their MILCA values are not converged in
`core`. LHD without pressure and the QA vacuum field are stable in both codes.
Cases, resolution studies and published values:
[specification](https://github.com/itpplasma/milca/blob/main/docs/stability-benchmarks.md#lhd-fixed-boundary-benchmark-n--2-family),
[inputs](https://github.com/itpplasma/milca/tree/main/benchmarks/stellarator-stability),
[outputs](https://github.com/itpplasma/milca-benchmark-data/tree/main/benchmarks/stellarator-stability).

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
