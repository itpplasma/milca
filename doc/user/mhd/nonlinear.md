---
title: Nonlinear MHD
---

## Visco-resistive MHD in two dimensions

$$
\begin{aligned}
\partial_t\rho+\nabla\cdot(\rho v)&=\nabla\cdot(D\nabla\rho)+S_\rho,\\
\rho(\partial_tv+v\cdot\nabla v)&=J\times B-\nabla p+\nabla\cdot(2\nu E_v)-v\,\big(\nabla\cdot(D\nabla\rho)+S_\rho\big),\\
\partial_tB&=-\nabla\times E,\qquad E=-v\times B+\eta(T)(J-J_s),\qquad B=\nabla\times A,
\end{aligned} \tag{1}
$$

with the symmetric traceless velocity gradient \(E_v\), heat equations for the temperatures \(T\), heat conductivity
\(\chi_\parallel bb+\chi_\perp(I-bb)\), viscosity \(\nu\), particle diffusivity
\(D\), particle source \(S_\rho\) and driven current \(J_s\). States are axisymmetric or helically symmetric.
Fourier harmonics about such a state are available for linear spectra and for
nonlinear coupling
([design](https://github.com/itpplasma/milca/blob/main/docs/nonlinear-resistive-mhd.md),
[weak form](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-weak-form.md),
[discretisation](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-section.md)).

There is no application and no input file. The solver runs from its tests:

```sh
ctest --test-dir build -R vrmhd
```

| Case | Status |
|---|---|
| manufactured solutions, waves, energy balance | passed |
| [stationary helical cylinder](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-cylinder.md) | solved, not compared with another code |
| [circular torus](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-torus.md) | steady state and toroidal limits checked analytically |
| [island in a slab](https://github.com/itpplasma/milca/blob/main/docs/vrmhd-island-benchmark.md) | setup and balances checked, island growth not run |
| published nonlinear result of another code | none reproduced |

## Steady islands in a torus

A circular torus carries a fixed external field with a 2/1 island:

$$
\begin{aligned}
-\nabla\cdot(K\nabla p)&=S,\qquad J\times B=\nabla p,\qquad \nabla\cdot J=0,\\
J_\parallel&=-\sigma_\parallel b\cdot\nabla\Phi,\qquad B=B_\mathrm{ext}+B_p,\qquad \nabla\times B_p=J,
\end{aligned} \tag{2}
$$

in units with \(\mu_0=1\), with \(K=\chi_\parallel bb+\chi_\perp(I-bb)\), plasma
current \(J\) and external field \(B_\mathrm{ext}\). MILCA solves (2)
for the full field, or its
[reduced-MHD form](https://github.com/itpplasma/milca/blob/main/docs/reduced-mhd-nn2.md)
\(B=B_\mathrm{ext}+\nabla u\times B_\mathrm{ext}\). JOREK model 183 solves the
time-dependent reduced equations to the same steady state.

| Comparison with JOREK 183 | Difference |
|---|---|
| [temperature, field fixed](https://github.com/itpplasma/milca/tree/main/benchmarks/island-heat-jorek) | 1.6e-6 at \(\chi_\parallel/\chi_\perp=10^3\) and \(10^5\), 4.5e-4 at \(10^7\) |
| [resonant field, 2 % beta on axis](https://github.com/itpplasma/milca/tree/main/benchmarks/island-pressure-jorek), full model | 1.1 to 1.9 % |
| same, reduced model | at most 0.33 % |
| same, reduced model, 0.2 % beta on axis | 0.003 % |

```sh
island_heat     RATIO NR ORDER MODES NPHI
island_pressure RATIO NR ORDER MODES S0 SIGMA_PAR [P_B [SIGMA_PAR/SIGMA_PERP [full|reduced]]]
```

`RATIO` is \(\chi_\parallel/\chi_\perp\), `NR` the number of radial rings,
`ORDER` the element degree, `MODES` the highest toroidal mode number and `NPHI`
the number of toroidal planes. The heat source is
\(S=\)`S0`\(\,\chi_\perp e^{-(r/0.3a)^2}\) at distance r from the axis and minor
radius a. `P_B` is the wall pressure (default 0). `SIGMA_PERP` is a small
perpendicular conductivity that regularises the potential (default ratio
`RATIO`). The default model is `full`. Both programs print profiles, the
second also the resonant field and the O and X points.

## Vacuum response for JOREK

`jorek_vacuum` computes the vacuum response matrix that JOREK reads for
free-boundary runs:

```sh
jorek_vacuum boundary=boundary.txt out=starwall-response.dat modes=1 wall=1.2
```

Input is the `boundary.txt` of JOREK. `modes` is a comma-separated list of
\(n\ge1\), `wall` the radius of a circular ideal wall about the centroid of the
boundary, which `wall_r` and `wall_z` move. Without `wall` there is no wall.
`n_w` (default 64) must be at least the number of MPI tasks of the JOREK run. The wall dependence of the 2/1 tearing
growth rate approaches cylinder theory as the resistivity falls, and the
absolute rate without a wall is 0.23 to 2.2 times that of cylinder theory
([benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/jorek-vacuum),
[specification](https://github.com/itpplasma/milca/blob/main/docs/jorek-vacuum-response.md)).

## M3D-C1

[M3D-C1](https://github.com/PrincetonUniversity/M3DC1) solves (1) and its
two-fluid extension in 3D, including stellarators. Its source is public. The
licence is the three-clause BSD text plus a clause that grants a licence on
published enhancements, which GitHub does not recognise as a standard licence.
MILCA has not been compared with it.

## References

- M. Hoelzl et al., Nucl. Fusion 61, 065001 (2021),
  [doi:10.1088/1741-4326/abf99f](https://doi.org/10.1088/1741-4326/abf99f):
  JOREK.
- S. Jardin, *Computational Methods in Plasma Physics*, CRC Press (2010).
