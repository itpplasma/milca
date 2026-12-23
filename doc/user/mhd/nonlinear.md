---
title: Nonlinear MHD
---

## Steady islands in a torus

A circular torus carries a fixed external field with a 2/1 island:

$$
\begin{aligned}
-\nabla\cdot(K\nabla p)&=S,\qquad J\times B=\nabla p,\qquad \nabla\cdot J=0,\\
J_\parallel&=-\sigma_\parallel b\cdot\nabla\Phi,\qquad B=B_\mathrm{ext}+B_p,\qquad \nabla\times B_p=J,
\end{aligned} \tag{1}
$$

in units with \(\mu_0=1\), with \(K=\chi_\parallel bb+\chi_\perp(I-bb)\), plasma
current \(J\) and external field \(B_\mathrm{ext}\). MILCA solves (1)
for the full field, or its
[reduced-MHD form](https://github.com/itpplasma/milca/blob/main/docs/reduced-mhd-nn2.md)
\(B=B_\mathrm{ext}+\nabla u\times B_\mathrm{ext}\).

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
`n_w` (default 64) must be at least the number of MPI tasks of the JOREK run. The growth rates of JOREK with this response are [not validated](gaps.html)
([benchmark](https://github.com/itpplasma/milca/tree/main/benchmarks/jorek-vacuum),
[specification](https://github.com/itpplasma/milca/blob/main/docs/jorek-vacuum-response.md)).

## Visco-resistive MHD in two dimensions

$$
\begin{aligned}
\partial_t\rho+\nabla\cdot(\rho v)&=\nabla\cdot(D\nabla\rho)+S_\rho,\\
\rho(\partial_tv+v\cdot\nabla v)&=J\times B-\nabla p+\nabla\cdot(2\nu E_v)-v\,\big(\nabla\cdot(D\nabla\rho)+S_\rho\big),\\
\partial_tB&=-\nabla\times E,\qquad E=-v\times B+\eta(T)(J-J_s),\qquad B=\nabla\times A,
\end{aligned} \tag{2}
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
