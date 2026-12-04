---
title: Grad-Shafranov equilibrium
---

The poloidal flux per radian \(\psi(R,Z)\) of an axisymmetric equilibrium
solves

$$
\Delta^*\psi \equiv R\,\partial_R\Big(\frac{1}{R}\partial_R\psi\Big)+\partial_Z^2\psi
= -\mu_0R^2p'(\psi)-FF'(\psi), \qquad \psi=0 \text{ on the boundary},
$$

with pressure \(p\), \(F=RB_\varphi\) and vacuum permeability \(\mu_0\).
The field is \(B_R=-\partial_Z\psi/R\), \(B_Z=\partial_R\psi/R\) (COCOS 3).
MILCA solves the weak form with continuous finite elements of polynomial order
1, 2 or 3 (P1, P2, P3) on triangles, curved along the boundary for P2 and P3
(module `milca_grad_shafranov`).

## Solov'ev check

For constant \(p'\) and \(F F'=0\),

$$
\psi = \frac{(R^2-1)^2}{4}+\frac{R^2Z^2}{\kappa^2}-a^2
\quad\Rightarrow\quad
\Delta^*\psi=\Big(2+\frac{2}{\kappa^2}\Big)R^2,
$$

with lengths in units of the major radius, minor radius \(a\) and elongation
\(\kappa\). Then \(\mu_0p'=-(2+2/\kappa^2)\) and the boundary is the level
set \(\psi=0\). The program meshes that boundary with \(a=0.3\),
\(\kappa=1.7\), solves on four meshes per element order and compares with the
exact \(\psi\) at the nodes:

```fortran
{!examples/doc/solovev.f90!}
```

```text
{!build/doc-media/doc_solovev.txt!}
```

![Flux surfaces of the P2 solution](|media|/solovev_flux.svg)

![Largest nodal error against mesh size](|media|/solovev_convergence.svg)

The slopes are about 2, 3 and 4 for P1, P2 and P3.

## Applications

| Program | Problem |
|---|---|
| `grad_shafranov_demo --config FILE` | fixed boundary, circular or shaped (elongation `kappa`, triangularity `delta`) or a boundary file, with `solve_mode = 'prescribed_constant_q'` a constant safety factor q |
| `gs_free --config FILE` | free boundary in the field of coils, with the coil-current inverse |

```text
{!examples/grad_shafranov_circle.in!}
```

Design specifications (not rendered on this site):
[fixed boundary](https://github.com/itpplasma/milca/blob/main/docs/grad-shafranov.md),
[prescribed q](https://github.com/itpplasma/milca/blob/main/docs/gs-inverse.md),
[free boundary](https://github.com/itpplasma/milca/blob/main/docs/gs-free-boundary.md).
