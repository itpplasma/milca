---
title: Magnetohydrodynamics
ordered_subpage: equilibrium.md
                 stability.md
                 alfven.md
                 response.md
                 nonlinear.md
                 benchmarks.md
                 gaps.md
---

MILCA solves equilibrium, linear and nonlinear problems of
magnetohydrodynamics (MHD). The momentum, induction, Ohm and Ampère equations are

$$
\rho\,(\partial_t v+v\cdot\nabla v)=J\times B-\nabla p,\qquad
\partial_t B=-\nabla\times E,\qquad E+v\times B=\eta J,\qquad
\mu_0J=\nabla\times B,
$$

with mass density \(\rho\), velocity \(v\), current density \(J\), magnetic
field \(B\), pressure \(p\), electric field \(E\) and resistivity \(\eta\).
Ideal MHD has \(\eta=0\). Each page adds the equations for density and pressure.

## Capabilities

1D means a cylinder, 2D an axisymmetric or helically symmetric state, 3D a
stellarator or a perturbed tokamak. *Linear* problems take the equilibrium in
the stated dimension and one family of coupled Fourier harmonics on top.

| Problem | 1D | 2D | 3D |
|---|---|---|---|
| [Equilibrium](equilibrium.html) | force-free pinch | fixed and free boundary | nested surfaces, islands, relaxed regions, free boundary |
| [Linear ideal stability](stability.html) | external and internal modes, wall, vacuum | fixed boundary | fixed boundary, agrees with TERPSICHORE for LHD, W7-X and QA |
| [Alfvén waves](alfven.html) | continuum | continuum, gap modes, fast-ion drive | continuum, gap modes |
| [Response to external coils](response.html) | layer models | shielded, ideal, resistive | not available |
| [Nonlinear MHD](nonlinear.html) | not available | full visco-resistive MHD, tests only | steady states with one island in a circular torus |

The [benchmarks](benchmarks.html) page lists every comparison with its input
files. The [gaps and bugs](gaps.html) page lists what is missing or wrong per
model.

## Linear MHD in stellarators

| Subject | Compared with | Result |
|---|---|---|
| \(\lvert B\rvert\) and Boozer coordinates, LHD | VMEC++, booz_xform, GVEC | agree to 1e-3 in \(\lvert B\rvert\), to 4e-5 in Boozer coordinates |
| Mercier criterion, LHD | VMEC++ | agrees to 2.5 % |
| ideal modes, LHD, n = 2 family | TERPSICHORE on the same equilibria | agree within 2.4 % from 2.97 to 5.55 % central beta |
| ideal modes, W7-X variant, N = 2 family | TERPSICHORE on the same equilibrium | same mode, the growth depends on MILCA's core radius: -7.99e-4 at 0.01 against -7.94e-4 |
| the same W7-X variant | published CAS3D eigenvalue with 139 harmonics | same mode, normalisation not established |
| ideal modes, precise QA at 1 % beta | TERPSICHORE on the same equilibrium | agree to 0.1 % (odd n) and 7 % (even n) for \(\lvert n\rvert\le5\) |
| Alfvén continuum, precise QA and W7-X | ALFVEX, STELLGAP | agree to 2.2e-4 (ALFVEX) and 0.23 % (STELLGAP) |
| Alfvén gap modes, W7-X | ALFVEX | agree to 1.1e-5 after extrapolation to the plasma edge |
| resistive, tearing and ballooning modes | none | not started |
| any stellarator mode | JOREK, M3D-C1 | no comparison exists |

Details: [stability](stability.html#stellarators) and
[Alfvén waves](alfven.html).

## Other codes

*Run* means that MILCA's comparison ran the code. *Published* means that only
numbers from papers are used.

| Code | Licence | Problem | Use here |
|---|---|---|---|
| [VMEC++](https://github.com/proximafusion/vmecpp) | MIT | 3D nested equilibrium | run |
| [DESC](https://github.com/PlasmaControl/DESC) | MIT | 3D nested equilibrium | run |
| [GVEC](https://gitlab.mpcdf.mpg.de/gvec-group/gvec) | MIT | 3D nested equilibrium | run |
| [SPEC](https://github.com/PrincetonUniversity/SPEC) | MIT | relaxed 3D equilibrium | run |
| [SPECTRE](https://gitlab.com/spectre-eq/spectre) | MIT | relaxed 3D equilibrium | run |
| [FreeGS](https://github.com/freegs-plasma/freegs) | LGPL-3.0 | 2D free boundary | run |
| [TERPSICHORE](https://gitlab.epfl.ch/spc/public/terpsichore) | Apache-2.0 | 3D linear ideal stability | run |
| [STELLGAP](https://github.com/ORNL-Fusion/Stellgap) and [AE3D](https://github.com/ORNL-Fusion/AE3D) | MIT | Alfvén continuum and modes | run |
| [ALFVEX](https://github.com/uwplasma/ALFVEX) (formerly FAX) | MIT | Alfvén continuum and modes | run |
| [JOREK](https://github.com/iterorganization/JOREK) | LGPL-3.0 | nonlinear reduced and full MHD | run in tokamak geometry |
| [M3D-C1](https://github.com/PrincetonUniversity/M3DC1) | public source, three-clause BSD terms plus a clause on published enhancements | nonlinear and linear MHD | not run |
| [GPEC with DCON](https://github.com/PrincetonUniversity/GPEC) | MIT | 2D linear ideal stability and response | conventions only |
| CAS3D, CASTOR3D, STARWALL | closed | 3D linear stability, walls | published |

## Data

The repository holds input files, recipes and tables of results. Equilibria
and coils of real devices come from public sources with an open licence.
[`fetch.py`](https://github.com/itpplasma/milca/tree/main/benchmarks/configurations)
downloads them and checks their checksums.
[Public equilibria and coil sets](https://github.com/itpplasma/milca/blob/main/docs/public-configurations.md)
lists sources and licences.
