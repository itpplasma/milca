---
title: MHD equilibrium
---

$$
J\times B=\nabla p,\qquad \nabla\times B=\mu_0J,\qquad \nabla\cdot B=0. \tag{1}
$$

The models differ in the topology they allow and in what closes (1).
[Equilibrium models](../models.html) gives the equation of each, this page
the program, its files and its benchmarks.

\(\psi\) is the poloidal flux per radian, \(q\) the safety factor, \(\iota\)
the rotational transform, \(s\) the normalised toroidal flux.

## 1D: cylinder

`gold_hoyle_demo` evaluates the force-free Gold-Hoyle pinch.
Input: namelist `&gold_hoyle` with `r0`, `a`, `b0`, `q`, `samples`
([example](https://github.com/itpplasma/milca/blob/main/examples/gold_hoyle.in)).

## 2D: axisymmetric

$$
\Delta^*\psi=-\mu_0R^2p'(\psi)-FF'(\psi),\qquad F=RB_\varphi. \tag{2}
$$

| Problem | Program and namelist | Input files | Specification |
|---|---|---|---|
| fixed boundary, given profiles or given \(q\) | `grad_shafranov_demo`, `&grad_shafranov` | shape parameters or boundary, profile and mesh files ([example](https://github.com/itpplasma/milca/blob/main/examples/grad_shafranov_circle.in)) | [fixed boundary](https://github.com/itpplasma/milca/blob/main/docs/grad-shafranov.md), [given q](https://github.com/itpplasma/milca/blob/main/docs/gs-inverse.md) |
| fixed boundary, splines | `gs_spline_fixed`, `&gs_spline_fixed` | `boundary_file` (count, then R Z), `profile_file` | [fixed boundary](https://github.com/itpplasma/milca/blob/main/docs/grad-shafranov.md) |
| free boundary | `gs_free`, `&gs_free` | `boundary_file`, `coil_file`, `profile_file`, `currents` or a fit to `constraints_file` | [free boundary](https://github.com/itpplasma/milca/blob/main/docs/gs-free-boundary.md) |
| free boundary, splines | `gs_spline_free`, `&gs_spline_free` | wall, interface, target, profile, coil and seed files | [free boundary](https://github.com/itpplasma/milca/blob/main/docs/gs-free-boundary.md) |

The [Grad-Shafranov page](../grad-shafranov.html) has a worked example.

Benchmarks:
[exact fixed-boundary solutions](https://github.com/itpplasma/milca/tree/main/benchmarks/gs-phase1),
[exact free boundary](https://github.com/itpplasma/milca/tree/main/benchmarks/free-boundary-exact),
[FreeGS](https://github.com/itpplasma/milca/tree/main/benchmarks/freegs).

## 3D: nested flux surfaces

The equilibrium minimises

$$
W=\int\Big(\frac{|B|^2}{2\mu_0}-p\Big)\,dV \tag{3}
$$

at fixed toroidal and poloidal flux and fixed \(p(s)\), for a map between flux
coordinates and space.

```sh
./build/nested_equilibrium --config examples/nested-equilibrium/helical-ellipse.nml
```

Input is one namelist with boundary, profiles and resolution. Output is
`output/nested_equilibrium.nc`. The
[nested 3D equilibrium page](../nested-equilibrium.html) documents both.
`milca_import INPUT OUTPUT.nml` converts VMEC, GVEC, DESC and SPECTRE inputs
([import](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-import.md)).

Examples:
[20 input files](https://github.com/itpplasma/milca/tree/main/examples/nested-equilibrium),
[exact 3D solutions of Landreman and of Issan et al.](https://github.com/itpplasma/milca/tree/main/examples/nested-oracles).

Specifications:
[triangle-Fourier](https://github.com/itpplasma/milca/blob/main/docs/ideal-map-3d.md),
[spline-Fourier](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md),
[direct flux map](https://github.com/itpplasma/milca/blob/main/docs/flux-map.md),
[free boundary](https://github.com/itpplasma/milca/blob/main/docs/ideal-free-boundary.md).

Benchmarks:
[VMEC++, DESC and GVEC on exact cases](https://github.com/itpplasma/milca/tree/main/benchmarks/nested),
[21 public device decks](https://github.com/itpplasma/milca/tree/main/benchmarks/devices),
[spline-Fourier](https://github.com/itpplasma/milca/tree/main/benchmarks/spline-fourier),
[free boundary](https://github.com/itpplasma/milca/tree/main/benchmarks/free-boundary-sf).

## 3D: islands and chaotic field lines

\(b=B/|B|\), \(\chi_\parallel\) and \(\chi_\perp\) are heat conductivities
along and across the field, \(\sigma_\parallel\) the parallel electrical
conductivity, \(\Phi\) the electrostatic potential, \(S\) the heat source and
\(K=\chi_\parallel bb+\chi_\perp(I-bb)\).

| Model | Closure | Program | Input | Specification |
|---|---|---|---|---|
| vacuum field in a box around the plasma | \(J=0\) | `coil_box_vacuum` | `&box`: MAKEGRID coils, wall, resolution | [vacuum](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-nonnested.md) |
| resistive relaxed state | \(-\nabla\cdot(K\nabla p)=S\), \(J_\parallel=-\sigma_\parallel b\cdot\nabla\Phi\) | `coil_box_equilibrium` | `&box` and `&plasma` | [resistive relaxed](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-nonnested-nn2.md) |
| Taylor state | \(\nabla\times B=\mu B\) | module `milca_nonnested_beltrami` | | [Taylor state](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-beltrami.md) |
| multi-region relaxed MHD (MRxMHD) | Taylor states between ideal interfaces, \([p+B^2/2\mu_0]=0\) | `milca_mrxmhd` | SPECTRE TOML file | [MRxMHD](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-mrxmhd.md) |

```sh
milca_mrxmhd INPUT.toml [MPOL NTOR ELEMENTS DEGREE NPERIOD [COILS CURRENTS] [points=FILE] [steps=N] [mint=K]]
```

writes the interfaces to `INPUT.toml.mrx`. With `NPERIOD` > 0 it follows field
lines over that many field periods and writes their punctures to
`INPUT.toml.poincare`. `points=FILE` writes the field at the given points to
`FILE.B`. All five numbers must precede the options.

`coil_box_vacuum` prints the error against the Biot-Savart field,
`coil_box_equilibrium` pressure and beta, and with `island_turns` the island
points and widths. Both write field-line punctures to `trace_file`.

Benchmarks:
[LHD coils](https://github.com/itpplasma/milca/tree/main/benchmarks/coil-box-lhd),
[W7-X coils](https://github.com/itpplasma/milca/tree/main/benchmarks/coil-box-w7x),
[precise QA coils](https://github.com/itpplasma/milca/tree/main/benchmarks/nn1_qa),
[Taylor state against SPEC](https://github.com/itpplasma/milca/tree/main/benchmarks/beltrami),
[MRxMHD against SPECTRE](https://github.com/itpplasma/milca/tree/main/benchmarks/mrxmhd),
[island with finite pressure against JOREK](https://github.com/itpplasma/milca/tree/main/benchmarks/island-pressure-jorek).

## References

- M. Landreman and R. Jorge, J. Plasma Phys. 86, 905860510 (2020),
  [doi:10.1017/S002237782000121X](https://doi.org/10.1017/S002237782000121X):
  Mercier criterion near the axis.
- M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022),
  [arXiv:2108.03711](https://arxiv.org/abs/2108.03711): precise QA and QH
  configurations.

The specifications cite the sources of each model.
