---
title: MHD equilibrium
---

$$
J\times B=\nabla p,\qquad \nabla\times B=\mu_0J,\qquad \nabla\cdot B=0. \tag{1}
$$

The models differ in the topology they allow and in what closes (1).
[Equilibrium models](../models.html) gives the equation of each, this page
the program and its files.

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
[spline-Fourier](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md),
[direct flux map](https://github.com/itpplasma/milca/blob/main/docs/flux-map.md),
[free boundary](https://github.com/itpplasma/milca/blob/main/docs/spline-fourier-map.md#free-boundary).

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
milca_mrxmhd INPUT.toml [MPOL NTOR ELEMENTS DEGREE NPERIOD [COILS CURRENTS] [points=FILE] [steps=N] [mint=K] [stability] [noband] [check] [swept] [x2]]
```

writes the interfaces to `INPUT.toml.mrx`. With `NPERIOD` > 0 it follows field
lines over that many field periods and writes their punctures to
`INPUT.toml.poincare`. `points=FILE` writes the field at the given points to
`FILE.B`. All five numbers must precede the options.

`stability` with `mint=K` below MPOL prints the lowest eigenvalues of the energy of the converged state. A negative one
means that the plasma is unstable to a displacement of the interfaces, with reconnection allowed inside every region. It gives
no growth rate. The boundary of the plasma is fixed.

The program also prints an [estimated error](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-mrxmhd.md#input-and-output)
from two coarser solves. `noband` turns this off.

`x2` after the coils and their currents lets the boundary of a plasma without net current move in unbounded space instead of a vacuum region up to
a fixed boundary. The [field error for W7-X](https://github.com/itpplasma/milca/blob/main/benchmarks/mrxmhd/README.md#vacuum-field-against-biot-savart) is the same either way.

`swept` with `mint=K` below MPOL describes the motion of an interface by the area it sweeps instead of its displacement along the normal. Use it for
cross-sections with sharp edges. In the W7-X vacuum with 14 harmonics it lowers the field error five times.
`check` compares the derivatives with finite differences.

`coil_box_vacuum` prints the error against the Biot-Savart field,
`coil_box_equilibrium` pressure and beta, and with `island_turns` the island
points and widths. Both write field-line punctures to `trace_file`.

`coil_box_equilibrium` also prints the [estimated error](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-nonnested-nn2.md#error-band-of-the-coil-box)
of these numbers from two coarser solves, which it keeps in `INPUT.nml.coarse1.log` and `INPUT.nml.coarse2.log`.
`error_band = .false.` in `&box` turns this off.

In `&plasma`, `state_file` keeps the solved state, and a second run with the same `&box` reads it instead of solving.
`ballooning_points = 41` with up to eight rays `ballooning_ray(:,k) = R1, Z1, R2, Z2, phi` prints the ideal
ballooning limit \(\gamma^2\mu_0\rho\) in T²/m² on the field lines through 41 points of every ray, also inside islands. A
positive value is unstable. `ballooning_turns` is the length to each side in toroidal turns. The table also holds the value at twice
the length and that of a second form of the drive, which differs from the first by the error of the force balance.

With `nested_file`, a nested equilibrium of the same coils in VMEC format, and `source_peak = 1` the heat source is the
one that holds the pressure of that equilibrium as long as no island forms. The pressure has to reach the edge with zero slope.
The entries `density` (m^-3), `electron_temperature`, `ion_temperature` (eV, coefficients in the normalized toroidal flux),
`effective_charge` and `helicity` add the
[bootstrap current](https://github.com/itpplasma/milca/blob/main/docs/equilibrium-nonnested-nn2.md#nested-equilibrium-as-input) of a
quasi-symmetric field. There is then no loop voltage.

The namelist `&growth` adds growth rates of the equilibrium with its islands, from resistive MHD reduced by a strong toroidal field.

| entry | meaning | default |
|---|---|---|
| `mass_density` | kg/m³, a value above zero switches the calculation on | 0 |
| `resistivity` | Ohm m | |
| `conduction` | diffusivity of heat across the field, m²/s, along it `chi_ratio` times as large | |
| `viscosity` | kinematic viscosity, m²/s | 0 |
| `growth_shift` | the modes with rates next to this one are searched, in 1/s | 0 |
| `growth_modes` | number of modes | 4 |
| `adiabatic_index` | | 5/3 |

Every line `growth` holds the rate in 1/s, the frequency in rad/s, the residual, the share of the harmonics 0, 1, ... in the potential,
and R, Z in m and phi in rad of its largest value. The modes have the field periodicity of the box, and the wall is an ideal conductor. A rate counts only when it stays the
same with more `modes`. Without viscosity it does not: interchange modes grow faster the shorter they are.

Compare two values of `chi_ratio`. Parallel conduction leaks across the surfaces in proportion to it: with 8 toroidal modes the pressure on the axis of a
quasi-axisymmetric stellarator is 7 % low at 1e5, 0.7 % at 1e4 and correct at 1e3. Islands flatten the pressure only at large ratios, so they need more modes instead.

[Benchmarks](benchmarks.html) lists the comparisons with other codes.
