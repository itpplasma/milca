# Bootstrap current and neoclassical fluxes against SFINCS and NEO-2

`neoclassical_surfaces` ([model](../../docs/bootstrap-current.md#drift-kinetics)) on one surface of published equilibria.
All codes solve the local drift-kinetic equation of electrons and deuterons (2.014 u) with the full linearised collision
operator. Results: [bootstrap current](../../docs/bootstrap-current.md#comparison-with-sfincs-and-neo-2).

| Code | Version | Licence |
| --- | --- | --- |
| [SFINCS](https://github.com/landreman/sfincs) version 3 | 8df54534 | BSD 2-Clause |
| [NEO-2](https://github.com/itpplasma/NEO-2), NEO-2-QL | 81bae31 | MIT |

## Equilibria

The files stay outside the repository.

| Name | File | Source, licence |
| --- | --- | --- |
| `wout_w7x.nc`, W7-X without coil ripple | `tests/test_files/wout_W7-X_without_coil_ripple_beta0p05_d23p4_tm_reference.nc` | [simsopt](https://github.com/hiddenSymmetries/simsopt), MIT |
| `wout_qh.nc`, quasi-helical, beta 5 % | `tests/test_files/wout_20220102-01-053-003_QH_nfp4_aspect6p5_beta0p05_iteratedWithSfincs_reference.nc` | simsopt, MIT |
| `wout_qa.nc`, quasi-axisymmetric, beta 2.5 % | `tests/test_files/wout_beta2.5_QA.nc` | [firm3d](https://github.com/ColumbiaStellaratorTheory/firm3d), MIT |
| `circ.bc`, circular tokamak | `python/tests/circ.bc` | [libneo](https://github.com/itpplasma/libneo), MIT |

## Profiles

Chosen, with \(T_e=T_i=T\), Coulomb logarithm 17 for all pairs and surface s = 0.5. W7-X: potential 0 or 3 kV · s.

| Case | n (m⁻³) | T (keV) |
| --- | --- | --- |
| W7-X | 1e20 (1 - s) | 3 (1 - s) |
| QA | 2.38e20 (1 - s⁵) | 9.45 (1 - s) |
| QH | 2.2e20 (1 - s⁵) | 10 (1 - s) |
| Tokamak | 5e19, d ln n/ds = -1 | 2, d ln T/ds = -2 |

## Stellarators

```sh
python compare.py write w7x 3 35 35 120 w7x35      # case, potential / s in kV, theta, zeta, Legendre, directory
(cd w7x35 && sfincs && neoclassical_surfaces milca.nml)
python compare.py read w7x35                       # SFINCS in SI units, needs h5py
```

A charge and d ln n/drho after the directory add a trace of tungsten:
`python compare.py write w7x 3 15 21 32 w7xw 40 -10`. Two gradients separate its D and V
([results](../../docs/impurity-transport.md#checks)).

SFINCS uses the trajectories of MILCA: electric drift with \(\langle B^2\rangle\), no change of speed or pitch by the electric
field. It reads a VMEC file only under a name that starts with `wout_`.

## Tokamak

NEO-2-QL: `neo2.in` with `boozer_s = 0.5`, two species with `conl_over_mfp_vec = -kappa`,
\(\kappa=2/l_c\), \(l_c=3T^2/(4\sqrt\pi\,n e^4\cdot17)\) (Gaussian units), `isw_qflux_na = 0`, `lag = leg = legmax = 6` or 8,
`phi_x_max = 5`, `eta_part_trapped = 50` or 70 and `collop_bspline_order = 3` or 4, `neo.in` with `inp_swi = 8`, one MPI
process per species. The flow is

$$
\langle u_a\cdot B\rangle=-\sum_b\big(D^{31}_{ab}A_{1b}+D^{32}_{ab}A_{2b}\big),\qquad
A_1=\frac{d\ln n}{dr}-\frac32\frac{d\ln T}{dr},\quad A_2=\frac{d\ln T}{dr},
$$

with `D31_AX`, `D32_AX` of the output and \(d/dr\) = `av_nabla_stor` \(\cdot\,d/ds\). The printed `ParFlow_AX_spec` contains the
flow of an induced electric field in addition. MILCA: `dk_surface_profile` with `circ.bc`.
