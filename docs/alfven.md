# Shear-Alfvén continuum (P1h stage A1)

Stage A1 of [P1h](stability.md#alfven-eigenmodes-and-structure-preserving-kinetic-mhd-p1h)
starts with the continuous spectrum of shear Alfvén waves on the flux surfaces
of a 3D equilibrium given in Boozer coordinates `(s, theta, phi_B)`, with `s`
the normalized toroidal flux, `psi' = dpsi_tor/ds` and the geometric Jacobian
`sqrt g = X_s . (X_theta x X_phiB)` of the [Boozer file](../src/equilibrium/boozer_file.f90).

## Model

Ideal MHD at low beta with the slow sound wave decoupled. On one surface the
potential `Phi(theta, phi_B)` makes the field-line bending and the inertia
stationary [1, eq. 5]:

```
int |sqrt g| (|grad s|^2/B^2) ( |B.grad Phi|^2 - mu0 rho omega^2 |Phi|^2 ) dtheta dphi_B = 0,     (1)
B.grad = (psi'/sqrt g) (iota d_theta + d_phi_B).                                                   (2)
```

With `Phi = sum_j x_j exp(i(m_j theta - n_j phi_B))` and `k_j = m_j iota - n_j`,
(1) is the Hermitian generalized eigenproblem

```
A x = mu0 rho omega^2 M x,                                                                         (3)
A_ij = k_i k_j < psi'^2 |grad s|^2/(B^2 |sqrt g|) e_ij >,    M_ij = < |sqrt g| |grad s|^2/B^2 e_ij >,  (4)
e_ij = exp(i((m_j - m_i) theta - (n_j - n_i) phi_B)),                                              (5)
```

with `< >` the average over one field period. Harmonics whose `n` differ by a
non-multiple of the field period do not couple. On a stellarator-symmetric
surface the real cos (`parity = +1`, as in STELLGAP) or sin (`parity = -1`, as
in AE3D) sector replaces (5) by half the sum of the difference and the sum
phase, `A_ij = k_i k_j (C_b(d) - p C_b(s))/2`, `M_ij = (C_i(d) + p C_i(s))/2`.

The two weights of (4) are FortSym leaves
([gen_alfven_continuum.f90](../gen/gen_alfven_continuum.f90)). Their Fourier
averages come from a uniform `ntheta x nphi` grid, and the dense problem (3)
is solved per surface by FortNum's `zhegv`, in parallel over surfaces.
`alfven_continuum INPUT` prints `s`, `f = omega/2 pi` and the dominant harmonic
of each branch.

## Verification

| check | case | result |
|---|---|---|
| cylinder limit `omega = |k| v_A/R0` | circular file, `R0/a = 2000` | 15 branches within 1e-3 (CTest `alfven_continuum_cylinder`) |
| parity identity | helical stellarator-symmetric file | complex spectrum on `S` and `-S` equals cos plus sin spectra on `S` to 1e-10 |
| CTOK tokamak [2], `n = 2`, `m = 0..12` | public STELLGAP/AE3D test problem | 99 surfaces: ALFVEX [R8] within 9.3e-6 (mean 1.4e-6), STELLGAP [R7] within 0.78 % (mean 0.50 %), the same as ALFVEX against STELLGAP |
| Landreman-Paul QA [3], VMEC++ `ns = 201` | 43 harmonics of the odd family, cos sector | 200 surfaces: ALFVEX within 4.5e-5 (mean 8e-7), STELLGAP within 0.30 % (mean 0.23 %), the same as ALFVEX against STELLGAP |
| W7-X, VMEC++ example deck, beta 4 % | 43 harmonics of the `n = 1` family, cos sector | 98 surfaces: ALFVEX within 2.2e-4 (mean 6.8e-6), STELLGAP within 0.20 % (mean 0.18 %), the same as ALFVEX against STELLGAP |
| precise QA of Knyazev et al. [4], archived finite-beta `boozmn` | AE3D's 162 harmonics of the `n = 0 mod 2` family, cos sector | 47 surfaces: ALFVEX within 1.6e-4 (mean 2.2e-5), archived STELLGAP within 3.0 % (mean 0.83 %), the same as ALFVEX against STELLGAP |

STELLGAP evaluates the metric on full-grid surfaces by averaging the
neighbouring half surfaces and labels surface `k` as `k/(ns - 1)`, which lies
at `(k - 1)/(ns - 1)`. Its remaining offset of 0.2 to 0.8 % comes from its
metric code `xmetric`, which samples `theta = 2 pi j/(ith - 1)` with the
endpoint repeated, while the continuum code transforms the data as
`2 pi j/ith`. With `xmetric` sampling `2 pi j/ith` and the label corrected,
STELLGAP differs from MILCA by a mean of 1.1e-6 (QA), 4.3e-6 (W7-X) and 7e-5
(CTOK, `s < 0.94`). booz_xform leaves modes above `m = 12` at its noise floor near the
axis, so the Boozer reader divides each mode only by the power of `s`
its data show there (`data_power`), which keeps the radial derivative of
these modes free of amplified noise.

The equilibria, the STELLGAP runs and the comparison scripts are kept outside
this repository. STELLGAP was built from ORNL-Fusion/Stellgap
9be3aa959bb36bd8c47e8598b6ed283e57a45336 with LIBSTELL of STELLOPT
c761def7d7ba6038840a77da6d4c18a503686778 and reproduces the published CTOK
answer to 1.2e-7. ALFVEX ran at uwplasma/fax cb7f1dabe7 (2.1.0), VMEC++ and
booz_xform as PyPI packages, the conversion to `.bc` with libneo's
`booz_xform_to_bc`.

## Global modes

The reduced ideal-MHD weak form of AE3D [5, eq. 4], without the current and
pressure terms, for the electrostatic potential `phi`:

```
omega^2 int mu0 rho/B^2 grad(phi~)* . grad(phi) dV = int grad(u~)* . grad(u) dV,           (6)
u = b.grad(phi) = B/(G + iota I) (iota d_theta + d_phi_B) phi,                              (7)
```

with the full contravariant metric of `(s, theta, phi_B)` (FortSym leaf
`alfven_inverse_metric`). `phi = sum_a f_a(s) exp(i(m_a theta - n_a phi_B))`
over one toroidal family, `f_a` in C0 Lagrange elements of order 1 to 3 on
`[s_in, s_out]` with Gauss quadrature, `phi = 0` at `s_out` and for `m /= 0` at
`s_in`. (6) is a Hermitian banded pencil `A x = omega^2 M x`
([alfven_global.f90](../src/mhd/alfven_global.f90)). The modes nearest a target
come from shift-invert Lanczos in the `M` inner product on the band LU of
`A - sigma M`, a dense solve gives all of them. `alfven_global INPUT` prints
frequency, residual, dominant harmonic and its peak, optionally the profiles.

| check | case | result |
|---|---|---|
| uniform cylinder | flat iota, constant B, `R0/a = 2000` | every radial mode at its continuum value within 1e-3 (CTest `alfven_global_modes`) |
| shift-invert | public tok02 tokamak, `n = 1`, `m = 0..5` | the six values nearest the target equal the dense ones to 1e-8 |
| ITPA-EP TAE [6], VMEC++ `ns = 201` | `n = 6`, `m = 5..16`, hydrogen 2e19 m^-3 | TAE 65.6852 kHz (omega = 4.127e5 rad/s), converged to 1e-9 with cubic elements, ALFVEX on the same file 65.6835 kHz (200 linear elements, MILCA's linear-element error there 3.1e-5), m = 10, 11 profiles coincide, inside the published MHD band 3.9 to 4.4e5 rad/s [6, fig. 2a] |
| CTOK [2] | `n = 2`, `m = 0..12`, AE3D's density | TAE 267.17 kHz, peak `s = 0.435`, `m = 2`, ALFVEX 266.98 kHz. AE3D's 337.9 kHz moves to 266.1 kHz once three of its `iota'` terms are corrected (ORNL-Fusion/AE3D#6) |
| W7-X, as the continuum row | 43 harmonics of the `n = 1` family, 120 cubic elements | gap modes at 90.238, 100.731 and 231.098 kHz, peaks at `r/a` 0.80, 0.82 and 0.76, against ALFVEX 90.238, 100.731 and 231.096 kHz (within 1.1e-5). Both are extrapolated: MILCA's `s_out` to 1, where ALFVEX puts `phi = 0`, and ALFVEX's radial spacing to zero. These edge-near modes move by 1e-3 between `s_out = 0.9948` and 1 |
| precise QA [4] | as the continuum row, 48 elements, `s = 0.01..0.98` | the 26 to 35 kHz gap is crossed by continuum branches of the highest harmonics (`m = 25, 26`). The modes there multiply from 7 to 34 between linear and cubic elements, so no isolated mode exists to match the archived AE3D mode at 30.31 kHz |

Element orders 1, 2 and 3 converge as `h^2`, `h^4` and `h^6` in the TAE
frequency.

## Next

The orbit-spectrum response of stage A2 on the ITPA TAE.

## Sources

1. D. A. Spong, R. Sanchez and A. Weller, Phys. Plasmas 10, 3217 (2003),
   doi:10.1063/1.1590316.
2. STELLGAP and AE3D CTOK test problems, ORNL-Fusion/Stellgap (MIT),
   https://github.com/ORNL-Fusion/Stellgap.
3. M. Landreman and E. Paul, Phys. Rev. Lett. 128, 035001 (2022),
   doi:10.1103/PhysRevLett.128.035001, input file from hiddenSymmetries/simsopt
   `tests/test_files/input.LandremanPaul2021_QA` (MIT).
4. Knyazev et al., J. Plasma Phys. (2026), arXiv:2603.03118, data
   doi:10.5281/zenodo.21299908 (CC-BY-4.0).
5. D. A. Spong, E. D'Azevedo and Y. Todo, Phys. Plasmas 17, 022106 (2010),
   doi:10.1063/1.3313818.
6. A. Könies et al., Nucl. Fusion 58, 126027 (2018), doi:10.1088/1741-4326/aae4e6,
   VMEC input from uwplasma/fax `examples/data/input.ITPA_Konies2018` (MIT),
   run at `ns = 201`.

Comparators [R7] STELLGAP and [R8] FAX, released as ALFVEX since 2.0, as
listed in [stability.md](stability.md#sources).
